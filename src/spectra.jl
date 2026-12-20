import DSP, FFTW

"""
    signal_spectrum(t,U; demean=false, segment=..., overlap=segment÷2)

A [discrete Fourier transform](https://en.wikipedia.org/wiki/Discrete_Fourier_transform)
sums samples against oscillations at `fₖ = k*fs/N`. The one-sided amplitude is `2abs(Xₖ)/N`
except at zero and the unpaired Nyquist bin, where it is `abs(Xₖ)/N`.

[Welch’s method](https://docs.juliadsp.org/stable/periodograms/) averages the power
densities of overlapping Hann windows. The separate full-record energy density equals
`psd * N/fs`.

Analyze equally spaced real samples, one channel per row or a single vector. Frequency and
time are in reciprocal units. Full-record one-sided spectra have shape (channels,
frequencies). Spectrograms add a final window index.
"""
function signal_spectrum(t,U::AbstractVecOrMat{<:Real};demean=false,
                         segment::Int=clamp(length(t)÷4,4,512),overlap::Int=segment÷2)
    n = length(t)
    X = U isa AbstractVector ? reshape(Float64.(U),1,:) : Float64.(U)
    size(X,2)==n || throw(DimensionMismatch("expected one column per time sample"))
    4<=segment<=n && 0<=overlap<segment || throw(ArgumentError("invalid segment length or overlap"))
    !isempty(X) && all(isfinite,X) && all(isfinite,t) || throw(ArgumentError("expected finite samples"))
    dt = Float64(last(t)-first(t))/(n-1)
    dt>0 && isfinite(dt) && all(h->isapprox(h,dt;rtol=1e-6),diff(t)) ||
        throw(ArgumentError("resample onto an increasing uniform time grid"))
    fs = inv(dt)
    demean && (X .-= sum(X;dims=2)./n)
    coefficients = FFTW.rfft(X,2)
    amplitude = abs.(coefficients)./n
    # Only the paired positive and negative frequency bins need doubling.
    amplitude[:,2:end-iseven(n)] .*= 2
    periods = [DSP.periodogram(x;fs,nfft=n) for x in eachrow(X)]
    freq = collect(DSP.freq(first(periods)))
    psd = stack(DSP.power,periods;dims=1)
    energy_density = (n*dt).*psd
    windows = [DSP.spectrogram(x,segment,overlap;fs,nfft=segment,window=DSP.hanning)
               for x in eachrow(X)]
    window_freq = collect(DSP.freq(first(windows)))
    centers = first(t) .+ time(first(windows))
    spectrogram = stack(DSP.power,windows;dims=1)
    # Welch's average of the same complete, overlapped Hann periodograms.
    welch = dropdims(sum(spectrogram;dims=3);dims=3)./length(centers)
    (;t,X,fs,df=fs/n,coefficients,amplitude,freq,psd,energy_density,
      window_freq,centers,spectrogram,welch)
end

"""
    field_spectrum(A; spacing=ntuple(_->1., ndims(A)))

For grid cell volume c and N samples, the centered multidimensional FFT F gives energy
density `c² abs(F)²`. Dividing by the sampled volume Nc gives power density.

Transform every grid axis. Return centered frequencies, Fourier coefficients, power and
energy densities with the same shape as A. Each frequency integral uses the product of the
per-axis frequency spacings.
"""
function field_spectrum(A::AbstractArray{<:Number};spacing=ntuple(_->1.,ndims(A)))
    ndims(A)>0 && !isempty(A) && all(isfinite,A) || throw(ArgumentError("expected a finite field"))
    length(spacing)==ndims(A) && all(d->isfinite(d) && d>0,spacing) ||
        throw(ArgumentError("supply one positive spacing per axis"))
    freq = ntuple(i->FFTW.fftshift(FFTW.fftfreq(size(A,i),1/spacing[i])),ndims(A))
    coefficients = FFTW.fftshift(FFTW.fft(A))
    cell = prod(Float64.(spacing))
    volume = length(A)*cell
    energy_density = abs2.(coefficients).*cell^2
    (;freq,coefficients,energy_density,psd=energy_density./volume,frequency_cell=inv(volume))
end

"""
    spectrum_plot(s; labels=..., fmax=s.fs/2, timeunit="s", frequnit="Hz")

Compare instantaneous intensity `abs(x)²`, Fourier amplitude, Welch power density and
full-record energy density. Summing energy density times frequency spacing gives the time
integral of squared amplitude for the sampled signal.
"""
function spectrum_plot(s;labels=["Channel $i" for i in axes(s.X,1)],fmax=s.fs/2,
                       timeunit="s",frequnit="Hz")
    length(labels)==size(s.X,1) || throw(DimensionMismatch("one label per channel"))
    0<fmax<=s.fs/2 || throw(ArgumentError("invalid frequency limit"))
    function panel(x,Y,title,ylabel;wave=false)
        p = plotInit(;title,ylabel,xlabel=wave ? "time ($timeunit)" : "frequency ($frequnit)",
                     legend=wave && length(labels)>1 ? :topright : false)
        wave || xlims!(p,0,fmax)
        for (i,y) in enumerate(eachrow(Y))
            color = palette_vis()[.98-.7*(i-1)/max(length(labels)-1,1)]
            plot!(p,x,y;color,label=labels[i],linewidth=1.7)
        end
        p
    end
    a = panel(s.t,abs2.(s.X),"Instantaneous intensity","amplitude²";wave=true)
    b = panel(s.freq,s.amplitude,"Fourier amplitude","amplitude")
    c = panel(s.window_freq,s.welch,"Welch power density","amplitude² / $frequnit")
    d = panel(s.freq,s.energy_density,"Energy density","amplitude² ⋅ $timeunit / $frequnit")
    plot(a,b,c,d;layout=(2,2),size=(1250,820),background_color=:black)
end

"""
    spectrogram_plot(s; channel=1, fmax=s.fs/2, range_db=70., kwargs...)

Display each window’s power P as `10 log₁₀(P/peak)` relative to the selected channel’s
maximum. A value of −20 dB means one hundredth of peak power. An all-zero channel uses the
display floor.
"""
function spectrogram_plot(s;channel=1,fmax=s.fs/2,range_db=70.,
                          title="Spectrogram",timeunit="s",frequnit="Hz")
    length(s.centers)>=2 || throw(ArgumentError("choose a shorter segment for at least two windows"))
    0<fmax<=s.fs/2 && isfinite(range_db) && range_db>0 || throw(ArgumentError("invalid display range"))
    power = s.spectrogram[channel,:,:]
    peak = maximum(power)
    db = peak==0 ? fill(-range_db,size(power)) : 10 .* log10.(max.(power./peak,floatmin(Float64)))
    p = plotInit(;title,xlabel="time ($timeunit)",ylabel="frequency ($frequnit)")
    heatmap!(p,s.centers,s.window_freq,db;ylims=(0,fmax),clims=(-range_db,0.),
             color=:magma,colorbar=true,colorbar_title="dB")
end
