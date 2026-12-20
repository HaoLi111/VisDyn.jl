ENV["GKSwstype"] = "100"
using VisDyn, Plots, LinearAlgebra
const out = mkpath(joinpath(@__DIR__,"..","results","spectra"))
save(p,name) = savefig(p,joinpath(out,name*".png"))

function channels()
    t = (0:2047)./256
    # Two synthetic recordings: stationary tones and a linear 6–30 Hz chirp.
    tones = @. .85sinpi(20t)+.35cospi(42t)
    chirp = @. .75sinpi(12t+3t^2)
    s = signal_spectrum(t,permutedims(hcat(tones,chirp));segment=256,overlap=224)
    p = spectrum_plot(s;labels=["10 + 21 Hz","6–30 Hz sweep"],fmax=36)
    xlims!(p[1],0,1)
    save(p,"channels")
    wave = plotTrajectory!(plotInit(title="Frequency sweep   •   color shows amplitude²"),
        chirp;t,colorby=abs2.(chirp),colorbar=false,xlab="time (s)",ylab="signal",linewidth=1.3)
    tf = spectrogram_plot(s;channel=2,fmax=36,title="Power relative to peak")
    xlims!(tf,0,8)
    xlims!(wave,0,8)
    plot!(tf;colorbar=false,title="Relative power   •   −70 to 0 dB")
    save(plot(wave,tf;link=:x,layout=(2,1),size=(1100,735),background_color=:black),"chirp")
    open(joinpath(out,"channels.csv"),"w") do io
        println(io,"channel,hz,fft_real,fft_imag,amplitude,psd,energy_density")
        for i in axes(s.X,1), j in eachindex(s.freq)
            z = s.coefficients[i,j]
            println(io,join((i,s.freq[j],real(z),imag(z),s.amplitude[i,j],
                             s.psd[i,j],s.energy_density[i,j]),','))
        end
    end
end

function heartbeat()
    t,U = simulate(ecg_oscillator,[0.,-1.,0.],(0,10);dt=.002)
    # Exclude the repeated endpoint of this ten-second record.
    s = signal_spectrum(t[1:end-1],U[3,1:end-1];segment=2500)
    p = spectrum_plot(s;fmax=30)
    plot!(p[1];title="Synthetic ECG   •   instantaneous intensity",xlims=(0,2))
    save(p,"ecg")
end

function waves()
    x = (0:127)./128
    t = (0:511)./128
    U = [sinpi(2*(3a-5b))+.55cospi(2*(6a+9b)) for a in x,b in t]
    s = field_spectrum(U;spacing=(1/128,1/128))
    a = plotInit(title="Traveling waves on a ring",xlabel="time (s)",ylabel="position (turns)")
    heatmap!(a,t,x,U;color=:magma,colorbar=false)
    b = plotInit(title="Space–time energy spectrum",xlabel="frequency (Hz)",ylabel="cycles per turn")
    k,f = s.freq
    # Sparse nonzero bins are shown at their exact locations.
    peaks = findall(>(maximum(s.energy_density)*1e-10),s.energy_density)
    scatter!(b,[f[j] for (i,j) in Tuple.(peaks)],[k[i] for (i,j) in Tuple.(peaks)];
        marker_z=s.energy_density[peaks],color=VisDyn.palette_vis(),colorbar=true,
        colorbar_title="energy density",clims=(0.,maximum(s.energy_density)),
        markersize=8,xlims=(-12,12),ylims=(-8,8),markerstrokecolor="#eee7ff")
    save(plot(a,b;layout=(1,2),size=(1170,520),background_color=:black),"waves")
end

function errors()
    # Fixed output grid isolates RK4 integration error from sample-rate effects.
    t = (0:63)./32
    exact = cospi.(10t)
    ref = signal_spectrum(t,exact)
    rhs(u,t) = 10π .* [-u[2],u[1]]
    a = plotInit(title="5 Hz oscillator   •   RK4 error",xscale=:log2,yscale=:log10,
                 xlabel="integration steps per second",ylabel="relative L2 error",legend=:bottomleft)
    rates = 32 .* 2 .^ (0:5)
    errors = zeros(length(rates),3)
    open(joinpath(out,"step_error.csv"),"w") do io
        println(io,"dt,output_hz,waveform_relative_l2,amplitude_relative_l2,psd_relative_l2,energy_relative_error")
        for (i,rate) in enumerate(rates)
            sol = simulate(rhs,[1.,0.],(0,2);dt=1/rate)
            x = sol.U[1,1:rate÷32:end-1]
            s = signal_spectrum(t,x)
            relative(y,r) = norm(y-r)/norm(r)
            errors[i,:] .= (relative(x,exact),relative(s.amplitude,ref.amplitude),relative(s.psd,ref.psd))
            energy_error = abs(sum(s.energy_density)*s.df-1)
            println(io,join((1/rate,32,errors[i,:]...,energy_error),','))
        end
    end
    for (i,(label,color)) in enumerate(zip(("Waveform","Amplitude","Power density"),
                                            ("#fff1ac","#ff705c","#b47bf1")))
        plot!(a,rates,errors[:,i];label,color,marker=:circle,linewidth=2)
    end
    b = plotInit(title="21 Hz tone   •   sampling error",xlabel="samples per second",
                 ylabel="observed peak (Hz)",ylims=(0,25))
    rates = [24,28,32,36,40,44,48,56,64]
    peaks = map(rates) do fs
        t = (0:2fs-1)./fs
        s = signal_spectrum(t,sinpi.(42t))
        s.freq[argmax(s.psd[1,:])]
    end
    open(joinpath(out,"sampling_error.csv"),"w") do io
        println(io,"sample_hz,nyquist_hz,true_hz,observed_hz,absolute_error_hz")
        for (fs,peak) in zip(rates,peaks)
            println(io,join((fs,fs/2,21,peak,abs(peak-21)),','))
        end
    end
    hline!(b,[21];color="#eee7ff",linestyle=:dash)
    vline!(b,[42];color="#eee7ff",linestyle=:dot)
    plot!(b,rates,peaks;color="#ff9362",linewidth=2,marker=:circle)
    save(plot(a,b;layout=(1,2),size=(1170,500),background_color=:black),"errors")
end
channels()
heartbeat()
waves()
errors()
