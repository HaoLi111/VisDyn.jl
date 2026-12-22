import FFTW
using LinearAlgebra: Diagonal, I, eigen, eigvals, norm, pinv, svd, svdvals

# Flatten the spatial axes so that each column is one state.
function snapshots(U,least)
    ndims(U)>1 && !isempty(U) && size(U,ndims(U))>=least && all(isfinite,U) ||
        throw(ArgumentError("expected a finite space by time field with $least or more snapshots"))
    reshape(U,:,size(U,ndims(U)))
end

"""
    pod(U; rank=nothing, center=true)

[Proper orthogonal decomposition](https://doi.org/10.1146/annurev.fl.25.010193.002543) is
the singular value decomposition `U − mean = Σ σₖ φₖ aₖᵀ` of space against time. The first r
terms give the smallest squared error of any r-term separable expansion.

Time is the last axis of U. Return the temporal mean, orthonormal `modes` shaped like the field
with the mode index last, and `coefficients` (mode by time, including σ), both cut to `rank` if
given. Also return every singular value and its `energy` fraction. Grid cells count equally, so
on a nonuniform grid scale U by the square root of cell volume. High energy does not imply
dynamical importance, and a travelling structure needs many modes.
"""
function pod(U;rank=nothing,center=true)
    X = snapshots(U,1)
    r = something(rank,minimum(size(X)))
    1<=r<=minimum(size(X)) || throw(ArgumentError("invalid rank"))
    average = center ? sum(X;dims=2)./size(X,2) : zeros(eltype(X),size(X,1),1)
    F = svd(X.-average)
    space = size(U)[1:end-1]
    energy = abs2.(F.S)./max(sum(abs2,F.S),floatmin(Float64))
    (;mean=reshape(average,space),modes=reshape(F.U[:,1:r],space...,r),
      singular_values=F.S,coefficients=F.S[1:r].*F.Vt[1:r,:],energy)
end

"""
    dmd(U, dt; rank)

[Exact dynamic mode decomposition](https://arxiv.org/abs/1312.0041) fits `uₙ₊₁ ≈ A uₙ` on the
leading POD coordinates and expands `uₙ ≈ Σ bₖ λₖⁿ⁻¹ φₖ`. The eigenvalues λ of A give
continuous `rates = log(λ)/dt`, with imaginary parts known only modulo `2π/dt`.

Return `eigenvalues`, `rates`, unit-norm `modes` (mode index last), `amplitudes` fitted to the
first snapshot, and a [ResDMD](https://arxiv.org/abs/2111.14889) `residual`
`‖(Ψ_Y − λΨ_X)g‖/‖Ψ_X g‖` for each eigenpair. Rows of Ψ hold the POD coordinates of successive
states and g is the observable with eigenvalue λ, a left eigenvector of A.

A large residual flags an eigenvalue whose observable does not evolve as λⁿ on these data. A
small one certifies this for linear observables on the sampled snapshots only. It says
nothing about unsampled states or missing eigenvalues. Use a record long enough to separate
neighboring frequencies, and a rank that keeps every mode still present. The residual
vanishes for any data once rank equals the number of snapshot pairs, so
[keep rank well below it](https://arxiv.org/abs/2403.05891).
"""
function dmd(U,dt;rank)
    X = snapshots(U,2)
    dt>0 && isfinite(dt) || throw(ArgumentError("invalid time step"))
    1<=rank<=min(size(X,1),size(X,2)-1) || throw(ArgumentError("invalid rank"))
    Y = X[:,2:end]
    F = svd(X[:,1:end-1])
    F.S[rank]>eps(eltype(F.S))*maximum(size(X))*F.S[1] ||
        throw(ArgumentError("rank exceeds the numerical rank of the data"))
    # Dividing by the singular values makes the rows of the first coordinates orthonormal.
    before = F.Vt[1:rank,:]
    after = Diagonal(F.S[1:rank])\(F.U[:,1:rank]'*Y)
    λ,W = eigen(after*before')
    λ = complex.(λ)
    observables = inv(W)
    g = observables*before
    residual = norm.(eachrow(observables*after.-λ.*g))./norm.(eachrow(g))
    modes = complex.(Y*before'*W)
    modes ./= max.(sqrt.(sum(abs2,modes;dims=1)),floatmin(Float64))
    (;eigenvalues=λ,rates=log.(λ)./dt,modes=reshape(modes,size(U)[1:end-1]...,rank),
      amplitudes=pinv(modes)*X[:,1],residual)
end

"""
    spod(U, dt; segment, overlap=segment÷2, rank=min(3,blocks,points))

[Spectral POD](https://arxiv.org/abs/1708.04393) splits the record into Hann windows and
Fourier transforms each in time. At every frequency the singular vectors across windows are
orthogonal spatial structures that oscillate coherently, ranked by power.

Subtract the temporal mean and return `freq` in cycles per unit time, `energies` (mode by
frequency) and the leading `modes` with trailing axes (mode, frequency). Energies are power
densities summed over grid points. Their sum over modes and frequencies, times
`df = 1/(segment*dt)`, equals the window-weighted variance averaged over blocks. Real fields
have a one-sided spectrum and complex fields a centered two-sided one. The number of blocks
bounds the rank, and few blocks inflate the first mode even for incoherent noise.
"""
function spod(U,dt;segment,overlap=segment÷2,rank=nothing)
    X = snapshots(U,4)
    dt>0 && isfinite(dt) || throw(ArgumentError("invalid time step"))
    4<=segment<=size(X,2) && 0<=overlap<segment ||
        throw(ArgumentError("invalid segment length or overlap"))
    starts = 0:segment-overlap:size(X,2)-segment
    most = min(size(X,1),length(starts))
    r = something(rank,min(3,most))
    length(starts)>1 && 1<=r<=most || throw(ArgumentError("need two blocks and rank ≤ $most"))
    X = X.-sum(X;dims=2)./size(X,2)
    # The periodic Hann window integrates sinusoids on interior bins exactly.
    window = sinpi.((0:segment-1)./segment).^2
    blocks = stack(FFTW.fft(X[:,s.+(1:segment)].*window',2) for s in starts)
    blocks .*= sqrt(dt/(sum(abs2,window)*length(starts)))
    onesided = eltype(U)<:Real
    bins = onesided ? (1:segment÷2+1) : FFTW.fftshift(1:segment)
    freq = (onesided ? FFTW.rfftfreq : FFTW.fftshift∘FFTW.fftfreq)(segment,1/dt)
    factors = [svd(blocks[:,k,:]) for k in bins]
    energies = stack(F.S.^2 for F in factors)
    # Only the paired positive and negative frequency bins need doubling.
    onesided && (energies[:,2:end-iseven(segment)] .*= 2)
    modes = stack(F.U[:,1:r] for F in factors)
    (;freq=collect(freq),energies,modes=reshape(modes,size(U)[1:end-1]...,r,length(bins)),
      df=1/(segment*dt),blocks=length(starts))
end

"""
    track_shift(U, L)

Find the translation s of each frame on a period L that maximizes its
[cross-correlation](https://en.wikipedia.org/wiki/Cross-correlation) with the first frame,
`Re ∫ conj(u₁(x)) uₙ(x+s) dx`. Newton steps on its Fourier series refine the best grid shift.

Return one displacement per column of `U[x,t]`, positive toward increasing x and unwrapped
under the assumption that successive frames move by less than L/2. The grid must resolve the
pattern. One that repeats within L has several equally good shifts, and one that changes shape
has no exact shift. If the phase of a complex wave rotates in time, track `abs2.(U)` instead.
"""
function track_shift(U::AbstractMatrix,L)
    n,m = size(snapshots(U,1))
    n>=4 && L>0 && isfinite(L) || throw(ArgumentError("invalid period or fewer than four points"))
    k = 2π/L.*FFTW.fftfreq(n,n)
    C = FFTW.fft(U,1)
    C .*= conj.(C[:,1])
    # Neither the mean nor the unpaired Nyquist mode carries a direction of motion.
    C[1,:] .= 0
    iseven(n) && (C[n÷2+1,:] .= 0)
    correlation = real.(FFTW.ifft(C,1))
    shifts = zeros(m)
    for j in 1:m
        peak,i = findmax(correlation[:,j])
        peak>n*eps(eltype(correlation))*norm(U[:,1])*norm(U[:,j]) ||
            throw(ArgumentError("frame $j does not correlate with the first"))
        s = (i-1)*L/n
        for _ in 1:20
            c = cis.(k.*s).*C[:,j]
            curvature = -sum(abs2.(k).*real.(c))
            curvature<0 || break
            s += clamp(sum(k.*imag.(c))/curvature,-L/2n,L/2n)
        end
        shifts[j] = j==1 ? 0. : s-L*round((s-shifts[j-1])/L)
    end
    shifts
end

"""
    comove(U, shifts, L)

Undo a translation of each periodic frame with the
[Fourier shift theorem](https://en.wikipedia.org/wiki/Discrete_Fourier_transform#Shift_theorem),
`v̂ₙ(k) = exp(i k sₙ) ûₙ(k)`, so that `vₙ(x) = uₙ(x+sₙ)`.

With `s = track_shift(U,L)`, `pod(comove(U,s,L))` is the
[shifted POD](https://arxiv.org/abs/1512.01985) for a single velocity. The unpaired Nyquist
mode of an even grid is multiplied by the cosine alone, which keeps real fields real but
makes that one mode irreversible. Several speeds at once need the full method.
"""
function comove(U::AbstractMatrix,shifts,L)
    n,m = size(snapshots(U,1))
    length(shifts)==m || throw(DimensionMismatch("one shift per frame"))
    L>0 && isfinite(L) && all(isfinite,shifts) || throw(ArgumentError("invalid shifts or period"))
    phase = cis.(2π/L.*FFTW.fftfreq(n,n).*reshape(shifts,1,:))
    iseven(n) && (phase[n÷2+1,:] .= real.(phase[n÷2+1,:]))
    V = FFTW.ifft(FFTW.fft(U,1).*phase,1)
    eltype(U)<:Real ? real.(V) : V
end

"""
    pseudospectrum(A, re, im)

The [ε-pseudospectrum](https://www.cs.ox.ac.uk/pseudospectra/) is where the smallest singular
value of `zI − A` is at most ε, equivalently where z is an eigenvalue of `A + E` for some
`‖E‖ ≤ ε`. For a normal matrix this value is the distance to the spectrum. Much smaller
values reveal sensitive eigenvalues and possible transient growth.

Return `sigma[i,j]` at `z = re[i] + im[j]*i` and the `eigenvalues` of A. Values below about
`eps(norm(A))` are rounding error, and for a discretized operator check that the result
settles as the grid is refined. Julia threads share the grid, so set BLAS to one thread.
"""
function pseudospectrum(A::AbstractMatrix,re,im)
    n = size(A,1)
    n==size(A,2)>0 && all(isfinite,A) || throw(ArgumentError("expected a finite square matrix"))
    !isempty(re) && !isempty(im) && all(isfinite,re) && all(isfinite,im) ||
        throw(ArgumentError("expected finite grids"))
    M = complex(float(A))
    sigma = zeros(length(re),length(im))
    Threads.@threads for j in eachindex(im)
        for i in eachindex(re)
            sigma[i,j] = last(svdvals(M-complex(re[i],im[j])*I))
        end
    end
    (;re,im,sigma,eigenvalues=eigvals(M))
end

"""
    mode_plot(p; x=axes(p.modes,1), count=min(3,size(p.modes,2)))

Show the energy fraction of up to 40 singular values from `pod` beside the real part of the
leading modes of a 1D field. Slow decay means that no small linear basis represents the data
well.
"""
function mode_plot(p;x=axes(p.modes,1),count=min(3,size(p.modes,ndims(p.modes))))
    ndims(p.modes)==2 && length(x)==size(p.modes,1) && 1<=count<=size(p.modes,2) ||
        throw(ArgumentError("expected 1D modes and a matching grid"))
    energy = first(filter(>(1e-16),p.energy),40)
    a = plotInit(title="Energy per mode",xlabel="mode",ylabel="fraction",yscale=:log10)
    plot!(a,energy;color=LAVENDER,alpha=.5)
    scatter!(a,energy;color="#ff705c",markerstrokewidth=0,ms=5)
    b = plotInit(title="Leading modes",xlabel="x",ylabel="amplitude",legend=:topright)
    for i in 1:count
        color = palette_vis()[.98-.7*(i-1)/max(count-1,1)]
        plot!(b,x,real.(p.modes[:,i]);color,lw=2,label="mode $i")
    end
    paired(a,b)
end

"""
    pseudospectrum_plot(s; levels=10, title="Pseudospectrum")

Draw contours of `log₁₀ ε` from `pseudospectrum` around the eigenvalues in white. The dashed
line is the boundary of continuous-time stability. If the ε contour reaches K times ε past it,
some solution of `u′ = Au` grows by a factor of at least K, even when every eigenmode decays.
"""
function pseudospectrum_plot(s;levels=10,title="Pseudospectrum")
    z = log10.(max.(s.sigma',eps(maximum(s.sigma))))
    p = plotInit(;title,xlabel="Re z",ylabel="Im z",aspect_ratio=:equal,
                 xlims=extrema(s.re),ylims=extrema(s.im))
    contour!(p,s.re,s.im,z;levels,color=palette_vis(),lw=1.6,colorbar=true,
             colorbar_title="log₁₀ ε")
    first(s.re)<0<last(s.re) && vline!(p,[0.];color=LAVENDER,ls=:dash,alpha=.6)
    scatter!(p,real.(s.eigenvalues),imag.(s.eigenvalues);color=:white,ms=3,markerstrokewidth=0)
end
