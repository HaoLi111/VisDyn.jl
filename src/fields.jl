import FFTW
using LinearAlgebra: eigvals

"""
    rollout(step,u0,n;every=1,dt=1.)

Repeat `u ← step(u)` n times, an [iterated map](https://en.wikipedia.org/wiki/Iterated_function)
on arrays of any shape. The stepper may be a solver step, a neural operator or a discrete map.

Return `(;t,U)` with a CPU copy of every `every`th state on the last axis of U, starting with
u0, at times `dt*step index`. Steps after the last saved state are not taken. Only saved states
are checked for nonfinite values, so `every` also sets how soon a blow-up is noticed.
"""
function rollout(step,u0,n::Integer;every::Integer=1,dt=1.)
    n>=0 && every>0 && isfinite(dt) && dt>0 && all(isfinite,u0) ||
        throw(ArgumentError("invalid initial state, step count, stride or dt"))
    u = copy(u0)
    # Untyped storage lets a real initial state turn complex.
    states = Any[Array(u)]
    for i in every:every:n
        for _ in 1:every
            u = step(u)
        end
        push!(states,Array(u))
        all(isfinite,last(states)) || error("nonfinite state by step $i")
    end
    (;t=dt*(0:every:n),U=stack(states))
end

"""
    field_trace(t,U;atol=1e-9,mass=u->sum(u),...)
    field_trace(t,U,(;mass=u->sum(u),...);atol=1e-9)

Evaluate each real functional F on every snapshot. A
[conserved quantity](https://en.wikipedia.org/wiki/Conserved_quantity) keeps the drift
`(F(t)−F(0))/abs(F(0))` at zero, and the energy of a gradient flow never increases.

Return `values`, `drift` and `increases` by functional name. Drift is absolute when
`abs(F(0)) ≤ atol`. Increases index saved values more than atol above the previous one, so
changes between snapshots go unseen. To couple species, stack them on an axis before time.
"""
function field_trace(t,U,functionals::NamedTuple=(;);atol=1e-9,more...)
    F = merge(functionals,values(more))
    length(t)==size(U,ndims(U))>0 && all(isfinite,t) && all(diff(t).>0) ||
        throw(ArgumentError("expected one increasing time per snapshot"))
    !isempty(F) && isfinite(atol) && atol>=0 ||
        throw(ArgumentError("supply a functional and a nonnegative tolerance"))
    traces = map(f->Float64[f(u) for u in eachslice(U;dims=ndims(U))],F)
    all(v->all(isfinite,v),traces) || throw(ArgumentError("nonfinite functional"))
    drift = map(v->(v.-v[1])./(abs(v[1])>atol ? abs(v[1]) : 1.),traces)
    increases = map(v->findall(>(atol),diff(v)).+1,traces)
    (;t,values=traces,drift,increases)
end

"""
    shell_spectrum(u;lengths)

Sum the Fourier energy `abs(ûₖ)²/2` over shells of width `dk = 2π/maximum(lengths)` centered
on `k = 0,dk,2dk,…`. [Parseval's theorem](https://mathworld.wolfram.com/ParsevalsTheorem.html)
gives `sum(E) = mean(abs2,u)/2`.

Take one real or complex snapshot on a periodic 1D to 3D grid that omits the repeated
endpoint, with one period for all axes or a tuple. Return angular wavenumbers k and energy per
shell E, so `E/dk` is the density. Shells beyond the smallest Nyquist wavenumber `π*n/length`
are incomplete.
"""
function shell_spectrum(u::AbstractArray{<:Number};lengths)
    L = lengths isa Number ? ntuple(_->lengths,ndims(u)) : Tuple(lengths)
    1<=ndims(u)<=3 && length(L)==ndims(u) ||
        throw(ArgumentError("supply one period per axis in 1D–3D"))
    s = field_spectrum(u;spacing=L./size(u))
    shells = [1+floor(Int,maximum(L)*hypot(f...)+.5) for f in Iterators.product(s.freq...)]
    E = zeros(maximum(shells))
    for (i,density) in zip(shells,s.psd)
        E[i] += density*s.frequency_cell/2
    end
    (;k=2π/maximum(L)*(0:length(E)-1),E)
end

"""
    dispersion(symbol,k)

A linear equation `uₜ = Lu` turns each mode `exp(ikx+λt)` into the eigenvalue problem
`λv = symbol(k)v`, the [dispersion relation](https://en.wikipedia.org/wiki/Dispersion_relation).
Try `k->k^2-k^4` for a scalar field or `k->J-k^2*D` for reaction and diffusion matrices.

Return `eigenvalues[branch,k]` with `growth = real(λ)` and `frequency = −imag(λ)`, so crests
move at `frequency/k`. Row 1 grows fastest at each k. Rates within about `1e-10*maximum(abs,λ)`
count as equal and are listed by decreasing frequency. Rows can swap physical branches where
growth rates cross.
"""
function dispersion(symbol,k)
    modes = collect(k)
    isempty(modes) && throw(ArgumentError("empty wavenumbers"))
    function branches(q)
        A = symbol(q)
        all(isfinite,A) || throw(ArgumentError("nonfinite symbol at k = $q"))
        λ = A isa Number ? [A] : eigvals(Matrix(A))
        # Roundoff must not order waves that grow equally fast.
        tie = 1e-10maximum(abs,λ)+floatmin()
        sort(complex.(float.(λ));by=z->(-round(Int,real(z)/tie),imag(z)))
    end
    eigenvalues = stack(branches,modes)
    (;k=modes,eigenvalues,growth=real.(eigenvalues),frequency=.-imag.(eigenvalues))
end

function check_wave(ψ,scales...)
    length(ψ)>1 && all(isfinite,ψ) && all(s->isfinite(s) && s>0,scales) ||
        throw(ArgumentError("expected a finite wave and positive scales"))
end
wavenumbers(n,dx) = 2π*FFTW.fftfreq(n,1/dx)
# Signed offsets in FFT order, 0,1,…,−2,−1.
offsets(n) = FFTW.ifftshift(-(n÷2):(n-1)÷2)

"""
    wigner(ψ;dx)

With `ħ = 1`, the
[Wigner function](https://en.wikipedia.org/wiki/Wigner_quasiprobability_distribution)
`W(x,p) = ∫ conj(ψ(x+s/2)) ψ(x−s/2) exp(ips) ds / 2π` has marginals `abs(ψ(x))²` and
`abs(ψ̂(p))²`. Negative values mark interference.

Return centered momenta p and `W[x,p]` for a periodic ψ on n points. Fourier interpolation
supplies the half steps, which keeps the full range `abs(p) ≤ π/dx` instead of aliasing at half
of it, and both discrete marginals are exact. Separations s stop at half a period, so keep a
localized state within half the box or its interference appears at the wrong midpoint.
"""
function wigner(ψ::AbstractVector{<:Number};dx)
    check_wave(ψ,dx)
    n = length(ψ)
    p = wavenumbers(n,dx)
    half = FFTW.ifft(FFTW.fft(ψ).*cis.(p.*(dx/2)))
    fine = vec(permutedims([ψ half]))
    C = [conj(fine[mod1(2j-1+s,2n)])*fine[mod1(2j-1-s,2n)] for s in offsets(n), j in 1:n]
    W = (dx/2π).*real.(FFTW.bfft(C,1))
    (;p=FFTW.fftshift(p),W=permutedims(FFTW.fftshift(W,1)))
end

"""
    husimi(ψ;dx,width)

The [Husimi function](https://en.wikipedia.org/wiki/Husimi_Q_representation) is the overlap
`Q(x,p) = abs(∫ g(y−x) ψ(y) exp(−ipy) dy)²/2π` with a normalized Gaussian
`g(y) ∝ exp(−y²/(2width²))`.

Return centered momenta p and `Q[x,p]` for a periodic ψ. Q is nonnegative and has the same
integral as `abs(ψ)²`. It is the Wigner function smoothed by `exp(−x²/width²−p²width²)/π`, so its
marginals are blurred densities. The grid must resolve the window, with width well between dx
and the period.
"""
function husimi(ψ::AbstractVector{<:Number};dx,width)
    check_wave(ψ,dx,width)
    n = length(ψ)
    g = exp.(-abs2.(dx.*offsets(n)./width)./2)
    g ./= sqrt(dx*sum(abs2,g))
    overlap = dx.*FFTW.fft(stack(circshift(g,j).*ψ for j in 0:n-1),1)
    Q = abs2.(overlap)./2π
    (;p=FFTW.fftshift(wavenumbers(n,dx)),Q=permutedims(FFTW.fftshift(Q,1)))
end

"""
    madelung(ψ;dx,cutoff=1e-6)

Write `ψ = √ρ exp(iS)` to read a wave as a [fluid](https://en.wikipedia.org/wiki/Madelung_equations)
with density `ρ = abs(ψ)²`, current `Im(conj(ψ)ψₓ)` and velocity `Sₓ = current/ρ`, for unit mass
and `ħ = 1`.

Differentiate a periodic ψ in Fourier space. Return density, current and velocity, with NaN
velocity where `ρ ≤ cutoff*maximum(ρ)` because the phase is undefined at a node.
"""
function madelung(ψ::AbstractVector{<:Number};dx,cutoff=1e-6)
    check_wave(ψ,dx)
    0<=cutoff<1 || throw(ArgumentError("invalid density cutoff"))
    k = collect(wavenumbers(length(ψ),dx))
    # The unpaired Nyquist mode has no direction, so it carries no current.
    iseven(length(ψ)) && (k[end÷2+1] = 0)
    density = abs2.(ψ)
    current = imag.(conj.(ψ).*FFTW.ifft(im.*k.*FFTW.fft(ψ)))
    velocity = ifelse.(density.>cutoff*maximum(density),current./density,NaN)
    (;density,current,velocity)
end
