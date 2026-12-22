import FFTW
using LinearAlgebra: norm, svdvals

# Derivative d of (1-s²)^q on [-1,1] from its binomial expansion, zero outside.
function bump(s,q,d)
    abs(s)<1 || return 0.
    sum((-1)^j*binomial(q,j)*prod(2j-d+1:2j;init=1.)*s^(2j-d) for j in cld(d,2):q)
end

# Each column holds the quadrature weights of one test function on n samples spaced by h.
function bump_matrix(n,h,tests,halfwidth,degree,d)
    centers = range(1+halfwidth,n-halfwidth,length=tests)
    [h*bump((i-c)/halfwidth,degree,d)/(h*halfwidth)^d for i in 1:n,c in centers]
end

function uniform_step(z)
    h = (last(z)-first(z))/(length(z)-1)
    h>0 && isfinite(h) && all(d->isapprox(d,h;rtol=1e-6),diff(z)) ||
        throw(ArgumentError("expected an increasing uniform grid"))
    h
end

function term_label((p,d))
    p==0 && return "1"
    d==0 && return p==1 ? "u" : "u^$p"
    (p==1 ? "u" : "(u^$p)")*"_"*"x"^d
end

"""
    distill(t, x, U; powers=1:2, orders=0:4, source=false, threshold=.05, tests=(24,24),
            halfwidth=(length(x)÷8,length(t)÷8), degree=maximum(orders)+4)

Fit `u_t = Σ c[p,d] ∂ᵈ(uᵖ)/∂xᵈ` to one field `U[x,t]` on uniform grids by
[weak-form SINDy](https://arxiv.org/abs/2007.02848). Multiply by bumps `φ(x)ψ(t)` with
`φ = (1−s²)^degree` and integrate by parts,

`−∬ u φ ψ′ = Σ c[p,d] (−1)ᵈ ∬ uᵖ φ⁽ᵈ⁾ ψ`,

so the samples are never differentiated and no boundary condition is needed. Least squares
is repeated without every term whose contribution falls below `threshold` times the norm of
the left side. `tests` counts bumps along x and t, and `halfwidth` is their radius in samples.
Choose a radius near the size of the structures. `source=true` adds a constant term. Terms such
as `abs2(u)*u`, `u*u_x*u_x` or a coefficient that varies in space are outside this library.

Return `labels`, `terms` as pairs (p,d), `coefficients` with zeros for dropped terms, the
relative `residual` and the `condition` number of the scaled library. A small residual does
not make the equation unique. On a single wave `u(x−ct)` the term `−c u_x` fits as well as the
true equation. The condition number is then huge, though noise in the data lowers it. Fit
several interacting waves or amplitudes, and test the result on a trajectory left out.
"""
function distill(t,x,U::AbstractMatrix;powers=1:2,orders=0:4,source=false,threshold=.05,
                 tests=(24,24),halfwidth=(length(x)÷8,length(t)÷8),degree=maximum(orders)+4)
    size(U)==(length(x),length(t)) || throw(DimensionMismatch("expected U[x,t]"))
    all(isfinite,U) || throw(ArgumentError("expected finite samples"))
    dx,dt = uniform_step(x),uniform_step(t)
    !isempty(powers) && !isempty(orders) && minimum(powers)>0 && minimum(orders)>=0 &&
        degree>maximum(orders) && threshold>=0 || throw(ArgumentError("invalid library"))
    terms = vec([(p,d) for d in orders,p in powers])
    source && push!(terms,(0,0))
    all(halfwidth.>1) && all(2 .*halfwidth.<size(U)) && prod(tests)>length(terms) ||
        throw(ArgumentError("invalid test functions"))
    Φ(d) = bump_matrix(length(x),dx,tests[1],halfwidth[1],degree,d)
    Ψ(d) = bump_matrix(length(t),dt,tests[2],halfwidth[2],degree,d)
    b = -vec(Φ(0)'*U*Ψ(1))
    norm(b)>0 || throw(ArgumentError("the field does not change in time"))
    G = stack((-1)^d*vec(Φ(d)'*(U.^p)*Ψ(0)) for (p,d) in terms)
    scale = max.(norm.(eachcol(G)),floatmin(Float64))
    A = G./scale'
    c,keep = zeros(eltype(A),length(terms)),trues(length(terms))
    # Each pass drops at least one term or changes nothing.
    for _ in 0:length(terms)
        c[.!keep] .= 0
        any(keep) && (c[keep] = A[:,keep]\b)
        keep .&= abs.(c).>=threshold*norm(b)
    end
    σ = svdvals(A)
    (;labels=term_label.(terms),terms,coefficients=c./scale,residual=norm(A*c-b)/norm(b),
      condition=first(σ)/last(σ))
end

# Time-mean energy in shells of width one cycle per longest period, up to the resolved radius.
function shell_energy(U,lengths)
    n,unit = size(U)[1:end-1],maximum(lengths)
    k = FFTW.fftfreq.(n,n.*unit./lengths)
    E = sum(abs2,FFTW.fft(U,1:length(n));dims=ndims(U))./(size(U,ndims(U))*prod(n)^2)
    shells = zeros(1+floor(Int,minimum((n.÷2).*unit./lengths)))
    for i in CartesianIndices(n)
        shell = 1+round(Int,norm(getindex.(k,Tuple(i))))
        shell<=length(shells) && (shells[shell] += E[i])
    end
    shells
end

"""
    field_score(t, U, reference; threshold=.4, lengths=size(U)[1:end-1], cutoff=1e-12)

Compare a predicted field history with a reference on the same grid. The relative L² `error`
of each snapshot is `‖U−R‖/‖R‖`. The
[valid prediction time](https://arxiv.org/abs/1910.05266) `horizon` is the first sample time
at which it exceeds `threshold` or is not finite, and `missing` if that never happens.

`spectrum` and `reference_spectrum` hold the time-mean energy `|û|²` per wavenumber shell 0,
1, 2, … in cycles per longest period, which are rings in 2D. `spectrum_error` is the root
mean square difference of their base 10 logarithms over shells above `cutoff` times the
reference peak, and NaN if the prediction blows up. `lengths` is one period for all axes or a
tuple, and by default assumes equal grid spacing.

For a chaotic system the pointwise error saturates after several Lyapunov times even for an
excellent model. Report the horizon in units of that time and judge longer runs by statistics
such as the spectrum. A matching spectrum ignores phases and does not certify the dynamics.
"""
function field_score(t,U,reference;threshold=.4,lengths=size(U)[1:end-1],cutoff=1e-12)
    size(U)==size(reference) && ndims(U)>1 && size(U,ndims(U))==length(t)>0 ||
        throw(DimensionMismatch("expected equal fields with one snapshot per time"))
    length(lengths) in (1,ndims(U)-1) && all(>(0),lengths) && threshold>0 && 0<cutoff<1 ||
        throw(ArgumentError("invalid lengths, threshold or cutoff"))
    amplitude = norm.(eachslice(reference;dims=ndims(U)))
    all(a->0<a<Inf,amplitude) || throw(ArgumentError("expected finite nonzero references"))
    error = norm.(eachslice(U.-reference;dims=ndims(U)))./amplitude
    # A blown-up prediction gives NaN, which must count as a miss.
    miss = findfirst(e->!(e<=threshold),error)
    spectrum,reference_spectrum = shell_energy(U,lengths),shell_energy(reference,lengths)
    low = cutoff*maximum(reference_spectrum)
    difference = [log10(max(a,low)/max(b,low)) for (a,b) in zip(spectrum,reference_spectrum)
                  if !(max(a,b)<=low)]
    (;error,horizon=isnothing(miss) ? missing : t[miss],spectrum,reference_spectrum,
      spectrum_error=norm(difference)/sqrt(length(difference)))
end
