using LinearAlgebra: norm, dot, nullspace
import FractalDimensions as FD
import ChaosTools, DynamicalSystemsBase

"""
    nullcline_scan(f, U; t=0., atol=1e-3)

For each state column, compare the residual `abs(fᵢ(u,t))` with `atolᵢ`. A hit marks a
candidate nullcline point, and a hit in every component marks a candidate equilibrium.
Supply one tolerance or a vector of component tolerances.
"""
function nullcline_scan(f,U::AbstractMatrix; t=0., atol=1e-3)
    !isempty(U) && all(isfinite,U) || throw(ArgumentError("expected finite samples"))
    tol = atol isa Real ? fill(atol,size(U,1)) : collect(atol)
    length(tol)==size(U,1) && all(x->isfinite(x) && x>=0,tol) ||
        throw(ArgumentError("supply a nonnegative tolerance per component"))
    residuals = abs.(stack(f(u,t) for u in eachcol(U)))
    size(residuals)==size(U) || throw(DimensionMismatch("field dimension differs"))
    hits = residuals .<= tol
    (;residuals,hits,equilibria=findall(vec(all(hits;dims=1))))
end

"""
    poincare_map(t, U, normal, offset; direction=1)

Measure the signed plane residual `s = normal ⋅ u − offset` and interpolate a crossing at
fraction `−sᵢ/(sᵢ₊₁−sᵢ)`. Pair consecutive crossings in plane coordinates to sample the
[Poincaré map](https://mathworld.wolfram.com/PoincareMap.html).

Set `direction=1` for increasing crossings or `-1` for decreasing ones.
The result includes ambient states, plane coordinates and successive `from` and `to` columns.
"""
function poincare_map(t,U,normal,offset;direction=1)
    length(t)==size(U,2) && length(t)>1 && all(diff(t).>0) && all(isfinite,t) &&
        all(isfinite,U) || throw(ArgumentError("invalid trajectory"))
    length(normal)==size(U,1)>=2 && direction in (-1,1) && isfinite(offset) ||
        throw(ArgumentError("invalid section"))
    v = Float64.(collect(normal))
    isfinite(norm(v)) && norm(v)>0 || throw(ArgumentError("invalid normal"))
    origin = (offset/norm(v)^2)*v
    basis = nullspace(v')
    s = direction .* [dot(v,u)-offset for u in eachcol(U)]
    indices = [i for i in 1:length(t)-1 if s[i]<0<=s[i+1]]
    α = [-s[i]/(s[i+1]-s[i]) for i in indices]
    times = [t[i]+a*(t[i+1]-t[i]) for (i,a) in zip(indices,α)]
    states = U[:,indices] .+ (U[:,indices.+1] .- U[:,indices]) .* reshape(α,1,:)
    coords = basis'*(states .- origin)
    (;times,states,coords,origin,basis,from=coords[:,1:end-1],to=coords[:,2:end])
end

"""
    dimension_estimates(U, radii; w=0)

Fit `log C(r)` against `log r` for
[correlation dimension](https://en.wikipedia.org/wiki/Correlation_dimension), where C is the
fraction of eligible pairs closer than r. Fit log occupied-box count and Shannon entropy
`−Σ pᵢ log pᵢ` against `log(1/r)` for box and information dimensions, with pᵢ the sample
fraction per box.

In the Grassberger–Procaccia pair count, `w` excludes pairs within w sample indices.
Box and entropy estimates use all samples.
"""
function dimension_estimates(U::AbstractMatrix,radii;w::Int=0)
    r = Float64.(collect(radii))
    length(r)>=3 && all(isfinite,r) && first(r)>0 && all(diff(r).>0) ||
        throw(ArgumentError("need at least three increasing positive radii"))
    0<=w<size(U,2)-1 && all(isfinite,U) || throw(ArgumentError("invalid samples or exclusion window"))
    X = FD.StateSpaceSet(permutedims(Float64.(U)))
    C = FD.correlationsum(X,r;w,show_progress=false)
    all(c->0<c<1,C) && maximum(C)>minimum(C) ||
        throw(ArgumentError("choose radii with varying correlation sums strictly between zero and one"))
    # Rényi entropy of order zero equals log of the occupied box count.
    H = [FD.entropy(FD.Renyi(q=0,base=2),FD.ValueHistogram(ε),X) for ε in r]
    maximum(H)>minimum(H) || throw(ArgumentError("box counts saturated"))
    entropy = [FD.entropy(FD.Shannon(base=2),FD.ValueHistogram(ε),X) for ε in r]
    information = FD.linreg(-log2.(r),entropy)[2]
    correlation = FD.linreg(log2.(r),log2.(C))[2]
    box = FD.linreg(-log2.(r),H)[2]
    (;radii=r,C,counts=round.(Int,exp2.(H)),entropy,information,correlation,box)
end

"""
    lyapunov_spectrum(f, u0; steps=1000, interval=.2, transient=10., k=length(u0), diffeq=...)

[ChaosTools](https://juliadynamics.github.io/DynamicalSystemsDocs.jl/chaostools/stable/lyapunovs/)
repeatedly factors the tangent frame as QR to keep k perturbations independent. Each rate is
`Σ log(abs(Rᵢᵢ))/elapsed_time`, so a positive value indicates average expansion.
"""
function lyapunov_spectrum(f,u0;steps=1000,interval=.2,transient=10.,k=length(u0),
                           diffeq=(abstol=1e-9,reltol=1e-9))
    1<=k<=length(u0) && steps>0 && interval>0 && transient>=0 ||
        throw(ArgumentError("invalid spectrum settings"))
    field!(du,u,p,t) = (du .= f(u,t); nothing)
    # The tangent integrator controls error from the base orbit. At a fixed
    # point it can otherwise step far beyond the requested QR interval.
    diffeq = merge((dtmax=interval/10,),diffeq)
    ds = DynamicalSystemsBase.CoupledODEs(field!,Float64.(collect(u0));diffeq)
    ChaosTools.lyapunovspectrum(ds,steps,k;Δt=interval,Ttr=transient)
end

"""
    divergence_trace(f, u0, span; dt, δ=1e-7, direction=ones(length(u0)), every=10)

After each block, measure separation d and reset its length to δ along the current
difference vector. The estimate `Σ log(d/δ)/elapsed_time` tracks growth even when the raw
distance saturates.

Compare an unmodified pair of solutions with a second nearby orbit periodically rescaled to
δ. Return raw distances and running estimates of the leading exponent.
"""
function divergence_trace(f,u0,span;dt,δ=1e-7,direction=ones(length(u0)),every=10)
    every isa Int && every>0 && δ>0 && isfinite(δ) && length(direction)==length(u0) &&
        0<norm(direction)<Inf || throw(ArgumentError("invalid perturbation"))
    v = δ .* collect(direction) ./ norm(direction)
    t,U = simulate(f,u0,span;dt)
    _,V = simulate(f,U[:,1]+v,span;dt)
    distance = [norm(a-b) for (a,b) in zip(eachcol(U),eachcol(V))]
    times, rates = Float64[], Float64[]
    growth = 0.
    for i in 1:every:length(t)-1
        j = min(i+every,length(t))
        # Use exactly the reference grid on every restart.
        y = U[:,i]+v
        for l in i:j-1
            y = rk4_step(f,y,t[l],step(t),t[l+1])
        end
        v = y-U[:,j]
        d = norm(v)
        0<d<Inf || throw(DomainError(d,"perturbation lost, adjust δ or every"))
        growth += log(d/δ)
        v .*= δ/d
        push!(times,t[j])
        push!(rates,growth/(t[j]-t[1]))
    end
    (;t,distance,times,rates,largest=last(rates))
end
