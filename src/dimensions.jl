using LinearAlgebra: qr
import DynamicalSystemsBase as DSB

"""
    kaplan_yorke(λ)

Lyapunov dimension from a full spectrum. Supply every exponent through the
first negative cumulative sum. A truncated nonnegative sum is insufficient.
"""
function kaplan_yorke(λ)
    !isempty(λ) && all(isfinite,λ) || throw(ArgumentError("expected finite exponents"))
    FD.kaplanyorke_dim(Float64.(collect(λ)))
end

"""
    spectrum_trace(f,u0,blocks; interval=.1,substeps=1,warmup=100)

Follow an autonomous ODE and its tangent frame together. After warmup QR
blocks, save substeps states per block and one vector of QR growth rates.
Column 1 of U is the starting state of the first retained block.
"""
function spectrum_trace(f,u0,blocks::Int;interval=.1,substeps::Int=1,warmup::Int=100)
    blocks>0 && substeps>0 && warmup>=0 && isfinite(interval) && interval>0 ||
        throw(ArgumentError("invalid QR schedule"))
    field!(du,u,p,t) = (du .= f(u,t); nothing)
    ds = DSB.CoupledODEs(field!,Float64.(collect(u0));
                         diffeq=(abstol=1e-9,reltol=1e-9,dtmax=interval/10))
    tangent = DSB.TangentDynamicalSystem(ds)
    U = Matrix{Float64}(undef,length(u0),blocks*substeps+1)
    rates = Matrix{Float64}(undef,length(u0),blocks)
    h = interval/substeps
    for b in 1-warmup:blocks
        b==1 && (U[:,1] = DSB.current_state(tangent))
        for j in 1:substeps
            DSB.step!(tangent,h,true)
            b>0 && (U[:,1+(b-1)*substeps+j] = DSB.current_state(tangent))
        end
        Q,R = qr(DSB.current_deviations(tangent))
        if b>0
            for i in axes(rates,1)
                rates[i,b] = log(abs(R[i,i]))/interval
            end
        end
        DSB.set_deviations!(tangent,Matrix(Q))
    end
    all(isfinite,rates) && all(isfinite,U) || error("nonfinite trajectory or QR growth")
    running = cumsum(rates;dims=2) ./ (1:blocks)'
    (;t=range(0.;step=h,length=size(U,2)),U,rates,running,interval,substeps)
end

"""
    local_dimensions(U,radii; anchors=axes(U,2),w=0,min_neighbors=5)

Fit log neighborhood mass versus log radius at selected sample indices.
Return missing when the smallest ball has too few eligible neighbors or
the mass does not vary. Exclude indices within w samples of the anchor.
"""
function local_dimensions(U,radii;anchors=axes(U,2),w::Int=0,min_neighbors::Int=5)
    r = Float64.(collect(radii))
    length(r)>=3 && all(isfinite,r) && first(r)>0 && all(diff(r).>0) &&
        all(isfinite,U) && w>=0 && min_neighbors>0 || throw(ArgumentError("invalid local fit"))
    map(anchors) do i
        u = view(U,:,i)
        counts = zeros(Int,length(r))
        for j in axes(U,2)
            abs(i-j)<=w && continue
            d = sqrt(sum((u[k]-U[k,j])^2 for k in axes(U,1)))
            bin = searchsortedfirst(r,d)
            bin<=length(r) && (counts[bin]+=1)
        end
        cumsum!(counts,counts)
        if first(counts)<min_neighbors || first(counts)==last(counts)
            missing
        else
            FD.linreg(log.(r),log.(counts))[2]
        end
    end
end

"""
Estimate dimensions on growing prefixes of a spectrum_trace. Each checkpoint
counts QR blocks. Flow sampling uses one state per block. The optional section
is computed from the full substep grid and fitted in plane coordinates.
"""
function dimension_history(trace,checkpoints,radii;w=0,section=nothing,
                           section_radii=radii,section_w=0)
    ns = collect(checkpoints)
    length(ns)>=2 && all(diff(ns).>0) && 1<=first(ns)<=last(ns)<=size(trace.rates,2) ||
        throw(ArgumentError("expected increasing block counts within trace"))
    map(ns) do n
        stop = 1+n*trace.substeps
        λ = trace.running[:,n]
        flow = dimension_estimates(trace.U[:,1:trace.substeps:stop-1],radii;w)
        slice = if !isnothing(section)
            k = searchsortedlast(section.times,trace.t[stop])
            d = dimension_estimates(section.coords[:,1:k],section_radii;w=section_w)
            (;visits=k,fit=d)
        end
        (;n,time=trace.t[stop],spectrum=λ,ky=kaplan_yorke(λ),flow,slice)
    end
end

"""
    convergence_rate(times, estimates)

Fit |D(T) - D(T/2)| ∝ T^(-p) on doubling windows. The fitted exponent and
R² are descriptive. Zero changes leave a logarithmic fit undefined.
"""
function convergence_rate(times,estimates)
    length(times)==length(estimates)>=4 && all(isfinite,times) && first(times)>0 &&
        all(isfinite,estimates) && all(times[2:end] .≈ 2 .* times[1:end-1]) ||
        throw(ArgumentError("need at least four finite estimates on doubling windows"))
    changes = abs.(diff(estimates))
    any(iszero,changes) && return (;changes,p=missing,r2=missing)
    x,y = log.(times[2:end]),log.(changes)
    a,slope = FD.linreg(x,y)
    total = sum(abs2,y .- sum(y)/length(y))
    r2 = iszero(total) ? missing : 1-sum(abs2,y .- a .- slope .* x)/total
    (;changes,p=-slope,r2)
end
