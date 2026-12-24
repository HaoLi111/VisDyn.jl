using LinearAlgebra: qr
import DynamicalSystemsBase as DSB

"""
    kaplan_yorke(λ)

Sort the exponents in descending order and find the largest j with nonnegative cumulative
sum, taking j = 0 if even the first exponent is negative. The
[Kaplan–Yorke dimension](https://en.wikipedia.org/wiki/Kaplan%E2%80%93Yorke_conjecture)
is `j + sum(λ[1:j])/abs(λ[j+1])` if j is below the state dimension, or j otherwise.

Supply the full spectrum or include at least the first negative cumulative sum.
[Research example](https://arxiv.org/abs/1303.0030) on when information and Lyapunov
dimensions can differ.
"""
function kaplan_yorke(λ)
    !isempty(λ) && all(isfinite,λ) || throw(ArgumentError("expected finite exponents"))
    FD.kaplanyorke_dim(Float64.(collect(λ)))
end

"""
    spectrum_trace(f,u0,blocks; interval=.1,substeps=1,warmup=100)

For each block, factor the evolved perturbations into QR and store `log(abs(Rᵢᵢ))/interval`.
The columns of `running` average these rates over all retained blocks so far.

Follow an autonomous ODE and its tangent frame together. After warmup QR blocks, save
substeps states per block and one vector of QR growth rates. Column 1 of U is the starting
state of the first retained block.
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

If a ball of radius r contains about `C*r^d` neighbors, the slope of log count against log
radius estimates d near its center.

Fit log neighborhood mass versus log radius at selected sample indices. Return missing when
the smallest ball has too few eligible neighbors or the mass does not vary. Exclude indices
within w samples of the anchor.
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
    dimension_history(trace, checkpoints, radii; w=0, section=nothing, section_radii=radii, section_w=0)

At checkpoint n the observation duration is `n*trace.interval`. Comparing fits at the same
radii shows how estimates change as more data arrive.

Estimate dimensions on growing prefixes of a spectrum_trace. Each checkpoint counts QR
blocks. Flow sampling uses one state per block. The optional section is computed from the
full substep grid and fitted in plane coordinates.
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

Regress log absolute change against log duration. The negative slope is p, so p near one
means doubling the observation time roughly halves the change.

Fit |D(T) - D(T/2)| ∝ T^(-p) on doubling windows. The fitted exponent and R² are
descriptive. Zero changes leave a logarithmic fit undefined.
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

"""
    local_dimension_growth(trace, radii; window, stride=window, w=0, min_neighbors=5)

Pair local mass slopes at QR block starts with the mean first QR rate over the
next `window` blocks, starting at that state. Sample every `stride` blocks and
exclude incomplete windows. Return all attempted `anchors` and the valid subset
`ids` with aligned `t`, state columns `U`, `slopes` and `growth`. The exclusion
radius `w` for `local_dimensions` is measured in blocks.
"""
function local_dimension_growth(trace,radii;window::Int,stride::Int=window,w=0,min_neighbors=5)
    n = size(trace.rates,2)
    1<=window<=n && stride>0 || throw(ArgumentError("invalid window or stride"))
    size(trace.U,2)==length(trace.t)==n*trace.substeps+1 ||
        throw(DimensionMismatch("expected one initial state and all QR substeps"))
    starts = 1:trace.substeps:n*trace.substeps
    states = view(trace.U,:,starts)
    anchors = 1:stride:n-window+1
    estimates = local_dimensions(states,radii;anchors,w,min_neighbors)
    keep = findall(!ismissing,estimates)
    ids = anchors[keep]
    slopes = Float64.(estimates[keep])
    growth = [sum(view(trace.rates,1,i:i+window-1))/window for i in ids]
    (;anchors,ids,t=trace.t[starts[ids]],U=states[:,ids],slopes,growth)
end
