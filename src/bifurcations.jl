import Roots

"""
    logistic_map(x, r)

One step of the [logistic map](https://mathworld.wolfram.com/LogisticMap.html) is
`r*x*(1−x)`. At its nonzero fixed point the slope is `2−r`, which crosses −1 at r = 3.
"""
logistic_map(x,r) = r*x*(1-x)

"""
    bifurcation_scan(f, parameters, starts; burnin=1000, keep=128, threaded=false)

For each p, discard the first `burnin` iterations and save the next `keep`. If an attracting
orbit has period two, its late samples alternate between two values.

Iterate a scalar map x ← f(x,p) independently for every parameter and start. The returned
samples are indexed by retained iteration, start and parameter. Use a thread-safe map for
threaded scans. Finite tails may include transients.
"""
function bifurcation_scan(f,parameters,starts;burnin::Integer=1000,keep::Integer=128,threaded=false)
    ps, xs = collect(Float64,parameters), collect(Float64,starts)
    burnin>=0 && keep>0 || throw(ArgumentError("invalid iteration counts"))
    for v in (ps,xs)
        !isempty(v) && all(isfinite,v) || throw(ArgumentError("expected finite parameters and starts"))
    end
    samples = Array{Float64}(undef,keep,length(xs),length(ps))
    function column(i)
        for (j,x0) in enumerate(xs)
            x = x0
            for k in 1:burnin+keep
                x = Float64(f(x,ps[i]))
                isfinite(x) || throw(DomainError(x,"nonfinite iterate at parameter $(ps[i])"))
                k>burnin && (samples[k-burnin,j,i] = x)
            end
        end
    end
    if threaded
        Threads.@threads for i in eachindex(ps)
            column(i)
        end
    else
        foreach(column,eachindex(ps))
    end
    (;parameters=ps,starts=xs,samples)
end

"""
    bifurcation_plot(scan; bins=300, limits=extrema(scan.samples), kwargs...)

On a uniform increasing parameter grid, assign each retained value to its nearest vertical
bin. Brightness follows `log(1 + visit count)`, so both frequent and rare visits remain
visible.
"""
function bifurcation_plot(scan;bins::Integer=300,limits=extrema(scan.samples),
                          title="Bifurcation diagram",xlabel="parameter")
    ps = scan.parameters
    lo,hi = limits
    bins>1 && isfinite(lo) && isfinite(hi) && lo<=hi || throw(ArgumentError("invalid state bins"))
    lo==hi && ((lo,hi)=(lo-0.5,hi+0.5))
    length(ps)>1 && last(ps)>first(ps) && ps ≈ range(first(ps),last(ps);length=length(ps)) ||
        throw(ArgumentError("use a uniform increasing parameter grid"))
    counts = zeros(Int,bins,length(ps))
    for (i,tail) in enumerate(eachslice(scan.samples;dims=3)), x in tail
        lo<=x<=hi || continue
        j = 1+round(Int,(bins-1)*(x-lo)/(hi-lo))
        counts[j,i] += 1
    end
    p = plotInit(;title,xlabel,ylabel="x",size=(1050,510))
    colors = cgrad([:black,"#74268a","#ed4368","#ff9d64","#fff4be"],[0,.09,.35,.65,1])
    heatmap!(p,ps,range(lo,hi;length=bins),log1p.(counts);color=colors,colorbar=false,
             xlims=extrema(ps),ylims=(lo,hi))
end

"""
    feigenbaum_sequence(levels=9)

For successive superstable parameters r, compute `(rₙ₋₁−rₙ₋₂)/(rₙ−rₙ₋₁)`. These ratios
approach [Feigenbaum’s constant](https://mathworld.wolfram.com/FeigenbaumConstant.html) of
about 4.6692.

Bisection solves `fᵖ(1/2) = 1/2` for periods 1, 2, …, 2^(levels−1) on the primary
cascade. These roots lie inside stable windows, distinct from their onset thresholds.
"""
function feigenbaum_sequence(levels::Integer=9)
    3<=levels<=14 || throw(ArgumentError("choose 3 to 14 levels for Float64"))
    rates = [2.,1+sqrt(5.)]
    for i in 3:levels
        period = 2^(i-1)
        function residual(r)
            x = .5
            for _ in 1:period
                x = logistic_map(x,r)
            end
            x-.5
        end
        # Bracket only the next root, excluding the preceding lower-period root.
        r = rates[end]
        gap = r-rates[end-1]
        push!(rates,Roots.find_zero(residual,(r+gap/6,r+gap/3),Roots.Bisection()))
    end
    [(period=2^(i-1),parameter=r,
      ratio=i<3 ? missing : (rates[i-1]-rates[i-2])/(r-rates[i-1]))
        for (i,r) in enumerate(rates)]
end

"""
    hopf(u, t; μ=1., ω=1.)

The [Hopf normal form](https://en.wikipedia.org/wiki/Hopf_bifurcation) rotates at angular
speed ω while the radius obeys `ρ′ = ρ(μ−ρ²)`. For μ > 0 and nonzero ω, every nonzero start
approaches a cycle of radius √μ.
"""
function hopf(u,t;μ=1.,ω=1.)
    x,y = u
    a = μ-x*x-y*y
    [a*x-ω*y,ω*x+a*y]
end

"""
    hopf_plot(parameters=range(-.5,1.;length=31))

Draw the equilibrium branch and the circles `x²+y² = μ` at positive μ directly from the
radial equation. Solid and dashed portions of the axis distinguish attracting and repelling
equilibria.
"""
function hopf_plot(parameters=range(-.5,1.;length=31))
    ps = sort(collect(Float64,parameters))
    !isempty(ps) && all(isfinite,ps) && first(ps)<0<last(ps) ||
        throw(ArgumentError("choose finite parameters spanning zero"))
    p = plotInit(;title="Hopf bifurcation",xlabel="μ",ylabel="x",zlabel="y",
                 camera=(32,22),size=(650,540))
    plot!(p,[first(ps),0.],[0.,0.],[0.,0.];color=LAVENDER,lw=3)
    plot!(p,[0.,last(ps)],[0.,0.],[0.,0.];color=LAVENDER,ls=:dash,lw=1.5)
    θ = range(0,2π;length=161)
    for μ in ps
        μ>0 || continue
        plot!(p,fill(μ,length(θ)),sqrt(μ).*cos.(θ),sqrt(μ).*sin.(θ);
              lw=1.7,color=cMap_def(μ/last(ps)))
    end
    scatter!(p,[0.],[0.],[0.];color=:white,ms=4,markerstrokewidth=0)
end
