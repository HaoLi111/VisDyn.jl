ENV["GKSwstype"] = "100"
using VisDyn, Plots, KernelDensity, Random

out = mkpath(joinpath(@__DIR__,"..","results","ergodicity"))
rng = Xoshiro(42)

# Average normalized per-run densities on a common grid, matching the
# equal trajectory weights in the conditional test.
function density(group,region,h,bounds)
    estimates = map(group) do X
        Y = X[:,findall(region,eachcol(X))]
        kde((Y[1,:],Y[2,:]);bandwidth=(h,h),boundary=bounds)
    end
    Z = sum(k.density for k in estimates)/length(group)
    first(estimates).x,first(estimates).y,Z
end

function compare(io,name,f,start,region,h,bounds,ylabel)
    function sample(side)
        runs = ensemble(f,[start(side) for _ in 1:8],(0.,160.);dt=.01)
        [r.U[:,3201:50:end-1] for r in runs]
    end
    A,B = sample(-1),sample(1)
    result = occupation_test(A,B;region,bandwidth=h,permutations=999,seed=17)
    a,b = result.fractions
    for key in keys(result.statistic)
        p = result.pvalue[key]
        println(io,join((name,sum(a)/length(a),sum(b)/length(b),key,
            result.statistic[key],p,min(1,3p)),','))
    end
    grids = [density(group,region,h,bounds) for group in (A,B)]
    scale = maximum(g -> maximum(g[3]),grids)
    map(grids,("Left","Right")) do (x,y,Z),label
        panel = plotInit(;title="$name  ·  $label starts",xlabel="x",ylabel)
        heatmap!(panel,x,y,Z';color=:magma,colorbar=false,clims=(0,scale))
    end
end

open(joinpath(out,"comparison.csv"),"w") do io
    println(io,"system,visit_left,visit_right,test,distance,p_raw,p_bonferroni_within_system")
    top = compare(io,"Lorenz",lorenz,s->[8s,8s,25.] + randn(rng,3),
        u->u[3]>20,1.5,((-30.,30.),(-35.,35.)),"y")
    bottom = compare(io,"Double well",(u,t)->bistable_motion(u,t;force=.1),
        s->[s*(.9+.2rand(rng)),.1randn(rng)],u->true,.035,
        ((-1.5,1.5),(-.4,.4)),"velocity")
    fig = plot(top...,bottom...;layout=(2,2),size=(950,720),background_color=:black)
    savefig(fig,joinpath(out,"density.png"))
end
