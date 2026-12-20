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

function compare(io,history_io,name,f,start,region,h,bounds,ylabel)
    function sample(side)
        runs = ensemble(f,[start(side) for _ in 1:8],(0.,160.);dt=.01)
        [r.U[:,3201:50:end-1] for r in runs]
    end
    A,B = sample(-1),sample(1)
    history = occupation_history(A,B,[16,32,64,128,256];region,bandwidth=h,permutations=999,seed=17)
    for row in history, key in keys(row.statistic)
        println(history_io,join((name,row.samples,row.samples/2,key,
            row.statistic[key],row.pvalue[key],row.holm[key]),','))
    end
    result = last(history)
    a,b = result.fractions
    for key in keys(result.statistic)
        p = result.pvalue[key]
        println(io,join((name,sum(a)/length(a),sum(b)/length(b),key,
            result.statistic[key],p,min(1,3p)),','))
    end
    grids = [density(group,region,h,bounds) for group in (A,B)]
    scale = maximum(g -> maximum(g[3]),grids)
    panels = map(grids,("Left","Right")) do (x,y,Z),label
        panel = plotInit(;title="$name  ·  $label starts",xlabel="x",ylabel)
        heatmap!(panel,x,y,Z';color=:magma,colorbar=false,clims=(0,scale))
    end
    panels,history
end

function render(io,history_io)
    println(history_io,"system,samples,window_duration,test,distance,p_raw,p_holm_within_system")
    println(io,"system,visit_left,visit_right,test,distance,p_raw,p_bonferroni_within_system")
    top,lorenz_rows = compare(io,history_io,"Lorenz",lorenz,s->[8s,8s,25.] + randn(rng,3),
        u->u[3]>20,1.5,((-30.,30.),(-35.,35.)),"y")
    bottom,well_rows = compare(io,history_io,"Double well",(u,t)->bistable_motion(u,t;force=.1),
        s->[s*(.9+.2rand(rng)),.1randn(rng)],u->true,.035,
        ((-1.5,1.5),(-.4,.4)),"velocity")
    fig = plot(top...,bottom...;layout=(2,2),size=(950,720),background_color=:black)
    savefig(fig,joinpath(out,"density.png"))
    charts = map((:mmd,:ks),("Gaussian MMD","Orthant KS distance")) do key,title
        panel = plotInit(;title,xlabel="Observation window (time units)",ylabel="Distance",
            legend=:right,legend_foreground_color=:black,legend_background_color=:black,
            legendfontcolor=VisDyn.LAVENDER,xscale=:log2,xticks=([8,16,32,64,128],string.([8,16,32,64,128])),
            ylims=(0,key == :mmd ? .45 : .85))
        for (rows,label,color) in ((lorenz_rows,"Lorenz","#ff5474"),(well_rows,"Double well","#ffcd78"))
            plot!(panel,[r.samples/2 for r in rows],[r.statistic[key] for r in rows];
                label,color,lw=2,marker=:circle)
        end
        panel
    end
    savefig(plot(charts...;size=(960,400),background_color=:black),joinpath(out,"history.png"))
end

open(joinpath(out,"comparison.csv"),"w") do io
    open(joinpath(out,"history.csv"),"w") do history_io
        render(io,history_io)
    end
end
