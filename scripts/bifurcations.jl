ENV["GKSwstype"] = "100"
using VisDyn, Plots

out = mkpath(joinpath(@__DIR__,"..","results","bifurcations"))
scan = bifurcation_scan(logistic_map,range(2.8,4.;length=1601),[.13,.41,.77];
                        burnin=2500,keep=256,threaded=true)
p = bifurcation_plot(scan;bins=275,limits=(0.,1.),xlabel="Growth rate r",title="Logistic map  ·  Period doubling")
vline!(p,[3.,1+sqrt(6.)];color=VisDyn.LAVENDER,ls=:dash,lw=1,alpha=.65)
for (r,label) in ((2.9,"Period 1"),(3.22,"Period 2"),(3.5,"4"))
    annotate!(p,r,.93,text(label,10,VisDyn.LAVENDER))
end
savefig(p,joinpath(out,"logistic.png"))
open(joinpath(out,"feigenbaum.csv"),"w") do io
    println(io,"period,superstable_r,gap_ratio")
    for row in feigenbaum_sequence(11)
        println(io,join((row.period,row.parameter,coalesce(row.ratio,"")),','))
    end
end

function hopf_frame(μ)
    stack = hopf_plot()
    θ = range(0,2π;length=161)
    radius = sqrt(max(μ,0.))
    if μ>0
        plot!(stack,fill(μ,length(θ)),radius.*cos.(θ),radius.*sin.(θ);lw=3,color=:white)
    else
        scatter!(stack,[μ],[0.],[0.];color="#ff8159",ms=5,markerstrokewidth=0)
    end
    plane = plotInit(;title="Phase plane  ·  μ = $μ",aspect_ratio=:equal,
                      xlims=(-1.3,1.3),ylims=(-1.3,1.3))
    for x0 in (1.2,-.09)
        t,U = simulate((u,t)->hopf(u,t;μ),[x0,0.],(0.,34.);dt=.025)
        plotTrajectory!(plane,eachrow(U)...;t,colorbar=false)
        scatter!(plane,[U[1,end]],[U[2,end]];ms=3,color=:white,markerstrokewidth=0)
    end
    plot(stack,plane;layout=(1,2),size=(1060,480),background_color=:black)
end

mktempdir() do dir
    anim = Animation(dir)
    for μ in -.5:.05:1.
        frame(anim,hopf_frame(μ))
    end
    gif(anim,joinpath(out,"hopf.gif");fps=5,show_msg=false)
end
