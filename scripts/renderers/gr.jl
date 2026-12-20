ENV["GKSwstype"] = "100"
include("scenes.jl")
using Plots
gr()
for d in (2,3)
    s = scene(d)
    depth = d==3 ? (;zlims=s.bounds[3],camera=(37,24)) : (;)
    p = plotInit(;title=s.title,xlims=s.bounds[1],ylims=s.bounds[2],depth...,
                 size=(1050,740),legend=:outertopright)
    for l in s.layers
        plot_isocontour!(p,l.g;opacity=l.opacity,color=l.color,label=l.name)
    end
    plotTrajectory!(p,eachrow(s.U)...;t=s.t,linewidth=2,colorbar=false,label="Orbit")
    savefig(p,joinpath(out,"gr_$(d)d.png"))
end
