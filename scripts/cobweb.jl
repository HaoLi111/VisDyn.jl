ENV["GKSwstype"] = "100"
using VisDyn, Plots
include("cobweb_maps.jl")
out = mkpath(joinpath(@__DIR__,"..","results","cobweb"))
left = cobweb_plot(x->logistic_map(x,2.75),.08,0:.002:1;steps=20,title="Logistic map  ·  r = 2.75")
right = cobweb_plot(f,g,start,grid,grid;steps=3,title="Coupled map  ·  First three updates")
savefig(plot(left,right;layout=(1,2),size=(1120,515),background_color=:black),
        joinpath(out,"cobweb.png"))

# Follow successive scalar and simultaneous updates from a fixed viewpoint.
mktempdir() do dir
    anim = Animation(dir)
    for k in 1:12
        scalar = cobweb_plot(x->logistic_map(x,2.75),.08,0:.002:1;steps=k,
                             title="Logistic map  ·  Step $k")
        pair = cobweb_plot(f,g,start,grid,grid;steps=k,title="Coupled map  ·  Step $k")
        frame(anim,plot(scalar,pair;layout=(1,2),size=(960,445),background_color=:black))
    end
    gif(anim,joinpath(out,"cobweb.gif");fps=3,show_msg=false)
end
