ENV["GKSwstype"] = "100"
using VisDyn, Plots

out = mkpath(joinpath(@__DIR__,"..","results"))
Plots.GR.setarrowsize(.5)

well(u,t) = [u[1]-u[1]^3]
line = vector_field_plot(well,-1.5:.125:1.5;linewidth=2,ylims=(-.1,.1),
                         title="Two attracting equilibria    •    dx/dt = x − x³")
savefig(line,joinpath(out,"phase_line.png"))

field = vector_field_plot(hopf,-1.5:.25:1.5,-1.5:.25:1.5;aspect_ratio=:equal,
                          linewidth=1.6,title="Hopf oscillator    •    velocity")
portrait = phase_portrait(hopf,-1.5:.75:1.5,-1.5:.75:1.5;span=(0,4),dt=.01,
                          aspect_ratio=:equal,title="25 starts    •    time 0 to 4")
savefig(plot(field,portrait;layout=(1,2),size=(1120,550),background_color=:black),
        joinpath(out,"phase_hopf.png"))

axis = -12:6:12
a = vector_field_plot(lorenz,axis,axis,5:8:37;title="Lorenz    •    velocity",linewidth=1.6)
b = phase_portrait(lorenz,[-10,0,10],[-10,0,10],[20];span=(0,3),dt=.005,
                   title="Nine starts    •    z = 20",linewidth=1.2)
savefig(plot(a,b;layout=(1,2),size=(1120,550),background_color=:black),
        joinpath(out,"phase_lorenz.png"))
