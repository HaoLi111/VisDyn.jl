ENV["GKSwstype"] = "100"
using VisDyn, Plots

out = mkpath(joinpath(@__DIR__,"..","results","stability"))
energy(u) = sum(abs2,u)/2
oscillator(γ) = (u,t) -> [u[2],-u[1]-γ*u[2]]
spiral(u,t) = [-u[2]-.12u[1],u[1]-.12u[2],-.16u[3]]
axis2 = -1.5:.025:1.5
axis3 = -1.6:.08:1.6
free = simulate(oscillator(0.),[1.4,0.],(0.,24.);dt=.01)
damped = simulate(oscillator(.24),[1.4,0.],(0.,24.);dt=.01)
spatial = simulate(spiral,[1.1,0.,.8],(0.,24.);dt=.01)

function report(io,name,f,run)
    trace = lyapunov_trace(f,energy,run.t,run.U)
    for i in eachindex(run.t)
        println(io,join((name,run.t[i],trace.values[i],trace.rates[i]),','))
    end
    trace
end

open(joinpath(out,"energy.csv"),"w") do io
    println(io,"system,time,V,Vdot")
    a = report(io,"conservative",oscillator(0.),free)
    b = report(io,"damped",oscillator(.24),damped)
    report(io,"spiral",spiral,spatial)
    p = stability_plot(energy,free.t,free.U,axis2,axis2;title="Conserved energy")
    q = stability_plot(energy,damped.t,damped.U,axis2,axis2;title="Dissipating energy")
    r = stability_plot(energy,spatial.t,spatial.U,axis3,axis3,axis3;level=1.,
                       title="3D spiral inside V = 1",opacity=.16)
    s = plotInit(;title="Energy along each orbit",xlabel="Time",ylabel="V",
                 legend=:right,legendfontcolor=VisDyn.LAVENDER,legend_foreground_color=:black)
    plot!(s,free.t,a.values;label="Conservative",lw=2,color="#ffcf83")
    plot!(s,damped.t,b.values;label="Damped",lw=2,color="#ff507b")
    savefig(plot(p,q,r,s;layout=(2,2),size=(1100,890),background_color=:black),
            joinpath(out,"stability.png"))
end
mesh = only(lyapunov_levels(energy,axis3,axis3,axis3;levels=[1.]))
write_obj(joinpath(out,"energy.obj"),mesh)
