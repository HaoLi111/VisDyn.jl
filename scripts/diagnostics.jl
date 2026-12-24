ENV["GKSwstype"] = "100"
using VisDyn, Plots
const output = mkpath(joinpath(@__DIR__,"..","results"))
saveplot(p,name) = savefig(p,joinpath(output,name*".png"))

function table(name,header,columns...)
    open(joinpath(output,name*".csv"),"w") do io
        println(io,header)
        for row in zip(columns...)
            println(io,join(row,','))
        end
    end
end

function diagnostics()
    initial = simulate(lorenz,ones(3),(0,30);dt=.005).U[:,end]
    t,U = simulate(lorenz,initial,(0,1500);dt=.005)
    s = poincare_map(t,U,[0.,0.,1.],27.)
    d = dimension_estimates(s.coords,exp2.(range(-2.5,1,length=16));w=2)
    @show length(s.times) d.correlation d.box
    table("crossings","time,x,y,z",s.times,eachrow(s.states)...)
    table("scales","radius,correlation_sum,occupied_boxes",d.radii,d.C,d.counts)
    saveplot(section_plot(U[:,1:8000],s;title="Lorenz   •   z = 27 ↑",stride=3),"section")
    saveplot(dimension_plot(d),"dimensions")
    trace = divergence_trace(lorenz,initial,(0,200);dt=.005,every=20)
    λ = lyapunov_spectrum(lorenz,initial;steps=1500)
    @show trace.largest λ
    table("divergence","time,distance,running_rate",trace.times,trace.distance[21:20:end],trace.rates)
    table("diagnostics","quantity,value",
          ["section_correlation","section_box","pair_leading","qr_1","qr_2","qr_3"],
          [d.correlation,d.box,trace.largest,λ...])
    saveplot(lyapunov_plot(trace,λ;until=35),"lyapunov")
    slice = nullcline_slice_plot(lorenz,-20:.2:20,-28:.2:28,[25];atol=[1.,.11,1.],size=(1300,440))
    saveplot(slice,"nullclines")
end
diagnostics()
