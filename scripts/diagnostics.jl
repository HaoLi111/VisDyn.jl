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

function nullclines()
    x = -20:.2:20
    y = -28:.2:28
    grid = stack([a,b,25.] for b in y for a in x)
    scan = nullcline_scan(lorenz,grid;atol=[1.,.11,1.])
    panels = map(1:3) do i
        p = plotInit(title="Component $i   at z = 25",xlabel="x",ylabel="y")
        z = reshape(scan.residuals[i,:],length(x),length(y))'
        heatmap!(p,x,y,log10.(1 .+ z);color=:magma,colorbar=false)
        hits = grid[:,scan.hits[i,:]]
        scatter!(p,hits[1,:],hits[2,:];color="#eee7ff",markersize=.95,markerstrokewidth=0)
    end
    saveplot(plot(panels...;layout=(1,3),size=(1300,440),background_color=:black),"nullclines")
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
    nullclines()
end
diagnostics()
