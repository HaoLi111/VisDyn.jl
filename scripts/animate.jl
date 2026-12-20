ENV["GKSwstype"] = "100"
using VisDyn

out = mkpath(joinpath(@__DIR__,"..","results"))

# Each sweep restarts from the same initial state. The frame table lists the
# swept value and selected extrema.
function sweep(f,values,u0,T,dt,name,label;columns="x_min,x_max,z_peak")
    runs = animate_sweep(values,joinpath(out,name*".gif");parameter=label,threaded=true) do v
        simulate(f(v),u0,(0,T);dt)
    end
    open(joinpath(out,name*"_sweep.csv"),"w") do io
        println(io,"frame,",split(label)[end],",",columns)
        for (i,s) in enumerate(runs)
            println(io,join((i,values[i],extrema(s.U[1,:])...,maximum(s.U[3,:])),','))
        end
    end
    runs
end

sweep(ρ->((u,t)->lorenz(u,t;ρ)),12:.5:36,[1.,1.,1.],30,.01,"lorenz","Lorenz   ρ")
sweep(c->((u,t)->rossler(u,t;c)),2.5:.125:6.5,[5.,0.,0.],180,.01,"rossler","Rössler   c")
sweep(α->((u,t)->chua(u,t;α)),9:.2:15.6,[.1,0.,0.],150,.01,"chua","Chua   α")
sweep(I->((u,t)->hindmarsh_rose(u,t;I)),1.25:.0625:3.5,[-1.3,-7.,3.],800,.04,"hindmarsh","Hindmarsh–Rose   I")
