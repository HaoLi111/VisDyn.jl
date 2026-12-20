ENV["GKSwstype"] = "100"
using VisDyn

out = mkpath(joinpath(@__DIR__,"..","results"))
values_ρ = 12:.5:36
runs = animate_sweep(values_ρ,joinpath(out,"lorenz.gif");parameter="Lorenz   ρ",threaded=true) do ρ
    simulate((u,t)->lorenz(u,t;ρ),[1.,1.,1.],(0,30);dt=.01)
end

open(joinpath(out,"lorenz_sweep.csv"),"w") do io
    println(io,"frame,rho,x_min,x_max,z_peak")
    for (i,s) in enumerate(runs)
        println(io,join((i,values_ρ[i],extrema(s.U[1,:])...,maximum(s.U[3,:])),','))
    end
end
