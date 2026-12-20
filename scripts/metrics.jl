using VisDyn

function benchmark(io,name,f,u0;exact=nothing)
    span = (0.,2.)
    ref = simulate(f,u0,span;dt=1/4096)
    for steps in (64,128,256)
        dt = 1/steps
        sol = simulate(f,u0,span;dt)
        target = isnothing(exact) ? ref.U[:,1:4096÷steps:end] : exact(sol.t)
        err = maximum(abs,sol.U-target)
        seconds = minimum((@elapsed simulate(f,u0,span;dt)) for _ in 1:10)
        method = isnothing(exact) ? "RK4_h=1/4096" : "analytic"
        println(io,join((name,dt,seconds,err,method),','))
    end
end

out = mkpath(joinpath(@__DIR__,"..","results"))
open(joinpath(out,"metrics.csv"),"w") do io
    println(io,"model,dt,best_seconds,max_abs_error,reference")
    benchmark(io,"rotation",(u,t)->[-u[2],u[1]],[1.,0.];
              exact=t->permutedims(hcat(cos.(t),sin.(t))))
    benchmark(io,"lorenz",lorenz,ones(3))
    benchmark(io,"chua",chua,[.1,0.,0.])
    benchmark(io,"hindmarsh",hindmarsh_rose,[-1.3,-7.,3.])
    benchmark(io,"hopfield",hopfield_ring(32),cospi.((1:32)./16))
end
