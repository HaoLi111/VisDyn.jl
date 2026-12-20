using CUDA, VisDyn, StaticArrays, Statistics
include("models.jl")

# Static arrays keep the entire neuron state local to one CUDA thread.
function ring(u::SVector{N},t) where N
    SVector(ntuple(Val(N)) do i
        tanh(1.4*u[i]+.3*u[i==1 ? N : i-1])-u[i]
    end)
end
noise(u,t) = .08

function compare(io,name,f,points;kwargs...)
    run(backend) = escape_times(f,points;backend,kwargs...)
    reference = run(:serial)
    @assert 0<count(reference.survived)<length(points)
    for backend in (:serial,:cpu,:gpu,:hybrid)
        r = run(backend)
        different = count(r.step .!= reference.step)
        decisions = count(r.survived .!= reference.survived)
        @assert !any(r.nonfinite)
        if name!="mandelbrot" || backend in (:serial,:cpu)
            @assert different==0 && decisions==0
        end
        times = [@elapsed run(backend) for _ in 1:5]
        println(io,join((name,backend,length(points),r.steps,count(r.survived),
                         different,decisions,median(times)*1000),','))
        flush(io)
    end
end

function main()
    CUDA.functional() || error("CUDA device required")
    println(CUDA.name(CUDA.device()))
    out = mkpath(joinpath(@__DIR__,"..","..","results","escape"))
    open(joinpath(out,"backends.csv"),"w") do io
        println(io,"case,backend,paths,steps,survived,step_disagreements,decision_disagreements,median_ms")
        params = vec([SVector(x,y) for x in -2.15:.004:.85,y in -1.2:.004:1.2])
        compare(io,"mandelbrot",quadratic,params;initial=SVector(0.,0.),steps=160,radius=2.)
        r = -1.6:.08:1.6
        compare(io,"flow",rotating_flow,vec([SVector(x,y,z) for x in r,y in r,z in r]);
                steps=120,radius=1.5,dt=.025)
        initials = [SVector{32}(ntuple(j->.08*i/512*cospi(j/16),32)) for i in 1:512]
        compare(io,"neural_ode",ring,initials;steps=200,radius=2.,dt=.02)
        states = fill(zero(SVector{32,Float64}),512)
        compare(io,"neural_sde",ring,states;steps=200,radius=2.,dt=.02,diffusion=noise,seed=42)
    end
end
main()
