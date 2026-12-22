ENV["JULIA_CUDA_HARD_MEMORY_LIMIT"] = "2GiB"  # Leave the rest of a shared card alone.
using CUDA, LinearAlgebra, Random, Statistics
include("models.jl")

# The same model code and ETDRK4 stepper on a CPU and a GPU, in Float64 from the same array.
# On the CPU only the FFTs are threaded. Look for the grid size at which many cells repay the
# launch cost of the GPU kernels. Other jobs share both devices, so this is no clean benchmark.
# The saved table comes from an Intel i7-9700K and an NVIDIA RTX 4090.
const out = mkpath(joinpath(@__DIR__,"..","..","results","fields"))
waves(n,L) = [sin(2π*x/L+1)*cos(4π*y/L)+.5cos(6π*(x+y)/L) for x in axis(n,L),y in axis(n,L)]
function patches(n,L)
    v = [.25exp(-((x-.4L)^2+(y-.55L)^2)/(.05L)^2)+.2exp(-((x-.6L)^2+(y-.4L)^2)/(.04L)^2)
         for x in axis(n,L),y in axis(n,L)]
    join_species(1 .-2v,v)
end
noise(n) = randn(Xoshiro(1),n)

function compare(io,name,model,u0,L;dt,steps,repeats=5,kwargs...)
    n = join(size(u0),'x')
    reference = nothing
    for (label,device) in (("cpu",CPU()),("gpu",GPU()))
        step = stepper(model,u0,L;dt,substeps=steps,device,kwargs...)
        u = device isa GPU ? CuArray(u0) : u0
        run() = device isa GPU ? CUDA.@sync(step(u)) : step(u)
        v = Array(run())  # Also compiles, so the timings below are warm.
        @assert all(isfinite,v)
        isnothing(reference) && (reference = v)
        difference = norm(v-reference)/norm(reference)
        @assert difference<1e-10
        times = [@elapsed run() for _ in 1:repeats]
        println(io,join((name,label,n,steps,difference,round(median(times)*1e6/steps,sigdigits=4),
                         round(minimum(times)*1e6/steps,sigdigits=4)),','))
        flush(io)
    end
    CUDA.reclaim()
end

function main()
    CUDA.functional() || error("CUDA device required")
    open(joinpath(out,"backends.csv"),"w") do io
        println(io,"case,device,grid,steps,relative_difference,median_us_per_step,minimum_us_per_step")
        for n in (128,1024,8192,65536)
            compare(io,"kuramoto_sivashinsky",kuramoto_sivashinsky(),noise(n),22n/64;
                    dt=.05,steps=50)
        end
        for n in (64,128,256,512)
            compare(io,"navier_stokes",navier_stokes(ν=1e-3),waves(n,2π),(2π,2π);dt=2e-3,steps=10)
            compare(io,"gray_scott",reaction_diffusion(gray_scott,2e-5,1e-5),patches(n,2.5),(2.5,2.5);
                    dt=1.,steps=10,keep=1/2)
        end
    end
end
main()
