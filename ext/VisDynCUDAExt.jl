module VisDynCUDAExt
using CUDA, VisDyn
using StaticArrays: SVector
using Random: Xoshiro

function paths_kernel!(records,f,points,c,noise)
    i = (blockIdx().x-1)*blockDim().x+threadIdx().x
    if i<=length(points)
        @inbounds records[i] = VisDyn.first_exit(f,points[i],c,noise,i)
    end
    return
end

function gpu_paths!(records,f,states,c,split)
    CUDA.functional() || error("CUDA backend requires a working CUDA device")
    isbitstype(eltype(states)) && isbits(c) && isbits(f) ||
        throw(ArgumentError("use concrete SVector or scalar states and GPU-compatible callbacks"))
    # Keep each path on one device. For SDEs stage a bounded batch of the same
    # path-indexed CPU noise streams that serial execution would generate.
    stochastic = !isnothing(c.diffusion)
    T = eltype(states)
    stochastic && !(T<:SVector || T<:Number) &&
        throw(ArgumentError("GPU diffusion expects SVector or scalar states"))
    B = T<:Number ? Float64 : SVector{length(first(states)),Float64}
    batch = stochastic ? max(1,(64*1024^2)÷max(1,c.steps*sizeof(B))) : length(states)
    for lo in split+1:batch:length(states)
        ids = lo:min(lo+batch-1,length(states))
        noise = if stochastic
            ξ = Matrix{B}(undef,length(ids),c.steps)
            Threads.@threads for i in eachindex(ids)
                rng = Xoshiro(c.seed+ids[i])
                for k in 1:c.steps
                    ξ[i,k] = VisDyn.normal_step(rng,states[ids[i]],k,i)
                end
            end
            CuArray(ξ)
        end
        points = CuArray(states[ids])
        result = CuArray{VisDyn.ExitRecord}(undef,length(ids))
        @cuda threads=128 blocks=cld(length(ids),128) paths_kernel!(result,f,points,c,noise)
        records[ids] = Array(result)
    end
end
end
