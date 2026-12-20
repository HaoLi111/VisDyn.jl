using StaticArrays: SVector
using Random: Xoshiro, randn

# step == steps+1 denotes a survivor. Failed numerical paths are recorded separately.
struct ExitRecord
    step::Int
    nonfinite::Bool
end

normal_step(rng::Xoshiro,u,k,i) = map(_->randn(rng),u)
normal_step(rng::Xoshiro,u::Number,k,i) = randn(rng)
normal_step(noise::AbstractMatrix,u,k,i) = @inbounds noise[i,k]

@inline function first_exit(f,p,c,noise,i)
    u = isnothing(c.initial) ? p : c.initial
    for k in 0:c.steps
        all(isfinite,u) || return ExitRecord(k,true)
        sum(x->abs2(float(x)),u)>c.radius2 && return ExitRecord(k,false)
        k==c.steps && break
        if isnothing(c.dt)
            u = isnothing(c.initial) ? f(u,k) : f(u,k,p)
        else
            t = c.t0+k*c.dt
            if isnothing(c.diffusion)
                u = rk4_step(f,u,t,c.dt,t+c.dt)
            else
                ξ = normal_step(noise,u,k+1,i)
                u = u+c.dt*f(u,t)+sqrt(c.dt)*(c.diffusion(u,t).*ξ)
            end
        end
    end
    ExitRecord(c.steps+1,false)
end

function cpu_paths!(records,f,points,c,n,threaded)
    function solve(i)
        rng = isnothing(c.diffusion) ? nothing : Xoshiro(c.seed+i)
        records[i] = first_exit(f,points[i],c,rng,i)
    end
    if threaded
        Threads.@threads for i in 1:n
            solve(i)
        end
    else
        foreach(solve,1:n)
    end
end

"""
    escape_times(f,points; steps,radius,dt=nothing,t0=0.,initial=nothing,
                 diffusion=nothing,seed=0,backend=:cpu,cpu_fraction=.25)

Record the first k with `‖uₖ‖ > radius`, flagging nonfinite paths separately. With diagonal
noise, [Euler–Maruyama](https://en.wikipedia.org/wiki/Euler%E2%80%93Maruyama_method) adds
`h*f + √h*(diffusion .* ξ)` per step, where ξ contains independent standard normal draws.

One state per matrix column, or an array of scalar/vector states. Check the closed ball at
steps 0:steps, stopping at the first exit or nonfinite state. Maps call f(u,k) with k
starting at 0. For a parameter grid supply a common initial state and f(u,k,parameter).
Positive dt selects fixed-step RK4 or, with diagonal diffusion(u,t), Euler–Maruyama. A
survivor has step steps+1.
"""
function escape_times(f,points;steps::Int,radius::Real,dt=nothing,t0=0.,
                      initial=nothing,diffusion=nothing,seed::Int=0,
                      backend=:cpu,cpu_fraction=.25)
    0<=steps<typemax(Int) && radius>0 && 0<float(radius)^2<Inf ||
        throw(ArgumentError("expected nonnegative horizon and positive finite radius"))
    isnothing(dt) || (isfinite(dt) && dt>0 && isfinite(t0+steps*dt)) ||
        throw(ArgumentError("invalid time grid"))
    isnothing(diffusion) || !isnothing(dt) || throw(ArgumentError("diffusion requires dt"))
    isnothing(initial) || isnothing(dt) || throw(ArgumentError("initial is for parameter maps"))
    backend in (:serial,:cpu,:gpu,:hybrid) || throw(ArgumentError("unknown backend"))
    0<cpu_fraction<1 && seed>=0 || throw(ArgumentError("invalid CPU fraction or seed"))
    states = if points isa AbstractMatrix{<:Number}
        collect(eachcol(points))
    elseif points isa Array
        vec(points)
    else
        vec(collect(points))
    end
    n = length(states)
    n>0 || throw(ArgumentError("empty input"))
    c = (;steps,radius2=float(radius)^2,dt,t0,initial,diffusion,seed)
    records = Vector{ExitRecord}(undef,n)
    if backend in (:serial,:cpu)
        cpu_paths!(records,f,states,c,n,backend==:cpu)
    else
        ext = Base.get_extension(@__MODULE__,:VisDynCUDAExt)
        isnothing(ext) && throw(ArgumentError("load CUDA in the scripts/escape environment"))
        split = backend==:gpu || n==1 ? 0 : clamp(round(Int,n*cpu_fraction),1,n-1)
        @sync begin
            if split>0
                Threads.@spawn cpu_paths!(records,f,states,c,split,true)
            end
            ext.gpu_paths!(records,f,states,c,split)
        end
    end
    step = map(r->r.step,records)
    (;step,survived=step .> steps,nonfinite=map(r->r.nonfinite,records),steps,radius,dt,t0)
end

"""
    escape_grid(f,x,y[,z]; lift=identity, kwargs...)

Each grid point p starts a path at `lift(p)` or supplies a parameter when `initial` is
fixed. For the [Mandelbrot set](https://en.wikipedia.org/wiki/Mandelbrot_set), start at zero
and vary c in `zₖ₊₁ = zₖ² + c`.

Build a rectilinear 2D or 3D scan. A lift can embed each point into a higher-dimensional
state. Results have the same axis order as the input.
"""
function escape_grid(f,grid...;lift=identity,kwargs...)
    length(grid) in (2,3) && all(r->r isa AbstractRange && length(r)>=2 &&
        step(r)>0 && isfinite(first(r)) && isfinite(last(r)),grid) ||
        throw(ArgumentError("expected two or three increasing finite ranges"))
    points = [lift(SVector(Float64.(p))) for p in Iterators.product(grid...)]
    shape = size(points)
    result = escape_times(f,vec(points);kwargs...)
    (;result...,grid,step=reshape(result.step,shape),survived=reshape(result.survived,shape),
      nonfinite=reshape(result.nonfinite,shape))
end

"""
    escape_boundary(scan; k=scan.steps, method=:cubes)

Set a grid value to one if the first exit is later than k, and zero otherwise. Contouring at
0.5 places the estimated boundary midway between unlike neighbors. Survival through k steps
gives no guarantee beyond that horizon.
"""
function escape_boundary(scan;k::Int=scan.steps,method=:cubes)
    0<=k<=scan.steps || throw(ArgumentError("cutoff must lie within the simulated horizon"))
    grid = scan.grid
    A = Float64.(scan.step .> k)
    if length(grid)==3
        extract_surface(A,grid,0,.5,method)
    else
        paths = [Contour.vertices(l) for l in Contour.lines(Contour.contour(grid...,A,.5))]
        (;paths,level=.5,bounds=map(extrema,grid),component=0)
    end
end
