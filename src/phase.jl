using LinearAlgebra: cross, norm

# GR draws arrowheads only on planar paths. Draw two perpendicular fins in 3D
# so a head stays visible when one of its fins is viewed edge-on.
function spatial_arrows!(p,points,deltas;kwargs...)
    path = [Float64[] for _ in 1:3]
    for (u,d) in zip(points,deltas)
        tip = u + d
        side = cross(d,Float64.(1:3 .== argmin(abs.(d))))
        side *= norm(d)/norm(side)
        for v in (side,cross(d,side)/norm(d))
            a,b = tip-.27d+.12v,tip-.27d-.12v
            for k in 1:3
                push!(path[k],a[k],tip[k],b[k],NaN)
            end
        end
        for k in 1:3
            push!(path[k],u[k],tip[k],NaN)
        end
    end
    plot!(p,path...;kwargs...)
end

"""
    plotVF!(p, points, velocities; scale, normalize=true, map_speed=true, log_speed=false)

Draw precomputed vectors at matching points. Each point and velocity has one to three
components. Zero velocities are omitted. With normalization off, displacement is
`scale * velocity`. Pass `map_speed=false` for a single stroke color.
"""
function plotVF!(p,points::AbstractVector,velocities::AbstractVector;scale,normalize=true,
                 map_speed=true,log_speed=false,linewidth=1)
    length(points)==length(velocities) || throw(DimensionMismatch("one velocity per point required"))
    isempty(points) && return p
    n = length(first(points))
    n in 1:3 && all(v->length(v)==n,points) && all(v->length(v)==n,velocities) ||
        throw(DimensionMismatch("expected matching one- to three-component vectors"))
    isfinite(scale) && scale>0 || throw(ArgumentError("expected a positive finite scale"))
    speed = norm.(velocities)
    all(isfinite,speed) || throw(ArgumentError("nonfinite velocity"))
    colors = map_speed ? qcMap_def(log_speed ? log1p.(speed) : speed) : fill(LAVENDER,length(speed))
    # GR uses a single stroke color per quiver series.
    for color in unique(colors)
        ids = findall(i->colors[i]==color && speed[i]>0,eachindex(speed))
        isempty(ids) && continue
        deltas = [collect(velocities[i]) * (normalize ? scale/speed[i] : scale) for i in ids]
        if n == 3
            spatial_arrows!(p,collect.(points[ids]),deltas;color,linewidth,label=false)
        else
            y = n == 1 ? zeros(length(ids)) : last.(points[ids])
            dy = n == 1 ? zeros(length(ids)) : last.(deltas)
            quiver!(p,first.(points[ids]),y;quiver=(first.(deltas),dy),color,linewidth,label=false)
        end
    end
    p
end

"""
    plotVF!(p, f, (x, y, ...); t=0., scale=nothing, kwargs...)

Overlay the field `f(u,t)` at one instant on a Cartesian grid. The default arrow length
is 60% of the smallest grid spacing, or 0.6 for a single sample.
"""
function plotVF!(p,f,grid::Tuple;t=0.,scale=nothing,kwargs...)
    length(grid) in 1:3 || throw(ArgumentError("expected one to three axes"))
    points = state_grid(grid...)
    if isnothing(scale)
        gaps = [abs(b-a) for axis in grid for (a,b) in zip(axis,Iterators.drop(axis,1))]
        scale = isempty(gaps) ? .6 : .6minimum(gaps)
    end
    plotVF!(p,points,[f(u,t) for u in points];scale,kwargs...)
end

"""
    vector_field_plot(f, x, [y, z]; t=0., scale=nothing, normalize=true,
                      map_speed=true, log_speed=false, kwargs...)

Sample the same vector-valued ODE as `simulate` on one to three axes. A single axis
gives a phase line. Color indicates speed, optionally on a log1p scale. Remaining
keywords configure the plot.
"""
function vector_field_plot(f,grid...;t=0.,scale=nothing,normalize=true,map_speed=true,
                           log_speed=false,linewidth=1,kwargs...)
    labels = length(grid)==1 ? (;yticks=false,ylims=(-1,1),size=(900,200)) :
             length(grid)==2 ? (;ylabel="y") : (;ylabel="y",zlabel="z")
    p = plotInit(;xlabel="x",labels...,kwargs...)
    plotVF!(p,f,grid;t,scale,normalize,map_speed,log_speed,linewidth)
end

"""
    phase_portrait(f, x, [y, z]; span, dt, region=:all, show_starts=true, kwargs...)

Integrate from every combination of axis values using `ensemble` (thread-safe `f(u,t)`
required). Use `region=:boundary` for points on any outer face or `:interior` for the
remaining points. White dots mark starts. A single state variable is plotted against
time. Remaining keywords configure the canvas.
"""
function phase_portrait(f,grid...;span,dt,region=:all,show_starts=true,linewidth=1.6,kwargs...)
    length(grid) in 1:3 || throw(ArgumentError("expected one to three axes"))
    runs = ensemble(f,state_grid(grid...;region),span;dt)
    trajectory_plot(runs;show_starts,linewidth,colorbar=false,kwargs...)
end
