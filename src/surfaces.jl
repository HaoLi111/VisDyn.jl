import Meshing, Contour
using LinearAlgebra: cross

function scalar_grid(V,grid)
    d = length(grid)
    d in (2,3) && all(r -> r isa AbstractRange && length(r)>=2 && isfinite(first(r)) &&
             isfinite(last(r)) && step(r)>0,grid) ||
        throw(ArgumentError("supply two or three increasing uniform ranges"))
    A = Array{Float64}(undef,map(length,grid))
    for I in CartesianIndices(A)
        A[I] = V(Float64[grid[j][I[j]] for j in 1:d])
        isfinite(A[I]) || throw(DomainError(A[I],"nonfinite scalar field at $I"))
    end
    A
end

function derivative_grid(f,grid,component,t)
    component in 1:length(grid) || throw(ArgumentError("invalid derivative component"))
    scalar_grid(grid) do u
        du = f(u,t)
        length(du)==length(grid) || throw(DimensionMismatch("field and grid dimensions differ"))
        du[component]
    end
end

function extract_surface(A,grid,component,level,method)
    isfinite(level) || throw(ArgumentError("expected a finite level"))
    iso = Float64(level)
    algorithm = if method === :cubes
        Meshing.MarchingCubes(;iso,reduceverts=true)
    elseif method === :tetrahedra
        Meshing.MarchingTetrahedra(;iso,eps=0.)
    else
        throw(ArgumentError("use :cubes or :tetrahedra"))
    end
    lo,hi = extrema(A)
    lo==hi==iso && throw(ArgumentError("entire sampled domain is at the requested level"))
    points,triangles = Meshing.isosurface(A,algorithm,grid...)

    # A grid corner exactly on the level can occur on several distinct edges.
    vertices = NTuple{3,Float64}[]
    faces = NTuple{3,Int}[]
    ids = Dict{NTuple{3,Float64},Int}()
    area = 0.
    for face in triangles
        a,b,c = map(i->points[i],face)
        Δ = norm(cross(collect(b .- a),collect(c .- a)))/2
        iszero(Δ) && continue
        area += Δ
        indices = map((a,b,c)) do p
            get!(ids,p) do
                push!(vertices,p)
                length(vertices)
            end
        end
        push!(faces,indices)
    end
    (;vertices,faces,area,component,level=iso,method,bounds=map(extrema,grid))
end

"""
    nullcline_mesh(f,x,y,z; component=1,level=0.,method=:cubes,t=0.)

On a grid edge with values a and b straddling level c, the crossing is estimated at fraction
`(c−a)/(b−a)`. [Marching cubes](https://en.wikipedia.org/wiki/Marching_cubes) or tetrahedra
join these points into triangles.

Triangulate f(u,t)[component] = level on increasing uniform ranges. Return physical
vertices, one-based triangular faces and total triangle area. An unresolved or absent
crossing produces an empty mesh.
"""
function nullcline_mesh(f,x,y,z;component::Int=1,level=0.,method=:cubes,t=0.)
    grid = (x,y,z)
    A = derivative_grid(f,grid,component,t)
    extract_surface(A,grid,component,level,method)
end

"""
    nullcline_band(f, x, y, z; atol, component=1, method=:cubes, t=0.)

The region `abs(fᵢ) ≤ atol` has two signed thresholds. Sample the field once and return the
meshes at −atol and +atol as `lower` and `upper`.
"""
function nullcline_band(f,x,y,z;atol,component::Int=1,method=:cubes,t=0.)
    isfinite(atol) && atol>0 || throw(ArgumentError("expected a positive finite tolerance"))
    grid = (x,y,z)
    A = derivative_grid(f,grid,component,t)
    surface(level) = extract_surface(A,grid,component,level,method)
    (;lower=surface(-atol),upper=surface(atol))
end

"""
    write_obj(path, mesh)

Write one OBJ vertex per position and one triangular face per triple of one-based indices.
Open the resulting file in a mesh viewer to inspect the level surface.
"""
function write_obj(path,mesh)
    open(path,"w") do io
        for (key,rows) in (("v",mesh.vertices),("f",mesh.faces))
            for (a,b,c) in rows
                println(io,key," ",a," ",b," ",c)
            end
        end
    end
    path
end

"""
    mesh_plot(mesh; title=..., camera=(38,28), opacity=1.)

Color each triangle by its centroid height `(z₁+z₂+z₃)/3` relative to the sampled box. All
vertices approximate the same scalar level even when their colors differ.
"""
function mesh_plot(mesh;title="Component $(mesh.component) = $(mesh.level)",camera=(38,28),opacity=1.)
    x,y,z = mesh.bounds
    p = plotInit(;title,camera,xlims=x,ylims=y,zlims=z,xlabel="x",ylabel="y",zlabel="z")
    isempty(mesh.faces) && throw(ArgumentError("no triangles to render"))
    X,Y,Z = eachrow(stack(mesh.vertices))
    heights = [sum(Z[i] for i in face)/3 for face in mesh.faces]
    gradient = palette_vis()
    colors = [gradient[clamp((h-z[1])/(z[2]-z[1]),0.,1.)] for h in heights]
    plot!(p,X,Y,Z;seriestype=:mesh3d,connections=mesh.faces,fillcolor=colors,
          linewidth=0,linecolor=:black,fillalpha=opacity,colorbar=false)
end

"""
    isocontours(f, axes...; component=1, levels=(0.,), t=0., method=:cubes)

An [isosurface](https://en.wikipedia.org/wiki/Isosurface) collects states with
`fᵢ(u,t) = c`. Setting c to zero finds where coordinate i stops changing while other
coordinates may still move.

Sample one signed derivative once. Return one geometry per level, with separate 2D polylines
in paths or indexed 3D triangles in vertices and faces.
"""
function isocontours(f,grid...;component::Int=1,levels=(0.,),t=0.,method=:cubes)
    level_geometry(derivative_grid(f,grid,component,t),grid,component,levels,method)
end

function level_geometry(A,grid,component,levels,method)
    bounds = map(extrema,grid)
    map(collect(levels)) do value
        level = Float64(value)
        isfinite(level) || throw(ArgumentError("expected a finite level"))
        if length(grid)==3
            extract_surface(A,grid,component,level,method)
        else
            lo,hi = extrema(A)
            lo==hi==level && throw(ArgumentError("entire grid at requested level"))
            lines = Contour.lines(Contour.contour(grid...,A,level))
            paths = [Contour.vertices(line) for line in lines]
            (;paths,component,level,bounds)
        end
    end
end

"""
    plot_isocontour!(p, g; color="#88c7ff", opacity=.35, label="", kwargs...)

Overlay the paths or triangles in g without resampling the field. Opacity runs from 0
(invisible) to 1 (opaque).
"""
function plot_isocontour!(p,g;color="#88c7ff",opacity=.35,label="",kwargs...)
    0<=opacity<=1 || throw(ArgumentError("opacity must lie in [0,1]"))
    if hasproperty(g,:paths)
        for (i,path) in enumerate(g.paths)
            plot!(p,first.(path),last.(path);color,linealpha=opacity,linewidth=2,
                  label=i==1 ? label : "",kwargs...)
        end
    elseif !isempty(g.faces)
        plot!(p,eachrow(stack(g.vertices))...;seriestype=:mesh3d,connections=g.faces,
              fillcolor=color,fillalpha=opacity,linewidth=0,linealpha=0,label,kwargs...)
    end
    p
end
