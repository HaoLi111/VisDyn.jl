import ForwardDiff

function check_stability_samples(t,U)
    size(U,1)>0 && length(t)==size(U,2)>0 && all(isfinite,t) &&
        all(diff(t).>0) && all(isfinite,U) || throw(ArgumentError("invalid trajectory"))
end

"""
    lyapunov_trace(f,V,t,U; gradient=nothing,level=nothing,atol=1e-9)

For `u′ = f(u,t)`, the chain rule gives `dV/dt = ∇V ⋅ f`. For a smooth autonomous flow, a
[positive-definite V](https://underactuated.mit.edu/lyapunov.html) with nonpositive
derivative throughout a neighborhood establishes Lyapunov stability there.

Evaluate a differentiable, time-independent scalar V and its Lie derivative ∇V(u)⋅f(u,t) on
state columns. Supply gradient(u) or use ForwardDiff. Report positive rates, increases
between saved values and samples outside V ≤ level (default V at the initial state), each
with absolute tolerance atol. These sample indices diagnose a candidate and cannot certify
stability.
"""
function lyapunov_trace(f,V,t,U::AbstractMatrix;gradient=nothing,level=nothing,atol=1e-9)
    check_stability_samples(t,U)
    isfinite(atol) && atol>=0 || throw(ArgumentError("invalid tolerance"))
    values = Vector{Float64}(undef,length(t))
    rates = similar(values)
    for (i,time) in enumerate(t)
        u = Vector{Float64}(U[:,i])
        values[i] = V(u)
        g = isnothing(gradient) ? ForwardDiff.gradient(V,u) : gradient(u)
        du = f(u,time)
        length(g)==length(du)==length(u) || throw(DimensionMismatch("inconsistent state dimensions"))
        rates[i] = dot(g,du)
        isfinite(values[i]) && isfinite(rates[i]) || throw(DomainError(i,"nonfinite value or rate"))
    end
    c = isnothing(level) ? first(values) : Float64(level)
    isfinite(c) || throw(ArgumentError("expected a finite level"))
    positive = findall(>(atol),rates)
    increases = findall(>(atol),diff(values)) .+ 1
    outside = findall(>(c+atol),values)
    (;values,rates,level=c,positive,increases,outside)
end

"""
    lyapunov_levels(V, grid...; levels, method=:cubes)

Interpolate the sampled scalar field at each requested value `V(u) = c`, producing planar
paths or spatial triangle meshes. If V never increases along the flow, a trajectory starting
in `V ≤ c` stays in that sublevel set.
"""
function lyapunov_levels(V,grid...;levels,method=:cubes)
    level_geometry(scalar_grid(V,grid),grid,nothing,levels,method)
end

"""
    stability_plot(V,t,U,grid...;level=V(U[:,1]),opacity=.22,method=:cubes)

A planar path becomes `(x(t), y(t), V(x(t),y(t)))`, so descending segments show loss of V.
For three state coordinates, compare the orbit with the boundary `V = level` in the original
space.

Use one increasing uniform range per state coordinate. In 1D and 2D lift the trajectory onto
the graph of V. In 3D show the state trajectory inside or outside the selected level
surface. Colors along the path encode time.
"""
function stability_plot(V,t,U::AbstractMatrix,grid...;level=nothing,opacity=.22,method=:cubes,
                        title="Lyapunov function",camera=(38,26))
    check_stability_samples(t,U)
    d = size(U,1)
    length(grid)==d && d in 1:3 || throw(ArgumentError("supply one range per coordinate in 1D–3D"))
    0<=opacity<=1 || throw(ArgumentError("invalid opacity"))
    values = [Float64(V(U[:,i])) for i in axes(U,2)]
    c = isnothing(level) ? first(values) : Float64(level)
    all(isfinite,values) && isfinite(c) || throw(ArgumentError("nonfinite values or level"))
    p = plotInit(;title)
    if d==1
        x = only(grid)
        x isa AbstractRange && length(x)>1 && step(x)>0 && all(isfinite,x) ||
            throw(ArgumentError("expected an increasing range"))
        heights = [V([a]) for a in x]
        all(isfinite,heights) || throw(ArgumentError("nonfinite graph"))
        plot!(p,x,heights;color=LAVENDER,lw=2)
        hline!(p,[c];color=LAVENDER,ls=:dash)
        coordinates = (U[1,:],values)
    else
        A = scalar_grid(V,grid)
        g = only(level_geometry(A,grid,nothing,(c,),method))
        plot!(p;camera)
        if d==2
            x,y = grid
            # A sparse wireframe keeps both the near and far sides visible.
            for (axis,other,H) in ((x,y,A),(y,x,transpose(A)))
                stride = max(1,cld(length(axis)-1,20))
                for i in unique([collect(1:stride:length(axis));length(axis)])
                    fixed = fill(axis[i],length(other))
                    a,b = H === A ? (fixed,other) : (other,fixed)
                    plot!(p,a,b,H[i,:];color="#b7a1ff",linealpha=opacity,lw=1)
                end
            end
            for path in g.paths
                plot!(p,first.(path),last.(path),fill(c,length(path));color=LAVENDER,ls=:dash)
            end
            coordinates = (U[1,:],U[2,:],values)
        else
            isempty(g.faces) && throw(ArgumentError("level surface unresolved on this grid"))
            plot_isocontour!(p,g;opacity,color="#b7a1ff")
            coordinates = Tuple(eachrow(U))
        end
    end
    plot!(p,coordinates...;line_z=t,color=palette_vis(),lw=3,colorbar=false,
          xlabel="x",ylabel=d==1 ? "V" : "y",zlabel=d==2 ? "V" : "z")
    scatter!(p,map(a->[last(a)],coordinates)...;ms=3,color=:white,markerstrokewidth=0)
end
