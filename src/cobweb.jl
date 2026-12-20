function cobweb_value(x)
    y = Float64(x)
    isfinite(y) || throw(DomainError(y,"nonfinite cobweb coordinate"))
    y
end

"""
    cobweb(f,x0;steps=512)

In a [cobweb diagram](https://en.wikipedia.org/wiki/Cobweb_plot), the horizontal move copies
the output back to the input, implementing `xₙ₊₁ = f(xₙ)`. The staircase shrinks near a
differentiable fixed point with absolute slope below one.

Return the sequence including `x0` in `states` and the drawing coordinates starting at
`(x0,0)` in the two rows of `path`.
"""
function cobweb(f,x0;steps::Integer=512)
    steps>0 || throw(ArgumentError("expected a positive number of updates"))
    states = Vector{Float64}(undef,steps+1)
    path = Matrix{Float64}(undef,2,2steps+1)
    states[1] = cobweb_value(x0)
    path[:,1] .= (states[1],0.)
    for i in 1:steps
        x = states[i]
        a = states[i+1] = cobweb_value(f(x))
        path[:,2i] .= (x,a)
        path[:,2i+1] .= (a,a)
    end
    (;states,path)
end

"""
    cobweb(f,g,u0;steps=512)

Simultaneous update (a,b) = (f(x,y),g(x,y)). The two paths each have five axis-aligned
segments per step. They project onto the xz and yz diagonals respectively, then meet at
(a,b,0). Column i of states holds the pair before step i. The last column holds the final
state.
"""
function cobweb(f,g,u0;steps::Integer=512)
    steps>0 || throw(ArgumentError("expected a positive number of updates"))
    length(u0)==2 || throw(DimensionMismatch("expected two starting coordinates"))
    states = Matrix{Float64}(undef,2,steps+1)
    xpath = Matrix{Float64}(undef,3,5steps+1)
    ypath = similar(xpath)
    x,y = cobweb_value.(u0)
    states[:,1] .= (x,y)
    xpath[:,1] .= ypath[:,1] .= (x,y,0.)
    for i in 1:steps
        a,b = cobweb_value(f(x,y)),cobweb_value(g(x,y))
        j = 5(i-1)
        xpath[:,j+2] .= (x,y,a)
        xpath[:,j+3] .= (x,0.,a)
        xpath[:,j+4] .= (a,0.,a)
        xpath[:,j+5] .= (a,0.,0.)
        ypath[:,j+2] .= (x,y,b)
        ypath[:,j+3] .= (0.,y,b)
        ypath[:,j+4] .= (0.,b,b)
        ypath[:,j+5] .= (0.,b,0.)
        xpath[:,j+6] .= ypath[:,j+6] .= (a,b,0.)
        states[:,i+1] .= (a,b)
        x,y = a,b
    end
    (;states,xpath,ypath)
end

function cobweb_axis(x)
    length(x)>=2 && all(isfinite,x) && all(diff(x).>0) ||
        throw(ArgumentError("expected an increasing plotting grid"))
    collect(Float64,x)
end

"""
    cobweb_plot(f, x0, grid; steps=512, title="Scalar cobweb")

Plot `y = f(x)` and the diagonal `y = x` together with the scalar path from `cobweb`. Their
intersections are fixed points.
"""
function cobweb_plot(f,x0,grid;steps=512,title="Scalar cobweb")
    s = cobweb(f,x0;steps)
    x = cobweb_axis(grid)
    y = cobweb_value.(f.(x))
    p = plotInit(;title,xlabel="x",ylabel="f(x)",aspect_ratio=:equal)
    plot!(p,x,x;ls=:dash,color=LAVENDER,lw=1.4)
    plot!(p,x,y;color="#bb9bff",lw=2.5)
    plot!(p,eachrow(s.path)...;line_z=collect(0:2steps),color=palette_vis(),lw=2,colorbar=false)
    scatter!(p,[s.states[end]],[s.states[end]];color=:white,ms=3,markerstrokewidth=0)
end

function cobweb_sheets(f,g,xgrid,ygrid)
    x,y = cobweb_axis(xgrid),cobweb_axis(ygrid)
    sheet(h) = [cobweb_value(h(a,b)) for b in y, a in x]
    (;x,y,F=sheet(f),G=sheet(g))
end

const COBWEB_COLORS = ("#ffab55","#f060a6")

"Plot two simultaneous updates with translucent graph surfaces and diagonal guides."
function cobweb_plot(f,g,u0,xgrid,ygrid;steps=512,opacity=.24,camera=(38,28),
                     title="Coupled cobweb")
    0<=opacity<=1 || throw(ArgumentError("opacity must lie in [0,1]"))
    s = cobweb(f,g,u0;steps)
    x,y,F,G = cobweb_sheets(f,g,xgrid,ygrid)
    p = plotInit(;title,camera,xlabel="x",ylabel="y",zlabel="Update",colorbar=false)
    for (surface,color) in zip((F,G),COBWEB_COLORS)
        surface!(p,x,y,surface;fillcolor=color,fillalpha=opacity,linealpha=0,colorbar=false)
    end
    plot!(p,x,zeros(length(x)),x;color=LAVENDER,ls=:dash)
    plot!(p,zeros(length(y)),y,y;color=LAVENDER,ls=:dash)
    for (path,color) in zip((s.xpath,s.ypath),COBWEB_COLORS)
        plot!(p,eachrow(path)...;color,lw=2)
    end
    scatter!(p,eachrow(s.states)...,zeros(steps+1);color=:white,ms=2,markerstrokewidth=0)
end
