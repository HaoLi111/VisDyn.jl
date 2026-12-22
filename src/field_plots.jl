function color_limits(A)
    eltype(A)<:Real || throw(ArgumentError("plot abs2, angle or real of a complex field"))
    finite = filter(isfinite,A)
    isempty(finite) && throw(ArgumentError("no finite values to color"))
    lo,hi = extrema(finite)
    lo==hi ? (lo-.5,hi+.5) : (lo,hi)
end

function field_map(x,y,A;clims=color_limits(A),kwargs...)
    size(A)==(length(x),length(y)) || throw(DimensionMismatch("expected A[x,y]"))
    all(v->length(v)>1 && all(isfinite,v) && all(diff(v).>0),(x,y)) ||
        throw(ArgumentError("expected increasing coordinates"))
    # Plots reads rows as the vertical axis.
    heatmap!(plotInit(),x,y,permutedims(A);clims,xlims=extrema(x),ylims=extrema(y),
             color=palette_vis(),colorbar=true,kwargs...)
end

"""
    spacetime_plot(t,x,U;kwargs...)

A [Hovmöller diagram](https://en.wikipedia.org/wiki/Hovm%C3%B6ller_diagram) of `U[x,t]`, with
space horizontal and time upward. A feature moving at speed c traces a line of slope `1/c`.

Pass `clims`, `color` or any Plots option. NaN samples stay black.
"""
spacetime_plot(t,x,U;kwargs...) =
    field_map(x,t,U;title="Space and time",xlabel="x",ylabel="t",kwargs...)

"""
    field_plot(x,y,A;kwargs...)

Color one snapshot `A[x,y]` with x to the right, y upward and equal scales on both axes. Pass
`aspect_ratio=:auto` for a phase-space function, whose axes have different units, and
symmetric `clims` to center the colors of a signed field on zero.
"""
field_plot(x,y,A;kwargs...) =
    field_map(x,y,A;xlabel="x",ylabel="y",aspect_ratio=:equal,size=(760,680),kwargs...)

"""
    animate_field(t,x,y,U,path;fps=12,clims=...,kwargs...)

Write a GIF with one `field_plot` per snapshot of `U[x,y,t]` and return its path. All frames
share color limits, by default the extrema of U, so a brighter frame means a larger value.
"""
function animate_field(t,x,y,U,path;fps=12,clims=color_limits(U),title="",kwargs...)
    ndims(U)==3 && length(t)==size(U,3) || throw(DimensionMismatch("expected U[x,y,t]"))
    fps>0 || throw(ArgumentError("fps must be positive"))
    mkpath(dirname(abspath(path)))
    mktempdir() do dir
        anim = Animation(dir)
        for (time,A) in zip(t,eachslice(U;dims=3))
            label = "t = $(round(time;sigdigits=4))"
            frame(anim,field_plot(x,y,A;clims,title=strip("$title   $label"),kwargs...))
        end
        gif(anim,path;fps,show_msg=false)
    end
    path
end

series_color(i,n) = palette_vis()[.95-.65*(i-1)/max(n-1,1)]

"""
    trace_plot(trace)

Plot the drift from `field_trace` beside `log₁₀ abs(drift)`. Conserved quantities stay at zero
on the left and near roundoff on the right, which starts at the second snapshot. Dots mark
snapshots where a functional increased.
"""
function trace_plot(trace)
    a = plotInit(title="Change from the initial value",xlabel="t",ylabel="drift",legend=:best)
    b = plotInit(title="Size of the change",xlabel="t",ylabel="log₁₀ abs(drift)")
    for (i,(name,drift)) in enumerate(pairs(trace.drift))
        color = series_color(i,length(trace.drift))
        up = trace.increases[name]
        plot!(a,trace.t,drift;color,lw=2,label=string(name))
        scatter!(a,trace.t[up],drift[up];color,ms=3,markerstrokewidth=0,label="")
        # A zero drift has no logarithm, so it sits on a floor below roundoff.
        plot!(b,trace.t[2:end],log10.(max.(abs.(drift[2:end]),1e-17));color,lw=2)
    end
    paired(a,b)
end

"""
    shell_plot(spectra;labels,slopes=(),kwargs...)

Compare one result of `shell_spectrum`, or a collection of them, on logarithmic axes, where a
power law `E ∝ kˢ` is a line of slope s. Each dashed reference slope touches the first spectrum
from above. It guides the eye and is not a fit.
"""
function shell_plot(spectra;labels=nothing,slopes=(),title="Energy spectrum",kwargs...)
    shells = spectra isa NamedTuple ? [spectra] : collect(spectra)
    isnothing(labels) || length(labels)==length(shells) ||
        throw(DimensionMismatch("one label per spectrum"))
    curves = map(shells) do s
        keep = (s.k.>0) .& (s.E.>0)
        any(keep) || throw(ArgumentError("no positive energy to plot"))
        (float.(s.k[keep]),s.E[keep])
    end
    lo,hi = extrema(reduce(vcat,last.(curves)))
    p = plotInit(;title,xlabel="k",ylabel="E",xscale=:log10,yscale=:log10,ylims=(lo/2,3hi),
                 legend=isnothing(labels) && isempty(slopes) ? false : :bottomleft,kwargs...)
    for (i,(k,E)) in enumerate(curves)
        label = isnothing(labels) ? "" : labels[i]
        plot!(p,k,E;color=series_color(i,length(curves)),lw=2,label)
    end
    k,E = first(curves)
    for s in slopes
        label = "slope $(round(s;digits=2))"
        plot!(p,k,maximum(E./k.^s).*k.^s;color=LAVENDER,ls=:dash,label)
    end
    p
end

"""
    dispersion_plot(d)

Plot growth and frequency from `dispersion` against k. Modes above the dashed zero line grow,
and the title names the fastest one on the sampled grid. The growth axis spans row 1, so
strongly damped rows may leave the frame.
"""
function dispersion_plot(d)
    top,i = findmax(d.growth[1,:])
    lo,hi = extrema([0;d.growth[1,:]])
    pad = lo==hi ? 1. : .05*(hi-lo)
    title = "Largest growth $(round(top;sigdigits=3)) at k = $(round(d.k[i];sigdigits=3))"
    a = plotInit(;title,xlabel="k",ylabel="growth",ylims=(lo-pad,hi+pad))
    b = plotInit(title="Oscillation",xlabel="k",ylabel="frequency")
    for (p,Y) in ((a,d.growth),(b,d.frequency))
        for (j,y) in enumerate(eachrow(Y))
            plot!(p,d.k,y;color=series_color(j,size(Y,1)),lw=2)
        end
        hline!(p,[0.];color=LAVENDER,ls=:dash)
    end
    paired(a,b)
end

"""
    branch_plot(parameter,measure,stable;kwargs...)

Draw a [bifurcation diagram](https://en.wikipedia.org/wiki/Bifurcation_diagram) from solutions
in the order they were continued, so a branch may fold back. Use one column of measure and
stable per branch. Solid segments join stable points and dim dashes cover the rest.
"""
function branch_plot(parameter,measure,stable;kwargs...)
    size(measure)==size(stable) && length(parameter)==size(measure,1) ||
        throw(DimensionMismatch("one parameter and stability flag per measure"))
    p = plotInit(;title="Solution branches",xlabel="parameter",ylabel="measure",kwargs...)
    plot!(p,parameter,measure;color="#b47bf1",alpha=.75,lw=1.6,ls=:dash)
    plot!(p,parameter,ifelse.(stable,measure,NaN);color="#fff1ac",lw=2.8)
end
