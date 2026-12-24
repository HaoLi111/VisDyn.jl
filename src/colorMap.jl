const LAVENDER = "#eee7ff"

"""
    plotInit(; kwargs...)

Create a black Plots canvas with pale lavender labels and grid lines. Pass plot options such
as `title` or `aspect_ratio=:equal` to customize it.
"""
plotInit(;kwargs...) = plot(; background_color=:black, foreground_color=LAVENDER,
    gridcolor=LAVENDER,gridalpha=0.23,framestyle=:box,legend=false,
    size=(900,600),margin=6Plots.mm,titlelocation=:left,titlefontsize=14,kwargs...)

"""
    cNormalize(x)

Map each value v to `(v−minimum(x))/(maximum(x)−minimum(x))`. A constant array gets the midpoint 0.5 so
the color remains defined.
"""
function cNormalize(x)
    lo,hi = extrema(x)
    lo==hi ? fill(0.5,size(x)) : (x .- lo)./(hi-lo)
end

"""
    cMap(x, seq)

Choose palette entry `1 + floor(x*(n−1))` for n colors and `0 ≤ x ≤ 1`. The endpoints select
the first and last colors.
"""
function cMap(x::Real,seq)
    0<=x<=1 || throw(DomainError(x))
    colors = hasproperty(seq,:colors) ? seq.colors : seq
    colors[1+floor(Int,x*(length(colors)-1))]
end

# Trim the darkest end of magma for contrast against black.
palette_vis() = cgrad([cgrad(:magma)[x] for x in range(.22,1,length=128)])
# Fields with both signs need zero in black. Use color limits symmetric about zero.
palette_signed() = cgrad(["#f3e9ff","#b47bf1","#000000","#ff705c","#fff1ac"])
"""
    cMap_def(x)

Map a single value in [0,1] to the visible part of the magma palette. Low values are purple
and high values are yellow.
"""
cMap_def(x::Real) = cMap(x,palette_vis())
"""
    qcMap_def(x)

Apply `cNormalize` to the entire array and map each result with `cMap_def`. Colors are
relative to this array’s extrema.
"""
qcMap_def(x) = cMap.(cNormalize(x),Ref(palette_vis()))

function draw!(draw,p,x,coords...; t=nothing,map_t=true,log_t=false,
               xlab=isempty(coords) ? "t" : "x",ylab=isempty(coords) ? "x" : "y",
               zlab="z",colorby=nothing,kwargs...)
    time = (isnothing(t) || t === Missing || ismissing(t)) ? (1:length(x)) : t
    log_t && (time = log.(time))
    data = isempty(coords) ? (time,x) : (x,coords...)
    values = isnothing(colorby) ? time : colorby
    all(v->length(v)==length(time), (data...,values)) || throw(DimensionMismatch("sample lengths differ"))
    colors = if map_t || !isnothing(colorby)
        z = draw === scatter! ? (;marker_z=values) : (;line_z=values)
        (;color=palette_vis(),colorbar=true,colorbar_title=isnothing(colorby) ? "time" : "amplitude",z...)
    else
        (;color=LAVENDER)
    end
    draw(p,data...;xlabel=xlab,ylabel=ylab,zlabel=zlab,colors...,kwargs...)
end

"""
    plotTrajectory!(p, x, coords...; t=nothing, colorby=nothing, kwargs...)
    plotTrajectory!(p, run; dims=1:min(3,size(run.U,1)), kwargs...)

For a saved run `(;t,U)`, choose one to three rows with `dims`. A single row is drawn
against time. The same projection works with `plotScatter!` and `plotTrace!`.

Connect samples in order, plotting one signal against time or two or three coordinates
against each other. Color follows time or sample number unless you provide values such as
`colorby=abs.(x)`.
"""
plotTrajectory!(p,args...;kwargs...) = draw!(plot!,p,args...;linewidth=1.6,kwargs...)
"""
    plotScatter!(p, x, coords...; t=nothing, colorby=nothing, kwargs...)
    plotScatter!(p, run; dims=1:min(3,size(run.U,1)), kwargs...)

Draw one point per sample using the same coordinates and colors as `plotTrajectory!`. Use
this for discrete returns where a line between samples would suggest an unobserved path.
"""
plotScatter!(p,args...;kwargs...) = draw!(scatter!,p,args...;markerstrokewidth=0,kwargs...)
"""
    plotTrace!(p, x, coords...; kwargs...)
    plotTrace!(p, run; dims=1:min(3,size(run.U,1)), kwargs...)

Overlay `plotScatter!` on `plotTrajectory!` to distinguish saved samples from connecting
segments.
"""
function plotTrace!(p,args...;kwargs...)
    plotTrajectory!(p,args...;kwargs...)
    plotScatter!(p,args...;kwargs...)
end
