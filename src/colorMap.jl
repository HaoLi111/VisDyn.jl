const LAVENDER = "#eee7ff"

"Start a black plot with pale lavender grid and labels."
plotInit(;kwargs...) = plot(; background_color=:black, foreground_color=LAVENDER,
    gridcolor=LAVENDER,gridalpha=0.23,framestyle=:box,legend=false,
    size=(900,600),margin=6Plots.mm,titlelocation=:left,titlefontsize=14,kwargs...)

function cNormalize(x)
    lo,hi = extrema(x)
    lo==hi ? fill(0.5,size(x)) : (x .- lo)./(hi-lo)
end

function cMap(x::Real,seq)
    0<=x<=1 || throw(DomainError(x))
    colors = hasproperty(seq,:colors) ? seq.colors : seq
    colors[1+floor(Int,x*(length(colors)-1))]
end

# Trim the darkest end of magma for contrast against black.
palette_vis() = cgrad([cgrad(:magma)[x] for x in range(.22,1,length=128)])
cMap_def(x::Real) = cMap(x,palette_vis())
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

plotTrajectory!(p,args...;kwargs...) = draw!(plot!,p,args...;linewidth=1.6,kwargs...)
plotScatter!(p,args...;kwargs...) = draw!(scatter!,p,args...;markerstrokewidth=0,kwargs...)
function plotTrace!(p,args...;kwargs...)
    plotTrajectory!(p,args...;kwargs...)
    plotScatter!(p,args...;kwargs...)
end
