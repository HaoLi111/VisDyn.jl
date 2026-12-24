function check_projection(run,dims)
    run.U isa AbstractMatrix && size(run.U,2)==length(run.t)>=2 ||
        throw(DimensionMismatch("expected one state column per time and at least two samples"))
    length(dims) in 1:3 && allunique(dims) && all(d->d isa Integer && d in axes(run.U,1),dims) ||
        throw(ArgumentError("select one to three distinct state rows"))
    all(isfinite,run.t) && all(d->all(isfinite,view(run.U,d,:)),dims) ||
        throw(ArgumentError("nonfinite trajectory"))
end

state_label(d) = d <= 3 ? ("x","y","z")[d] : "u[$d]"

"""
    plotTrajectory!(p, run; dims=1:min(3,size(run.U,1)), kwargs...)

Add a saved trajectory with fields `t` and `U`. Select a single row with `dims=(i,)`
to draw it against time, or two or three rows for a phase projection.
"""
function plotTrajectory!(p,run::NamedTuple;dims=1:min(3,size(run.U,1)),kwargs...)
    check_projection(run,dims)
    labels = map(state_label,dims)
    xlab,ylab = length(dims)==1 ? ("t",first(labels)) : (labels[1],labels[2])
    plotTrajectory!(p,(view(run.U,d,:) for d in dims)...;t=run.t,xlab,ylab,
                    zlab=last(labels),kwargs...)
end

"""
    trajectory_plot(data; dims, show_starts=false, show_ends=false, kwargs...)

Plot one `simulate` result or a collection of runs such as the output of `ensemble`.
External data can be supplied as `(;t,U)` with one state per column. Select one,
two or three state rows with `dims` (the first three by default, or fewer if needed).
Runs may have different time grids. They share a time color scale. Remaining
keywords configure the canvas.
"""
function trajectory_plot(data;dims=nothing,show_starts=false,show_ends=false,
                         linewidth=1.6,colorbar=data isa NamedTuple,kwargs...)
    runs = data isa NamedTuple ? (data,) : data
    isempty(runs) && throw(ArgumentError("expected at least one trajectory"))
    isnothing(dims) && (dims = 1:min(3,size(first(runs).U,1)))
    p = plotInit(;kwargs...)
    for run in runs
        plotTrajectory!(p,run;dims,linewidth,colorbar)
    end
    for (show,at) in ((show_starts,first),(show_ends,last))
        show || continue
        coords = [[at(view(r.U,d,:)) for r in runs] for d in dims]
        length(dims)==1 && pushfirst!(coords,[at(r.t) for r in runs])
        scatter!(p,coords...;color=:white,ms=3,markerstrokewidth=0,label=false)
    end
    p
end

"""
    signal_phase_plot(run; signal=1, dims=(1,2), labels, unit="t", title="Signal",
                      upto=nothing, size=(1170,475))

Pair a signal colored by amplitude with a phase projection colored by time.
Use `upto=k` to draw through sample k with endpoint markers and axes fixed to the
full run. Supply one label per state row.
"""
function signal_phase_plot(run;signal=1,dims=(1,2),labels=state_label.(axes(run.U,1)),
                           unit="t",title="Signal",upto=nothing,size=(1170,475))
    length(dims)==2 || throw(ArgumentError("select two phase coordinates"))
    check_projection(run,dims)
    check_projection(run,(signal,))
    length(labels)==Base.size(run.U,1) || throw(DimensionMismatch("one label per state row required"))
    partial = !isnothing(upto)
    k = partial ? upto : length(run.t)
    k isa Integer && 2<=k<=length(run.t) || throw(ArgumentError("invalid final sample"))
    prefix = (;t=view(run.t,1:k),U=view(run.U,:,1:k))
    i,j = dims
    limits(d) = sweep_limits((run,),d;pad_fraction=.07)
    signal_axes = partial ? (;xlims=extrema(run.t),ylims=limits(signal),titlefontsize=12) : (;)
    phase_axes = partial ? (;xlims=limits(i),ylims=limits(j),titlefontsize=12) : (;)
    a = plotInit(;title,signal_axes...)
    plotTrajectory!(a,prefix;dims=(signal,),xlab=unit,ylab=labels[signal],
                    colorby=view(prefix.U,signal,:),clims=extrema(view(run.U,signal,:)),
                    colorbar=false,linewidth=2)
    b = plotInit(;title="Phase portrait",phase_axes...)
    plotTrajectory!(b,prefix;dims,xlab=labels[i],ylab=labels[j],clims=extrema(run.t),
                    colorbar_title=unit,colorbar=!partial,linewidth=partial ? 2 : 1.6)
    if partial
        scatter!(a,[run.t[k]],[run.U[signal,k]];ms=3,color=:white,markerstrokewidth=0)
        scatter!(b,[run.U[i,k]],[run.U[j,k]];ms=3,color=:white,markerstrokewidth=0)
    end
    plot(a,b;layout=(1,2),size,background_color=:black)
end
