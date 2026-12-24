"""
    animate_frames(render, items, path; fps=10)

Write a GIF by calling `render(item)` for each item in order. The callback
returns a Plots figure. Temporary frames are removed even if drawing fails.
For example, `animate_frames(k -> signal_phase_plot(run; upto=k), 2:10, "run.gif")`.
"""
function animate_frames(render,items,path;fps=10)
    isfinite(fps) && fps>0 || throw(ArgumentError("fps must be finite and positive"))
    mkpath(dirname(abspath(path)))
    mktempdir() do dir
        anim = Animation(dir)
        for item in items
            frame(anim,render(item))
        end
        isempty(anim.frames) && throw(ArgumentError("expected at least one frame"))
        gif(anim,path;fps,show_msg=false)
    end
end

function sweep_limits(runs,d;pad_fraction=.05)
    lo = minimum(s -> minimum(view(s.U,d,:)), runs)
    hi = maximum(s -> maximum(view(s.U,d,:)), runs)
    pad = hi == lo ? 1.0 : pad_fraction*(hi-lo)
    (lo-pad,hi+pad)
end

"""
    animate_sweep(solve, values, path; parameter="parameter", dims=(1,2,3), fps=8, threaded=false)

Each frame calls `solve(value)` and plots the selected rows of `U` on shared space and
time scales. Hold the initial state fixed to isolate the effect of changing the parameter.

Return runs in frame order. Each must have `t` and `U` fields with states in columns.
Use `dims=(1,2)` for a planar view. Threaded execution requires a thread-safe solver.
"""
function animate_sweep(solve,values,path;parameter="parameter",dims=(1,2,3),fps=8,threaded=false)
    params = collect(values)
    isempty(params) && throw(ArgumentError("empty sweep"))
    length(dims) in (2,3) && allunique(dims) || throw(ArgumentError("select two or three distinct axes"))
    fps>0 || throw(ArgumentError("fps must be positive"))
    runs = Vector{Any}(undef,length(params))
    if threaded
        Threads.@threads for i in eachindex(params)
            runs[i] = solve(params[i])
        end
    else
        map!(solve,runs,params)
    end
    for s in runs
        length(s.t)==size(s.U,2) && length(s.t)>=2 || throw(DimensionMismatch("invalid trajectory"))
        all(isfinite,s.U) && all(isfinite,s.t) || throw(ArgumentError("nonfinite sample"))
    end
    limits = map(d->sweep_limits(runs,d),dims)
    clims = (minimum(s->minimum(s.t),runs),maximum(s->maximum(s.t),runs))
    depth = length(dims)==3 ? (;zlims=limits[3],camera=(35,25)) : (;)
    animate_frames(zip(params,runs),path;fps) do (value,s)
        p = plotInit(;title="$parameter = $value     |     color by time",size=(780,580),
                     xlims=limits[1],ylims=limits[2],depth...)
        plotTrajectory!(p,(;t=s.t,U=s.U);dims,clims,colorbar_title="",
                        xlab="u[$(dims[1])]",ylab="u[$(dims[2])]",zlab="u[$(last(dims))]")
    end
    runs
end

"""
    animate_signal_phase(run, path; frames=40, fps=10, size=(860,365), kwargs...)

Save synchronized views of a recorded trajectory as a GIF. Frames are evenly
spaced in sample index. Other keywords go to `signal_phase_plot`.
"""
function animate_signal_phase(run,path;frames::Int=40,fps=10,size=(860,365),kwargs...)
    frames>=2 || throw(ArgumentError("expected at least two frames"))
    samples = round.(Int,range(2,length(run.t);length=frames))
    animate_frames(samples,path;fps) do upto
        signal_phase_plot(run;upto,size,kwargs...)
    end
end
