paired(a,b) = plot(a,b;layout=(1,2),size=(1100,490),background_color=:black)

"""
    section_plot(U, s; axis=1, title="Poincaré section", stride=1)

Mark plane crossings on a 3D orbit and plot successive coordinate pairs `(xₙ,xₙ₊₁)` for the
selected axis. A diagonal point means the selected coordinate repeats, even if the full
state does not.
"""
function section_plot(U,s;axis=1,title="Poincaré section",stride=1)
    size(U,1)==3 && size(s.states,1)==3 && 1<=axis<=3 && length(s.times)>=2 ||
        throw(ArgumentError("need a 3D trajectory and at least two crossings"))
    a = plotInit(;title,camera=(34,24),xlabel="x",ylabel="y",zlabel="z")
    plot!(a,eachrow(U[:,1:stride:end])...;color=LAVENDER,alpha=.27,linewidth=.65)
    # Draw the selected plane in its orthonormal coordinates.
    x,y = [range(extrema(z)...,length=9) for z in eachrow(s.coords)]
    for (swap,u,v) in ((false,x,y),(true,y,x))
        for c in u
            line = [fill(c,2)'; [first(v),last(v)]']
            pts = s.origin .+ s.basis*(swap ? reverse(line;dims=1) : line)
            plot!(a,eachrow(pts)...;color=LAVENDER,alpha=.6,linewidth=.85)
        end
    end
    plotScatter!(a,eachrow(s.states)...;t=s.times,markersize=1.7,colorbar=false)
    b = plotInit(title="Successive crossings")
    z = s.states[axis,:]
    label = ("x","y","z")[axis]
    plotScatter!(b,z[1:end-1],z[2:end];t=s.times[1:end-1],markersize=2,
                 xlab="$label at visit n",ylab="$label at visit n + 1")
    paired(a,b)
end

"""
    dimension_plot(d)

Display the fitted slopes for the close-pair fraction `C(r)` and occupied-box count `N(r)`
from `dimension_estimates`. Curvature across scales warns that one exponent may describe the
data poorly.
"""
function dimension_plot(d)
    function panel(x,y,title,xlab,ylab,slope)
        p = plotInit(title="$title   $(round(slope,digits=3))",xlabel=xlab,ylabel=ylab)
        intercept = sum(y .- slope.*x)/length(x)
        plot!(p,x,intercept .+ slope.*x;color=LAVENDER,linestyle=:dash)
        scatter!(p,x,y;marker_z=d.radii,color=palette_vis(),markerstrokewidth=0,
                 markersize=5,colorbar=false)
    end
    x = log2.(d.radii)
    paired(panel(x,log2.(d.C),"Correlation dimension","log₂ radius","log₂ C",d.correlation),
           panel(-x,log2.(d.counts),"Box dimension","−log₂ box width","log₂ count",d.box))
end

"""
    lyapunov_plot(d, λ; until=last(d.t))

Compare log separation and the running rate from `divergence_trace` with the QR exponents λ.
The dashed line on the running-rate panel marks the first QR estimate.
"""
function lyapunov_plot(d,λ;until=last(d.t))
    a = plotInit(title="Nearby trajectories",xlims=(first(d.t),until))
    plotTrajectory!(a,log10.(max.(d.distance,floatmin(Float64)));t=d.t,
                    ylab="log₁₀ distance",colorbar=false)
    b = plotInit(title="Running rate   $(round(d.largest,digits=3))")
    plotTrajectory!(b,d.rates;t=d.times,ylab="growth / time",colorbar=false)
    hline!(b,[first(λ)];color=LAVENDER,linestyle=:dash)
    c = plotInit(title="QR spectrum",xticks=collect(eachindex(λ)),xlabel="index",ylabel="growth / time")
    scatter!(c,eachindex(λ),λ;marker_z=λ,color=palette_vis(),markersize=6,
             markerstrokewidth=0,colorbar=false)
    hline!(c,[0.];color=LAVENDER,linestyle=:dash)
    plot(a,b,c;layout=(1,3),size=(1380,460),background_color=:black)
end

"""
    convergence_plot(history)

For each dimension estimate D, plot `abs(Dᵢ − Dᵢ₋₁)` beside the estimates. Small changes
indicate agreement between adjacent windows, even if both share a bias.

Pass the output of `dimension_history`, optionally including a Poincaré section.
"""
function convergence_plot(history)
    times = [h.time for h in history]
    labels_t = [isinteger(t) ? string(Int(t)) : string(t) for t in times]
    ticks = (times,labels_t)
    colors = (LAVENDER,"#ffc275","#ff6176","#ba78ef")
    function panels(title,ds;ky=nothing)
        p = plotInit(;title,legend=:bottomright,ylabel="dimension",xscale=:log2,
                     xlabel="observation time",xticks=ticks)
        changes = [abs.(diff(v)) for v in (ky,getproperty.(ds,:information),
                   getproperty.(ds,:correlation),getproperty.(ds,:box)) if !isnothing(v)]
        scale = all(v->all(>(0),v),changes) ? :log10 : :identity
        q = plotInit(title="$title   •   change",ylabel="absolute change",
                     xlabel="observation time",yscale=scale,xscale=:log2,
                     xticks=(times[2:end],labels_t[2:end]))
        series = (ky,getproperty.(ds,:information),getproperty.(ds,:correlation),getproperty.(ds,:box))
        labels = ("Kaplan–Yorke","Information","Correlation","Box")
        for (values,color,label) in zip(series,colors,labels)
            isnothing(values) && continue
            plot!(p,times,values;label,color,marker=:circle,linewidth=2,markersize=3)
            plot!(q,times[2:end],abs.(diff(values));color,marker=:circle,linewidth=2,markersize=3)
        end
        p,q
    end
    a,b = panels("Flow",[h.flow for h in history];ky=[h.ky for h in history])
    isnothing(first(history).slice) && return paired(a,b)
    c,d = panels("Section",[h.slice.fit for h in history])
    plot(a,c,b,d;layout=(2,2),size=(1220,865),background_color=:black)
end

"""
    nullcline_slice_plot(f, grid...; t=0., atol=1e-3, components=1:length(grid))

Vary two increasing axes and hold all others fixed on singleton axes. For each
selected derivative, show log₁₀(1 + |fᵢ|) and mark samples within the tolerance
used by `nullcline_scan`. For example, `nullcline_slice_plot(lorenz,-20:20,-28:28,[25])`
takes a horizontal slice.
"""
function nullcline_slice_plot(f,grid...;t=0.,atol=1e-3,components=1:length(grid),
                              size=(440length(components),440))
    varying = findall(a->length(a)>1,grid)
    length(varying)==2 && all(issorted,grid) ||
        throw(ArgumentError("expected two increasing axes and singleton slice coordinates"))
    !isempty(components) && all(i->i in eachindex(grid),components) ||
        throw(ArgumentError("select valid field components"))
    i,j = varying
    x,y = grid[i],grid[j]
    fixed = join(("$(state_label(k)) = $(first(grid[k]))" for k in eachindex(grid) if k ∉ varying),", ")
    states = stack(state_grid(grid...))
    scan = nullcline_scan(f,states;t,atol)
    panels = map(components) do k
        title = isempty(fixed) ? "Component $k" : "Component $k   at $fixed"
        p = plotInit(;title,xlabel=state_label(i),ylabel=state_label(j))
        residual = reshape(scan.residuals[k,:],length(x),length(y))'
        heatmap!(p,collect(x),collect(y),log10.(1 .+ residual);color=:magma,colorbar=false)
        hits = view(states,:,scan.hits[k,:])
        scatter!(p,hits[i,:],hits[j,:];color=LAVENDER,markersize=.95,markerstrokewidth=0)
    end
    plot(panels...;layout=(1,length(panels)),size,background_color=:black)
end
