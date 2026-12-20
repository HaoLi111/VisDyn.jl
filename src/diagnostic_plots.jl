paired(a,b) = plot(a,b;layout=(1,2),size=(1100,490),background_color=:black)

"Overlay a section grid and crossings on a 3D trajectory and show its return map."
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

"Show both log–log fits over the selected scale range."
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

"Plot unrescaled separation, running leading rate, and the QR spectrum."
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
Plot dimension estimates and absolute changes between successive observation
windows. Supply a dimension_history with optional Poincaré section estimates.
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
