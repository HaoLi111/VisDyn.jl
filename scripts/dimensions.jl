ENV["GKSwstype"] = "100"
using VisDyn, Plots, Statistics
const out = mkpath(joinpath(@__DIR__,"..","results"))

function save_history(history)
    open(joinpath(out,"dimension_history.csv"),"w") do io
        println(io,"time,samples,crossings,lambda1,lambda2,lambda3,ky,flow_info,flow_corr,flow_box,section_info,section_corr,section_box,ky_minus_info")
        for h in history
            a,b = h.flow,h.slice.fit
            println(io,join((h.time,h.n,h.slice.visits,h.spectrum...,h.ky,
                a.information,a.correlation,a.box,b.information,b.correlation,b.box,h.ky-a.information),','))
        end
    end
    estimates = [("ky",[h.ky for h in history])]
    open(joinpath(out,"dimension_changes.csv"),"w") do io
        println(io,"estimate,time,absolute_change_per_doubling")
        for key in (:information,:correlation,:box)
            push!(estimates,("flow_$key",[getproperty(h.flow,key) for h in history]))
            push!(estimates,("section_$key",[getproperty(h.slice.fit,key) for h in history]))
        end
        for (name,values) in estimates
            for i in 2:length(history)
                println(io,join((name,history[i].time,abs(values[i]-values[i-1])),','))
            end
        end
    end
    open(joinpath(out,"dimension_rates.csv"),"w") do io
        println(io,"estimate,decay_exponent,log_fit_r2")
        for (name,values) in estimates
            fit = convergence_rate([h.time for h in history],values)
            println(io,join((name,fit.p,fit.r2),','))
        end
    end
    savefig(convergence_plot(history),joinpath(out,"dimension_history.png"))
end

function local_report(tr,history,radii)
    U = tr.U[:,1:tr.substeps:end-1]
    window = 10
    anchors = collect(1:10:size(U,2)-window+1)
    estimates = local_dimensions(U,radii;anchors,w=10)
    keep = findall(!ismissing,estimates)
    ids = anchors[keep]
    slopes = Float64.(estimates[keep])
    growth = [mean(tr.rates[1,i:i+window-1]) for i in ids]
    open(joinpath(out,"local_dimensions.csv"),"w") do io
        println(io,"time,x,y,z,local_slope,forward_qr_rate")
        for (i,d,g) in zip(ids,slopes,growth)
            println(io,join(((i-1)*tr.interval,U[:,i]...,d,g),','))
        end
    end
    h = last(history)
    @show h.ky h.flow.information length(ids) length(anchors) mean(slopes) cor(slopes,growth)
    a = plotInit(title="Local mass slopes",xlabel="x",ylabel="z")
    scatter!(a,U[1,ids],U[3,ids];marker_z=slopes,color=:magma,markersize=2.7,
             markerstrokewidth=0,colorbar=true)
    r = round(cor(slopes,growth);digits=3)
    b = plotInit(title="Local slope and growth   •   r = $r",xlabel="forward QR rate over 1 time unit",
                 ylabel="local mass slope")
    scatter!(b,growth,slopes;marker_z=slopes,color=:magma,markersize=2.3,
             markerstrokewidth=0,colorbar=false)
    c = plotInit(title="Kaplan–Yorke   •   $(round(h.ky;digits=4))",xlabel="number of exponents",
                 ylabel="cumulative sum",xticks=0:3)
    plot!(c,0:3,[0.;cumsum(sort(h.spectrum;rev=true))];color="#ff9371",marker=:circle,linewidth=2)
    hline!(c,[0.];color="#eee7ff",linestyle=:dash)
    scatter!(c,[h.ky],[0.];color="#fff2bf",markersize=6)
    d = plotInit(title="Information dimension and local mean",xlabel="dimension",ylabel="anchors")
    histogram!(d,slopes;bins=45,color="#8c448f",linecolor=:black,label=false)
    for (v,col,label) in ((mean(slopes),"#fff1af","Local mean"),(h.flow.information,"#ff725f","Information"),
                          (h.ky,"#eee7ff","Kaplan–Yorke"))
        vline!(d,[v];color=col,legend=:topright,label="$label  $(round(v;digits=3))",linewidth=2)
    end
    p = plot(a,b,c,d;layout=(2,2),size=(1270,880),background_color=:black)
    savefig(p,joinpath(out,"local_dimensions.png"))
end

function main()
    tr = spectrum_trace(lorenz,ones(3),20480;substeps=10,warmup=300)
    s = poincare_map(tr.t,tr.U,[0,0,1],27.)
    radii = exp2.(range(.5,2.2,length=12))
    history = dimension_history(tr,640 .* 2 .^ (0:5),radii;w=10,section=s,
                                section_radii=exp2.(range(-2.5,1,length=12)),section_w=2)
    save_history(history)
    local_report(tr,history,radii)
end
main()
