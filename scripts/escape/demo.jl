ENV["GKSwstype"]="100"
using VisDyn, Plots
include("models.jl")
const out = mkpath(joinpath(@__DIR__,"..","..","results","escape"))

function mandelbrot()
    s = escape_grid(quadratic,-2.15:.004:.85,-1.2:.004:1.2;
                    initial=SVector(0.,0.),steps=160,radius=2.)
    @assert !any(s.nonfinite)
    values = log10.(Float64.(s.step))
    values[s.survived] .= NaN
    a = plotInit(title="Mandelbrot   •   160 iterations",aspect_ratio=:equal)
    heatmap!(a,s.grid...,values';color=VisDyn.palette_vis(),colorbar=false,
             xlabel="Re(c)",ylabel="Im(c)")
    b = plotInit(title="Survivor boundaries",aspect_ratio=:equal,
                 xlabel="Re(c)",ylabel="Im(c)",legend=:bottomleft)
    for (k,c) in zip((5,15,160),("#a76de8","#ff674f","#fff0b3"))
        plot_isocontour!(b,escape_boundary(s;k);color=c,label="k = $k",opacity=.95,linewidth=1.1)
    end
    savefig(plot(a,b;layout=(1,2),size=(1260,550),background_color=:black),
            joinpath(out,"mandelbrot.png"))
end

function flow()
    r = -1.6:.05:1.6
    s = escape_grid(rotating_flow,r,r,r;dt=.025,steps=120,radius=1.5)
    @assert !any(s.nonfinite)
    m = escape_boundary(s)
    write_obj(joinpath(out,"survivors.obj"),m)
    a = mesh_plot(m;title="Survivors at t = 3",opacity=.85)
    b = plotInit(title="Slice at z = 0",aspect_ratio=:equal,xlabel="x",ylabel="y",
                 legend=:bottomright)
    slice = (;grid=(r,r),steps=s.steps,step=s.step[:,:,33])
    for (k,c) in zip((0,10,120),("#a76de8","#ff674f","#fff0b3"))
        plot_isocontour!(b,escape_boundary(slice;k);color=c,opacity=1.,label="t = $(k*s.dt)")
    end
    savefig(plot(a,b;layout=(1,2),size=(1220,560),background_color=:black),
            joinpath(out,"flow.png"))
end

function neural()
    states = zeros(32,512)
    times = 0:.02:4
    p = plotInit(title="32-state neural SDE",xlabel="time",ylabel="fraction inside until time t",
                 legend=:bottomleft,ylims=(-.03,1.03))
    open(joinpath(out,"neural_survival.csv"),"w") do io
        println(io,"noise,time,survivors,paths")
        for (σ,color) in zip((.08,.16,.24),("#a76de8","#ff674f","#fff0b3"))
            s = escape_times(neural_drift,states;steps=200,radius=2.,dt=.02,
                             diffusion=(u,t)->σ,seed=42)
            @assert !any(s.nonfinite)
            counts = [count(>(k),s.step) for k in 0:200]
            for (t,n) in zip(times,counts)
                println(io,join((σ,t,n,length(s.step)),','))
            end
            plot!(p,times,counts./length(s.step);label="σ = $σ",color,linewidth=2.5)
        end
    end
    savefig(p,joinpath(out,"neural_survival.png"))
end

mandelbrot()
flow()
neural()
