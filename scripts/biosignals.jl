ENV["GKSwstype"] = "100"
using VisDyn, Plots

function bioanimation(base,t,U,title,unit,labels,signal,axes)
    i,j = axes
    # Keep both axes and color scales fixed while the two traces grow together.
    function limits(k)
        lo,hi = extrema(U[k,:])
        pad = .07*(hi-lo)
        (lo-pad,hi+pad)
    end
    mktempdir() do dir
        anim = Animation(dir)
        for k in round.(Int,range(2,length(t);length=40))
            a = plotInit(;title,xlims=extrema(t),ylims=limits(signal),titlefontsize=12)
            plotTrajectory!(a,U[signal,1:k];t=t[1:k],xlab=unit,ylab=labels[signal],
                colorby=U[signal,1:k],clims=extrema(U[signal,:]),colorbar=false,linewidth=2)
            b = plotInit(;title="Phase portrait",xlims=limits(i),ylims=limits(j),titlefontsize=12)
            plotTrajectory!(b,U[i,1:k],U[j,1:k];t=t[1:k],xlab=labels[i],ylab=labels[j],
                clims=extrema(t),colorbar=false,linewidth=2)
            scatter!(a,[t[k]],[U[signal,k]];ms=3,color=:white,markerstrokewidth=0)
            scatter!(b,[U[i,k]],[U[j,k]];ms=3,color=:white,markerstrokewidth=0)
            frame(anim,plot(a,b;layout=(1,2),size=(860,365),background_color=:black))
        end
        gif(anim,base*".gif";fps=10,show_msg=false)
    end
end

# Each row selects the signal component and a two-coordinate phase projection.
function bioexample(f,u0,T,dt,title,unit,labels,signal,axes)
    t,U = simulate(f,u0,(0,T);dt)
    base = joinpath(mkpath(joinpath(@__DIR__,"..","results")),string(f))
    "--animate" in ARGS && return bioanimation(base,t,U,title,unit,labels,signal,axes)
    i,j = axes
    a = plotInit(;title)
    plotTrajectory!(a,U[signal,:];t,xlab=unit,ylab=labels[signal],
                    colorby=U[signal,:],colorbar=false,linewidth=2)
    b = plotInit(title="Phase portrait")
    plotTrajectory!(b,U[i,:],U[j,:];t,xlab=labels[i],ylab=labels[j],
                    colorbar_title=unit,linewidth=1.6)
    p = plot(a,b;layout=(1,2),size=(1170,475),background_color=:black)
    savefig(p,base*".png")
    open(base*".csv","w") do io
        println(io,join(("time ($unit)",labels...),','))
        for k in eachindex(t)
            println(io,join((t[k],U[:,k]...),','))
        end
    end
end

bioexample(fitzhugh_nagumo,[-1.,0.],180,.05,"FitzHugh–Nagumo","model time",
           ("voltage","recovery"),1,(1,2))
bioexample(hodgkin_huxley,[-65.,.053,.596,.318],100,.01,"Hodgkin–Huxley spikes","ms",
           ("voltage (mV)","m","h","n"),1,(1,4))
bioexample(wilson_cowan,[.2,.1],600,.1,"Wilson–Cowan populations","ms",
           ("excitation","inhibition"),1,(1,2))
bioexample(ecg_oscillator,[0.,-1.,0.],5,.001,"Synthetic ECG","seconds",
           ("phase x","phase y","signal (a.u.)"),3,(2,3))
bioexample(rhythmic_joint,[.05,0.],9,.002,"Rhythmic joint motion","seconds",
           ("angle (rad)","velocity (rad/s)"),1,(1,2))
bioexample(bistable_motion,[.1,0.],200,.02,"Driven bistable motion","model time",
           ("displacement","velocity"),1,(1,2))
