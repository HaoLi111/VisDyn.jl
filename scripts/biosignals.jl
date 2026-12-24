ENV["GKSwstype"] = "100"
using VisDyn, Plots

# Each row selects the signal component and a two-coordinate phase projection.
function bioexample(f,u0,T,dt,title,unit,labels,signal,axes)
    run = simulate(f,u0,(0,T);dt)
    base = joinpath(mkpath(joinpath(@__DIR__,"..","results")),string(f))
    options = (;title,unit,labels,signal,dims=axes)
    "--animate" in ARGS && return animate_signal_phase(run,base*".gif";options...)
    savefig(signal_phase_plot(run;options...),base*".png")
    t,U = run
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
