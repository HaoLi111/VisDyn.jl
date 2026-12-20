ENV["GKSwstype"] = "100"
using VisDyn, Plots

const out = mkpath(joinpath(@__DIR__,"..","results"))
save(p,name) = savefig(p,joinpath(out,name*".png"))

function attractor(f,u0,T,dt,title,name)
    t,U = simulate(f,u0,(0,T);dt)
    p = plotInit(;title,camera=(35,25),size=(1050,760))
    plotTrajectory!(p,eachrow(U)...;t,linewidth=1.15)
    save(p,name)
end

function disk_demo()
    fx(x,y) = -y
    fy(x,y) = x
    save(winding_plot(fx,fy),"winding")
    check = disk_check(fx,fy)
    t,U = simulate_disk(fx,fy,[.75,0.],(0,20);dt=.005)
    times = section_returns(t,U,last)
    a = plotInit(title="Rotation in the unit disk",aspect_ratio=:equal,xlabel="x",ylabel="y")
    θ = range(0,2π,length=201)
    plot!(a,cos.(θ),sin.(θ);color="#eee7ff",linestyle=:dash)
    plotValongCycle!(a,fx,fy;scale=.12,map_speed=false)
    first_lap = t .<= 2π
    plotTrajectory!(a,U[1,first_lap],U[2,first_lap];t=t[first_lap],linewidth=3,colorbar=false)
    scatter!(a,[.75],[0.];color=:white)
    b = plotInit(title="Distance from the initial state")
    distance = hypot.(U[1,:] .- .75,U[2,:])
    plotTrajectory!(b,distance;t,xlab="time",ylab="distance",colorbar=false,linewidth=2.5)
    scatter!(b,times,zeros(length(times));color=:white)
    save(plot(a,b;layout=(1,2),size=(1070,510),background_color=:black),"recurrence")
    open(joinpath(out,"returns.txt"),"w") do io
        println(io,"Unit disk rotation   ",check)
        println(io,"Re-entry times (radius 0.01)   ",recurrence_times(t,U))
        println(io,"Upward y=0 crossings   ",section_returns(t,U,last))
        println(io,"Maximum orbit radius   ",maximum(hypot.(eachrow(U)...)))
    end
end

# Synthetic waveforms, arbitrary units. A Gaussian pulse train drives a
# two-element Windkessel. The ECG shares its beat clock.
function signals()
    beat(t) = mod(t+.4,.8)-.4
    pulse(t) = 6exp(-((beat(t)-.14)/.09)^2)
    pressure(u,t) = [(pulse(t)-u[1]/1.4)/1.1]
    t,U = simulate(pressure,[1.65],(0,4);dt=.001)
    waves = ((.15,-.18,.035),(-.2,-.035,.012),(1.,0.,.012),
             (-.32,.035,.014),(.35,.24,.065))
    ecg(t) = sum(a*exp(-.5*((beat(t)-μ)/σ)^2) for (a,μ,σ) in waves)
    eeg(t) = (.6+.35cospi(1.5t))*sinpi(20t)+.23sinpi(12t)+.1cospi(42t)
    panels = map(("Windkessel pressure","Synthetic ECG","Synthetic EEG"),
                 (U[1,:],ecg.(t),eeg.(t))) do title,v
        plotTrajectory!(plotInit(;title),v;t,xlab="seconds",ylab="a.u.",colorby=v)
    end
    save(plot(panels...;layout=(3,1),size=(1050,900),background_color=:black),"signals")
end

function ring_demo()
    n = 64
    states = [[.1cospi(2i/n-φ) for i in 1:n] for φ in (0,.5,1,1.5)]
    runs = ensemble(hopfield_ring(n),states,(0,12);dt=.025)
    panels = map(enumerate(runs)) do (i,run)
        p = plotInit(title="Initial phase   $((i-1)*90)°")
        heatmap!(p,run.t,1:n,tanh.(run.U);color=:magma,clims=(-1,1),
                 xlabel="time",ylabel="neuron",colorbar=true,colorbar_title="rate")
    end
    save(plot(panels...;layout=(2,2),size=(1150,800),background_color=:black),"hopfield")
end

disk_demo()
attractor(lorenz,[1.,1.,1.],40,.005,"Lorenz attractor","lorenz")
attractor(rossler,[5.,0.,0.],180,.01,"Rössler attractor","rossler")
attractor(chua,[.1,0.,0.],150,.01,"Chua circuit","chua")
attractor(hindmarsh_rose,[-1.3,-7.,3.],800,.04,"Hindmarsh–Rose neuron","hindmarsh")
signals()
ring_demo()
