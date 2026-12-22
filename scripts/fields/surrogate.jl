ENV["GKSwstype"] = "100"
using Lux, NeuralOperators, Optimisers, Zygote
using LinearAlgebra, Plots, Printf, Random, Serialization, Statistics
include("models.jl")
const out = mkpath(joinpath(@__DIR__,"..","..","results","fields"))
const cache = mkpath(joinpath(@__DIR__,"..","..","data","surrogate"))  # Delete to train again.
save(p,name) = savefig(p,joinpath(out,name*".png"))
BLAS.set_num_threads(1)
FFTW.set_num_threads(1)  # Threads cost more than they save on 48 points.

# Kuramoto-Sivashinsky u' = -u_xx-u_xxxx-(u²/2)_x on a ring of length 22, a standard small case
# with sustained chaos. Every model is a plain function step(u) that advances time by h, so the
# solver, a linear map and a neural operator all pass through the same tools.
const L,n,h = 22.,48,1.
const x = axis(n,L)
# Exponents from Table 1 of Edson et al. (2019), arXiv:1902.09651. The Lyapunov time is 1/.043.
# Cvitanović et al. (2010) give .048 for the first one.
const λ_published = [.043,.003,.002,-.004,-.008,-.185,-.253,-.296,-.309,-1.965]
relative(a,b) = norm(a-b)/norm(b)
solver(;dt=.05) = stepper(kuramoto_sivashinsky(),zeros(n),L;dt,substeps=round(Int,h/dt))
function attractor(seed,T)
    u = .5randn(Xoshiro(seed),n)
    u = rollout(solver(),u.-mean(u),200;every=200).U[:,end]
    rollout(solver(),u,round(Int,T/h);dt=h).U
end

# Snapshots of the attractor never show how a perturbation decays. A kick moves half of the
# inputs off the attractor, and the solver supplies their true successors.
function training_pairs(U,kick)
    X,Y = U[:,1:end-1],U[:,2:end]
    iszero(kick) && return X,Y
    rng,half = Xoshiro(7),1:2:size(X,2)
    X[:,half] .+= kick.*rand(rng,1,length(half)).*randn(rng,n,length(half))
    X .-= mean(X;dims=1)
    Y[:,half] = stack(solver(),eachcol(X[:,half]))
    X,Y
end

# A Fourier neural operator without coordinate input, so it commutes with grid shifts.
const network = FourierNeuralOperator(gelu;chs=(1,24,24,24,24,48,1),modes=(18,))
function train(X,Y,scale,seed;iterations=6000,batch=16,rate=6e-3)
    rng = Xoshiro(seed)
    inputs,increments = Float32.(X./scale.u),Float32.((Y-X)./scale.d)
    ps,st = Lux.setup(rng,network)
    state = Optimisers.setup(Adam(rate),ps)
    for i in 1:iterations
        j = rand(rng,axes(X,2),batch)
        u,d = reshape(inputs[:,j],n,1,:),reshape(increments[:,j],n,1,:)
        g, = Zygote.gradient(p->mean(abs2,first(network(u,p,st)).-d),ps)
        Optimisers.adjust!(state,rate*(1+cospi(i/iterations))/2)
        state,ps = Optimisers.update!(state,ps,g)
    end
    ps
end
function trained(U,kick;seeds=1:3)
    scale = (;u=std(U),d=std(diff(U;dims=2)))
    files = [joinpath(cache,"fno_kick$(kick)_seed$seed.jls") for seed in seeds]
    if !all(isfile,files)
        X,Y = training_pairs(U,kick)
        @sync for (file,seed) in zip(files,seeds)
            Threads.@spawn serialize(file,train(X,Y,scale,seed))
        end
    end
    map(files) do file
        # Double precision keeps the finite differences in tangent_spectrum accurate.
        ps,st = f64(deserialize(file)),Lux.initialstates(Xoshiro(1),network)
        function step(u)
            d = scale.d.*vec(first(network(reshape(u./scale.u,n,1,1),ps,st)))
            u.+d.-mean(d)  # The equation conserves the mean.
        end
    end
end

# Some networks blow up. Freeze a state that passes twice the amplitude of the attractor and
# mark it NaN in the history. The number of steps before that is `stay`.
function follow(step,u,frames,bound)
    U = rollout(v->maximum(abs,v)<bound ? step(v) : v,u,frames).U
    stay = something(findfirst(v->maximum(abs,v)>=bound,eachcol(U)),frames+2)-2
    U[:,stay+2:end] .= NaN
    U,stay
end
equation(law) = join([@sprintf("%+.3f %s",c,l) for (c,l) in zip(law.coefficients,law.labels) if c!=0]," ")
function score(step,test;blocks=1000,frames=200)
    bound = 2maximum(abs,test)
    one = median(relative(step(test[:,j]),test[:,j+1]) for j in 1:40:size(test,2)-1)
    runs = [field_score(h*(0:frames),first(follow(step,test[:,j],frames,bound)),test[:,j:j+frames])
            for j in 1:190:size(test,2)-frames]
    # In Lyapunov times. A forecast that never fails scores the whole window.
    horizon = λ_published[1].*[coalesce(r.horizon,h*frames) for r in runs]
    U,stay = follow(step,test[:,1],size(test,2)-1,bound)
    seen = 1:stay+1
    climate = field_score(h*(seen.-1),U[:,seen],test[:,seen];cutoff=1e-8).spectrum_error
    # Average the exponents only while the state stays near the attractor.
    λ = tangent_spectrum(step,test[:,1];k=10,blocks=min(blocks,stay-20),warmup=20,interval=h).exponents
    seen = 1:min(stay,400)
    law = equation(distill(h*seen,x,U[:,seen];halfwidth=(12,14)))
    cost = 1e6*minimum(@elapsed(step(test[:,j])) for j in 1:500)
    (;one,horizon,error=vec(median(stack(r.error for r in runs);dims=2)),U,stay,climate,λ,law,cost)
end

function scorecard(scores)
    open(joinpath(out,"surrogate.csv"),"w") do io
        println(io,"model,seed,one_step_error,horizon_lyapunov_times,horizon_min,horizon_max,steps_near_attractor,",
                "spectrum_error_decades,lambda1,lambda6,lambda10,kaplan_yorke,microseconds_per_step,distilled_law")
        for ((name,seed),s) in scores
            # Without enough contracting directions among ten the dimension is unknown.
            dimension = sum(s.λ)<-.01 ? kaplan_yorke(s.λ) : NaN
            numbers = (s.one,median(s.horizon),extrema(s.horizon)...,s.stay,s.climate,s.λ[[1,6,10]]...,dimension,s.cost)
            println(io,join((name,seed,round.(numbers;sigdigits=4)...,s.law),','))
        end
    end
end

shades = [VisDyn.series_color(i,3) for i in 1:3]  # As in a shell_plot of three spectra.
function forecasts(test,kicked,plain)
    t,m = λ_published[1]*h*(0:200),1:201
    wave(A,title;kw...) = spacetime_plot(t,x,A[:,m];title,ylabel="time / Lyapunov time",
        clims=(-3.2,3.2),xlims=(0,last(x)),colorbar=false,titlefontsize=12,kw...)
    a,b = wave(test,"Solver (colors ±3.2)"),wave(kicked.U,"Network trained with kicks")
    c = wave(kicked.U-test,"Difference (dashed: 40% error)";
             color=VisDyn.palette_signed())
    d = wave(plain.U,"Network trained without kicks";grid=false)
    foreach(p->hline!(p,kicked.horizon[1:1];color=:white,ls=:dash),(b,c))
    save(plot(a,b,c,d;layout=(1,4),size=(1500,660),background_color=:black,plot_titlefontsize=14,
        plot_title="Distilled from the network with kicks:   u_t = $(kicked.law)"),"surrogate_forecast")
end

function diagnostics(scores,test)
    pick(name) = [s for ((m,_),s) in scores if m==name]
    kicked,plain = pick("network with kicks"),pick("network without kicks")
    # A curve ends when the first of its forecasts leaves the attractor.
    a = plotInit(title="Median error against solver dt=0.05",xlabel="time / Lyapunov time",
                 ylabel="relative error",yscale=:log10,ylims=(1e-7,5),legend=:bottomright)
    for (name,color,ls) in (("solver dt=0.025",shades[1],:solid),("linear map",VisDyn.LAVENDER,:dot),
            ("network with kicks",shades[2],:solid),("network without kicks",shades[3],:solid),
            ("solver dt=1",VisDyn.LAVENDER,:dash)), (i,s) in enumerate(pick(name))
        plot!(a,λ_published[1]*h*(1:200),s.error[2:end];color,ls,lw=2,label=i==1 ? name : "")
    end
    hline!(a,[.4];color=:white,ls=:dashdot,label="40% error")
    function average(U)
        s = [shell_spectrum(u;lengths=L) for u in eachcol(U)]
        (;s[1].k,E=mean(q.E for q in s))
    end
    b = shell_plot(average.((test[:,1:10:end],kicked[1].U[:,1:10:end],plain[1].U[:,1:plain[1].stay+1]));
        labels=["solver dt=0.05","network with kicks","network without kicks"],title="Time-mean energy",
        ylims=(1e-13,3),xticks=([.3,1,3,6],["0.3","1","3","6"]))
    c = plotInit(title="Lyapunov exponents",xlabel="index",ylabel="growth / time",xticks=1:10,legend=:bottomleft)
    hline!(c,[0.];color=VisDyn.LAVENDER,ls=:dash,label="")
    scatter!(c,1:10,λ_published;color=:white,marker=:hline,ms=16,label="published")
    names = ("solver dt=0.05","network with kicks","network without kicks")
    for (j,name) in enumerate(names), (i,s) in enumerate(pick(name))
        scatter!(c,(1:10).+.2(j-2),s.λ;color=shades[j],ms=5,markerstrokewidth=0,label=i==1 ? name : "")
    end
    save(plot(a,b,c;layout=(1,3),size=(1620,560),background_color=:black),"surrogate_diagnostics")
end

function main()
    U,test = attractor(1,20000.),attractor(2,4000.)  # Separate training and test trajectories.
    # The best linear map on all 30 resolved coordinates, u ← real(ΦΛΦ⁺u).
    d = dmd(U,h;rank=30)
    A = real(d.modes*Diagonal(d.eigenvalues)*pinv(d.modes))
    models = Any[("solver dt=0.05","")=>solver(),("solver dt=0.025","")=>solver(dt=.025),
                 ("solver dt=1","")=>solver(dt=h),("linear map","")=>(u->A*u)]
    for (name,kick) in (("network with kicks",.1),("network without kicks",0.))
        append!(models,[(name,i)=>step for (i,step) in enumerate(trained(U,kick))])
    end
    # Runs that need no network are cheap enough for four times the average.
    scores = first.(models).=>fetch.([Threads.@spawn(score(step,test;blocks=seed=="" ? 4000 : 1000))
                                      for ((_,seed),step) in models])
    s = Dict(scores)
    λ = s[("solver dt=0.05","")].λ
    @assert s[("solver dt=0.025","")].one<1e-6  # The time step has converged.
    @assert maximum(abs,λ-λ_published)<.015 && abs(kaplan_yorke(λ)-5.198)<.15
    # A linear step has exact exponents, the logarithms of its eigenvalue moduli.
    exact = sort(log.(abs.(d.eigenvalues));rev=true)[1:10]
    @assert maximum(abs,s[("linear map","")].λ-exact)<.01
    scorecard(scores)
    forecasts(test,s[("network with kicks",1)],s[("network without kicks",1)])
    diagnostics(scores,test)
end
main()
