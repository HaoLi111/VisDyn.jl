ENV["GKSwstype"]="100"
using LinearAlgebra, Random, Statistics
using OrdinaryDiffEqTsit5: ODEProblem, Tsit5, solve
import ForwardDiff
include("models.jl")
using Plots
const out = mkpath(joinpath(@__DIR__,"..","..","results","fields"))
save(p,name) = savefig(p,joinpath(out,name*".png"))
# Independent runs share the threads, so each uses one for its transforms.
FFTW.set_num_threads(1)
const bare = (;colorbar=false,xlabel="",ylabel="",ticks=false)

# Gray–Scott equation with diffusivities 2e-5 and 1e-5 as in Pearson (1993,
# https://doi.org/10.1126/science.261.5118.189). v feeds on u, so it starves inside a patch and
# survives at the rim. Feed F and removal k alone select the pattern. The Greek classes and
# their example values are listed at https://mrob.com/pub/comp/xmorphia/pearson-classes.html.
feed(F,k) = reaction_diffusion((u,v)->gray_scott(u,v;F,k),2e-5,1e-5)
function drops(n,L,centers)
    x = axis(n,L)
    gap(a,b) = min(abs(a-b),L-abs(a-b))
    v = [min(1.,sum(c->exp(-(gap(a,c[1])^2+gap(b,c[2])^2)/.05^2),centers)) for a in x,b in x]
    join_species(1 .-v./2,v./4)
end

# The grid decides where spots land. On a finer one the steady classes keep their mean
# concentrations and spacings to one percent.
function gray_scott_classes()
    n,L,rng = 128,1.6,Xoshiro(3)
    x,u0 = axis(n,L),drops(n,L,[L.*(rand(rng),rand(rng)) for _ in 1:14])
    classes = ((.026,.061,"λ   spots"),(.058,.063,"κ   folding rims"),(.030,.057,"θ   labyrinth"),
               (.022,.051,"γ   uneasy stripes"),(.042,.059,"δ   holes"),(.046,.0594,"ι   lone holes"),
               (.018,.055,"ε   restless spots"),(.010,.047,"α   broken waves"))
    runs = [Threads.@spawn(evolve(feed(F,k),u0,(L,L);T=5000.,dt=4.,frames=1)) for (F,k,_) in classes]
    panels = map(classes,fetch.(runs)) do (F,k,name),s
        u,v = eachslice(s.U[:,:,:,end];dims=3)
        # Integrating the equations over the plane gives this balance for any steady pattern.
        balance = F*(1-mean(u))/((F+k)*mean(v))
        println("$name   supply over removal $balance")
        @assert maximum(v)-minimum(v)>.1  # A dead uniform state would balance too.
        first(name) in "λθδι" && @assert abs(balance-1)<1e-3
        field_plot(x,x,v;bare...,title="$name\nF = $F, k = $k",titlefontsize=12)
    end
    save(plot(panels...;layout=(2,4),size=(1500,850),background_color=:black),"patterns_gray_scott")
end

function division()
    n,L = 96,1.2
    x = axis(n,L)
    s = evolve(feed(.026,.061),drops(n,L,[(.57,.58),(.63,.61)]),(L,L);T=6000.,dt=4.,frames=50)
    animate_field(s.t,x,x,s.U[:,:,2,:],joinpath(out,"patterns_division.gif");
                  fps=10,bare...,size=(440,470),title="Gray–Scott spots divide")
end

# Schnakenberg kinetics settle to rest when well mixed. Letting v diffuse twenty times faster
# than u makes waves of one band of lengths grow instead, which is Turing's instability.
function turing()
    D,rest = (1.,20.),[1.,.9]
    model = reaction_diffusion(schnakenberg,D...)
    J = ForwardDiff.jacobian(w->collect(schnakenberg(w...)),rest)
    symbol(k) = J-k^2*Diagonal(collect(D))
    d = dispersion(symbol,0:.005:1.2)
    band = extrema(d.k[d.growth[1,:].>0])
    rng = Xoshiro(1)
    start(size...;noise) = join_species((r.+noise.*randn(rng,size...) for r in rest)...)

    # On a line each spectral shell is a single wave, whose energy grows as exp(2λt).
    L,n = 200.,512
    s = evolve(model,start(n;noise=1e-11),L;T=120.,dt=.05,frames=120)
    early,late = (shell_spectrum(s.U[:,1,i].-rest[1];lengths=L) for i in (21,31))
    grows = findall(k->band[1]<k<band[2],early.k)
    k = early.k[grows]
    measured = log.(late.E[grows]./early.E[grows])./2(s.t[31]-s.t[21])
    gap = maximum(abs,measured-dispersion(symbol,k).growth[1,:])
    println("Turing band $band, largest error of $(length(k)) growth rates $gap")
    @assert gap<1e-6

    a = plotInit(title="Reaction alone returns to rest",xlabel="u",ylabel="v",xlims=(0,3),ylims=(0,3))
    fu,fv = ((u,v)->schnakenberg(u,v)[i] for i in 1:2)
    plotVF!(a,fu,fv,.1:.2:3,.1:.2:3;log_speed=true)
    plotNullCline!(a,fu,fv,.02:.02:3,.02:.02:3)
    t,w = simulate((w,t)->collect(schnakenberg(w...)),[2.6,.3],(0.,40.);dt=.01)
    plot!(a,w[1,:],w[2,:];color=:white,lw=2.5)
    b = dispersion_plot(d)
    scatter!(b[1],k,measured;color="#ff705c",ms=5,markerstrokewidth=0)
    plot!(b[1];title="Growth of each wave, PDE as dots")
    wave = s.U[:,1,:].-rest[1]
    c = spacetime_plot(s.t,axis(n,L),wave./maximum(abs,wave;dims=1);colorbar=false,
                       title="u - 1 on a line, each row scaled")

    L,n = 100.,128
    s = evolve(model,start(n,n;noise=.01),(L,L);T=300.,dt=.1,frames=1)
    u = s.U[:,:,1,end]
    spectrum = shell_spectrum(u.-mean(u);lengths=L)
    peak = spectrum.k[argmax(spectrum.E)]
    println("spectral peak of the 2D pattern at k = $peak")
    @assert band[1]<peak<band[2]
    e = field_plot(axis(n,L),axis(n,L),u;bare...,title="u in the plane at t = 300")
    f = shell_plot(spectrum;xlims=(.1,3),ylims=(1e-9,1),title="Its spectrum and the unstable band")
    vspan!(f,collect(band);color="#b47bf1",alpha=.35)
    layout = @layout [a{.34w} b;grid(1,3)]
    save(plot(a,b,c,e,f;layout,size=(1560,980),background_color=:black),"patterns_turing")
end

# One free energy E = ∫ (u²-1)²/4 + γ|∇u|²/2 and two ways downhill. Allen–Cahn u′ = -δE/δu may
# turn one phase into the other. Cahn–Hilliard u′ = ΔδE/δu can only move material around.
function phases()
    γ,L,n = .01,6.,128
    x,k = axis(n,L),2π/L.*fftfreq(n,n)
    smooth = evolve(heat(),randn(Xoshiro(7),n,n),(L,L);T=.004,dt=.004,frames=1).U[:,:,end]
    u0 = .05 .+.25smooth./sqrt(mean(abs2,smooth))
    energy(u) = mean((u.^2 .-1).^2)/4+γ/2*sum((k.^2 .+k'.^2).*abs2.(fft(u)))/n^4
    # Half the waves carry the cubic term without aliasing, so truncation keeps the energy law.
    # The solver treats that term explicitly, which limits Cahn–Hilliard to dt ≈ 0.004.
    names = ("Allen–Cahn","Cahn–Hilliard")
    models = ((reaction_diffusion(bistable,γ),.02),(cahn_hilliard(;γ),.003))
    # A flat wall tanh(x/√2γ) between the phases is an exact state of rest for both.
    wall = tanh.((L/4 .-abs.(x.-L/2))./sqrt(2γ))
    slip = [maximum(abs,evolve(m,wall,L;T=1.,dt,frames=1,keep=1/2).U[:,2]-wall) for (m,dt) in models]
    println("largest change of a flat wall ",names.=>slip)
    @assert maximum(slip)<2e-3
    runs = fetch.([Threads.@spawn(evolve(m,u0,(L,L);T=30.,dt,frames=300,keep=1/2)) for (m,dt) in models])
    traces = [field_trace(s.t,s.U;energy,mean,atol=1e-12) for s in runs]
    drift = [maximum(abs,tr.values.mean.-tr.values.mean[1]) for tr in traces]
    println("largest change of the mean ",names.=>drift)
    @assert all(tr->isempty(tr.increases.energy),traces) && drift[1]>.5 && drift[2]<1e-12
    maps = [field_plot(x,x,s.U[:,:,i];bare...,clims=(-1,1),title="$name   •   t = $(s.t[i])",
                       titlefontsize=12) for (name,s) in zip(names,runs) for i in (6,31,101,301)]
    a = plotInit(title="Free energy per area",xlabel="t",xscale=:log10,legend=:topright)
    b = plotInit(title="Mean of u",xlabel="t",xscale=:log10,ylims=(0,1.05))
    for (tr,color,label) in zip(traces,("#ff705c","#fff1ac"),names)
        plot!(a,tr.t[2:end],tr.values.energy[2:end];color,label,lw=2.5)
        plot!(b,tr.t[2:end],tr.values.mean[2:end];color,lw=2.5)
    end
    save(plot(maps[1:4]...,a,maps[5:8]...,b;layout=(2,5),size=(1750,760),background_color=:black),
         "patterns_phases")
end

# Fisher–KPP equation u′ = u″+u(1-u). Units of time 1/r and length √(D/r) turn the speed 2√(Dr)
# into 2. The front is pulled by its faint tip, and compact data approach that speed from
# below as 2-3/2t+3√π/2t^1.5 (Bramson 1983, Ebert and van Saarloos 2000,
# https://doi.org/10.1016/S0167-2789(00)00068-3). The unstable state ahead amplifies the
# roundoff of a Fourier method by exp(t). Finite differences keep an exact zero there.
function kpp(u0,x,T)
    h = step(x)
    function rhs!(du,u,_,t)
        for i in eachindex(u)
            left,right = u[max(i-1,1)],u[min(i+1,end)]
            du[i] = (left-2u[i]+right)/h^2+fisher(u[i])
        end
    end
    s = solve(ODEProblem(rhs!,u0,(0.,T)),Tsit5();saveat=.5,abstol=1e-8,reltol=1e-8,maxiters=10^7)
    U = stack(s.u)
    front(u) = (i=findlast(>(.5),u); x[i]+h*(u[i]-.5)/(u[i]-u[i+1]))
    (;t=s.t,U,front=front.(eachcol(U)))
end

function pulled_front()
    x = 0:.1:460
    # Ablowitz and Zeppetella (1979) found one travelling wave in closed form.
    wave(x,t) = (1+exp((x-5t/sqrt(6))/sqrt(6)))^-2
    s = kpp(wave.(x.-60,0.),x,30.)
    gap = norm(s.U[:,end]-wave.(x.-60,30.),Inf)
    println("error of the exact wave after 30 time units $gap")
    @assert gap<2e-3

    s = kpp(Float64.(x.<=2),x,200.)
    # Average the speed over ten time units. A lattice carries the marginal front at 2+h²/12.
    t = s.t[11:end-10]
    speed = (s.front[21:end]-s.front[1:end-20])./10 .-step(x)^2/12
    theory = @. 2-3/2t+3sqrt(π)/2t^1.5
    late = t.>=40
    z = 1 ./sqrt.(t[late])
    bramson = ([z.^0 z z.^2]\(t[late].*(2 .-speed[late])))[1]
    println("speed at t = $(t[end]) is $(speed[end]) against $(theory[end]), fitted 3/2 is $bramson")
    @assert abs(speed[end]-theory[end])<1e-3 && abs(bramson-1.5)<.05 && all(speed.<2)

    a = spacetime_plot(s.t[1:121],x[1:5:1401],s.U[1:5:1401,1:121];colorbar=false,
                       title="Front and a line of speed 2")
    plot!(a,2 .+2s.t[1:121],s.t[1:121];color=:white,ls=:dash,lw=1.5)
    # Moving at speed 2 is a shift by ten cells between saved times.
    ξ = -20:.1:10
    cell(q,t) = round(Int,(q+2+2t)/step(x))+1
    U = [cell(q,t)<1 ? NaN : s.U[cell(q,t),j] for q in ξ,(j,t) in enumerate(s.t)]
    b = spacetime_plot(s.t,ξ,U;colorbar=false,title="Seen from the dashed line",xlabel="x - 2 - 2t")
    plot!(b,s.front.-2 .-2s.t,s.t;color=:white,lw=1.5)
    lag(t) = 1.5log(t)+3sqrt(π/t)
    behind = 2 .+(2+step(x)^2/12).*s.t.-s.front
    c = plotInit(title="Distance behind the dashed line",xlabel="t",xscale=:log10,legend=:topleft)
    scatter!(c,s.t[3:end],behind[3:end];color="#ff705c",ms=4,markerstrokewidth=0,label="simulation")
    plot!(c,s.t[60:end],lag.(s.t[60:end]).+behind[end].-lag(s.t[end]);color="#fff1ac",lw=2.5,
          label="3/2 ln t + 3√π/√t + constant")
    save(plot(a,b,c;layout=(1,3),size=(1560,540),background_color=:black),"patterns_front")
end

gray_scott_classes()
division()
turing()
phases()
pulled_front()
