ENV["GKSwstype"]="100"
using VisDyn, Plots, ForwardDiff
using SpecialFunctions: erfc
include("models.jl")
const out = mkpath(joinpath(@__DIR__,"..","..","results","fields"))
save(p,name) = savefig(p,joinpath(out,name*".png"))
grid4(ps...) = plot(ps...;layout=(2,2),size=(1180,900),background_color=:black)
shade(i,n) = VisDyn.palette_vis()[.2+.8*(i-1)/(n-1)]
const yellow,coral,violet = "#fff1ac","#ff705c","#b47bf1"
const ∂ = ForwardDiff.derivative

# Solver curves with exact values as dots, one color per time.
function compare(x,U,t,dots,exact)
    p = plotInit(title="Solver lines through exact dots",xlabel="x",ylabel="u",xlims=(0,2π),legend=:topright)
    for (i,(u,e)) in enumerate(zip(eachcol(U),eachcol(exact)))
        plot!(p,x,u;color=shade(i,length(t)),lw=2,label="t = $(t[i])")
        scatter!(p,x[dots],e;color=shade(i,length(t)),ms=3,markerstrokewidth=0,label="")
    end
    p
end

# Heat, u′ = Du_xx on a ring. A Gaussian of variance s² keeps its shape and widens to s²+2Dt.
# Look for ∫u log u falling to its uniform value while the mode of wavenumber k decays at rate Dk².
function diffusion()
    L,n,D = 2π,256,.5
    x = axis(n,L)
    bumps = ((1.,1.3,.10),(.6,2.5,.2),(1.4,4.4,.16))  # mass, center, width
    exact(x,t) = sum(m*exp(-(x-c-L*i)^2/2(s^2+2D*t))/sqrt(2π*(s^2+2D*t)) for (m,c,s) in bumps,i in -3:3)
    t,U = evolve(heat(;D),exact.(x,0.),L;T=2.,dt=.01,frames=200)
    @assert maximum(abs,U.-exact.(x,t'))<1e-12
    trace = field_trace(t,U;mass=u->sum(u)*L/n,H=u->sum(u.*log.(u))*L/n)
    @assert isempty(trace.increases.H) && maximum(abs,trace.drift.mass)<1e-12
    # Short waves are gone by t = 0.4, so nine modes span the later snapshots.
    rates = sort(real.(dmd(U[:,41:10:end],t[11];rank=9).rates);rev=true)[1:8]
    @assert maximum(abs,rates.+D.*(0:7).^2)<1e-3

    a = spacetime_plot(t,x,U;title="Density, color capped at 1.2",clims=(0,1.2))
    pick,dots = [1,3,11,41,201],1:6:n
    b = compare(x,U[:,pick],t[pick],dots,exact.(x[dots],t[pick]'))
    c = plotInit(title="Entropy integral H = ∫u log u",xlabel="t",ylabel="H",legend=:topright)
    plot!(c,t,trace.values.H;color=coral,lw=2.5,label="solution")
    hline!(c,[3log(3/L)];color=VisDyn.LAVENDER,ls=:dash,label="uniform state")
    d = plotInit(title="Growth rate of each mode",xlabel="k",ylabel="rate",legend=:bottomleft)
    line = dispersion(k->-D*k^2,0:.05:7.4)
    plot!(d,line.k,line.growth[1,:];color=violet,lw=2,label="-Dk²")
    scatter!(d,0:7,rates;color=yellow,ms=6,markerstrokewidth=0,label="DMD of the snapshots")
    save(grid4(a,b,c,d),"exact_heat")
end

# Burgers, u′+uu_x = νu_xx on a ring. Cole and Hopf set u = -2νφ_x/φ, where φ′ = νφ_xx.
# Look for energy loss at shocks, which tends to a nonzero limit as ν → 0.
const waves = ((1.,1,0.),(.9,2,1.),(.6,3,2.2))  # amplitude, wavenumber, phase
start(x) = sum(a*sin(k*x+q) for (a,k,q) in waves)
potential(x) = -sum(a/k*cos(k*x+q) for (a,k,q) in waves)
# Heat-kernel average of (x-y)/t. As ν → 0 only the minimizer of G counts.
function cole_hopf(x,t,ν)
    y = x.+(-6:.002:6)
    G = @. potential(y)+(x-y)^2/2t
    low,i = findmin(G)
    ν==0 && return (x-y[i])/t
    w = @. exp((low-G)/2ν)
    sum(@. (x-y)*w)/(t*sum(w))
end

function shocks()
    L,n,νs = 2π,1024,(.015,.04,.1)
    x = axis(n,L)
    runs = [evolve(burgers(;ν),start.(x),L;T=4.,dt=1e-3,frames=160) for ν in νs]
    t,U = runs[1]
    pick,dots = [5,13,29,61,161],1:16:n
    exact = cole_hopf.(x[dots],t[pick]',νs[1])
    miss = maximum(abs,U[dots,pick].-exact)
    @assert miss<1e-5

    a = spacetime_plot(t,x,U;title="Shocks form and merge, ν = $(νs[1])")
    b = compare(x,U[:,pick],t[pick],dots,exact)
    c = plotInit(title="Energy ∫u²/2",xlabel="t",ylabel="fraction of the initial energy",legend=:topright)
    for (run,ν,color) in zip(runs,νs,(yellow,coral,violet))
        E = field_trace(run...;energy=u->sum(abs2,u))
        @assert isempty(E.increases.energy)
        plot!(c,t,1 .+E.drift.energy;color,lw=2.2,label="ν = $ν")
    end
    breaking = -1/minimum(a->∂(start,a),x)
    late = range(breaking,4;length=40)
    left = [sum(abs2,cole_hopf.(x[1:2:n],s,0))/sum(abs2,start.(x[1:2:n])) for s in late]
    plot!(c,[0;late],[1;left];color=:white,ls=:dash,label="limit ν → 0, exact")
    vline!(c,[breaking];color=VisDyn.LAVENDER,ls=:dot,label="first shock at ν → 0")
    save(plot(a,b,c;layout=(1,3),size=(1560,500),bottom_margin=9Plots.mm,background_color=:black),"exact_burgers")
    println("Burgers minus Cole-Hopf ",miss)
end

# Black and Scholes, V_t+σ²S²V_SS/2+rSV_S-rV = 0 with constant r and σ and no dividends.
# With x = log(S/K), τ = σ²(T-t)/2 and V = K exp(αx+βτ)w the kinked payoff diffuses, w_τ = w_xx.
const K,r,σ,T = 50.,.1,.4,5/12
# These two values cancel the w_x and w terms. The discount exp(-r(T-t)) is part of exp(βτ).
const α,β = 1/2-r/σ^2,-(1/2+r/σ^2)^2
Φ(z) = erfc(-z/sqrt(2))/2
function call(S,t;K=K,r=r,σ=σ,T=T)
    s = σ*sqrt(T-t)
    d = (log(S/K)+r*(T-t))/s+s/2
    S*Φ(d)-K*exp(-r*(T-t))*Φ(d-s)
end

function option()
    # Hull, Options, Futures, and Other Derivatives, prints 4.76 for this call.
    @assert round(call(42,0;K=40,r=.1,σ=.2,T=.5);digits=2)==4.76
    # The box is so wide that its periodic edges stay out of sight.
    n,L = 4096,8.
    x = axis(n,L).-L/2
    payoff = @. max(exp((1-α)*x)-exp(-α*x),0)
    τ,w = evolve(heat(),payoff,L;T=σ^2*T/2,dt=1e-4,frames=60)
    near = findall(z->-.8<=z<=.6,x)
    x,w = x[near],w[near,:]
    S,t = K.*exp.(x),T.-2τ./σ^2
    V = @. K*exp(α*x+β*τ')*w
    miss = maximum(abs,V[:,2:end].-call.(S,t[2:end]'))
    @assert miss<1e-3

    function sheet(time,y,z;kwargs...)
        y,z = y[1:8:end],z[1:8:end,:]
        p = plotInit(;camera=(50,26),kwargs...)
        surface!(p,time,y,z;color=VisDyn.palette_vis(),colorbar=false)
        plot!(p,fill(time[1],length(y)),y,z[:,1];color=:white,lw=2.5)
    end
    a = sheet(t,S,V;title="Call price V(S,t), payoff at t = T",xlabel="t",ylabel="S",zlabel="V")
    b = sheet(τ,x,w;title="The same call as heat w(x,τ), payoff at τ = 0",xlabel="τ",ylabel="log(S/K)",zlabel="w")
    save(plot(a,b;layout=(1,2),size=(1240,580),background_color=:black),"exact_call")
    println("Call from the heat solver minus closed form ",miss)
end

# The Greeks are derivatives of the closed form, taken here by automatic differentiation.
# Look for time decay Θ paying for convexity Γ, which both concentrate at the strike.
function greeks()
    delta(S,t) = ∂(s->call(s,t),S)
    gamma(S,t) = ∂(s->delta(s,t),S)
    theta(S,t) = ∂(q->call(S,q),t)
    S,t = range(30.,75.;length=226),range(0.,.97T;length=160)
    V,Δ,Γ,Θ = (f.(S,t') for f in (call,delta,gamma,theta))
    convexity,interest = (@. σ^2*S^2*Γ/2),(@. r*(V-S*Δ))
    balance = maximum(abs,Θ.+convexity.-interest)
    @assert balance<1e-10

    maps = [spacetime_plot(t,S,A;title,xlabel="S") for (A,title) in ((Δ,"Delta V_S"),(Γ,"Gamma V_SS"),(Θ,"Theta V_t"))]
    j = 120
    d = plotInit(title="Balance at t = $(round(t[j];digits=2))",xlabel="S",ylabel="value per year",legend=:topright)
    for (A,color,label) in ((Θ,violet,"Θ"),(convexity,coral,"σ²S²Γ/2"),(interest,yellow,"r(V-SΔ)"))
        plot!(d,S,A[:,j];color,lw=2.4,label)
    end
    scatter!(d,S[1:8:end],(Θ.+convexity)[1:8:end,j];color=:white,ms=3,markerstrokewidth=0,label="Θ+σ²S²Γ/2")
    save(grid4(maps...,d),"exact_greeks")
    println("Theta-gamma balance ",balance)
end

# An American put may be exercised at any time, so P ≥ K-S. This is a numerical solution.
# Look for price and slope both meeting the payoff at the free boundary S_f.
function american_put(years;n=2048,L=8.,steps=36_000,frames=900)
    x = axis(n,L).-L/2
    payoff = @. max(exp(-α*x)-exp((1-α)*x),0)
    # Each step finds the value of waiting, then takes the better of waiting and exercising.
    # Heat must cross a grid cell per step, 2dτ > (L/n)², or the kink in the payoff rings.
    dτ = σ^2*years/2steps
    wait = stepper(heat(),payoff,L;dt=dτ)
    τ,w = rollout(w->max.(exp(β*dτ).*wait(w),payoff),payoff,steps;dt=dτ,every=steps÷frames)
    S,P = K.*exp.(x),K.*exp.(α.*x).*w
    # Just above S_f the equation gives P = K-S+rK((S-S_f)/σS_f)². Solve for S_f two cells away.
    boundary = map(2:frames+1) do i
        j = findlast(j->x[j]<0 && w[j,i]==payoff[j],eachindex(x))+2
        S[j]-σ*S[j]*sqrt((P[j,i]-K+S[j])/(r*K))
    end
    (;S,s=2τ./σ^2,P,boundary=[K;boundary])
end

# Kim (1990, doi.org/10.1093/rfs/3.4.547) proved that the right to exercise early is worth the
# interest rK collected while the price is below S_f. Midpoint rule over the times u ahead.
function premium(S,s,boundary)
    middle(v) = (v[1:end-1].+v[2:end])./2
    u,b = s[end].-middle(s),middle(boundary)
    step(s)*sum(@. r*K*exp(-r*u)*Φ((log(b/S)-(r-σ^2/2)*u)/(σ*sqrt(u))))
end

function early_exercise()
    # Only time to expiry matters, so one long life covers every shorter one.
    (;S,s,P,boundary) = american_put(9T)
    near = findall(q->22<q<80,S)
    S,P = S[near],P[near,:]
    forever = K*2r/(2r+σ^2)  # Exact boundary of the put that never expires.
    @assert last(boundary)>forever

    worth = [S[i]<boundary[j] ? NaN : P[i,j]-max(K-S[i],0) for i in eachindex(S),j in 1:9:length(s)]
    a = spacetime_plot(s[1:9:end],S,worth;title="Value of waiting, black where exercise is best",
                       xlabel="S",ylabel="years to expiry",legend=:topright)
    plot!(a,boundary,s;color=:white,lw=2,label="S_f")
    vline!(a,[forever];color=yellow,ls=:dash,label="S_f without expiry, exact")
    b = plotInit(title="Price meets the payoff",xlabel="S",ylabel="P",xlims=(25,65),ylims=(0,25),legend=:topright)
    c = plotInit(title="Slope meets -1",xlabel="S",ylabel="dP/dS",xlims=(25,65),ylims=(-1.05,.05),legend=:bottomright)
    d = plotInit(title="American minus European, dots from S_f",xlabel="S",ylabel="premium",xlims=(25,65),legend=:topright)
    plot!(b,S,max.(K.-S,0);color=VisDyn.LAVENDER,ls=:dash,label="payoff")
    middle,slope,dots = (S[1:end-1].+S[2:end])./2,diff(P;dims=1)./diff(S),1:12:length(S)
    for (i,color) in ((901,violet),(101,coral),(21,yellow))
        label,edge = "$(round(s[i];digits=2)) years",boundary[i]
        extra = P[:,i].-(call.(S,0;T=s[i]).-S.+K*exp(-r*s[i]))
        exact = premium.(S,Ref(s[1:i]),Ref(boundary[1:i]))
        miss,touch = maximum(abs,extra-exact),slope[findfirst(>(edge),middle),i]
        println("American put, ",label,", premium minus Kim's formula ",miss,", slope at S_f ",touch)
        @assert miss<5e-3 && abs(touch+1)<.01
        plot!(b,S,P[:,i];color,lw=2,label)
        scatter!(b,[edge],[K-edge];color,ms=6,label="")
        plot!(c,middle,slope[:,i];color,lw=2,label)
        scatter!(c,[edge],[-1];color,ms=6,label="")
        plot!(d,S,extra;color,lw=2,label)
        scatter!(d,S[dots],exact[dots];color,ms=3,markerstrokewidth=0,label="")
    end
    save(grid4(a,b,c,d),"american_put")
end

diffusion()
shocks()
option()
greeks()
early_exercise()
