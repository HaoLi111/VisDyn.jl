ENV["GKSwstype"]="100"
using VisDyn, Plots, StochasticDiffEq, ForwardDiff, LinearAlgebra, Random, Statistics
using VisDyn: LAVENDER
using StaticArrays: SVector
const out = mkpath(joinpath(@__DIR__,"..","..","results","fields"))
const CORAL,CREAM,VIOLET = "#ff705c","#fff1ac","#b47bf1"
Plots.GR.setarrowsize(.5)  # Plots has no option for the size of arrow heads.
save(p,name) = savefig(p,joinpath(out,name*".png"))
panels(ps...;kwargs...) = plot(ps...;background_color=:black,layout=(1,3),size=(1650,520),kwargs...)
centers(a,b,n) = range(a,b;length=2n+1)[2:2:end]
ball(x,y,r) = u->hypot(u[1]-x,u[2]-y)<r
white(ε) = _->SVector(ε,ε)

# Paths of the Ito equation dX = b(X)dt + sqrt(2D(X))dW. The matrix returned by
# diffusion_generator(b,D,grid...) governs the probabilities of these same paths.
function paths(b,D,u0,T,n;alg=SOSRA(),kwargs...)
    prob = SDEProblem((u,p,t)->b(u),(u,p,t)->sqrt.(2 .*D(u)),u0,(0.,T))
    solve(EnsembleProblem(prob),alg,EnsembleThreads();trajectories=n,seed=1,kwargs...).u
end

# The Müller-Brown surface of theoretical chemistry (doi.org/10.1007/BF00547608).
const HILLS = ((-200.,-1.,0.,-10.,1.,0.),(-100.,-1.,0.,-10.,0.,.5),
               (-170.,-6.5,11.,-6.5,-.5,1.5),(15.,.7,.6,.7,-1.,1.))
muller_brown((x,y)) =
    sum(((A,a,b,c,X,Y),)->A*exp(a*(x-X)^2+b*(x-X)*(y-Y)+c*(y-Y)^2),HILLS)

# dX = -∇U dt + sqrt(2ε)dW is reversible with density exp(-U/ε)/Z. Look for reactive paths
# that cross a middle well, and for passage times nearing the Eyring-Kramers formula as ε falls.
function metastable()
    U = muller_brown
    force(u) = -ForwardDiff.gradient(U,u)
    hessian(u) = Symmetric(ForwardDiff.hessian(U,u))
    critical(u...) = foldl((v,_)->v+hessian(v)\force(v),1:20;init=SVector(u))
    left,right,saddle = critical(-.56,1.44),critical(.62,.03),critical(-.82,.62)
    @assert all(isapprox.(U.((left,right,saddle)),(-146.70,-108.17,-40.66);atol=.01))  # Published.
    # 2π/|λ| sqrt(|det H(saddle)|/det H(x)) exp(ΔU/ε), λ the negative curvature at the saddle.
    kramers(x,ε) = 2π/abs(eigmin(hessian(saddle)))*exp((U(saddle)-U(x))/ε)*
        sqrt(-det(hessian(saddle))/det(hessian(x)))
    near(y) = ball(y...,.1)
    passages(x,y,ε,n;save_everystep=false) = paths(force,white(ε),x,Inf,n;save_everystep,
        callback=DiscreteCallback((u,t,_)->near(y)(u),terminate!))
    noise = [5.5,7,10,15,20,30,40]
    chains = [diffusion_generator(force,ε,-1.7:.025:1.3,-.5:.025:2.2) for ε in noise]
    g = chains[4]
    p,gibbs = stationary_density(g),exp.((U(left).-U.(g.states))./noise[4])
    @assert sum(abs,p-gibbs./(sum(gibbs)*g.cell))*g.cell < 1e-6  # Exact.
    r = reactive_current(g,p,near(right),near(left))
    path = only(passages(right,left,noise[4],1;save_everystep=true))
    a = landscape_plot(g,p;paths=stack(path.u),title="Müller–Brown   •   one passage")
    b = field_plot(g.grid...,sqrt.(hypot.(r.current...));aspect_ratio=:auto,colorbar=false,
                   title="√ reactive current   •   committor levels")
    contour!(b,g.grid...,r.forward';levels=.1:.2:.9,color=LAVENDER,alpha=.6,lw=1)
    c = plotInit(title="Mean passage time / Eyring–Kramers",xlabel="noise ε",ylabel="ratio",
                 xlims=(0,42),ylims=(.8,4),legend=:topleft)
    hline!(c,[1];color=LAVENDER,ls=:dash,label="limit ε → 0")
    for (x,y,color,label) in ((right,left,CREAM,"right to left"),(left,right,VIOLET,"left to right"))
        start = argmin(norm.(g.states.-Ref(x)))
        ratio = [mean_passage(g,near(y))[start]/kramers(x,ε) for (g,ε) in zip(chains,noise)]
        @assert issorted(ratio) && 1<ratio[1]<1.15
        plot!(c,noise,ratio;color,label,lw=2.5)
        for i in 6:7
            τ = [s.t[end] for s in passages(x,y,noise[i],500)]./kramers(x,noise[i])
            error = std(τ)/sqrt(500)
            @assert abs(mean(τ)-ratio[i])<4error
            scatter!(c,[noise[i]],[mean(τ)];yerror=2error,color,markerstrokecolor=color,
                     label=x==left && i==7 ? "500 paths ± 2 s.e." : "")
        end
    end
    save(panels(a,b,c;layout=grid(1,3;widths=(.36,.31,.33))),"noise_passage")
end

# dx = (x-x³-αxy²)dt + sqrt(2D)dW₁, dy = -(1+x²)y dt + sqrt(2D)dW₂. Only α = 1 is a gradient.
# For α > 4 the likeliest weak-noise exit path leaves the axis y = 0 (Maier and Stein 1993,
# doi.org/10.1103/PhysRevLett.71.1783). Look for reactive current splitting around the axis.
maier_stein(α) = ((x,y),)->SVector(x-x^3-α*x*y^2,-(1+x^2)*y)

function nonreversible()
    D,x,y,αs = .03,centers(-1.7,1.7,170),centers(-1.2,1.2,120),1:10
    function study(b)
        g = diffusion_generator(b,D,x,y)
        p = stationary_density(g)
        (;g,p,entropy=entropy_production(g,p).total)
    end
    # Along a path, entropy production is the Stratonovich integral of b⋅dX/D per unit time.
    along(b) = mean(paths(b,white(D),SVector(1.,0.),2000.,16;dt=.005,adaptive=false)) do s
        sum(dot(b((u+v)/2),v-u) for (u,v) in zip(s.u,s.u[2:end]))/(D*s.t[end])
    end
    @assert abs(study(((x,y),)->SVector(-x-2y,2x-y)).entropy-8)<.05  # Exact 2ω², rotation ω = 2.
    systems,dots = study.(maier_stein.(αs)),1:3:10
    entropy,measured = getfield.(systems,:entropy),along.(maier_stein.(αs[dots]))
    @assert entropy[1]<1e-12 && maximum(abs,measured-entropy[dots])<.03  # Zero is exact.
    reactive((;g,p)) = reactive_current(g,p,ball(-1,0,.2),ball(1,0,.2))
    (;g,p) = systems[10]
    a = landscape_plot(g,p;current=probability_current(g,p),arrows=18,
                       title="Maier–Stein, α = 10   •   stationary current")
    b = field_plot(x,y,sqrt.(hypot.(reactive(systems[10]).current...));aspect_ratio=:auto,
                   colorbar=false,title="√ reactive current, α = 10, left to right")
    foreach(p->plot!(p;xlims=(-1.5,1.5),ylims=(-.8,.8)),(a,b))
    c = plotInit(title="Reactive flux across x = −0.5",xlabel="y",ylabel="share per unit y",
                 legend=:topright)
    for (α,color) in ((1,VIOLET),(4,CORAL),(10,CREAM))
        r = reactive(systems[α])
        flux = r.current[1][findfirst(>(-.5),x),:]./r.rate
        @assert sum(flux)*step(y)≈1 && (abs(y[argmax(flux)])>.2)==(α>4)
        plot!(c,y,flux;color,lw=2.5,label="α = $α")
    end
    d = plotInit(title="Entropy production",xlabel="α",ylabel="entropy per unit time",legend=:topleft)
    plot!(d,αs,entropy;color=CREAM,lw=2.5,label="generator")
    scatter!(d,αs[dots],measured;color=CORAL,ms=6,markerstrokewidth=0,label="16 paths")
    save(panels(a,b,c,d;layout=(2,2),size=(1300,980)),"noise_nonreversible")
end

# Two proteins repress each other. Birth and death are both noisy, so D = (birth+death)/2V
# varies (chemical Langevin equation). drift_diffusion must recover both from paths alone.
birth((x,y)) = SVector(3/(1+y^2),3/(1+x^2))
toggle(u) = birth(u)-u
toggle_noise(u;V=20) = (birth(u)+max.(u,0))/2V

function learned()
    # Both estimates carry a bias of order Δt, so four solver steps resolve each sample. Averaging
    # over a bin flattens the drift by another 5% here, and 12% at twice the width.
    X = [stack(s.u) for s in paths(toggle,toggle_noise,SVector(1.,1.),200.,250;alg=SOSRI(),
                                   dt=.005,adaptive=false,saveat=.02)]
    t,edges = range(0,200;length=size(X[1],2)),-.1:.1:4.4
    fine,coarse = map((1,10)) do k
        drift_diffusion(t[1:k:end],[x[:,1:k:end] for x in X],edges,edges;min_count=200)
    end
    known(A) = Float64.(coalesce.(A,NaN))
    u = [SVector(a,b) for a in fine.grid[1],b in fine.grid[2]]
    drift,D = toggle.(u),first.(toggle_noise.(u))
    shown = filter(i->all(k->k%4==2,Tuple(i)) && !ismissing(fine.D[1][i]),CartesianIndices(D))
    function field(D,v,title)
        p = field_plot(fine.grid...,D;clims=(0,.18),aspect_ratio=:auto,title)
        quiver!(p,first.(u[shown]),last.(u[shown]);color=LAVENDER,lw=1.6,
                quiver=(.35first.(v[shown]),.35last.(v[shown])))
    end
    a = field(D,drift,"Toggle switch   •   true drift and D₁")
    b = field(known(fine.D[1]),SVector.(known.(fine.drift)...),"Learned from 250 paths")
    c = plotInit(title="Drift of x in each bin",xlabel="true",ylabel="learned",legend=:topleft)
    d = plotInit(title="D₁ in each bin",xlabel="true",ylabel="learned",legend=:topleft)
    for (e,color,label) in ((coarse,VIOLET,"every 0.2"),(fine,CREAM,"every 0.02"))
        for (p,truth,guess) in ((c,first.(drift),known(e.drift[1])),(d,D,known(e.D[1])))
            k = findall(!isnan,guess)
            scatter!(p,truth[k],guess[k];color,label,ms=2.5,markerstrokewidth=0)
            error = norm(sqrt.(e.counts[k]).*(guess-truth)[k])/norm(sqrt.(e.counts[k]).*truth[k])
            @assert e===coarse || error<(p===c ? .2 : .03)
        end
    end
    foreach(p->plot!(p,identity,xlims(p)...;color=LAVENDER,ls=:dash,label=""),(c,d))
    save(panels(a,b,c,d;layout=(2,2),size=(1300,980)),"noise_learned")
end

# dx = (1/2-x)dt + σx(1-x)dW in the Ito sense (genetic model of Horsthemke and Lefever,
# doi.org/10.1007/3-540-36852-3). The noiseless equilibrium x = 1/2 never changes, yet the
# density has two peaks once σ² > 2. Read in the Stratonovich sense, the threshold is 4.
function noise_induced()
    drift(x) = .5-x
    D(v) = x->v*(x*(1-x))^2/2
    x,variance = centers(0.,1.,400),.2:.1:10
    # Zero current gives p ∝ exp(∫b/D)/D, with maxima where x(1-x) = 1/(2σ²).
    function exact(v)
        p = @. exp((4-1/(x*(1-x)))/v)/(x*(1-x))^2
        p./(sum(p)*step(x))
    end
    P = stack(stationary_density(diffusion_generator(drift,D(v),x)) for v in variance)
    peaks(p) = count(i->p[i]>p[i-1] && p[i]>=p[i+1],2:length(p)-1)
    @assert maximum(abs,P-stack(exact,variance))<1e-4
    @assert all(peaks(p)==1+(v>2) for (p,v) in zip(eachcol(P),variance) if !(v≈2))
    a = field_plot(variance,x,P';clims=(0,4),aspect_ratio=:auto,xlabel="noise variance σ²",
                   ylabel="x",title="Density   •   white marks its maxima")
    fork = [sqrt(max(0,1/4-1/2v)) for v in 2:.01:10]
    plot!(a,[.2,2],[.5,.5];color=:white,lw=2.5)
    plot!(a,2:.01:10,.5 .+[fork -fork];color=:white,lw=2.5)
    b = plotInit(title="Lines exact, dots from 50 paths",xlabel="x",ylabel="density",
                 ylims=(0,4),legend=:top)
    c = plotInit(title="One path at two noise levels",xlabel="t",ylabel="x",ylims=(0,1))
    for (v,color) in ((.5,VIOLET),(2,CORAL),(8,CREAM))
        s = paths(drift,D(v),.5,1000.,50;alg=SOSRI(),saveat=.05)
        z = reduce(vcat,q.u[201:10:end] for q in s)
        h = [40count(a->i-1<=40a<i,z)/length(z) for i in 1:40]
        @assert mean(abs,h-vec(mean(reshape(exact(v),10,:);dims=1)))<.04
        plot!(b,x,exact(v);color,lw=2.5,label="σ² = $v")
        scatter!(b,centers(0,1,40),h;color,ms=3.5,markerstrokewidth=0,label="")
        v==2 || plot!(c,s[1].t[1:801],s[1].u[1:801];color,lw=1.1)
    end
    save(panels(a,b,c),"noise_induced")
end

# Heavy traffic turns two queues in tandem into Z = X+RY on z ≥ 0. X is Brownian with drift θ
# and covariance Γ, and Yᵢ is the least push that keeps queue i nonnegative (Skorokhod map).
# An idle first server starves the second, hence R[2,1] = -1. Entries of Γ add the squared
# coefficients of variation of arrivals, first server and second server.
const R,θ = [1. 0.;-1. 1.],SVector(-1.,-1.)
traffic(arrival,first,second) = [arrival+first -first;-first first+second]

function tandem(Γ;dt=.005,T=300,burn=60,n=4000)
    L = cholesky(Γ).L
    # Random lowest point of a Brownian bridge from 0 to x with variance v. Pushing by it makes
    # each wall exact in distribution. Only steps that reach both walls need a small dt.
    dip(x,v,rng) = (x-sqrt(x^2-2v*log(rand(rng))))/2
    Z = zeros(2,4(T-burn),n)
    Threads.@threads for path in 1:n
        rng,z1,z2 = Xoshiro(path),0.,0.
        for i in 1-4burn:size(Z,2)
            for _ in 1:round(Int,.25/dt)
                w1,w2 = sqrt(dt)*randn(rng),sqrt(dt)*randn(rng)
                x1 = L[1,1]*w1+θ[1]*dt
                y1 = max(0.,-z1-dip(x1,Γ[1,1]*dt,rng))
                x2 = L[2,1]*w1+L[2,2]*w2+θ[2]*dt-y1
                y2 = max(0.,-z2-dip(x2,Γ[2,2]*dt,rng))
                z1,z2 = z1+x1+y1,z2+x2+y2
            end
            i>0 && (Z[:,i,path] .= (z1,z2))
        end
    end
    reshape(Z,2,:)
end

# A positive sum of c*exp(-a*z₁-b*z₂) is stationary iff it balances all tests exp(-s⋅z). One
# term suffices iff 2Γ = RΔ+ΔR' with Δ = diag(Γ), and then (a,b) = -2Δ⁻¹R⁻¹θ (Harrison and
# Williams 1987, doi.org/10.1214/aop/1176992259). The second case breaks this but has angle
# parameter -1, so three terms suffice (Dieker and Moriarty, doi.org/10.1214/ECP.v14-1437).
# Look for the corner, where both queues are short, emptying when the first server varies more.
function queues()
    x,y = centers(0.,3.,60),centers(0.,1.5,50)
    cell = step(x)*step(y)
    c = plotInit(title="Queue 2 while queue 1 is nearly empty",xlabel="queue 2",ylabel="density",
                 legend=:topright)
    # Covariance, terms (c,a,b), and the means and correlation obtained by integrating them.
    cases = ((traffic(1,1,0),((1.,1.,4.),),(1,1/4),0,"Equal variability",VIOLET),
             (traffic(1,3,0),((7.,1/2,5/3),(5.,5/2,5/3),(-12.,5/2,4.)),(2,13/20),-.0647,
              "First server 3× as variable",CREAM))
    maps = map(cases) do (Γ,terms,means,ρ,label,color)
        total(f) = sum(f(t...) for t in terms)
        balance(s) = (s'Γ*s/2-θ's)*total((c,a,b)->c/((a+s[1])*(b+s[2])))-
            dot(R's,diag(Γ)./2 .*(total((c,a,b)->c/(b+s[2])),total((c,a,b)->c/(a+s[1]))))
        @assert all(abs(balance([s,t]))<1e-12 for s in (.3,1.,5.),t in (.2,2.))
        Z = tandem(Γ)
        @assert all(isapprox.(mean(Z;dims=2),means;rtol=.01)) && abs(cor(Z[1,:],Z[2,:])-ρ)<.005
        p = zeros(length(x),length(y))
        for (a,b) in eachcol(Z)
            a<3 && b<1.5 && (p[1+floor(Int,20a),1+floor(Int,b/.03)] += 1/(size(Z,2)*cell))
        end
        q = [total((c,a,b)->c*exp(-a*u-b*v)) for u in x,v in y]./total((c,a,b)->c/(a*b))
        @assert sum(abs,p-q)*cell<.03 && isapprox(p[1,1],q[1,1];rtol=.1)
        given(p) = p[1,:]./(sum(p[1,:])*step(y))
        plot!(c,y,given(q);color,lw=2.5,label)
        scatter!(c,y,given(p);color,ms=3,markerstrokewidth=0,label="")
        fig = field_plot(x,y,p;aspect_ratio=:auto,title="$label   •   dashed exact",
                         xlabel="queue 1",ylabel="queue 2",xlims=(0,3),ylims=(0,1.5))
        contour!(fig,x,y,q';levels=(.1:.2:.9).*maximum(q),color=LAVENDER,lw=1.8,ls=:dash,
                 colorbar_entry=false)
    end
    save(panels(maps...,c),"noise_queues")
end

metastable()
nonreversible()
learned()
noise_induced()
queues()
