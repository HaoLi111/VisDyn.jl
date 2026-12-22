using LinearAlgebra: Diagonal, tr, lyap, diag, norm
using Random: Xoshiro

# Cell centers of n cells filling [a,b], and running integrals on a fine uniform grid.
cell_centers(a,b,n) = (h=(b-a)/n; range(a+h/2,b-h/2,length=n))
running_integral(y,x) = [0;cumsum((y[1:end-1]+y[2:end])/2)]*step(x)

@testset "Diffusion generator" begin
    b(u) = (sin(u[2])-u[1],u[1]*u[2]+1)
    D(u) = (1+u[1]^2/4,.6+.1*u[1]+.2*u[2]^2)
    function applied(n)
        chain = diffusion_generator(b,D,range(-1,1,length=n),range(-.5,2,length=2n-1))
        X = chain.states
        # Ito's formula gives the generator b⋅∇f + ΣₖDₖ∂ₖ²f with D undifferentiated.
        mismatch(f,Lf) = maximum(abs,(reshape(chain.Q*vec(f.(X)),size(X))-Lf.(X))[2:end-1,2:end-1])
        chain,[mismatch(u->u[1],u->b(u)[1]),mismatch(u->u[2],u->b(u)[2]),
               mismatch(u->u[1]^2*u[2],u->2u[1]*u[2]*b(u)[1]+u[1]^2*b(u)[2]+2u[2]*D(u)[1])]
    end
    g,coarse = applied(21)
    fine = last(applied(41))
    @test size(g.states)==(21,41) && size(g.Q)==(861,861) && g.cell ≈ .1*.0625
    @test g.states[3,7] ≈ [-.8,-.125]
    @test all(>=(0),g.Q-Diagonal(diag(g.Q)))
    @test maximum(abs,sum(g.Q;dims=2)) < 1e-10
    @test maximum(fine) < .006
    @test all(3.5 .< coarse./fine .< 4.5)
    # Rates of a single edge with constant coefficients, w = b*h/D = 1.
    two = diffusion_generator(u->2.,1.,0:.5:.5).Q
    @test two ≈ [-4/(1-exp(-1)) 4/(1-exp(-1)); 4/(exp(1)-1) -4/(exp(1)-1)]
    @test diffusion_generator(x->0.,3,0:1).Q == [-3 3; 3 -3]
    @test diffusion_generator(u->-u,(1.,2.),0:3,0:4).Q ==
        diffusion_generator(u->-u,u->[1,2],0:3,0:4).Q
    @test_throws ArgumentError diffusion_generator(b,D)
    @test_throws ArgumentError diffusion_generator(b,D,0:1,0:1,0:1)
    @test_throws ArgumentError diffusion_generator(x->-x,1.,[0.,1.])
    @test_throws ArgumentError diffusion_generator(x->-x,1.,1:-1:0)
    @test_throws DimensionMismatch diffusion_generator(x->-x[1],1.,0:1,0:1)
    @test_throws DimensionMismatch diffusion_generator(u->-u,(1.,),0:1,0:1)
    @test_throws DomainError diffusion_generator(x->-x,0.,0:1)
    @test_throws DomainError diffusion_generator(x->NaN,1.,0:1)
end

@testset "Stationary density" begin
    gibbs(g,U,D) = (e=exp.(-U.(g.states)./D); e./(sum(e)*g.cell))
    for (U,b,D) in ((x->x^2/2,x->-x,.7),(x->x^4/4-x^2/2-.1x,x->x-x^3+.1,.08))
        g = diffusion_generator(b,D,cell_centers(-3.,3.5,130))
        p = stationary_density(g)
        @test sum(p)*g.cell ≈ 1
        @test p ≈ gibbs(g,U,D) rtol=1e-10
        # Relative accuracy also holds in tails that −log p displays.
        @test all(isapprox.(p,gibbs(g,U,D);rtol=1e-8))
    end
    # A coupled quartic potential keeps detailed balance on a grid with unequal steps.
    U(u) = u[1]^4/4+u[2]^2/2+u[1]^2*u[2]^2/2-u[1]*u[2]/2
    force(u) = (-u[1]^3-u[1]*u[2]^2+u[2]/2,-u[2]-u[1]^2*u[2]+u[1]/2)
    g = diffusion_generator(force,.4,cell_centers(-2.5,2.5,30),cell_centers(-3.,3.,47))
    p = stationary_density(g)
    @test size(p) == (30,47)
    @test p ≈ gibbs(g,U,.4) rtol=1e-10
    @test abs(entropy_production(g,p).total) < 1e-18
    @test all(J->all(iszero,J),probability_current(g,p))
    # A wide box, where the density underflows to zero, changes none of this.
    wide = diffusion_generator(x->-x,.01,-5:.02:5)
    q = stationary_density(wide)
    @test first(q)==0 && maximum(q) ≈ 1/sqrt(.02π)
    @test abs(entropy_production(wide,q).total) < 1e-18
    @test_throws ErrorException stationary_density(diffusion_generator(x->x-x^3,.005,-2:.01:2))
    # Near the limit of resolution the weights of the wells are right or refused.
    function weight_error(D,n)
        chain = diffusion_generator(x->x-x^3+.003,D,cell_centers(-2,2,n))
        exact = gibbs(chain,x->x^4/4-x^2/2-.003x,D)
        try sum(abs,stationary_density(chain)-exact)*chain.cell catch; missing end
    end
    errors = [weight_error(D,n) for D in .0075:.0001:.014,n in (100,600)]
    @test any(ismissing,errors) && count(!ismissing,errors) > 40
    @test maximum(skipmissing(errors)) < 1e-3
end

@testset "Ito multiplicative noise" begin
    # dX = (1-X)dt + sqrt(X/2)dW has a Gamma density with shape and rate 4.
    gamma(x) = 4^4*x^3*exp(-4x)/6
    # dY = -Y dt + sqrt(1+Y²)dW has density proportional to (1+y²)^(-2).
    student(y) = 2/(π*(1+y^2)^2)
    function mismatch(n)
        chain = diffusion_generator(x->1-x,x->x/4,cell_centers(0,8,n))
        maximum(abs,stationary_density(chain)-gamma.(chain.states))
    end
    @test mismatch(200) < 1e-3
    # The largest error sits in the first cells, where D vanishes and p grows as x³.
    @test mismatch(100)/mismatch(200) > 6
    x,y = cell_centers(0,6,90),cell_centers(-40,40,800)
    g = diffusion_generator(u->(1-u[1],-u[2]),u->(u[1]/4,(1+u[2]^2)/2),x,y)
    p = stationary_density(g)
    @test maximum(abs,p-gamma.(x)*student.(y)') < 4e-3
    @test all(J->all(iszero,J),probability_current(g,p))
end

@testset "Committor and mean passage" begin
    U(x) = x^4/4-x^2/2+.1x
    b(x) = x-x^3-.1
    D = .15
    fine = range(-1,1,length=20001)
    scale = running_integral(exp.(U.(fine)./D),fine)
    function mismatch(n)
        chain = diffusion_generator(b,D,range(-2,2,length=n))
        q,τ = committor(chain,<=(-1),>=(1)),mean_passage(chain,>=(1))
        # The reflecting wall sits half a cell below the first center, so z[401] is that center.
        h = step(only(chain.grid))/2
        z = range(-2-h,1,length=1+400round(Int,3/h+1))
        inner = running_integral(exp.(-U.(z)./D),z)
        outer = running_integral(exp.(U.(z)./D).*inner./D,z)
        x = chain.states
        inside = findall(x->-1<=x<=1,x)
        exact = [scale[round(Int,(a+1)*10000)+1]/last(scale) for a in x[inside]]
        (;x,q,τ,committor=maximum(abs,q[inside]-exact),time=abs(τ[1]/(last(outer)-outer[401])-1))
    end
    a,c = mismatch(101),mismatch(201)
    @test a.committor < 1e-3 && a.time < 1e-2
    @test 3.7 < a.committor/c.committor < 4.3
    @test 3.7 < a.time/c.time < 4.3
    @test all(iszero,a.q[a.x .<= -1]) && all(==(1),a.q[a.x .>= 1])
    @test issorted(a.q) && all(iszero,a.τ[a.x .>= 1])
    # Unbiased motion on an interval gives a linear committor and a parabola.
    free = diffusion_generator(x->0.,2.,0:.1:1)
    @test committor(free,<=(0),>=(1)) ≈ 0:.1:1
    @test mean_passage(free,x->x<=0 || x>=1) ≈ [x*(1-x)/4 for x in 0:.1:1]
    @test mean_passage(free,x->true) == zeros(11)
    @test committor(free,<(.45),>(.45)) == (0:.1:1 .> .45)
    # A wait longer than the solve resolves is refused. Without the check it came out negative.
    @test_throws ErrorException mean_passage(diffusion_generator(x->x-x^3,.006,-2:.01:2),>=(1))
    @test_throws ArgumentError committor(free,<=(.5),>=(.5))
    @test_throws ArgumentError committor(free,<(0),>=(1))
    @test_throws ArgumentError mean_passage(free,>(2))
end

@testset "Circulation and entropy production" begin
    # For dX = M X dt + sqrt(2D)dW the covariance S solves MS + SM' + 2D = 0, the current is
    # p(M + D/S)x and the entropy production is tr(inv(D) V S V') with V = M + D/S.
    function mismatch(M,d,n)
        S = lyap(M,2Matrix(Diagonal(d)))
        V = M+Diagonal(d)/S
        σ = sqrt.(diag(S))
        g = diffusion_generator(u->M*u,Tuple(d),cell_centers(-6σ[1],6σ[1],n),
                                cell_centers(-6σ[2],6σ[2],3n÷2))
        p = stationary_density(g)
        exact = [exp(-u'*(S\u)/2)/(2π*sqrt(S[1,1]*S[2,2]-S[1,2]^2)) for u in g.states]
        J = probability_current(g,p)
        current = [[(V*u)[k] for u in g.states].*exact for k in 1:2]
        e = entropy_production(g,p)
        rate = tr(Diagonal(d)\V*S*V')
        @test sum(e.density)*g.cell ≈ e.total
        (;density=norm(p-exact)/norm(exact),current=norm(J .- current)/norm(current),
          entropy=abs(e.total/rate-1),rate,g,p,J)
    end
    for (M,d) in (([-1. -1.5; 1.5 -1.],[.5,.5]),([-1. .4; -2. -.7],[.3,.8]))
        a,b = mismatch(M,d,40),mismatch(M,d,80)
        @test b.density < .02 && b.current < .02 && b.entropy < .02
        @test all(3.4 < a[k]/b[k] < 4.6 for k in (:density,:current,:entropy))
    end
    # Rotation at rate ω turns counterclockwise and produces 2ω² at any noise level.
    for (ω,D) in ((1.5,.5),(-.8,.2))
        r = mismatch([-1. -ω; ω -1.],[D,D],80)
        @test r.rate ≈ 2ω^2
        turning = sum(u[1]*r.J[2][i]-u[2]*r.J[1][i] for (i,u) in pairs(r.g.states))*r.g.cell
        @test turning ≈ 2D*ω rtol=.02
        # Stationary flow through any vertical line cancels.
        @test maximum(abs,sum(r.J[1];dims=2)) < 1e-10
        @test_throws ArgumentError probability_current(r.g,permutedims(r.p))
        @test_throws ArgumentError probability_current(r.g,-r.p)
        @test entropy_production(r.g,r.p.*(r.p .> 1e-3)).total == Inf
    end
    # Rates that underflow in an empty corner do not count as one-way traffic.
    vanderpol(u) = (u[2],2*(1-u[1]^2)*u[2]-u[1])
    x,y = cell_centers(-3.5,3.5,150),cell_centers(-6,6,180)
    full,inner = map(((x,y),(x[16:135],y[19:162]))) do box
        chain = diffusion_generator(vanderpol,.01,box...)
        entropy_production(chain,stationary_density(chain)).total
    end
    @test full ≈ inner rtol=.02
end

@testset "Transition paths" begin
    # In 1D the reactive current between the sets is constant, 1/∫dx/(Dp).
    D = .15
    U(x) = x^4/4-x^2/2+.1x
    g = diffusion_generator(x->x-x^3-.1,D,range(-2.2,2.2,length=221))
    p = stationary_density(g)
    r = reactive_current(g,p,<=(-1),>=(1))
    z = range(-2.21,2.21,length=20001)
    s = range(-1,1,length=20001)
    exact = D/(last(running_integral(exp.(-U.(z)./D),z))*last(running_integral(exp.(U.(s)./D),s)))
    @test r.rate ≈ exact rtol=2e-3
    @test all(≈(r.rate),only(r.current)[abs.(g.states) .< .99])
    @test r.backward ≈ 1 .- r.forward
    # The current stays constant through a deep well between the sets, where the net flow is
    # below 1e-10 of the traffic. A deeper well hides the committor in roundoff.
    b(x) = -2.4x+2x^3-.4x^5
    deep = diffusion_generator(b,.05,cell_centers(-2.6,2.6,400))
    r = reactive_current(deep,stationary_density(deep),<=(-2.1),>=(2.1))
    @test r.rate > 0 && all(isapprox.(only(r.current)[abs.(deep.states) .< 2],r.rate;rtol=2e-3))
    deeper = diffusion_generator(b,.035,cell_centers(-2.6,2.6,400))
    @test_throws ErrorException committor(deeper,<=(-2.1),>=(2.1))
end

@testset "Nonreversible transition paths" begin
    # Adding a flow along the level sets of U = x⁴/4 − x²/2 + y²/2 keeps the density exp(−U/D).
    # Reversing time only turns that flow around, so the backward committor belongs to −ω.
    drift(ω) = u->(u[1]-u[1]^3-ω*u[2],ω*(u[1]^3-u[1])-u[2])
    A(u) = u[1] < -.95
    B(u) = u[1] > .75
    function compare(n)
        x,y = cell_centers(-2,2,n),cell_centers(-2.4,2.4,5n÷4)
        g,mirror = (diffusion_generator(drift(ω),.25,x,y) for ω in (1.2,-1.2))
        p = stationary_density(g)
        r = reactive_current(g,p,A,B)
        opposite = committor(mirror,A,B)
        weighted(e) = sqrt(sum(p.*e.^2)*g.cell)
        (;g,p,r,reversed=weighted(r.backward+opposite .- 1),
          naive=weighted(r.backward+r.forward .- 1))
    end
    a,b = compare(40),compare(80)
    @test b.reversed < 1e-4 && b.naive > .1
    @test a.reversed/b.reversed > 3.4
    # Every vertical section between the sets carries the full rate from A to B.
    between = findall(x->-.9<x<.7,b.g.grid[1])
    @test all(≈(b.r.rate),vec(sum(b.r.current[1];dims=2))[between].*step(b.g.grid[2]))
    @test b.r.rate > 0
    # Swapping the sets counts the returns, equally frequent in the stationary state.
    @test reactive_current(b.g,b.p,B,A).rate ≈ b.r.rate
    # The same backward committor from an explicitly reversed dense generator.
    q = vec(a.p)
    R = transpose(q.*Matrix(a.g.Q))./q
    @test maximum(abs,sum(R;dims=2)) < 1e-8
    @test committor((;Q=R,a.g.states),B,A) ≈ a.r.backward rtol=1e-8
end

@testset "Kramers-Moyal coefficients" begin
    # Uneven steps of a straight line have exact drift and no diffusion.
    t = [0.,.1,.3,.6,1.,1.5]
    line = permutedims(hcat(2 .* t,-1 .- t))
    e = drift_diffusion(t,line,[0.,1.,2.5,4.],[-3.,0.];min_count=2)
    @test e.counts == reshape([3,2,0],3,1)
    @test collect(skipmissing(e.drift[1])) ≈ [2.,2.]
    @test collect(skipmissing(e.drift[2])) ≈ [-1.,-1.]
    @test maximum(abs,skipmissing(e.D[1])) < 1e-14 && ismissing(e.D[2][3,1])
    @test e.grid == ([.5,1.75,3.25],[-1.5])
    # Moments by hand: steps 1, 3 over Δt = 1, 1 give drift 2 and D = (1+1)/2.
    hand = drift_diffusion([0,1,2],[0. 1. 4.],[-1.,2.];min_count=2)
    @test only(hand.drift[1]) ≈ 2 && only(hand.D[1]) ≈ 1
    # The jump between two constant paths is not a step of either.
    still = [fill(.5,1,4),fill(5.5,1,3)]
    rest = drift_diffusion([0:3,0:2],still,0:6;min_count=2)
    @test rest.counts == [3,0,0,0,0,2]
    @test only(rest.drift)[1] == only(rest.drift)[6] == 0
    @test all(ismissing,only(rest.D)[2:5])
    @test drift_diffusion(0:1,[[0. 1.],[0. 1.]],0:1;min_count=2).counts == [2]
    # Exact transitions of an Ornstein-Uhlenbeck process give the finite-step values
    # drift = -x(1-exp(-dt))/dt and D(1-exp(-2dt))/(2dt), up to sampling error.
    rng = Xoshiro(17)
    dt,n,rates,D = .05,40000,[1.,2.],[.5,.2]
    decay = exp.(-dt.*rates)
    width = sqrt.(D./rates.*(1 .- decay.^2))
    paths = map(1:4) do _
        X = zeros(2,n)
        X[:,1] = sqrt.(D./rates).*randn(rng,2)
        for i in 1:n-1
            X[:,i+1] = decay.*X[:,i]+width.*randn(rng,2)
        end
        X
    end
    s = (0:n-1)*dt
    est = drift_diffusion(s,paths,-1.25:.25:1.25,-.5:.2:.5;min_count=200)
    @test size(est.counts)==(10,5) && all(>=(200),est.counts)
    for k in 1:2
        x = [(a,b)[k] for a in est.grid[1],b in est.grid[2]]
        spread = D[k]*(1-exp(-2dt*rates[k]))/(2dt*rates[k])
        z = (est.drift[k]+x.*(1-exp(-rates[k]*dt))/dt)./sqrt.(2spread./(est.counts.*dt))
        @test maximum(abs,z) < 4.5 && .6 < sqrt(sum(abs2,z)/length(z)) < 1.4
        z = (est.D[k]./spread .- 1)./sqrt.(2 ./est.counts)
        @test maximum(abs,z) < 4.5 && .6 < sqrt(sum(abs2,z)/length(z)) < 1.4
    end
    one = drift_diffusion(s,paths[1][1:1,:],-1.25:.25:1.25)
    @test sum(one.counts) < n-1
    @test_throws ArgumentError drift_diffusion(s,paths,-1:1)
    @test_throws ArgumentError drift_diffusion(s,paths,1:-1:-1,-1:1)
    @test_throws ArgumentError drift_diffusion(s,paths,-1:1,-1:1;min_count=1)
    @test_throws ArgumentError drift_diffusion(s[1:9],paths,-1:1,-1:1)
    @test_throws ArgumentError drift_diffusion([0,0,1],[0. 1. 2.],0:2)
    @test_throws ArgumentError drift_diffusion([0,1],[0. NaN],0:2)
end

@testset "Landscape" begin
    b(u) = (u[1]-u[1]^3-u[2],-2u[2]+u[1])
    g = diffusion_generator(b,.2,cell_centers(-2,2,36),cell_centers(-2,2,28))
    p = stationary_density(g)
    r = reactive_current(g,p,u->u[1] < -.9,u->u[1] > .9)
    fig = landscape_plot(g,p;current=r.current,q=r.forward,paths=[[-1. 0. 1.; 0. .3 0.]])
    heights = first(s for s in fig.series_list if s[:seriestype]==:heatmap)[:z].surf
    @test size(heights)==(28,36)
    @test minimum(heights)==0 && maximum(heights)<=12
    @test heights[5,9] ≈ min(12,log(maximum(p)/p[9,5]))
    half = last(s for s in fig.series_list if s[:seriestype]==:contour)[:z].surf
    @test half == permutedims(r.forward)
    @test length(repr("image/png",fig)) > 1000
    # Arrows of a counterclockwise flow point up on the right and left on the top.
    chain = diffusion_generator(u->(-u[1]-u[2],u[1]-u[2]),.5,cell_centers(-3,3,40),
                                cell_centers(-4,4,30))
    density = stationary_density(chain)
    flow = landscape_plot(chain,density;current=probability_current(chain,density))
    heads = only(s for s in flow.series_list if !isnothing(s[:arrow]))
    starts = findall(isnan,heads[:x][1:end-2])
    arrows = [(heads[:x][i+1:i+2],heads[:y][i+1:i+2]) for i in starts if !isnan(heads[:x][i+1])]
    @test length(arrows) > 20
    @test all(x[1]*diff(y)[1]-y[1]*diff(x)[1] > 0 for (x,y) in arrows)
    @test landscape_plot(g,p;paths=[-1. 0. 1.; 0. .3 0.],cap=5) !== nothing
    @test landscape_plot(g,p;current=0 .*r.current) !== nothing
    @test_throws ArgumentError landscape_plot(g,p;cap=0)
    @test_throws ArgumentError landscape_plot(g,permutedims(p))
    line = diffusion_generator(x->-x,1.,-3:.1:3)
    @test_throws ArgumentError landscape_plot(line,stationary_density(line))
end
