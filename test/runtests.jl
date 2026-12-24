using VisDyn, Test

fx(x,y) = -y
fy(x,y) = x
rotation(u,t) = [-u[2],u[1]]

@testset "Planar index" begin
    @test circularCycle(0;center=(2,3),r=2) == [4,3]
    s = circle_scan(fx,fy)
    @test s.index == 1
    @test length(s.xzeros)==length(s.yzeros)==2
    @test all(p->abs(p[2])<1e-12,s.xzeros)
    @test winding_number(fx,fy;direction=-1) == -1
    @test winding_number((x,y)->x,(x,y)->-y) == -1
    @test winding_number(fx,fy;center=(3,2)) == 0
    @test_throws DomainError circle_scan(fx,fy;center=(1,0))
    @test_throws ArgumentError circularCycle(0;r=0)
end

@testset "Disk and returns" begin
    @test disk_check(fx,fy).tangent
    @test_throws DomainError simulate_disk(fy,fx,[0.,0.],(0,1);dt=.01)
    @test_throws ArgumentError simulate_disk(fx,fy,[2.,0.],(0,1);dt=.01)
    @test_throws DomainError simulate_disk(fx,fy,[1.,0.],(0,4);dt=4.)
    @test simulate_disk(fx,fy,[1.,0.],(0,1);dt=.01).U[1,end] ≈ cos(1.)
    @test !disk_check(fy,fx).inward
    @test disk_check((x,y)->-x,fx).inward
    t,U = simulate(rotation,[1.,0.],(0,14);dt=.01)
    @test maximum(abs.(U[1,:]-cos.(t))) < 2e-9
    @test section_returns(t,U,last) ≈ [2π,4π] atol=1e-7
    @test recurrence_times(t,U;ε=.02) ≈ [2π,4π] atol=.03
    @test isempty(recurrence_times(t,ones(2,length(t))))
    @test ensemble(rotation,[[1.,0.],[0.,1.]],(0,14);dt=.01)[1].U == U
    @test_throws ArgumentError simulate(rotation,[1.,0.],(0,1);dt=0.)
end

include("phase.jl")

@testset "Models and plots" begin
    @test rossler([1.,2.,3.],0.) ≈ [-5.,1.4,-13.9]
    @test rossler([1.,2.,3.],0.;a=.5,b=1.,c=2.) == [-5.,2.,-2.]
    for f in (lorenz,rossler,chua,hindmarsh_rose,hopfield_ring(3))
        @test all(isfinite,simulate(f,ones(3),(0,1);dt=.005).U)
    end
    @test cNormalize(ones(3)) == fill(.5,3)
    @test length(qcMap_def(1:3)) == 3
    p = plotInit()
    @test plotTrace!(p,1:4;t=2:5) === p
    @test_throws DimensionMismatch plotTrajectory!(p,1:3,1:4)
    @test plotVF!(plotInit(),fx,fy,-1:1,-1:1) !== nothing
    @test length(repr("image/png",winding_plot(fx,fy))) > 1000
end

@testset "Parameter sweep" begin
    mktempdir() do dir
        path = joinpath(dir,"planar.gif")
        runs = animate_sweep([1.,2.],path;dims=(1,2)) do r
            simulate(rotation,[r,0.],(0,6);dt=.1)
        end
        @test [s.U[1,1] for s in runs] == [1.,2.]
        @test read(path,3) == codeunits("GIF")
        @test_throws ArgumentError animate_sweep(identity,[],path)
    end
end

@testset "Higher-dimensional diagnostics" begin
    U = [0. 1. 1.; 0. 0. 2.; 0. 0. 0.; 0. .002 3.]
    scan = nullcline_scan((u,t)->u,U;atol=[1.,0.,0.,.003])
    @test scan.equilibria == [1,2]
    @test scan.hits[3,:] == trues(3)
    @test_throws ArgumentError nullcline_scan(lorenz,U;atol=-1.)
    A = [-1. 1. -1. 1.; 0. 0. 0. 0.; 0. 2. 4. 6.]
    s = poincare_map(0:3,A,[1,1,0],0)
    @test s.times ≈ [.5,2.5]
    @test s.states[3,:] ≈ [1.,5.]
    @test s.basis*s.coords .+ s.origin ≈ s.states
    @test s.from == s.coords[:,1:1] && s.to == s.coords[:,2:2]
    @test poincare_map(0:3,A,[1,1,0],0;direction=-1).times == [1.5]
    @test isempty(poincare_map(0:3,A,[1,1,0],10).times)
    @test_throws ArgumentError poincare_map(0:3,A,zeros(3),0)
    line = reshape(range(0,1,length=1001),1,:)
    dims = dimension_estimates(line,[.01,.02,.04,.08])
    @test dims.box ≈ 1 atol=.06
    @test dims.correlation ≈ 1 atol=.06
    @test_throws ArgumentError dimension_estimates(line,[1.,2.,3.])
    rates = [.25,.05,-.2,-1.]
    linear(u,t) = rates .* u
    d = divergence_trace(linear,zeros(4),(0,2);dt=.01,direction=[1.,0.,0.,0.])
    @test d.largest ≈ .25 atol=1e-8
    @test d.distance[end] ≈ 1e-7*exp(.5)
    @test lyapunov_spectrum(linear,zeros(4);steps=20,transient=0.) ≈ rates atol=1e-6
    @test lyapunov_spectrum(linear,zeros(4);steps=20,transient=0.,k=2) ≈ rates[1:2] atol=1e-6
end

@testset "Bioelectric signals and motion" begin
    t,U = simulate(fitzhugh_nagumo,[-1.,0.],(0,180);dt=.05)
    @test length(section_returns(t,U,first)) >= 4
    for V in (-40.,-55.)
        @test all(isfinite,hodgkin_huxley([V,.05,.6,.32],0.))
    end
    t,U = simulate(hodgkin_huxley,[-65.,.053,.596,.318],(0,100);dt=.01)
    @test 6 <= length(section_returns(t,U,first)) <= 8
    @test all(x->0<=x<=1,U[2:4,:])
    t,U = simulate(wilson_cowan,[.2,.1],(0,600);dt=.1)
    @test all(x->0<=x<=1,U)
    @test length(section_returns(t,U,u->u[1]-.5)) >= 4
    t,U = simulate(ecg_oscillator,[0.,-1.,0.],(0,5);dt=.001)
    beats = section_returns(t,U,u->u[3]-.7)
    @test length(beats)==6
    @test all(x->abs(x-60/72)<.001,diff(beats))
    @test maximum(abs.(hypot.(U[1,:],U[2,:]).-1)) < 1e-8
    t,U = simulate(rhythmic_joint,[.05,0.],(0,9);dt=.002)
    @test .65 < maximum(U[1,end÷2:end]) < .75
    t,U = simulate(bistable_motion,[.1,0.],(0,200);dt=.02)
    @test minimum(U[1,:]) < -1 && maximum(U[1,:]) > 1
end

@testset "3D nullcline geometry" begin
    field(u,t) = [u[1]-t, sum(abs2,u)-1, 1.]
    grid = (0:.5:2,-2:1:2,3:.25:5)
    for method in (:cubes,:tetrahedra)
        m = nullcline_mesh(field,grid...;method,t=1.)
        @test m.area ≈ 8
        @test all(p->p[1]≈1,m.vertices)
        @test all(f->allunique(f) && all(i->1<=i<=length(m.vertices),f),m.faces)
        band = nullcline_band(field,grid...;method,t=.75,atol=.01)
        @test band.lower.area ≈ 8 && band.upper.area ≈ 8
        @test all(p->p[1]≈.74,band.lower.vertices)
        @test all(p->p[1]≈.76,band.upper.vertices)
        r = -1.2:.1:1.2
        sphere = nullcline_mesh(field,r,r,r;method,component=2)
        @test sphere.area ≈ 4π rtol=.02
        @test maximum(p->abs(sum(abs2,p)-1),sphere.vertices)<.01
        mktempdir() do dir
            lines = readlines(write_obj(joinpath(dir,"plane.obj"),m))
            @test count(startswith("v "),lines)==length(m.vertices)
            @test count(startswith("f "),lines)==length(m.faces)
        end
    end
    @test isempty(nullcline_mesh(field,grid...;component=3).faces)
    @test_throws ArgumentError nullcline_mesh(field,grid...;component=3,level=1)
    @test_throws ArgumentError nullcline_band(field,grid...;atol=0)
    @test_throws ArgumentError nullcline_mesh(field,grid...;method=:other)
end

@testset "Spectral and geometric dimensions" begin
    @test kaplan_yorke([-3.,1.,0.]) ≈ 2+1/3
    @test kaplan_yorke([-1.,-2.]) == 0
    @test kaplan_yorke([1.,-1.]) == 2
    @test_throws ArgumentError kaplan_yorke([NaN])
    line = reshape(collect(0.:1000.),1,:)
    radii = [8.,16.,32.,64.]
    @test dimension_estimates(line,radii).information ≈ 1 atol=.04
    @test only(local_dimensions(line,radii;anchors=[501])) ≈ 1
    @test ismissing(only(local_dimensions(line,radii;anchors=[501],w=10)))
    rates = [.2,0.,-.5]
    tr = spectrum_trace((u,t)->rates.*u,ones(3),100;interval=.05,substeps=2,warmup=0)
    @test tr.running[:,end] ≈ rates atol=1e-8
    @test tr.U[:,end] ≈ exp.(5rates)
    @test tr.t[end] ≈ 5
    history = dimension_history(tr,[50,100],[.06,.1,.15])
    @test last(history).ky ≈ 2.4
    @test first(history).time ≈ 2.5
    @test isnothing(first(history).slice)
    @test_throws ArgumentError dimension_history(tr,[50,110],radii)
end

@testset "Doubling windows" begin
    t = 2. .^ (1:6)
    fit = convergence_rate(t,2 .+ t.^(-.5))
    @test fit.p ≈ .5
    @test fit.r2 ≈ 1.
    @test ismissing(convergence_rate(t,ones(6)).p)
    @test_throws ArgumentError convergence_rate(1:6,ones(6))
end

@testset "Reusable isocontours" begin
    r = -2:.1:2
    f(u,t) = [u[1]^2-1,u[2]+t]
    a,b = isocontours(f,r,r;levels=[0.,5.])
    @test length(a.paths)==2
    @test all(path->all(p->abs(p[1])≈1,path),a.paths)
    @test isempty(b.paths)
    p = plotInit()
    @test plot_isocontour!(p,a;opacity=.25) === p
    @test_throws ArgumentError plot_isocontour!(p,a;opacity=2.)
    g = isocontours((u,t)->u,r,r,r;component=3,levels=[-.25,.25])
    @test all(m->m.area≈16,g)
    @test all(m->all(v->v[3]≈m.level,m.vertices),g)
    @test plot_isocontour!(plotInit(),first(g)) !== nothing
end

@testset "Finite-horizon escape" begin
    r = escape_times((x,k)->2x,[2.,1.,.5,.25,0.,NaN];radius=1,steps=2)
    @test r.step == [0,1,2,3,3,0]
    @test escape_times((x,k)->x,[typemax(Int)];steps=0,radius=3).step == [0]
    @test r.nonfinite == [false,false,false,false,false,true]
    @test r.survived == [false,false,false,true,true,false]
    @test escape_times((x,k)->0.,[2.,0.];steps=0,radius=1).step == [0,1]
    @test escape_times((x,k)->k==0 ? Inf : x,[1.];radius=2,steps=2).nonfinite[1]
    @test escape_times((x,k)->-x,[1.];radius=1,steps=3).survived[1]
    c = escape_times((z,k,p)->z^2+p,[0.,-2.,1.,2.];initial=0.,radius=2,steps=10)
    @test c.step == [11,11,3,2]
    u = reshape([.5,.1,1.,0.],2,2)
    @test escape_times((u,t)->u,u;dt=.1,radius=1.,steps=15).step == [7,1]
    f(x,t) = -.2x
    g(x,t) = .7
    paths = zeros(12,64)
    a = escape_times(f,paths;steps=20,dt=.05,diffusion=g,seed=22,radius=2,backend=:serial)
    b = escape_times(f,paths;steps=20,dt=.05,diffusion=g,seed=22,radius=2)
    @test a.step == b.step
    @test 0<count(a.survived)<64
    rgrid = -1.5:.1:1.5
    disk = escape_grid((u,k)->u,rgrid,rgrid;steps=3,radius=1.)
    @test size(disk.step)==(31,31)
    @test length(escape_boundary(disk).paths)==1
    ball = escape_grid((u,k)->2u,rgrid,rgrid,rgrid;steps=1,radius=1.)
    @test escape_boundary(ball;k=0).area>escape_boundary(ball).area>0
    @test_throws ArgumentError escape_boundary(disk;k=4)
    @test_throws ArgumentError escape_times(f,paths;steps=-1,radius=1.)
    @test_throws ArgumentError escape_times(f,paths;steps=1,radius=1.,diffusion=g)
    @test_throws ArgumentError escape_times(f,paths;steps=1,radius=1.,backend=:other)
end

import DSP, FFTW
@testset "Fourier, power and energy" begin
    for n in (127,128)
        t = (0:n-1)./64
        x = 3 .+ 2sinpi.(2*7 .* (0:n-1)./n)
        s = signal_spectrum(t,x;segment=32)
        @test s.amplitude[1,1] ≈ 3
        @test s.amplitude[1,8] ≈ 2
        @test s.coefficients[1,:] ≈ FFTW.rfft(x)
        @test sum(s.psd)*s.df ≈ sum(abs2,x)/n
        @test sum(s.energy_density)*s.df ≈ sum(abs2,x)/64
        @test s.welch[1,:] ≈ DSP.power(DSP.welch_pgram(x,32,16;fs=64,window=DSP.hanning))
        @test signal_spectrum(t,x;demean=true).amplitude[1,1] < 1e-12
    end
    t = (0:255)./128
    X = permutedims(hcat(sinpi.(20t),cospi.(40t),(-1.).^(0:255)))
    s = signal_spectrum(t,X;segment=64)
    @test size(s.spectrogram)==(3,33,7)
    @test [s.freq[argmax(y)] for y in eachrow(s.psd)] ≈ [10.,20.,64.]
    @test s.amplitude[3,end] ≈ 1
    @test s.centers[1] ≈ .25
    @test spectrum_plot(s) !== nothing
    @test spectrogram_plot(s;channel=2) !== nothing
    @test_throws ArgumentError signal_spectrum([0.,1.,3.,4.],ones(4))
    @test_throws DimensionMismatch signal_spectrum(t,ones(5))
    @test_throws ArgumentError signal_spectrum(t,X;segment=64,overlap=64)
    @test_throws ArgumentError signal_spectrum(t,fill(NaN,256))
    A = reshape(sin.(1:120),4,5,6)
    f = field_spectrum(A;spacing=(.2,.5,.1))
    @test size(f.psd)==size(A)
    @test sum(f.psd)*f.frequency_cell ≈ sum(abs2,A)/length(A)
    @test sum(f.energy_density)*f.frequency_cell ≈ .01sum(abs2,A)
    @test_throws ArgumentError field_spectrum(A;spacing=(1.,2.))
end

@testset "Regional occupation distributions" begin
    X = [-1. 1.; -1. 1.]
    Y = [-1. 1.; 1. -1.]
    same = occupation_test(X,X;bandwidth=1)
    @test same.statistic == (visit=0.,mmd=0.,ks=0.)
    @test all(ismissing,same.pvalue)
    # Same marginals, opposite dependence. The two joint laws differ.
    opts = (bandwidth=1.,permutations=199,seed=32)
    joint = occupation_test(fill(X,8),fill(Y,8);opts...)
    @test joint.statistic.ks == .5
    @test joint.statistic.mmd ≈ 1-exp(-2)
    @test 0 < joint.pvalue.ks < .05
    @test joint.pvalue.ks == joint.pvalue.mmd
    @test joint.pvalue.visit == 1
    @test occupation_test(fill(X,8),fill(Y,8);opts...).pvalue == joint.pvalue
    r = occupation_test(X,abs.(X);region=u->u[1]>0,opts...)
    @test r.statistic == (visit=.5,mmd=0.,ks=0.)
    missed = occupation_test(fill(X,8),fill(-abs.(X),8);region=u->u[1]>0,opts...)
    @test ismissing(missed.statistic.ks) && ismissing(missed.pvalue.mmd)
    @test missed.pvalue.visit < .05
    for d in (1,3,6)
        s = occupation_test(zeros(d,3),ones(d,3);opts...)
        @test s.statistic.ks == 1
        @test s.statistic.mmd ≈ sqrt(2-2exp(-d/2))
    end
    @test_throws ArgumentError occupation_test(X,Y;bandwidth=0)
    @test_throws DimensionMismatch occupation_test(X,zeros(2,1);opts...)
    @test_throws ArgumentError occupation_test(X,Y.*NaN;opts...)
end

@testset "Increasing occupation windows" begin
    X = zeros(2,4)
    Y = [0. 0. 1. 1.; 0. 0. 1. 1.]
    A,B = fill(X,8),fill(Y,8)
    opts = (bandwidth=1.,permutations=199,seed=13)
    rows = occupation_history(A,B,[2,4];opts...)
    @test first(rows).statistic.ks == 0
    @test last(rows).statistic.ks == .5
    @test last(rows).pvalue == occupation_test(A,B;opts...).pvalue
    @test last(rows).holm.ks ≈ 6*last(rows).pvalue.ks
    @test first(rows).holm.mmd == 1
    @test all(ismissing,only(occupation_history(X,Y,[2];opts...)).holm)
    censored = occupation_history(A,B,[2,4];opts...,region=x->x[1]>0)
    @test ismissing(last(censored).holm.mmd)
    @test last(censored).holm.visit ≈ 6*last(censored).pvalue.visit
    for windows in (Int[], [0], [4,2], [1,1], [5])
        @test_throws ArgumentError occupation_history(A,B,windows;opts...)
    end
end

@testset "Bifurcation scans and Hopf cycles" begin
    ps = [2.8,3.2,3.5]
    starts = [.13,.41]
    s = bifurcation_scan(logistic_map,ps,starts;keep=16)
    @test size(s.samples) == (16,2,3)
    @test s.samples == bifurcation_scan(logistic_map,ps,starts;keep=16,threaded=true).samples
    @test all(x->x≈1-1/2.8,s.samples[:,:,1])
    for (i,k) in enumerate((1,2,4)), j in eachindex(starts)
        @test length(unique(round.(s.samples[:,j,i];digits=8))) == k
    end
    @test bifurcation_scan(+,1:2,[0.];burnin=1,keep=2).samples[:,1,2] == [4.,6.]
    @test_throws ArgumentError bifurcation_scan(logistic_map,ps,starts;keep=0)
    @test_throws DomainError bifurcation_scan((x,r)->Inf,ps,starts)
    @test_throws ArgumentError bifurcation_plot(s)
    @test bifurcation_plot(bifurcation_scan(logistic_map,2.8:.1:3.2,starts)) !== nothing
    rows = feigenbaum_sequence(11)
    @test ismissing(rows[2].ratio)
    @test rows[end].ratio ≈ 4.669201609 atol=1e-4
    for row in rows
        x = .5
        for k in 1:row.period
            x = logistic_map(x,row.parameter)
            k==row.period÷2 && @test abs(x-.5)>1e-6
        end
        @test x ≈ .5 atol=1e-9
    end
    @test hopf([0.,0.],0.;μ=.4) == [0.,0.]
    for μ in (-.5,0.,.5)
        run = simulate((u,t)->hopf(u,t;μ),[1.,0.],(0.,20.);dt=.01)
        radius = hypot(run.U[:,end]...)
        @test radius ≈ (μ==0 ? 1/sqrt(41) : sqrt(max(0.,μ))) atol=5e-5
    end
    @test hopf_plot() !== nothing
    @test_throws ArgumentError hopf_plot([1.,2.])
end

@testset "Lyapunov functions and invariant levels" begin
    V(u) = sum(abs2,u)/2
    damp(u,t) = [u[2],-u[1]-.3u[2]]
    t,U = simulate(damp,[1.,0.],(0.,10.);dt=.02)
    result = lyapunov_trace(damp,V,t,U)
    @test result.rates ≈ -.3 .* U[2,:].^2
    @test result.level == .5
    @test isempty(result.positive) && isempty(result.outside) && isempty(result.increases)
    @test lyapunov_trace(damp,V,t,U;gradient=identity).rates ≈ result.rates
    @test maximum(abs,lyapunov_trace(rotation,V,t,U).rates) < 1e-14
    # An inconsistent saved path can gain energy even with a negative Lie derivative.
    bad = lyapunov_trace((u,t)->-u,V,[0.,1.],[1. 2.])
    @test isempty(bad.positive)
    @test bad.increases == bad.outside == [2]
    @test lyapunov_trace((u,t)->t*u,V,[0.,1.],[1. 2.]).positive == [2]
    @test_throws DimensionMismatch lyapunov_trace((u,t)->[1.],V,t,U)
    @test_throws ArgumentError lyapunov_trace(damp,V,t,U;atol=-1.)
    @test_throws ArgumentError lyapunov_trace(damp,V,reverse(t),U)
    grid = -1.3:.1:1.3
    circle = only(lyapunov_levels(V,grid,grid;levels=[.5]))
    @test length(circle.paths)==1
    @test maximum(u->abs(V(u)-.5),only(circle.paths)) < .002
    for method in (:cubes,:tetrahedra)
        sphere = only(lyapunov_levels(V,grid,grid,grid;levels=[.5],method))
        @test sphere.area ≈ 4π rtol=.02
        @test maximum(u->abs(V(u)-.5),sphere.vertices) < .005
    end
    @test stability_plot(V,[0.,1.],[1. .5],grid) !== nothing
    @test stability_plot(V,t,U,grid,grid) !== nothing
    @test stability_plot(V,t,vcat(U,zeros(1,length(t))),grid,grid,grid) !== nothing
    @test_throws ArgumentError stability_plot(V,t,U,grid)
end

@testset "Scalar and coupled cobwebs" begin
    s = cobweb(x->x/2,1.;steps=2)
    @test s.states == [1.,.5,.25]
    @test s.path == [1. 1. .5 .5 .25; 0. .5 .5 .25 .25]
    @test length(cobweb(identity,0.).states) == 513
    f(x,y) = y/2
    g(x,y) = (1+x)/2
    c = cobweb(f,g,(.2,.8))
    @test size(c.states) == (2,513)
    @test c.states[:,2] ≈ [.4,.6]
    @test c.states[:,end] ≈ [1/3,2/3]
    @test c.xpath[:,1:6] ≈ [.2 .2 .2 .4 .4 .4; .8 .8 0 0 0 .6; 0 .4 .4 .4 0 0]
    @test c.ypath[:,1:6] ≈ [.2 .2 0 0 0 .4; .8 .8 .8 .6 .6 .6; 0 .6 .6 .6 0 0]
    for path in (s.path,c.xpath,c.ypath)
        segments = diff(path;dims=2)
        @test all(v->count(!iszero,v)<=1,eachcol(segments))
        @test all(iszero,segments[:,1:end-1].*segments[:,2:end])
    end
    @test c.xpath[:,1:5:end] == c.ypath[:,1:5:end] == vcat(c.states,zeros(1,513))
    grid = 0:.05:1
    @test cobweb_plot(identity,.5,grid;steps=2) !== nothing
    @test cobweb_plot(f,g,(.2,.8),grid,grid;steps=2) !== nothing
    @test_throws ArgumentError cobweb(identity,1;steps=0)
    @test_throws DomainError cobweb(x->Inf,.2)
    @test_throws DimensionMismatch cobweb(f,g,[1.])
    @test_throws ArgumentError cobweb_plot(f,g,(.2,.8),grid,grid;opacity=2)
end

foreach(include,("fields.jl","modes.jl","tangent.jl","stochastic.jl"))
