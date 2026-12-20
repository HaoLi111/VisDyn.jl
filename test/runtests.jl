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
