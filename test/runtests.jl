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
    for f in (lorenz,chua,hindmarsh_rose,hopfield_ring(3))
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
