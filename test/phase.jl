@testset "Vector fields and phase portraits" begin
    grid = (-1:1,0:3)
    states = state_grid(grid...)
    @test length(states)==12
    @test states[1:3]==[[-1,0],[0,0],[1,0]]
    inside = state_grid(grid...;region=:interior)
    @test inside==[[0,1],[0,2]]
    @test state_grid(grid...;region=:boundary)==setdiff(states,inside)
    @test length(state_grid(-1:1,-1:1,-1:1;region=:boundary))==26
    @test_throws ArgumentError state_grid(1:2;region=:interior)
    @test_throws ArgumentError state_grid([0,0])
    @test_throws ArgumentError state_grid()
    @test_throws DimensionMismatch vector_field_plot(rotation,-1:1,-1:1,-1:1)

    line = vector_field_plot((u,t)->[t-u[1]],0:2;t=1.,map_speed=false)
    @test filter(isfinite,line[1][1][:x]) ≈ [0.,.6,2.,1.4]
    p = plotInit()
    @test plotVF!(p,rotation,grid;normalize=false,scale=.1,map_speed=false) === p
    @test filter(isfinite,p[1][1][:y])[1:2] ≈ [0.,-.1]
    @test length(repr("image/png",vector_field_plot(lorenz,-1:1,-1:1,1:2)))>1000

    q = phase_portrait(rotation,grid...;span=(0,1),dt=.01,region=:interior)
    @test length(q.series_list)==3
    @test q[1][1][:x][end] ≈ -sin(1.) atol=1e-8
    @test q[1][3][:y]==[1,2]
    r = phase_portrait((u,t)->-u,[1.];span=(2,3),dt=.01,show_starts=false)
    @test extrema(r[1][1][:x])==(2,3)
    @test r[1][1][:y][end] ≈ exp(-1)
end

@testset "Saved trajectories and state grids" begin
    starts = state_grid(1:2,[0],[1],[2])
    @test stack(starts) == [1 2; 0 0; 1 1; 2 2]
    runs = ensemble((u,t)->-u,starts,(0,1);dt=.1)
    p = trajectory_plot(runs;dims=(4,1),show_ends=true)
    @test p[1][1][:x] == runs[1].U[4,:]
    @test p[1][3][:y] == [r.U[1,end] for r in runs]
    @test trajectory_plot(runs[1];dims=(2,))[1][1][:x] == runs[1].t
    @test_throws ArgumentError trajectory_plot(runs;dims=(2,2))
    @test_throws ArgumentError trajectory_plot(runs;dims=(5,))
    @test_throws ArgumentError trajectory_plot([])
    @test_throws DimensionMismatch trajectory_plot((;t=1:2,U=zeros(2,3)))

    recorded = (;t=[.25,.75],U=[1 2; 3 4])
    marked = trajectory_plot(recorded;dims=(2,),show_starts=true,show_ends=true)
    @test marked[1][2][:x] == [.25]
    @test marked[1][3][:x] == [.75]
    traceplot = plotTrace!(plotInit(),recorded;dims=(2,1))
    @test traceplot[1][1][:x] == traceplot[1][2][:x] == [3,4]
    @test traceplot[1][1][:y] == traceplot[1][2][:y] == [1,2]
    @test traceplot[1][2][:marker_z] == recorded.t
    @test_throws ArgumentError plotScatter!(plotInit(),recorded;dims=(3,))

    run = runs[2]
    frame = signal_phase_plot(run;signal=4,dims=(3,1),upto=5)
    @test frame[1][2][:x] == [run.t[5]]
    @test frame[2][2][:y] == [run.U[1,5]]
    @test_throws ArgumentError signal_phase_plot(run;upto=1)
    mktempdir() do dir
        path = joinpath(dir,"pair.gif")
        animate_signal_phase(run,path;frames=3)
        @test filesize(path)>100
        @test_throws ArgumentError animate_frames(identity,Int[],path)
        @test_throws ArgumentError animate_frames(identity,1:2,path;fps=Inf)
        seen = Int[]
        custom = joinpath(dir,"plots","custom.gif")
        animate_frames(3:-1:2,custom) do i
            push!(seen,i)
            plotTrajectory!(plotInit(),run;dims=(i,))
        end
        @test seen == [3,2]
        @test read(custom,3) == codeunits("GIF")
    end

    slice = nullcline_slice_plot((u,t)->u,[2],-1:1,0:3;components=(2,))
    @test slice[1][2][:x] == zeros(4)
    @test slice[1][2][:y] == 0:3
    @test_throws ArgumentError nullcline_slice_plot(lorenz,1:3,1:3,1:3)

    trace = (;t=0:.5:6,U=reshape(0.:12.,1,:),rates=reshape(1.:6.,1,:),substeps=2)
    result = local_dimension_growth(trace,[2.,4.,6.];window=2,stride=1,min_neighbors=2)
    @test result.ids == [2,3,4,5]
    @test result.growth == [2.5,3.5,4.5,5.5]
    @test result.t == 1:4
    @test vec(result.U) == 2:2:8
    @test_throws ArgumentError local_dimension_growth(trace,1:3;window=7)
end
