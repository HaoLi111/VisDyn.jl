# Run each pool size in a fresh process. Only the workers load VisDyn.
const root = dirname(@__DIR__)
const report = joinpath(root,"results","parallel.csv")
if isempty(ARGS)
    mkpath(dirname(report))
    open(report,"w") do io
        println(io,"case,states,solves,steps,julia_threads,blas_threads,serial_ms,parallel_ms,speedup,max_abs_difference,serial_iqr_ms,parallel_iqr_ms")
    end
    for n in (2,4,8)
        run(`$(Base.julia_cmd()) --project=$root --threads=$n --gcthreads=1 $(@__FILE__) worker`)
    end
    exit()
end

using VisDyn, LinearAlgebra, Statistics

# One coupled ODE, with a periodic nearest-neighbor voltage current.
# Only the neuron derivatives are independent within each RK4 stage.
function neuron_ring(threaded)
    function field(u,t)
        du = similar(u)
        function cell(i)
            left = i==1 ? length(u)-3 : i-4
            right = i+4>length(u) ? 1 : i+4
            current = 10 + .15*(u[left]+u[right]-2*u[i])
            du[i:i+3] .= hodgkin_huxley(view(u,i:i+3),t;I=current)
        end
        if threaded
            Threads.@threads for i in 1:4:length(u)
                cell(i)
            end
        else
            for i in 1:4:length(u)
                cell(i)
            end
        end
        du
    end
end

function compare(label,states,solves,steps,serial,parallel;blas=1)
    BLAS.set_num_threads(1)
    ref = serial()
    BLAS.set_num_threads(blas)
    trial = parallel()
    @assert length(ref)==length(trial)==solves
    err = maximum(zip(ref,trial)) do (a,b)
        @assert a.t==b.t && size(a.U)==size(b.U)==(states,steps+1)
        maximum(abs(a.U[i]-b.U[i]) for i in eachindex(a.U))
    end
    @assert err < 1e-8
    # Warm timing wrappers and alternate order to reduce ordering bias.
    a,b = Float64[],Float64[]
    GC.gc()
    for i in 1:12
        for par in (iseven(i),isodd(i))
            BLAS.set_num_threads(par ? blas : 1)
            elapsed = par ? (@elapsed parallel()) : (@elapsed serial())
            i>1 && push!(par ? b : a,1000elapsed)
        end
    end
    BLAS.set_num_threads(1)
    row = (label,states,solves,steps,Threads.nthreads(),blas,median(a),median(b),
           median(a)/median(b),err,quantile(a,.75)-quantile(a,.25),quantile(b,.75)-quantile(b,.25))
    open(report,"a") do io
        println(io,join(row,','))
    end
    println(label," ",states," states, ",Threads.nthreads()," threads, ",round(row[9];digits=2),"x")
end

function sweep(steps,threaded)
    ρs = 12:.5:36
    solve(ρ) = simulate((u,t)->lorenz(u,t;ρ),ones(3),(0,steps*.01);dt=.01)
    if threaded
        runs = Vector{Any}(undef,length(ρs))
        Threads.@threads for i in eachindex(ρs)
            runs[i] = solve(ρs[i])
        end
        runs
    else
        map(solve,ρs)
    end
end

function benchmark()
    println("Julia ",VERSION," ",Sys.cpu_info()[1].model," ",BLAS.get_config())
    for steps in (2,3000)
        compare("lorenz_sweep",3,49,steps,()->sweep(steps,false),()->sweep(steps,true))
    end
    for n in (16,256,4096)
        u = repeat([-65.,.053,.596,.318],n)
        u[1:4:end] .+= sinpi.((1:n)./n)
        batch = n==256 ? 8 : 1
        states = [u .+ (1:4n .== 1).*i for i in 1:batch]
        span = (0.,.32)
        f,g = neuron_ring(false),neuron_ring(true)
        solveall(h) = [simulate(h,x,span;dt=.01) for x in states]
        compare("neuron_rhs",4n,batch,32,()->solveall(f),()->solveall(g))
        if batch>1
            compare("neuron_ensemble",4n,batch,32,()->solveall(f),()->ensemble(f,states,span;dt=.01))
        end
    end
    for n in (64,512,2048)
        f = hopfield_ring(n)
        u = cospi.((1:n).*(2/n))
        solve() = [simulate(f,u,(0,1);dt=1/32)]
        compare("hopfield_blas",n,1,32,solve,solve;blas=Threads.nthreads())
        if n==512
            states = [circshift(u,i*n÷8) for i in 1:8]
            serial() = [simulate(f,x,(0,1);dt=1/32) for x in states]
            parallel() = ensemble(f,states,(0,1);dt=1/32)
            compare("hopfield_ensemble",n,8,32,serial,parallel)
            compare("hopfield_nested",n,8,32,serial,parallel;blas=Threads.nthreads())
        end
    end
end
benchmark()
