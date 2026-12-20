ENV["GKSwstype"] = "100"
using VisDyn, Plots

function parallel_plot()
    out = joinpath(@__DIR__,"..","results")
    data = [split(s,',') for s in readlines(joinpath(out,"parallel.csv"))[2:end]]
    cases = [
        ("lorenz_sweep",3,2,"Lorenz   •   49 runs, 2 steps"),
        ("lorenz_sweep",3,3000,"Lorenz   •   49 runs, 3,000 steps"),
        ("neuron_rhs",64,32,"16 neurons   •   within each step"),
        ("neuron_rhs",1024,32,"256 neurons   •   within each step"),
        ("neuron_ensemble",1024,32,"256 neurons   •   across 8 runs"),
        ("neuron_rhs",16384,32,"4,096 neurons   •   within each step"),
        ("hopfield_blas",64,32,"Hopfield 64   •   BLAS"),
        ("hopfield_blas",512,32,"Hopfield 512   •   BLAS"),
        ("hopfield_blas",2048,32,"Hopfield 2,048   •   BLAS"),
        ("hopfield_ensemble",512,32,"Hopfield 512   •   across 8 runs"),
        ("hopfield_nested",512,32,"Hopfield 512   •   runs + BLAS")]
    threads = [2,4,8]
    speed = [parse(Float64,only(filter(r->r[1]==name && parse(Int,r[2])==n &&
        parse(Int,r[4])==steps && parse(Int,r[5])==nt,data))[9])
        for (name,n,steps,_) in cases, nt in threads]
    p = plotInit(title="Speedup over serial   •   above 1× is faster",size=(960,630))
    heatmap!(p,1:3,1:length(cases),log2.(speed);color=:magma,clims=(-2.5,2.5),
        xticks=(1:3,["$n threads" for n in threads]),yticks=(1:length(cases),last.(cases)),
        yflip=true,tickfontsize=11,grid=false,colorbar=false)
    for i in axes(speed,1), j in axes(speed,2)
        s = speed[i,j]
        annotate!(p,j,i,text("$(round(s;digits=2))×",12,s>1.45 ? :black : :white))
    end
    savefig(p,joinpath(out,"parallel.png"))
end
parallel_plot()
