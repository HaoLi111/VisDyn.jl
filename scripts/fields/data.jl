ENV["GKSwstype"]="100"
using Plots, LinearAlgebra, Random, Statistics, Downloads, SHA, MAT
include("models.jl")
using VisDyn: LAVENDER, palette_signed
const data = mkpath(joinpath(@__DIR__,"..","..","data"))
const out = mkpath(joinpath(@__DIR__,"..","..","results","fields"))
save(p,name) = savefig(p,joinpath(out,name*".png"))
FFTW.set_num_threads(1)

# Solutions computed by other authors with other codes, each pinned to one commit.
# PDE-FIND, Rudy et al. 2017, https://doi.org/10.1126/sciadv.1602614, states no licence, so
# its files are only read here and never redistributed. PINNs, Raissi et al. 2019,
# https://doi.org/10.1016/j.jcp.2018.10.045, carries the MIT licence.
const PDEFIND = "https://raw.githubusercontent.com/snagcliffs/PDE-FIND/86911349b9fac82996e35465a13d06205730cc05/Datasets/"
const PINNS = "https://raw.githubusercontent.com/maziarraissi/PINNs/932f50a2d8ef4e80d1456bbae6887a73ff5166ef/appendix/Data/"
const files = (
    ("burgers.mat",PDEFIND,"a3e94965062ff4fc4b473c0909e0b1fb891dbc740dd7359743f38b351a281b8e"),
    ("kdv.mat",PDEFIND,"e858b69d5c6dbf867dadb889cdd22fb598b3e48625042594378817750a153d4f"),
    ("kuramoto_sivishinky.mat",PDEFIND,"0e3607e2fe46297e7651d883cecfd3dec587f6555aaaa11e496b320e17ca4528"),
    ("burgers_shock.mat",PINNS,"f4d11e6798b8d29b6829984952b04adcc470d9bf70dd7e56c7985cd8e316c4bf"))

# Fetch a file unless data/ already holds it with the recorded SHA-256. All four take 3.7 MB.
function download(name,folder,hash)
    path = joinpath(data,name)
    matches() = isfile(path) && bytes2hex(open(sha256,path))==hash
    matches() && return
    println("fetching $folder$name")
    try
        Downloads.download(folder*name,path)
    catch e
        error("Download failed. Save $folder$name as $path and rerun. "*sprint(showerror,e))
    end
    matches() || error("$path differs from its recorded SHA-256, so its contents changed.")
end

# KdV, u′ = -6uuₓ-uₓₓₓ. Solitons keep their shape because steepening balances dispersion.
kdv() = s->(;linear=im.*s.k[1].^3,nonlinear=w->-3im.*s.k[1].*s.F(s.Fi(w).^2))
# Terms are in the conservative form of distill, where uuₓ = (u²)ₓ/2. published holds the
# values PDE-FIND itself reports for 1% noise in Tables 2, 3 and 6 of its supplement.
const records = [
    (title="Burgers",file="burgers.mat",names=("t","x","usol"),
     short="Burgers",model=burgers(ν=.1),refine=1,terms=["(u^2)_x","u_xx"],
     stated=[-.5,.1],published=[-1.01/2,.103]),
    (title="KdV",file="kdv.mat",names=("t","x","usol"),
     short="KdV",model=kdv(),refine=1,terms=["(u^2)_x","u_xxx"],
     stated=[-3.,-1.],published=[-6.152/2,-1.124]),
    (title="Kuramoto–Sivashinsky",file="kuramoto_sivishinky.mat",names=("tt","x","uu"),
     short="KS",model=kuramoto_sivashinsky(),refine=1,terms=["(u^2)_x","u_xx","u_xxxx"],
     stated=[-.5,-1.,-1.],published=[-.459/2,-.481,-.492]),
    (title="Burgers, thin shock",file="burgers_shock.mat",names=("t","x","usol"),
     short="Shock",model=burgers(ν=.01/π),refine=8,terms=["(u^2)_x","u_xx"],stated=[-.5,.01/π],
     published=[NaN,NaN])]

# Return t, x and U[x,t] on one period. Only the shock record repeats its endpoint.
function load(r)
    d = matread(joinpath(data,r.file))
    t,x,U = (real.(d[k]) for k in r.names)
    n = length(x)-(r.short=="Shock")
    vec(t),vec(x)[1:n],U[1:n,:]
end

# Rerun the first snapshot with the ETDRK4 stepper on a grid refine times finer. The result
# compares two numerical solutions by independent codes, so neither one is exact. KdV differs
# only in short waves, which a kink of the record at its periodic seam excites.
function replay(r;dt)
    t,x,U = load(r)
    n,m = length(x),r.refine
    fine = m*irfft([rfft(U[:,1]);zeros(m*n÷2-n÷2)],m*n)
    s = evolve(r.model,fine,n*(x[2]-x[1]);T=t[end]-t[1],dt,frames=length(t)-1)
    field_score(t,s.U[1:m:end,:],U).error
end

# Fit the equation to the record with noise times its standard deviation added.
function recover(r;noise=0.,seed=1)
    t,x,U = load(r)
    s = distill(t,x,U.+noise*std(U).*randn(Xoshiro(seed),size(U)...))
    @assert sort(s.labels[s.coefficients.!=0])==sort(r.terms)  # No missing or spurious term.
    [s.coefficients[findfirst(==(term),s.labels)] for term in r.terms]
end

# Four records from other authors. Look for solutions that a second solver reproduces, and
# for coefficients that weak-form regression reads back even from noisy samples.
function external()
    draws = 10
    maps = map(records) do r
        t,x,U = load(r)
        spacetime_plot(t,x,U;color=palette_signed(),clims=(-1,1).*maximum(abs,U),title=r.title)
    end
    a = plotInit(title="Coefficient error at 1% noise",ylabel="relative error",yscale=:log10,
                 ylims=(1e-5,1e2),yticks=10. .^(-5:0),legend=:topright)
    b = plotInit(title="Our rerun against each record",xlabel="t / final time",
                 ylabel="relative L² difference",yscale=:log10,ylims=(1e-12,10),
                 yticks=10. .^(-12:3:0),legend=:topright)
    labels,ours,theirs = String[],Float64[],Float64[]
    open(joinpath(out,"distilled.csv"),"w") do io
        println(io,"record,term,stated,clean,noisy_mean,clean_relative_error,noisy_rms_relative_error,",
                "pdefind_noisy,replay_largest_difference")
        for (r,color) in zip(records,("#fff1ac","#ff705c","#b47bf1",LAVENDER))
            clean = recover(r)
            noisy = stack(recover(r;noise=.01,seed) for seed in 1:draws)
            relative(c) = abs.(c./r.stated.-1)
            rms = vec(sqrt.(mean(abs2,relative(noisy);dims=2)))
            e = replay(r;dt=r.refine>1 ? 5e-4 : .02)
            @assert maximum(relative(clean))<.01 && maximum(rms)<.02 && maximum(e)<1e-4
            println(rpad(r.title,24),"clean error ",round(maximum(relative(clean));sigdigits=2),
                    ", noisy ",round(maximum(rms);sigdigits=2),", rerun ",round(maximum(e);sigdigits=2))
            plot!(b,range(0,1;length=length(e))[2:end],max.(e[2:end],1e-12);color,lw=2,label=r.title)
            append!(labels,r.short.*" ".*replace.(r.terms,"(u^2)_x"=>"uuₓ","_"=>"","x"=>"ₓ"))
            append!(ours,rms)
            append!(theirs,relative(r.published))
            for (i,term) in enumerate(r.terms)
                println(io,join((r.short,term,r.stated[i],clean[i],mean(noisy[i,:]),
                                 relative(clean)[i],rms[i],r.published[i],maximum(e)),','))
            end
        end
    end
    i = eachindex(labels)
    scatter!(a,i,theirs;color="#ff705c",ms=7,marker=:diamond,markerstrokewidth=0,
             label="PDE-FIND, published")
    scatter!(a,i,ours;color="#fff1ac",ms=7,markerstrokewidth=0,label="distill, rms of $draws draws",
             xticks=(i,labels),xrotation=40,xlims=(.5,length(labels)+.5))
    save(plot(maps...,a,b;layout=(2,3),size=(1440,900),background_color=:black),"distilled")
end

foreach(f->download(f...),files)
external()
