ENV["GKSwstype"]="100"
using LinearAlgebra
import BifurcationKit as BK
include("models.jl")
using Plots
const out = mkpath(joinpath(@__DIR__,"..","..","results","fields"))
save(p,name) = savefig(p,joinpath(out,name*".png"))
# Two branches run side by side, so each uses one linear algebra thread.
BLAS.set_num_threads(1)

# Swift–Hohenberg equation u′ = -(1+Δ)²u+λu+νu²-u³ on a line. For λ < 0 the flat state is
# stable, yet patches of rolls survive in it because each front locks to the rolls behind it.
# Burke and Knobloch (2006, https://doi.org/10.1103/PhysRevE.73.056211) take wavenumber 1/2 and
# v = 0.41. In units of that wavenumber ν = 4v, and λ is 16 times their parameter r.
const ν = 4*.41
const edges = 16 .*(-.01464,-.01245)

# Even states on [0,ℓ] are cosine series. Points lie half a cell from both walls, so a mirrored
# state is a periodic field that models.jl can evolve without interpolation.
const n,ℓ = 256,25π
const x = ((1:n).-.5).*ℓ/n
const L = let k=(0:n-1).*π/ℓ
    C = [cos(q*a)*sqrt((q>0 ? 2 : 1)/n) for q in k,a in x]
    -C'*Diagonal((1 .-k.^2).^2)*C
end
rhs(u,p) = L*u.+p.λ.*u.+ν.*u.^2 .-u.^3
jacobian(u,p) = L+Diagonal(p.λ.+2ν.*u.-3u.^2)
mirror(u) = [reverse(u;dims=1);u]
relax(u,λ;T) = evolve(swift_hohenberg(;λ,ν),mirror(u),2ℓ;T,dt=.1,frames=200)

# Relax a patch with the PDE solver, then follow the steady state both ways in arclength.
# sign = ±1 puts a crest or a trough at the center.
function snake(sign)
    inner = -.22  # Between the edges.
    u = relax(sign.*cos.(x).*exp.(-(x./12).^2),inner;T=300.).U[n+1:end,end]
    prob = BK.BifurcationProblem(rhs,u,(;λ=inner),BK.@optic(_.λ);J=jacobian)
    # Stop once the patch feels the far wall.
    inside(z,args...;kwargs...) = maximum(abs,z.u[end-20:end])<.03
    options = BK.ContinuationPar(ds=.003,dsmax=.003,p_min=-.4,p_max=-.01,max_steps=2000,
        detect_bifurcation=0,newton_options=BK.NewtonPar(tol=1e-10))
    br = BK.continuation(prob,BK.PALC(),options;bothside=Val(true),finalise_solution=inside,
                         normC=v->norm(v,Inf))
    l2(u) = norm(u)*sqrt(2ℓ/n)
    states = l2(br.sol[1].x)<l2(br.sol[end].x) ? br.sol : reverse(br.sol)
    λ,U = [s.p for s in states],stack(s.x for s in states)
    residual = maximum(s->norm(rhs(s.x,(;λ=s.p)),Inf),states)
    @assert residual<1e-9
    # This Jacobian acts on even states, so stability here means stability to even perturbations.
    stable = [eigmax(Symmetric(jacobian(s.x,(;λ=s.p))))<1e-8 for s in states]
    # λ turns back at a fold. A parabola through three steps places the turning point.
    folds = [i for i in 2:length(λ)-1 if (λ[i]-λ[i-1])*(λ[i+1]-λ[i])<0]
    turn(a,b,c) = b-(c-a)^2/8(a-2b+c)
    (;λ,U,l2=l2.(eachcol(U)),stable,residual,folds,at=[turn(λ[i-1:i+1]...) for i in folds])
end

function branches(crest,trough)
    for s in (crest,trough)
        # The first folds belong to one or two rolls. All later ones sit on the published edges.
        late = s.at[4:end]
        error = maximum(λ->minimum(abs.(λ.-edges)),late)
        @assert length(late)>=12 && error<3e-4 && all(diff(sign.(late.-sum(edges)/2)).!=0)
        println("$(length(late)) folds within $error of the published edges, residual $(s.residual)")
    end
    p = branch_plot(crest.λ,crest.l2,crest.stable;title="Thick = stable   •   red = trough-centered",
                    xlabel="λ",ylabel="L2 norm",xlims=(-.25,-.14),ylims=(0,7.6))
    plot!(p,trough.λ,trough.l2;color="#ff705c",lw=1)
    plot!(p,trough.λ,ifelse.(trough.stable,trough.l2,NaN);color="#ff705c",lw=2.4)
    vline!(p,collect(edges);color=VisDyn.LAVENDER,ls=:dot,lw=1.5)
    # Take every second fold on the right edge.
    shown = [i for (i,λ) in zip(crest.folds,crest.at) if λ>-.21][3:2:9]
    colors = ["#b47bf1","#ff705c","#ffb27a","#fff1ac"]
    scatter!(p,crest.λ[shown],crest.l2[shown];color=colors,ms=8,markerstrokewidth=0)
    line = [-reverse(x);x]
    grown = spacetime_plot(1:length(crest.λ),line,mirror(crest.U);colorbar=false,xlims=(-60,60),
        title="States along the crest branch",ylabel="continuation step")
    profiles = map(reverse(eachindex(shown))) do j
        q = plotInit(title="u(x) at the fold with norm $(round(crest.l2[shown[j]];digits=1))",
            titlefontsize=11,xlims=(-60,60),ylims=(-.7,1.6),yticks=[0,1],xlabel=j==1 ? "x" : "")
        plot!(q,line,mirror(crest.U[:,shown[j]]);color=colors[j],lw=2)
    end
    layout = @layout [a{.4w} b{.28w} grid(4,1)]
    save(plot(p,grown,profiles...;layout,size=(1600,800),background_color=:black,
              top_margin=8Plots.mm),"snaking")
    open(joinpath(out,"snaking.csv"),"w") do io
        println(io,"center,step,lambda,l2_norm,stable_to_even")
        for (name,s) in (("crest",crest),("trough",trough)), i in eachindex(s.λ)
            println(io,join((name,i,round(s.λ[i];digits=6),round(s.l2[i];digits=5),s.stable[i]),','))
        end
    end
end

# The PDE solver decides what one stable patch does next. Between the edges its fronts stay
# pinned. Past either edge they slip one roll at a time.
function fronts(crest)
    i = findfirst(i->crest.stable[i] && crest.l2[i]>4 && abs(crest.λ[i]+.217)<.003,eachindex(crest.λ))
    runs = [relax(crest.U[:,i],λ;T=600.) for λ in (-.24,crest.λ[i],-.193)]
    gain = [norm(s.U[:,end])/norm(s.U[:,1]) for s in runs]
    drift = norm(runs[2].U[:,end]-runs[2].U[:,1])/norm(runs[2].U[:,1])
    println("pinned patch changes by $drift in 600 time units, final to initial norms $gain")
    @assert drift<1e-7 && gain[1]<1e-6 && gain[3]>1.5
    titles = ("λ = -0.24   •   fronts retreat","λ = $(round(crest.λ[i];digits=3))   •   fronts pinned",
              "λ = -0.193   •   fronts advance")
    panels = [spacetime_plot(s.t,[-reverse(x);x],s.U;title,clims=(-.6,1.4),colorbar=false)
              for (s,title) in zip(runs,titles)]
    save(plot(panels...;layout=(1,3),size=(1500,560),background_color=:black),"snaking_fronts")
end

crest,trough = fetch.([Threads.@spawn(snake(s)) for s in (1,-1)])
branches(crest,trough)
fronts(crest)
