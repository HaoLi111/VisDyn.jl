ENV["GKSwstype"]="100"
using Plots, LinearAlgebra, Random, Statistics
include("models.jl")
using VisDyn: LAVENDER, palette_signed
FFTW.set_num_threads(1)  # Each run has a thread of its own instead.
BLAS.set_num_threads(1)
const out = mkpath(joinpath(@__DIR__,"..","..","results","fields"))
save(p,name) = savefig(p,joinpath(out,name*".png"))
panels(ps...;layout,size) = plot(ps...;layout,size,background_color=:black)
signed(top) = (;color=palette_signed(),clims=(-top,top))
report(name,value) = println(rpad(name,46),round.(value;sigdigits=3))

# Kuramoto-Sivashinsky u′ = -uuₓ-uₓₓ-uₓₓₓₓ on a ring of length 200 from weak noise. The band
# 0 < k < 1 grows at k²-k⁴ until advection hands its energy to damped short waves.
function flame()
    L,n = 200.,512
    x = axis(n,L)
    noise = randn(Xoshiro(3),n)
    noise .-= mean(noise)
    # Growth rates of an infinitesimal field, before the quadratic term matters.
    _,V = evolve(kuramoto_sivashinsky(),1e-6noise,L;T=2.,dt=.05,frames=1)
    k = 2π/L.*(1:45)
    d = dispersion(q->q^2-q^4,k)
    growth = log.(abs.(rfft(V[:,2])./rfft(V[:,1]))[2:46])./2
    gap = maximum(abs,growth.-d.growth[1,:])
    report("KS growth rates, largest error",gap)
    @assert gap<1e-3
    t,U = evolve(kuramoto_sivashinsky(),.01noise,L;T=400.,dt=.05,frames=800)
    a = spacetime_plot(t[1:301],x,U[:,1:301];signed(3.)...,title="Noise, cells, then chaos   •   u")
    b = plotInit(title="Linear growth   •   dots measured",xlabel="k",ylabel="growth",xlims=(0,1.45))
    hline!(b,[0.];color=LAVENDER,ls=:dash)
    plot!(b,k,d.growth[1,:];color="#b47bf1",lw=2.5)
    scatter!(b,k,growth;color="#fff1ac",ms=3.5,markerstrokewidth=0)
    late = [shell_spectrum(u;lengths=L) for u in eachcol(U[:,401:end])]
    c = shell_plot((;k=late[1].k,E=mean(s.E for s in late));title="Mean energy once chaotic",
                   xlims=(.03,6),ylims=(1e-14,1))
    save(panels(a,b,c;layout=@layout([a{.56w} [b;c]]),size=(1200,900)),"chaos_front")
end

# The same equation at L = 22, where chaos has one positive exponent. Time shifts, space
# shifts and the conserved mean give three zeros. Vectors 1 to 9 can align with each other,
# but they stay apart from the strongly damped rest. Cvitanović et al. count 8 such physical
# vectors, without the mean.
function tangents()
    L,n,k,blocks = 22.,64,13,1500
    x = axis(n,L)
    function orbit(seed)
        u0 = [.2sin(2π*a/L+seed)+.1cos(4π*a/L) for a in x]
        step = stepper(kuramoto_sivashinsky(),u0,L;dt=.1,substeps=10)
        tangent_spectrum(step,u0;k,blocks,interval=1.,warmup=200,vectors=true,seed)
    end
    runs = fetch.([Threads.@spawn(orbit(seed)) for seed in 1:2])
    rates = hcat((r.rates for r in runs)...)
    running = cumsum(rates;dims=2)./(1:2blocks)'
    λ = running[:,end]
    # Statistical error of a mean over correlated samples, from 20 batches of 150 time units.
    σ = vec(std(mean(reshape(rates,k,150,:);dims=2);dims=3))./sqrt(20)
    # Cvitanović, Davidchack and Siminos 2010, https://arxiv.org/abs/0709.2944, section 4,
    # with a third zero added for the mean, which they hold fixed. Edson et al. 2019,
    # https://arxiv.org/abs/1902.09651, Table 1, give λ₁ = 0.043 and dimension 5.198.
    published = [.048,0,0,0,-.003,-.189,-.256,-.290,-.310,-1.963,-1.967]
    report("KS exponents",λ)
    report("standard errors",σ)
    report("Kaplan-Yorke dimension, published 5.198",kaplan_yorke(λ))
    # Four standard errors plus 0.005, by which the two published tables differ.
    @assert all(abs.(λ[1:11].-published).<4σ[1:11].+.005)
    @assert abs(kaplan_yorke(λ)-5.198)<.1
    # Splitting inside a group of equal exponents would be meaningless, so cut at the gaps.
    cuts = [covariant_vectors(r;split,discard=300) for r in runs,split in (5,9)]
    near,apart = (reduce(vcat,c.angles for c in cut) for cut in eachcol(cuts))
    report("smallest angle, split after 5 and after 9",(minimum(near),minimum(apart)))
    @assert minimum(near)<.01 && minimum(apart)>.2
    p = tangent_plot((;t=1.:2blocks,running,exponents=λ);angles=apart)
    scatter!(p[1],1:11,published;color=:white,marker=:x,ms=7,xlims=(.5,11.5),ylims=(-2.2,.25),
             title="Dimension $(round(kaplan_yorke(λ);digits=2))   •   × published")
    plot!(p[2];ylims=(-.4,.2))
    p[3][1][:label] = "1–9 from the rest"
    histogram!(p[3],near;bins=range(0,π/2;length=46),normalize=:probability,color="#ff705c",
               linecolor=:black,alpha=.8,label="1–5 from the rest",legend=:topright)
    V,w = cuts[1].vectors,401:550
    history(F,title,color) = spacetime_plot(w,x,F;title,color,colorbar=false)
    top = (history(runs[1].U[:,w],"Field u",palette_signed()),
           history(abs.(V[:,1,w]),"Size of growing vector 1",:magma),
           history(abs.(V[:,10,w]),"Size of damped vector 10",:magma))
    save(panels(panels(top...;layout=(1,3),size=(1380,430)),p;layout=(2,1),size=(1380,900)),
         "chaos_tangents")
end

# Velocity from vorticity on a 2π square through the stream function, -Δψ = ω.
function velocity(ω)
    n = size(ω,1)
    kx,ky = rfftfreq(n,n),fftfreq(n,n)'
    ψ = rfft(ω)./max.(kx.^2 .+ky.^2,1)
    irfft(im.*ky.*ψ,n),irfft(-im.*kx.*ψ,n)
end
energy(ω) = sum(v->mean(abs2,v),velocity(ω))/2
enstrophy(ω) = mean(abs2,ω)/2
function energy_spectrum(ω)
    s = shell_spectrum.(velocity(ω);lengths=2π)
    (;s[1].k,E=s[1].E.+s[2].E)
end

# Navier-Stokes ω′ = -v⋅∇ω+νΔω on a 2π square without forcing, from random eddies near k = 8.
# Like-signed vortices merge, so energy survives in large eddies while enstrophy drains.
function decaying()
    n,ν = 256,2.5e-3
    k = hypot.(rfftfreq(n,n),fftfreq(n,n)')
    ω = irfft(rfft(randn(Xoshiro(5),n,n)).*exp.(-((k.-8)./2).^2),n)
    t,U = evolve(navier_stokes(;ν),ω./sqrt(2energy(ω)),(2π,2π);T=16.,dt=.0075,frames=64)
    ν,t,U
end

# Two crossed waves ω = sin(x)+sin(2y) have ψ = sin(x)+sin(2y)/4, so -v⋅∇ω = 3cos(x)cos(2y)/2.
# One tiny step must reproduce this exact rate of change, up to an error of order h.
function crossed_waves()
    x,ν,h = axis(32,2π),.05,1e-4
    ω = [sin(a)+sin(2b) for a in x,b in x]
    rate = [1.5cos(a)*cos(2b)-ν*(sin(a)+4sin(2b)) for a in x,b in x]
    _,V = evolve(navier_stokes(;ν),ω,(2π,2π);T=h,dt=h,frames=1)
    gap = maximum(abs,(V[:,:,2].-ω)./h.-rate)
    report("rate of change of crossed waves, error",gap)
    @assert gap<1e-3
end

function turbulence(ν,t,U)
    trace = field_trace(t,U;energy,enstrophy)
    @assert all(isempty,trace.increases)
    # The energy lost must equal 2ν times the time integral of enstrophy.
    E,Z = trace.values
    lost,predicted = E[1]-E[end],2ν*t[2]*(sum(Z)-(Z[1]+Z[end])/2)
    report("energy budget, relative error",predicted/lost-1)
    @assert abs(predicted/lost-1)<2e-3
    x = axis(size(U,1),2π)
    bare = (;signed(10.)...,colorbar=false,ticks=false,xlabel="",ylabel="")
    function snapshot(i)
        top = maximum(abs,U[:,:,i])
        field_plot(x,x,U[:,:,i];bare...,clims=(-.7top,.7top),
                   title="t = $(round(Int,t[i]))   •   peak vorticity $(round(top;digits=1))")
    end
    a = plotInit(title="Decay",xlabel="t",ylabel="fraction left",yscale=:log10,legend=:bottomleft,
                 yticks=([.03,.1,.3,1],["0.03","0.1","0.3","1"]))
    plot!(a,t,E./E[1];color="#fff1ac",lw=2.5,label="energy")
    plot!(a,t,Z./Z[1];color="#ff705c",lw=2.5,label="enstrophy")
    b = shell_plot(energy_spectrum.(U[:,:,i] for i in (65,17,1));labels=["t = 16","t = 4","t = 0"],
                   slopes=(-3,),title="Energy spectrum   •   k⁻³ is a guide",
                   xlims=(1,85),ylims=(1e-10,3))
    save(panels(snapshot.((1,9,33,65))...,a,b;layout=@layout([grid(2,2){.64w} grid(2,1)]),
                size=(1300,870)),"chaos_turbulence")
    animate_field(t[17:end],x,x,U[:,:,17:end],joinpath(out,"chaos_turbulence.gif");fps=12,bare...,
                  title="Vorticity",size=(300,320))
end

# The forcing makes a jet 10sech²((y-π)/w) along x a steady flow against viscosity and drag α.
# That flow is unstable and settles into one vortex pair that drifts and pulses.
function meandering()
    n,ν,α,w = 64,.02,.15,.5
    x = axis(n,2π)
    jet = [20/w*tanh((y-π)/w)*sech((y-π)/w)^2 for _ in x,y in x]
    model = navier_stokes(;ν,drag=α,forcing=irfft((α.+ν.*fftfreq(n,n)'.^2).*rfft(jet),n))
    # The jet alone must not change. It is faster than the final flow, so it needs a shorter step.
    @assert isapprox(evolve(model,jet,(2π,2π);T=.2,dt=.005,frames=1).U[:,:,2],jet;rtol=1e-4)
    start = .3jet.+[sin(a+cos(b))+.3cos(2a+b)+.2cos(3a+b) for a in x,b in x]
    t,U = evolve(model,start,(2π,2π);T=300.,dt=.02,frames=600)
    t[1:401],U[:,:,201:end]  # Drop a transient of 100 time units.
end

# POD needs many modes for a drifting pattern and few in the frame that follows it. One
# oscillation and its harmonics remain there. SPOD peaks and small DMD residuals mark them,
# while stray DMD points with large residuals are artifacts of the fit.
function modes(t,U)
    n,dt = size(U,1),t[2]
    x = axis(n,2π)
    s = track_shift(U[:,n÷2+1,:],2π)
    c = s[end]/t[end]
    V = reshape(comove(reshape(U,n,:),repeat(s;inner=n),2π),size(U))
    fixed,moving = pod(U;rank=1),pod(V;rank=1)
    needed(p) = findfirst(>(.99),cumsum(p.energy))
    f1,f2 = spod(U,dt;segment=200),spod(V,dt;segment=200)
    peak(f) = f.freq[argmax(f.energies[1,:])]
    d = dmd(V,dt;rank=20)
    f = abs.(imag.(d.rates))./2π
    beat = minimum(f[(d.residual.<.01) .& (f.>.01)])
    report("drift speed, laps per unit time",(c,c/2π))
    report("SPOD peak at rest and in the moving frame",(peak(f1),peak(f2)))
    report("DMD frequency",beat)
    report("modes for 99% of variance",(needed(fixed),needed(moving)))
    @assert abs(peak(f1)-c/2π)<=f1.df && abs(peak(f2)-beat)<=f2.df
    @assert needed(fixed)>4needed(moving)
    j = findall(d.residual.<.01)
    @assert all(abs.(f[j].-beat.*round.(f[j]./beat)).<.002)
    row(W,title) = spacetime_plot(t[1:241],x,W[:,n÷2+1,1:241];signed(6.)...,colorbar=false,title)
    a = field_plot(x,x,U[:,:,1];signed(6.)...,colorbar=false,title="Vorticity of a forced jet")
    b = plotInit(title="POD variance missed by r modes",xlabel="r",ylabel="fraction",yscale=:log10,
                 xlims=(0,40),ylims=(1e-5,1),legend=:topright)
    e = plotInit(title="SPOD power   •   dashed n × $(round(beat;digits=4))",yscale=:log10,
                 xlabel="cycles per unit time",ylabel="leading mode",xlims=(0,.6))
    for (p,q,color,label) in ((fixed,f1,"#ff705c","fixed frame"),(moving,f2,"#fff1ac","moving frame"))
        plot!(b,1:40,1 .-cumsum(p.energy)[1:40];color,lw=2.5,label)
        plot!(e,q.freq,q.energies[1,:];color,lw=2)
    end
    r = plotInit(title="DMD residual, moving frame",xlabel="cycles per unit time",
                 ylabel="residual",yscale=:log10,xlims=(-.02,.6))
    vline!.((e,r),Ref(beat.*(1:6));color=LAVENDER,ls=:dash,alpha=.5)
    scatter!(r,f,max.(d.residual,1e-6);color="#b47bf1",ms=6,markerstrokewidth=0)
    save(panels(a,row(U,"At y = π, fixed frame"),row(V,"At y = π, moving frame"),b,e,r;
                layout=(2,3),size=(1380,880)),"chaos_modes")
end

# The two flows share the threads. Figures are drawn one at a time.
flows = [Threads.@spawn(run()) for run in (decaying,meandering)]
crossed_waves()
turbulence(fetch(flows[1])...)
modes(fetch(flows[2])...)
flame()
tangents()
