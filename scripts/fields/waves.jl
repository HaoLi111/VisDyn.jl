ENV["GKSwstype"] = "100"
using Plots, LinearAlgebra, Random, ForwardDiff, OrdinaryDiffEqSymplecticRK, OrdinaryDiffEqTsit5
include("models.jl")
using VisDyn: LAVENDER, palette_signed
BLAS.set_num_threads(1) # pseudospectrum threads over z instead.
const out = mkpath(joinpath(@__DIR__,"..","..","results","fields"))
save(p,name) = savefig(p,joinpath(out,name*".png"))
panels(ps...;layout,size=(1200,980)) = plot(ps...;layout,size,background_color=:black)
signed(top) = (;color=palette_signed(),clims=(-top,top))
centered(n,L) = axis(n,L).-L/2
function check(name,U,exact;tol)
    e = norm(U-exact)/norm(exact)
    println(rpad(name,32),"relative error ",round(e;sigdigits=2))
    @assert e<tol
end

# Nonlinear wave u_tt = u_xx-force(u) on a ring, a Hamiltonian system in u and v = u_t.
# Space is differentiated by FFT. Return times and the states U[x,(u,v),t].
function wave(force,u0,v0,L;T,dt,frames,alg=KahanLi8())
    F,k = plan_rfft(u0),2π/L.*rfftfreq(length(u0),length(u0))
    kick!(a,v,u,p,t) = (a .= F\(-k.^2 .*(F*u)) .- force.(u))
    drift!(du,v,u,p,t) = (du .= v)
    h = T/frames # Whole steps between saved times avoid interpolation.
    sol = solve(DynamicalODEProblem(kick!,drift!,v0,u0,(0.,T)),alg;adaptive=false,
                dt=h/ceil(Int,h/dt-1e-6),save_everystep=false,saveat=h)
    sol.t,stack([w.x[2] w.x[1]] for w in sol.u)
end
function energy_density(w,L)
    k = 2π/L.*fftfreq(size(w,1),size(w,1))
    slope = real.(ifft(im.*k.*fft(w[:,1])))
    @. (w[:,2]^2+slope^2)/2+1-cos(w[:,1])
end
# Exact solutions of the sine-Gordon equation u_tt = u_xx-sin(u), two kinks that meet at t = 0
# and a breather.
kinks(x,t;c) = (γ=1/sqrt(1-c^2); 4atan(sinh(γ*c*t),c*cosh(γ*x)))
breather(x,t;ω) = (a=sqrt(1-ω^2); 4atan(a*cos(ω*t),ω*cosh(a*x)))

# A kink and an antikink of speed c cross and leave ahead of their free paths.
function collision(;c=.4,L=60.,n=512,T=60.)
    x = centered(n,L)
    rate = ForwardDiff.derivative(t->kinks.(x,t;c),-T/2)
    s,U = wave(sin,kinks.(x,-T/2;c),rate,L;T,dt=.1,frames=300)
    t = s.-T/2
    e = stack(w->energy_density(w,L),eachslice(U;dims=3))
    check("kink and antikink",U[:,1,:],kinks.(x,t';c);tol=1e-7)
    check("their energy 16γ",vec(sum(e;dims=1)).*L/n,fill(16/sqrt(1-c^2),length(t));tol=1e-9)
    a = spacetime_plot(t,x,U[:,1,:];xlims=(-20,20),signed(2π)...,title="Kink meets antikink   •   u")
    b = spacetime_plot(t,x,e;xlims=(-20,20),color=:magma,title="Energy density   •   dashed free paths")
    ahead = -log(c)*sqrt(1-c^2)
    foreach(s->plot!(b,s.*(c.*t.-ahead),t;color=LAVENDER,ls=:dash,lw=1.3),(-1,1))
    panels(a,b;layout=(1,2))
end

# A breather runs for 380 periods under two integrators. Both evaluate the force 60 times per
# unit time, ten times per KahanLi6 step and six times per Tsit5 step.
function long_run(;ω=.6,L=40.,n=128,T=4000.)
    x = centered(n,L)
    p = plotInit(title="Breather energy   •   equal force count",xlabel="t",
                 ylabel="relative change",legend=:bottomleft)
    function run(alg,dt;tol,label,color)
        t,U = wave(sin,breather.(x,0.;ω),zeros(n),L;T,dt,frames=4000,alg)
        check("breather, $label",U[:,1,:],breather.(x,t';ω);tol)
        E = [sum(energy_density(w,L)) for w in eachslice(U;dims=3)]
        plot!(p,t,E./E[1].-1;label,color,lw=2)
        E./E[1].-1
    end
    symplectic = run(KahanLi6(),1/6;tol=1e-4,label="KahanLi6, symplectic",color="#fff1ac")
    other = run(Tsit5(),.1;tol=1e-2,label="Tsit5, Runge-Kutta",color="#ff705c")
    @assert maximum(abs,symplectic)<5e-8<1e-7<-other[end]
    p
end
sine_gordon() = save(panels(collision(),long_run();layout=grid(2,1;heights=[.58,.42])),"waves_sine_gordon")

# Klein-Gordon u_tt = u_xx-u has ω² = 1+k² and no wave below ω = 1. A sine-Gordon breather
# oscillates inside this gap, so it cannot radiate at its own frequency, even in noise.
function dispersion_relation(;ω=.6,L=80.,n=512,T=300.)
    x,k = centered(n,L),2π/L.*fftfreq(n,n)
    run(force,u,v) = wave(force,u,v,L;T,dt=.1,frames=2000)
    function spectrum(u,title)
        window = sinpi.((0:length(t)-1)./length(t)).^2
        s = field_spectrum(u.*window';spacing=(L/n,t[2]))
        q,w = 2π.*s.freq
        p = field_plot(q,w,log10.(s.psd./maximum(s.psd));title,color=:magma,clims=(-6,0),
                       aspect_ratio=:auto,xlims=(-5,5),ylims=(-5,5),xlabel="k",ylabel="ω")
        plot!(p;colorbar_title="log₁₀ power"),abs(w[argmax(s.psd)[2]])
    end
    pulse = exp.(-x.^2)
    t,U = run(identity,pulse,zeros(n))
    exact = real.(ifft(fft(pulse).*cos.(sqrt.(1 .+k.^2).*t'),1))
    check("Klein-Gordon pulse",U[:,1,:],exact;tol=1e-8)
    a = spacetime_plot(t[1:214],x,U[:,1,1:214];signed(.35)...,
                       title="Klein–Gordon pulse   •   light cone")
    plot!(a,[-32,0,32],[32,0,32];color=LAVENDER,ls=:dash)
    b,_ = spectrum(U[:,1,:],"Its spectrum   •   dots from DMD")
    # The state (u,v) obeys a linear law with modes ±ω for each wavenumber the pulse excites.
    d = dmd(U[:,:,1:2:end],t[3];rank=200)
    q = [abs(k[argmax(abs.(fft(m)))]) for m in eachcol(d.modes[:,1,:])]
    kept = findall((d.residual.<1e-6) .& (q.<4.8))
    check("DMD frequencies √(1+k²)",abs.(imag.(d.rates[kept])),sqrt.(1 .+q[kept].^2);tol=1e-9)
    shown = filter(i->imag(d.rates[i])>0,kept)[1:3:end]
    scatter!(b,q[shown],imag.(d.rates[shown]);color="#b47bf1",ms=3.5,markerstrokecolor=:white)
    noise(seed) = .1real.(ifft((abs.(k).<6).*fft(randn(Xoshiro(seed),n))))
    _,V = run(sin,breather.(x,0.;ω).+noise(1),noise(2))
    c = spacetime_plot(t[1:401],x,V[:,1,1:401];signed(1.5)...,title="Sine–Gordon breather in noise")
    e,peak = spectrum(V[:,1,:],"Its spectrum   •   dashed ω² = 1 + k²")
    @assert abs(peak-ω)<2π/T
    plot!(e,-5:.05:5,[k->sqrt(1+k^2),k->-sqrt(1+k^2)];color=LAVENDER,ls=:dash)
    save(panels(a,b,c,e;layout=(2,2)),"waves_dispersion")
end

# Exact pair of solitons with heights A and speeds v (Gordon, Opt. Lett. 8, 596, 1983).
function solitons(x,t;A=(1.2,.8),v=(2.,-2.),x0=(-12.,12.))
    λ = A.+im.*v
    γ = exp.(λ.*(x.-x0).+.5im.*λ.^2 .*t)
    sum([(1/γ[i]+conj(γ[j]))/(λ[i]+conj(λ[j])) for i in 1:2,j in 1:2]\ones(2))
end
# Focusing Schrödinger equation iψ′ = -ψ_xx/2-|ψ|²ψ. Solitons interfere, then recover.
function schrodinger_solitons(;L=100.,n=1280,T=12.)
    x,dx = centered(n,L),L/n
    t,U = evolve(schrodinger(),solitons.(x,0.),L;T,dt=.001,frames=240,keep=1/2)
    check("two solitons",U,solitons.(x,t');tol=1e-5)
    function energy(ψ)
        s = field_spectrum(ψ;spacing=(dx,))
        sum(abs2.(2π.*s.freq[1]).*s.energy_density)*s.frequency_cell/2-sum(abs2.(ψ).^2)*dx/2
    end
    momentum(ψ) = sum(madelung(ψ;dx).current)*dx
    trace = field_trace(t,U;mass=ψ->sum(abs2,ψ)*dx,momentum,energy)
    # One soliton has mass 2A, momentum 2Av and energy Av²-A³/3.
    totals = [4.,1.6,8-(1.2^3+.8^3)/3]
    check("mass, momentum, energy",first.(collect(trace.values)),totals;tol=1e-9)
    @assert all(d->maximum(abs,d)<1e-10,trace.drift)
    a = spacetime_plot(t,x,abs2.(U);color=:magma,xlims=(-20,20),title="Soliton collision   •   |ψ|²")
    b = spacetime_plot(t,x,real.(U);signed(1.2)...,xlims=(-20,20),title="The same wave   •   Re ψ")
    save(panels(panels(a,b;layout=(1,2)),trace_plot(trace);layout=(2,1)),"waves_solitons")
    x,t,U
end

# In phase space each soliton is a blob. The Wigner function adds fringes of both signs halfway
# between them, the mark of a coherent sum. The Husimi function blurs the fringes away.
function phase_space(x,t,U)
    dx = step(x)
    W(ψ) = wigner(ψ;dx)
    s = W(sech.(x.-dx/2))
    q = s.p.!=0
    exact = [2sin(2p*y)/(sinh(π*p)*sinh(2y)) for y in x.-dx/2,p in s.p[q]]
    check("Wigner function of sech(x)",s.W[:,q],exact;tol=1e-9)
    near = findall(<(10),abs.(x))
    function window((p,A))
        r = findall(<(5),abs.(p))
        p[r],A[near,r]
    end
    axes = (;aspect_ratio=:auto,ylabel="p")
    picture(F,title;kw...) = ((p,A)=window(F); field_plot(x[near],p,A;axes...,title,kw...))
    i,j = 81,121
    a = picture(W(U[:,i]),"Wigner   •   t = $(t[i])";signed(1.2)...)
    b = picture(husimi(U[:,i];dx,width=1.),"Husimi   •   t = $(t[i])";color=:magma)
    c = picture(W(U[:,j]),"Wigner   •   t = $(t[j])";signed(1.2)...)
    m = madelung(U[:,j];dx)
    d = plotInit(title="Density   •   t = $(t[j])",xlims=(-6,6),ylims=(-4.5,1))
    plotTrajectory!(d,x[near],log10.(m.density[near]);colorby=clamp.(m.velocity[near],-6,6),
                    lw=3,ylab="log₁₀ ρ",colorbar_title="velocity, clipped at ±6")
    save(panels(a,b,c,d;layout=(2,2)),"waves_phase_space")
    frames = 55:4:195
    movie = [window(W(U[:,i])) for i in frames]
    animate_field(t[frames],x[near],movie[1][1],stack(last,movie),joinpath(out,"waves_wigner.gif");
                  signed(1.2)...,axes...,title="Wigner function",size=(560,480),fps=9)
end

# Davies' operator -u″+ix²u has eigenvalues exp(iπ/4)(2n+1) but nearly parallel eigenfunctions.
# Rounding shifts them by about ε‖A‖κₙ, and the condition number κₙ grows by 1+√2 per level.
function complex_oscillator(;N=140,count=45)
    # In Hermite functions x² is a band matrix and -u″+x²u is diag(2n+1).
    X = Matrix(SymTridiagonal(zeros(N+2),sqrt.((1:N+1)./2)))
    A = Diagonal(1:2:2N-1)+(im-1).*(X^2)[1:N,1:N]
    exact = cispi(1/4).*(1:2:2count-1)
    λ,V = eigen(A)
    i = [argmin(abs.(λ.-z)) for z in exact]
    # A is symmetric but not Hermitian, so the left eigenvector of v is conj(v).
    κ = [1/abs(sum(v.^2)) for v in eachcol(V[:,i])]
    # Closed form 2^(1/4)Pₙ(√2) from the recursion of the Legendre polynomials.
    P = [1.,√2]
    foreach(n->push!(P,((2n+1)*√2*P[end]-n*P[end-1])/(n+1)),1:count-2)
    exact_κ = 2^.25 .*P
    check("lowest 10 eigenvalues",λ[i[1:10]],exact[1:10];tol=1e-11)
    check("lowest 20 condition numbers",κ[1:20],exact_κ[1:20];tol=1e-6)
    a = pseudospectrum_plot(pseudospectrum(A,0:60,0:60);levels=-12.5:2.5:0,
                            title="Pseudospectrum   •   exact eigenvalues on line")
    plot!(a,[0,60],[0,60];color="#ff705c",lw=1)
    b = plotInit(title="Eigenvalue sensitivity",xlabel="n",yscale=:log10,ylims=(1e-15,1e18),
                 legend=:topleft)
    n = 0:count-1
    plot!(b,n,exact_κ;color="#fff1ac",lw=2,label="exact κₙ")
    scatter!(b,n,κ;color="#fff1ac",ms=3.5,markerstrokewidth=0,label="computed κₙ")
    plot!(b,n,eps()*opnorm(A).*exact_κ;color=LAVENDER,ls=:dash,label="ε‖A‖κₙ")
    scatter!(b,n,abs.(λ[i].-exact);color="#ff705c",ms=3.5,markerstrokewidth=0,label="eigenvalue error")
    save(panels(a,b;layout=(1,2),size=(1200,540)),"waves_nonnormal")
end
sine_gordon()
dispersion_relation()
phase_space(schrodinger_solitons()...)
complex_oscillator()
