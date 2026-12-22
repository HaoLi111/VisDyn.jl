using FourierFlows, FFTW, VisDyn
using FourierFlows: CPU, GPU, Equation, Problem, EmptyVars, EmptyParams

# Each model takes the spectral tools s and returns the two halves of
#   d(Fu)/dt = linear .* Fu + nonlinear(Fu).
# s.F and s.Fi transform between u and its Fourier coefficients. s.k holds one angular
# wavenumber array per axis and s.k2 their squared sum. All arrays live on one device,
# so the same line of model code runs on CPU and GPU.
species(u,i) = selectdim(u,ndims(u),i)
join_species(us...) = cat(us...;dims=ndims(first(us))+1)

"""
    stepper(model, u0, L; dt, substeps=1, device=CPU(), keep=2/3)

Return `step(u)`, which advances a periodic field by `dt*substeps` with the
[FourierFlows](https://fourierflows.github.io/FourierFlowsDocumentation/stable/) ETDRK4
scheme. L holds one period per spatial axis, a number in 1D and a tuple in 2D. An extra last
axis of u0 holds chemical species. Only the lowest fraction `keep` of the wavenumbers is
retained, which removes aliasing from quadratic products at 2/3 and from cubic products at
1/2. The nonlinear part is explicit and limits dt, so halve dt to check a result.
"""
function stepper(model,u0,L;dt,substeps=1,device=CPU(),keep=2/3)
    array = device isa GPU ? FourierFlows.CuArray : Array
    d,n = length(L),size(u0)
    length(n)-d in (0,1) || throw(ArgumentError("supply one period per spatial axis"))
    u = array(float.(u0))
    F = u isa AbstractArray{<:Real} ? plan_rfft(u,1:d) : plan_fft(u,1:d)
    Fi = inv(F)
    waves = ntuple(d) do i
        m = n[i]
        k = i==1 && eltype(u)<:Real ? rfftfreq(m,m) : fftfreq(m,m)
        reshape(collect(k),ntuple(j->j==i ? length(k) : 1,d))
    end
    mask = array(Float64.(reduce((a,b)->a .& b,[abs.(k).<keep*n[i]/2 for (i,k) in enumerate(waves)])))
    k = ntuple(i->array(2π/L[i] .* waves[i]),d)
    # Inverse real transforms overwrite their input, so hand them a copy.
    s = (;k,k2=reduce((a,b)->a .+ b,map(q->q.^2,k)),F=a->F*a,Fi=a->Fi*copy(a))
    m = model(s)
    N!(N,w,args...) = (N .= mask .* m.nonlinear(w); nothing)
    linear = m.linear .* fill!(similar(mask,size(F*u)),1)
    # Required by the API, although the model supplies its own waves. The constructor resets
    # the global FFTW thread count unless told to keep it.
    grid = OneDGrid(device;nx=8,Lx=1.,nthreads=FFTW.get_num_threads())
    prob = Problem(Equation(linear,N!,grid),"ETDRK4",dt,grid,EmptyVars(),EmptyParams())
    function step(u)
        # A real field stores its kx = 0 modes twice in 2D. Roundoff between the copies is
        # unseen by the nonlinear term and would grow at the linear rate. Returning to real
        # space every 50 steps removes it.
        for batch in Iterators.partition(1:substeps,50)
            prob.sol .= mask .* s.F(array(u))
            stepforward!(prob,length(batch))
            u = s.Fi(prob.sol)
        end
        u
    end
end

"""
    evolve(model, u0, L; T, dt, frames=100, kwargs...)

Save `frames+1` equally spaced snapshots on [0,T]. Time is the last axis of U.
"""
function evolve(model,u0,L;T,dt,frames=100,kwargs...)
    substeps = max(1,ceil(Int,T/frames/dt))
    h = T/frames
    rollout(stepper(model,u0,L;dt=h/substeps,substeps,kwargs...),u0,frames;dt=h)
end
axis(n,L) = range(0.,L;length=n+1)[1:n]

# Gradient flow of entropy. Linear flux down the gradient, constant diffusivity D.
heat(;D=1.) = s->(;linear=-D.*s.k2,nonlinear=w->zero(w))

# Advection steepens a front until viscosity ν balances it.
burgers(;ν=.05) = s->(;linear=-ν.*s.k2,nonlinear=w->-im.*s.k[1].*s.F(s.Fi(w).^2 ./2))

"""
    reaction_diffusion(rates, D...)

Mass-action or logistic kinetics `rates(u,v,...)` with one constant diffusivity per
species. The same pointwise function gives nullclines, the Jacobian for a dispersion
curve and the PDE.
"""
reaction_diffusion(rates,D) = s->(;linear=-D.*s.k2,nonlinear=w->s.F(rates.(s.Fi(w))))
function reaction_diffusion(rates,D...)
    function (s)
        function nonlinear(w)
            u = s.Fi(w)
            r = rates.((species(u,i) for i in eachindex(D))...)
            s.F(join_species((getindex.(r,i) for i in eachindex(D))...))
        end
        (;linear=join_species((-d.*s.k2 for d in D)...),nonlinear)
    end
end

# Feed F replenishes u, the autocatalyst v converts it and decays at rate F+k.
gray_scott(u,v;F=.037,k=.06) = (-u*v^2+F*(1-u), u*v^2-(F+k)*v)
# Uniform state (a+b, b/(a+b)^2). Unequal diffusion destabilizes a finite wavelength.
schnakenberg(u,v;a=.1,b=.9) = (a-u+u^2*v, b-u^2*v)
# Uniform state (A, B/A). The kinetics alone oscillate for B > 1+A^2.
brusselator(u,v;A=1.,B=3.) = (A-(B+1)*u+u^2*v, B*u-u^2*v)
# Logistic growth. Fronts from localized data approach speed 2sqrt(Dr).
fisher(u;r=1.) = r*u*(1-u)
# Two preferred phases ±1. The amount of each phase can change.
bistable(u) = u-u^3

# Phase separation with conserved mean, u′ = Δ(u³-u-γΔu).
cahn_hilliard(;γ=.01) = s->(;linear=s.k2.-γ.*s.k2.^2,nonlinear=w->-s.k2.*s.F(s.Fi(w).^3))

# Finite-wavenumber instability, u′ = -(1+Δ)²u+λu+νu²-u³.
swift_hohenberg(;λ=.2,ν=0.) =
    s->(;linear=λ.-(1 .-s.k2).^2,nonlinear=w->(u=s.Fi(w); s.F(ν.*u.^2 .-u.^3)))

# Cubic Schrödinger equation iψ′ = -Δψ/2+Vψ+κ|ψ|²ψ. Negative κ focuses.
schrodinger(;κ=-1.,V=0.) =
    s->(;linear=-.5im.*s.k2,nonlinear=w->(ψ=s.Fi(w); -im.*s.F((V.+κ.*abs2.(ψ)).*ψ)))

# Flame-front slope in 1D. Long waves grow, short waves decay and advection links them.
kuramoto_sivashinsky() =
    s->(;linear=s.k2.-s.k2.^2,nonlinear=w->-im.*s.k[1].*s.F(s.Fi(w).^2 ./2))
# The front height in any dimension, h′ = -Δh-Δ²h-|∇h|²/2, without its uniform drift.
function flame_front()
    function (s)
        moving = s.k2.>0
        energy(w,k) = s.F(s.Fi(im.*k.*w).^2 ./2)
        (;linear=s.k2.-s.k2.^2,nonlinear=w->-moving.*sum(k->energy(w,k),s.k))
    end
end

"""
    navier_stokes(; ν, drag=0., forcing=0.)

Incompressible 2D flow in vorticity form, `ω′ = -v⋅∇ω+νΔω-drag*ω+forcing`. The stream
function solves `-Δψ = ω`, and `v = (∂ψ/∂y, -∂ψ/∂x)` is divergence free by construction.
"""
function navier_stokes(;ν,drag=0.,forcing=0.)
    function (s)
        kx,ky = s.k
        inverse = ifelse.(s.k2.>0,1 ./max.(s.k2,eps()),0.)
        function nonlinear(w)
            ψ = inverse.*w
            ω = s.Fi(w)
            flux(q) = s.F(s.Fi(q).*ω)
            force = forcing isa Number ? 0. : s.F(forcing)
            -im.*kx.*flux(im.*ky.*ψ).+im.*ky.*flux(im.*kx.*ψ).+force
        end
        (;linear=-ν.*s.k2.-drag,nonlinear)
    end
end
