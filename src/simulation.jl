function rk4_step(f,u,t,h,tnext)
    k1 = f(u,t)
    k2 = f(u+h/2*k1,t+h/2)
    k3 = f(u+h/2*k2,t+h/2)
    k4 = f(u+h*k3,tnext)
    u+(h/6)*(k1+2*k2+2*k3+k4)
end

"""
    simulate(f, u0, (start, stop); dt)

Fixed-step classical RK4 for a nonstiff system u′ = f(u,t). Shortens all
steps equally to land on stop. Returns sample times and a state-by-time matrix.
"""
function simulate(f,u0,span;dt)
    a,b = Float64.(span)
    isfinite(dt) && dt>0 && a<b || throw(ArgumentError("invalid integration interval or step"))
    n = max(1,ceil(Int,(b-a)/dt))
    t = range(a,b,length=n+1)
    h = step(t)
    U = Matrix{Float64}(undef,length(u0),n+1)
    U[:,1] = u0
    for i in 1:n
        u = U[:,i]
        U[:,i+1] = rk4_step(f,u,t[i],h,t[i+1])
        all(isfinite,view(U,:,i+1)) || error("nonfinite state at step $i")
    end
    (;t,U)
end

"Integrate independent initial states on Julia threads, preserving input order."
function ensemble(f,states,span;dt)
    results = Vector{NamedTuple{(:t,:U)}}(undef,length(states))
    Threads.@threads for i in eachindex(states)
        results[i] = simulate(f,states[i],span;dt)
    end
    results
end

function lorenz(u,t; σ=10.,ρ=28.,β=8/3)
    x,y,z = u
    [σ*(y-x), x*(ρ-z)-y, x*y-β*z]
end

"Rössler flow with adjustable spiral and folding parameters a, b and c."
function rossler(u,t; a=0.2,b=0.2,c=5.7)
    x,y,z = u
    [-y-z, x+a*y, b+z*(x-c)]
end

function chua(u,t; α=15.6,β=28.,m0=-1.143,m1=-0.714)
    x,y,z = u
    diode = m1*x+(m0-m1)*(abs(x+1)-abs(x-1))/2
    [α*(y-x-diode), x-y+z, -β*y]
end

function hindmarsh_rose(u,t; I=3.25,r=0.005)
    x,y,z = u
    [y-x^3+3*x^2-z+I, 1-5*x^2-y, r*(4*(x+1.6)-z)]
end

"Continuous-time Hopfield dynamics with symmetric cosine weights on a discrete ring."
function hopfield_ring(n::Int; gain=4.,τ=1.)
    n>=3 && τ>0 || throw(ArgumentError("invalid ring size or time constant"))
    W = [gain*cospi(2*(i-j)/n)/n for i in 1:n, j in 1:n]
    (u,t) -> (W*tanh.(u)-u)/τ
end

"""
    simulate_disk(fx, fy, u0, span; dt, center=(0.,0.), r=1., n=512, atol=1e-10)

Reject outward flux at sampled boundary points and any saved state outside
the disk. No clipping or reflection is applied. This is a numerical check.
"""
function simulate_disk(fx,fy,u0,span;dt,center=(0.,0.),r=1.,n=512,atol=1e-10)
    check = disk_check(fx,fy;center,r,n,atol)
    check.inward || throw(DomainError(check.maximum_flux,"outward boundary flux"))
    inside(u) = hypot(u[1]-center[1],u[2]-center[2]) <= r+atol
    length(u0)==2 && inside(u0) || throw(ArgumentError("expected planar initial state inside disk"))
    sol = simulate((u,t)->[fx(u...),fy(u...)],u0,span;dt)
    all(inside,eachcol(sol.U)) || throw(DomainError(dt,"orbit escaped disk, check field and step size"))
    sol
end
