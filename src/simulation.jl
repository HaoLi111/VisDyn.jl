function rk4_step(f,u,t,h,tnext)
    k1 = f(u,t)
    k2 = f(u+h/2*k1,t+h/2)
    k3 = f(u+h/2*k2,t+h/2)
    k4 = f(u+h*k3,tnext)
    u+(h/6)*(k1+2*k2+2*k3+k4)
end

"""
    simulate(f, u0, (start, stop); dt)

For a nonstiff ODE `u′ = f(u,t)`, classical
[RK4](https://mathworld.wolfram.com/Runge-KuttaMethod.html) samples the slope at the start,
twice near the midpoint and at the end. The update is `u + h(k₁ + 2k₂ + 2k₃ + k₄)/6`, with
equal steps `h ≤ dt` chosen to reach `stop` exactly.

Return `(; t, U)`, where column `U[:,i]` is the state at `t[i]`.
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

"""
    ensemble(f, states, span; dt)

Solve the same ODE from each initial state using `simulate` on Julia threads. Result `i`
belongs to `states[i]` regardless of completion order, so the field must be thread-safe.
"""
function ensemble(f,states,span;dt)
    results = Vector{NamedTuple{(:t,:U)}}(undef,length(states))
    Threads.@threads for i in eachindex(states)
        results[i] = simulate(f,states[i],span;dt)
    end
    results
end

"""
    lorenz(u, t; σ=10., ρ=28., β=8/3)

The [Lorenz equations](https://mathworld.wolfram.com/LorenzAttractor.html) return
`[σ(y−x), x(ρ−z)−y, xy−βz]` for `u = [x,y,z]`. Vary ρ to see how the feedback between x and
z changes the orbit.
"""
function lorenz(u,t; σ=10.,ρ=28.,β=8/3)
    x,y,z = u
    [σ*(y-x), x*(ρ-z)-y, x*y-β*z]
end

"""
    rossler(u, t; a=0.2, b=0.2, c=5.7)

The [Rössler field](https://mathworld.wolfram.com/RoesslerAttractor.html) is
`[−y−z, x+ay, b+z(x−c)]`. The first two components drive rotation while x crossing c changes
the sign of the growth term multiplying z.
"""
function rossler(u,t; a=0.2,b=0.2,c=5.7)
    x,y,z = u
    [-y-z, x+a*y, b+z*(x-c)]
end

"""
    chua(u, t; α=15.6, β=28., m0=-1.143, m1=-0.714)

[Chua’s circuit](https://en.wikipedia.org/wiki/Chua%27s_circuit) returns
`[α(y−x−h(x)), x−y+z, −βy]`. The continuous diode law `h(x) = m1*x + (m0−m1)*clamp(x,−1,1)`
switches slope at ±1.
"""
function chua(u,t; α=15.6,β=28.,m0=-1.143,m1=-0.714)
    x,y,z = u
    diode = m1*x+(m0-m1)*(abs(x+1)-abs(x-1))/2
    [α*(y-x-diode), x-y+z, -β*y]
end

"""
    hindmarsh_rose(u, t; I=3.25, r=0.005)

The [Hindmarsh–Rose neuron](https://en.wikipedia.org/wiki/Hindmarsh%E2%80%93Rose_model)
evolves voltage x and recovery y by `x′ = y−x³+3x²−z+I` and `y′ = 1−5x²−y`. With small r,
`z′ = r(4(x+1.6)−z)` slowly changes the drive between bursts.
"""
function hindmarsh_rose(u,t; I=3.25,r=0.005)
    x,y,z = u
    [y-x^3+3*x^2-z+I, 1-5*x^2-y, r*(4*(x+1.6)-z)]
end

"""
    hopfield_ring(n; gain=4., τ=1.)

Build a [Hopfield](https://en.wikipedia.org/wiki/Hopfield_network) field
`u′ = (W tanh(u) − u)/τ` for use with `simulate`. Weights `W[i,j] = gain*cos(2π(i−j)/n)/n`
couple nearby neurons positively and opposite neurons negatively for positive gain.
"""
function hopfield_ring(n::Int; gain=4.,τ=1.)
    n>=3 && τ>0 || throw(ArgumentError("invalid ring size or time constant"))
    W = [gain*cospi(2*(i-j)/n)/n for i in 1:n, j in 1:n]
    (u,t) -> (W*tanh.(u)-u)/τ
end

"""
    simulate_disk(fx, fy, u0, span; dt, center=(0.,0.), r=1., n=512, atol=1e-10)

The boundary test samples `n̂ ⋅ f`, the velocity along the outward unit normal. Each RK4
state must also satisfy `‖u−center‖ ≤ r + atol`.

Reject outward flux at sampled boundary points and any saved state outside the disk. No
clipping or reflection is applied. This is a numerical check.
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

"""
    state_grid(axes...; region=:all)

Return a vector of Float64 states for `ensemble`, with the first axis varying fastest.
Each axis must be finite and strictly monotone. A point is on the boundary when any
coordinate is at either endpoint, including a fixed (singleton) axis. Select
`:boundary` or `:interior` to restrict the product. Use `stack(states)` for a matrix
with one state per column, as used by `nullcline_scan`.
"""
function state_grid(grid...;region=:all)
    isempty(grid) && throw(ArgumentError("expected at least one axis"))
    region in (:all,:boundary,:interior) || throw(ArgumentError("unknown region"))
    for axis in grid
        !isempty(axis) && all(isfinite,axis) && (issorted(axis) || issorted(axis;rev=true)) &&
            allunique(axis) || throw(ArgumentError("expected strictly monotone finite axes"))
    end
    boundary(u) = any(i -> u[i] == first(grid[i]) || u[i] == last(grid[i]),eachindex(u))
    states = [collect(Float64,u) for u in Iterators.product(grid...)
              if region == :all || boundary(u) == (region == :boundary)]
    isempty(states) && throw(ArgumentError("no starting points in selected region"))
    states
end
