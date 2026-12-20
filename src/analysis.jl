"Point at angle θ on a positively oriented circle."
function circularCycle(θ; center=(0.,0.), r=1.)
    isfinite(r) && r > 0 || throw(ArgumentError("expected positive finite radius"))
    [center[1]+r*cos(θ), center[2]+r*sin(θ)]
end

# Use a half-open interval so a root at a shared endpoint appears once.
function crossings(g, angles, values, point)
    roots = Vector{Float64}[]
    for i in 1:length(angles)-1
        a,b = angles[i:i+1]
        v,w = values[i:i+1]
        if iszero(v)
            push!(roots,point(a))
        elseif !iszero(w) && signbit(v) != signbit(w)
            for _ in 1:45
                mid = (a+b)/2
                if signbit(g(point(mid)...)) == signbit(v)
                    a = mid
                else
                    b = mid
                end
            end
            push!(roots,point((a+b)/2))
        end
    end
    roots
end

"""
    circle_scan(fx, fy; center=(0,0), r=1, n=512, direction=1, atol=1e-10)

Sample a planar field, bracket component zeros and unwrap field angle in turns.
A nonzero index implies a zero inside for a continuous field. Increase n to
check resolution. Sampled near-zeros and ambiguous half-turns raise DomainError.
"""
function circle_scan(fx,fy; center=(0.,0.), r=1., n::Int=512, direction=1, atol=1e-10)
    n >= 4 && direction in (-1,1) && atol >= 0 || throw(ArgumentError("invalid scan options"))
    point(θ) = circularCycle(θ; center,r)
    θ = collect(range(0, direction*2π,length=n+1))
    points = point.(θ)
    points[end] = copy(first(points))
    dx = [fx(p...) for p in points]
    dy = [fy(p...) for p in points]
    speed = hypot.(dx,dy)
    all(s -> isfinite(s) && s > atol,speed) || throw(DomainError(minimum(speed),"undefined field direction"))
    increments = rem2pi.(diff(atan.(dy,dx)),RoundNearest)
    any(x -> abs(x) ≈ π,increments) && throw(DomainError(n,"ambiguous rotation, refine the circle"))
    turns = [0.; cumsum(increments)./(2π)]
    (;θ,points,dx,dy,turns,index=round(Int,last(turns)),
      xzeros=crossings(fx,θ,dx,point), yzeros=crossings(fy,θ,dy,point))
end

winding_number(fx,fy; kwargs...) = circle_scan(fx,fy;kwargs...).index

"""
Check sampled outward flux on a circle. For locally Lipschitz autonomous
dynamics, nonpositive flux everywhere suffices for forward invariance.
"""
function disk_check(fx,fy; center=(0.,0.), r=1., n=512, atol=1e-10)
    n >= 4 && atol >= 0 || throw(ArgumentError("invalid boundary options"))
    flux = map(0:n-1) do i
        θ = 2π*i/n
        p = circularCycle(θ;center,r)
        cos(θ)*fx(p...) + sin(θ)*fy(p...)
    end
    (; maximum_flux=maximum(flux), inward=maximum(flux)<=atol,
       tangent=maximum(abs,flux)<=atol)
end

"Times of sampled re-entry into an ε-ball after leaving it. States are columns."
function recurrence_times(t,U; ε=0.01)
    ε > 0 && length(t)==size(U,2) && !isempty(t) && all(diff(t).>0) ||
        throw(ArgumentError("expected positive radius and increasing sample times"))
    outside = false
    times = eltype(t)[]
    for i in 2:length(t)
        inside = sum(abs2,U[:,i]-U[:,1]) <= ε^2
        outside && inside && push!(times,t[i])
        outside = !inside
    end
    times
end

"Linearly interpolated upward crossings of a scalar section g(state)=0."
function section_returns(t,U,g)
    length(t)==size(U,2) && !isempty(t) && all(diff(t).>0) || throw(ArgumentError("invalid times"))
    s = map(g,eachcol(U))
    [t[i]-s[i]*(t[i+1]-t[i])/(s[i+1]-s[i]) for i in 1:length(t)-1 if s[i]<0<=s[i+1]]
end
