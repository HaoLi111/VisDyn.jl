using LinearAlgebra: qr, diag, norm, opnorm, I, Diagonal, UpperTriangular
using Random: Xoshiro, randn

"""
    tangent_spectrum(step,u0; k,blocks,interval,warmup=100,substeps=1,delta=1e-6,
                     jvp=nothing,vectors=false,seed=1)

Let J be the Jacobian of one step. Push k perturbations v through
`J*v ≈ (step(u+h*v) - step(u-h*v))/2h`, where h is delta times the largest state norm met so
far, and [factor the frame as QR](https://arxiv.org/abs/1212.3961) after every substeps
steps. The exponents average `log(abs(Rᵢᵢ))` per unit time, where interval is the time of
one step.

`lyapunov_spectrum` and `spectrum_trace` integrate the linearized flow of an ODE field.
Here step(u) -> next u can be any deterministic solver, map or neural emulator, and u may
have any shape. Complex entries count as two real coordinates. Supply jvp(u,v) for an exact
derivative, for example when a step wraps around a torus.

After warmup blocks, return block times t, per-block rates, their running averages and the
final exponents. With vectors=true also keep the states U and the factors Q and R of every
block for `covariant_vectors`, which stores k copies of the state per block.

At the default delta the differences carry a relative error near 1e-9 in Float64, so
directions that shrink by more than this in one block return noise. Choose shorter blocks or
supply jvp to go further. A step that computes in Float32 needs delta near 5e-3, even if it
accepts and returns Float64.
"""
function tangent_spectrum(step,u0;k::Int,blocks::Int,interval,warmup::Int=100,substeps::Int=1,
                          delta=1e-6,jvp=nothing,vectors=false,seed=1)
    T = float(eltype(u0))
    S = real(T)
    coordinates(u) = Vector{S}(vec(reinterpret(real(eltype(u)),collect(u))))
    field(x) = reshape(collect(reinterpret(T,x)),size(u0))
    advance(x) = coordinates(step(field(x)))
    x = coordinates(u0)
    n = length(x)
    1<=k<=n && blocks>0 && warmup>=0 && substeps>0 && isfinite(interval) && interval>0 ||
        throw(ArgumentError("invalid tangent schedule"))
    # Below sqrt(eps) rounding costs more than the truncation it saves.
    isnothing(jvp) && !(sqrt(eps(S))<=delta<1) &&
        throw(ArgumentError("delta is too small or large for $S states"))
    first_step = step(field(x))
    size(first_step)==size(u0) && length(coordinates(first_step))==n ||
        throw(DimensionMismatch("step changed the state shape or number type"))
    function push_forward(x,v,h)
        isnothing(jvp) || return coordinates(jvp(field(x),field(v)))
        (advance(x+h*v)-advance(x-h*v))/2h
    end
    # The current norm alone would lose the difference to rounding when a state nears zero.
    scale = norm(x)
    # A random frame avoids starting inside an invariant subspace.
    Q = Matrix(qr(randn(Xoshiro(seed),S,n,k)).Q)
    rates = Matrix{Float64}(undef,k,blocks)
    saved = vectors ? blocks : 0
    U = Array{T}(undef,size(u0)...,saved)
    Qs,Rs = Array{S}(undef,n,k,saved),Array{S}(undef,k,k,saved)
    for b in 1-warmup:blocks
        for _ in 1:substeps
            h = S(delta)*(iszero(scale) ? 1 : scale)
            Q = stack(v->push_forward(x,v,h),eachcol(Q))
            x = advance(x)
            scale = max(scale,norm(x))
        end
        F = qr(Q)
        Q = Matrix(F.Q)
        growth = log.(abs.(diag(F.R)))./(interval*substeps)
        all(isfinite,x) && all(isfinite,growth) || error("nonfinite state or growth at block $b")
        b>0 || continue
        rates[:,b] = growth
        if vectors
            selectdim(U,ndims(U),b) .= field(x)
            Qs[:,:,b],Rs[:,:,b] = Q,F.R
        end
    end
    running = cumsum(rates;dims=2)./(1:blocks)'
    trace = (;t=interval*substeps*(1:blocks),rates,running,exponents=running[:,end])
    vectors ? (;trace...,U,Q=Qs,R=Rs) : trace
end

"""
    covariant_vectors(trace; discard=size(trace.rates,2)÷4,split=count(>(0),trace.exponents))

Column j of `V = Q*C` is the perturbation that grows at the jth exponent both forward and
backward in time, and one block maps it onto column j of the next. The
[Ginelli backward pass](https://arxiv.org/abs/0706.0510) starts from any upper triangular C
at the last block, repeats `C ← R⁻¹C` and rescales the columns to unit length.

Use a trace saved with vectors=true. Return t, vectors shaped like the state with axes for
the exponent index and block, and per block the minimum angle in radians between the span of
the first split vectors and the span of the others. Angles near zero mean near tangency of
the two subspaces.

The last discard blocks are the backward transient and are dropped. The forward transient
must already be gone, which is the job of warmup in `tangent_spectrum`. Both transients
decay at the gap between neighboring exponents, so vectors of nearly equal exponents are not
resolved individually. Zero exponents have an arbitrary computed sign, so set split for
flows. With k below the state dimension the angle only bounds the full one from above.
"""
function covariant_vectors(trace;discard::Int=size(trace.rates,2)÷4,
                           split::Int=count(>(0),trace.exponents))
    hasproperty(trace,:Q) || throw(ArgumentError("rerun tangent_spectrum with vectors=true"))
    n,k,blocks = size(trace.Q)
    0<=discard<blocks || throw(ArgumentError("discard fewer blocks than the trace has"))
    1<=split<k || throw(ArgumentError("choose a split with vectors on both sides"))
    kept = blocks-discard
    V = Array{Float64}(undef,n,k,kept)
    angles = Vector{Float64}(undef,kept)
    lead,rest = 1:split,split+1:k
    C = UpperTriangular(Matrix(1.0I,k,k))
    for b in blocks:-1:1
        if b<=kept
            V[:,:,b] = trace.Q[:,:,b]*C
            # In the Q basis the first subspace is spanned by the first split axes, so this
            # ratio of blocks is the largest cotangent between the two subspaces.
            angles[b] = acot(opnorm(C[lead,rest]/UpperTriangular(C[rest,rest])))
        end
        C = UpperTriangular(trace.R[:,:,b])\C
        C = C*Diagonal(inv.(norm.(eachcol(C))))
    end
    T = eltype(trace.U)<:Complex ? ComplexF64 : Float64
    vectors = reshape(collect(reinterpret(T,V)),size(trace.U)[1:end-1]...,k,kept)
    (;t=trace.t[1:kept],vectors,angles,split)
end

"""
    tangent_plot(trace; angles=nothing)

Show the exponents from `tangent_spectrum` around a dashed zero line, beside their running
averages. The title gives the `kaplan_yorke` dimension, or a lower bound when the k
exponents have a nonnegative sum. Pass angles from `covariant_vectors` to add their
histogram.
"""
function tangent_plot(trace;angles=nothing)
    λ = trace.exponents
    k = length(λ)
    colors = [palette_vis()[.98-.7*(i-1)/max(k-1,1)] for i in 1:k]
    bound = sum(λ)<0 ? "" : "≥ "
    a = plotInit(title="Kaplan–Yorke dimension   $bound$(round(kaplan_yorke(λ),digits=3))",
                 xlabel="index",ylabel="growth / time",xlims=(.5,k+.5),xticks=1:cld(k,10):k)
    hline!(a,[0.];color=LAVENDER,linestyle=:dash)
    scatter!(a,1:k,λ;color=colors,markersize=6,markerstrokewidth=0)
    b = plotInit(title="Running estimates",xlabel="time",ylabel="growth / time")
    hline!(b,[0.];color=LAVENDER,linestyle=:dash)
    plot!(b,trace.t,trace.running';color=permutedims(colors),linewidth=1.7)
    isnothing(angles) && return paired(a,b)
    c = plotInit(title="Subspace angle",xlabel="minimum angle",ylabel="fraction of blocks",
                 xlims=(0,π/2),xticks=([0,π/4,π/2],["0","π/4","π/2"]))
    # Bins exclude their right edge, which must not drop exactly orthogonal subspaces.
    histogram!(c,angles;bins=range(0,nextfloat(π/2),length=46),normalize=:probability,
               color="#b47bf1",linecolor=:black)
    plot(a,b,c;layout=(1,3),size=(1380,460),background_color=:black)
end
