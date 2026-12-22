using LinearAlgebra: Diagonal, lu
using SparseArrays: sparse, findnz
using StaticArrays: SVector

# z/(exp(z)-1), continued through z = 0.
bernoulli(z) = iszero(z) ? 1. : z/expm1(z)

"""
    diffusion_generator(b, D, grid...)

For the Ito equation `dX = b(X)dt + σ(X)dW` with diagonal `D = σ²/2`, the probability flux on
axis k is `bₖp − ∂ₖ(Dₖp)`. Holding `bₖ/Dₖ` constant between neighbors gives the
[Scharfetter–Gummel](https://doi.org/10.1109/T-ED.1969.16566) jump rates
`Dₖ(uᵢ)B(∓w)/h²`, with `B(z) = z/(eᶻ−1)` and w the integral of `bₖ/Dₖ` along the edge. The
edge drift is therefore `bₖ − ∂ₖDₖ`, with no derivative of D to supply.

Ranges hold cell centers, and reflecting walls lie half a step beyond their ends. b and D
receive a number in 1D and an SVector in 2D. D is a positive number, one value per axis, or
a function returning either.

Return the sparse generator Q with grid, states and cell volume. Off-diagonal rates are
nonnegative and rows sum to zero. Densities obey `dp/dt = Q'p` and expected values
`df/dt = Q*f`. Errors fall as h² while w is small. Where `abs(w)` exceeds one the rates
approach upwind transport, which adds diffusion near `abs(b)*h/2`. A tiny D on an axis
without noise relies on that limit.
"""
function diffusion_generator(b,D,grid...)
    d = length(grid)
    d in (1,2) && all(r->r isa AbstractRange && length(r)>=2 && step(r)>0 &&
        isfinite(first(r)) && isfinite(last(r)),grid) ||
        throw(ArgumentError("supply one or two increasing uniform ranges"))
    states = [d==1 ? Float64(only(x)) : SVector(Float64.(x)) for x in Iterators.product(grid...)]
    spread(u) = D isa Union{Number,Tuple,AbstractVector} ? D : D(u)
    b0,D0 = b(first(states)),spread(first(states))
    length(b0)==d && (D0 isa Number || length(D0)==d) ||
        throw(DimensionMismatch("drift or diffusion differs from the grid dimension"))
    along(v,k) = v isa Number ? v : v[k]
    ratio(u,k) = along(b(u),k)/along(spread(u),k)
    cells = LinearIndices(states)
    from,to,rates = Int[],Int[],Float64[]
    for k in 1:d
        h,n = Float64(step(grid[k])),length(grid[k])
        for (i,j) in zip(selectdim(cells,k,1:n-1),selectdim(cells,k,2:n))
            u,v = states[i],states[j]
            # Two-point Gauss quadrature is exact for cubic drift, so constant noise in a
            # quartic potential also satisfies detailed balance on the grid.
            w = h/2*sum(s->ratio(u+s*(v-u),k),(.5-√3/6,.5+√3/6))
            Du,Dv = along(spread(u),k),along(spread(v),k)
            isfinite(w) && 0<Du<Inf && 0<Dv<Inf ||
                throw(DomainError(u,"expected finite drift and positive diffusion"))
            append!(from,(i,j))
            append!(to,(j,i))
            append!(rates,(Du*bernoulli(-w)/h^2,Dv*bernoulli(w)/h^2))
        end
    end
    Q = sparse(from,to,rates,length(states),length(states))
    (;Q=Q-Diagonal(vec(sum(Q;dims=2))),grid,states,cell=Float64(prod(step,grid)))
end

function check_density(g,p)
    size(p)==size(g.states) && all(x->0<=x<Inf,p) && any(>(0),p) ||
        throw(ArgumentError("expected a nonnegative density on the grid"))
end

"""
    stationary_density(g)

Solve `Q'p = 0` for the density on the grid of `diffusion_generator`, scaled so that
`sum(p)*g.cell = 1`. [Inverse iteration](https://en.wikipedia.org/wiki/Inverse_iteration)
with a shift near roundoff repeats one sparse factorization until every entry settles, which
also resolves the tails that −log p displays.

When wells exchange probability at a rate near roundoff in the largest rate, their relative
weights are not computable this way and an error is raised.
"""
function stationary_density(g)
    n = length(g.states)
    F = lu(Diagonal(fill(eps()*maximum(abs,g.Q),n))-sparse(transpose(g.Q)))
    # An uneven start exposes slow exchange that symmetric wells would hide.
    p = collect(1.:n)
    for k in 1:40
        q = F\p
        q ./= sum(q)*g.cell
        change = abs.(q-p)
        p = q
        # Only far tails need many solves. A bulk that still drifts will settle on wrong weights.
        k>3 && sum(change)*g.cell>1e-6 && break
        all(change .<= 1e-6 .* q) && return reshape(p,size(g.states))
    end
    error("stationary density unresolved, the slowest relaxation is near roundoff")
end

# Solve M*x = source on the free cells, holding the other entries of x.
function solve_outside!(x,M,free,source=0.)
    any(free) && (x[free] = M[free,free]\(source .- (M*x)[free]))
    x
end

"""
    committor(g, A, B)

The probability q(u) of reaching B before A solves `Q*q = 0` between the sets, with `q = 0`
on A and `q = 1` on B. A and B are predicates on a state, as in `u -> u[1] < -1`. Their
boundaries are resolved only to the grid, an error of order h unless they pass through cell
centers. See [transition path theory](https://doi.org/10.1137/070699500).

An error is raised if a deep well outside both sets holds paths too long to resolve q.
"""
function committor(g,A,B)
    a,b = vec(A.(g.states)),vec(B.(g.states))
    any(a) && any(b) && !any(a .& b) ||
        throw(ArgumentError("A and B must be disjoint and each contain a grid state"))
    mean_passage(g,u->A(u) || B(u)) # Raises the error above.
    reshape(solve_outside!(Float64.(b),g.Q,.!(a .| b)),size(g.states))
end

"""
    mean_passage(g, B)

The [mean time](https://en.wikipedia.org/wiki/First-hitting-time_model) τ(u) to first enter
the set where the predicate B holds solves `Q*τ = −1` outside B with `τ = 0` inside. Paths
reflect at the walls of the grid, so the box must be large enough not to matter.

The longest time also bounds how much the solve amplifies roundoff in the rates. An error is
raised when that could reach one percent.
"""
function mean_passage(g,B)
    b = vec(B.(g.states))
    any(b) || throw(ArgumentError("B contains no grid state"))
    τ = solve_outside!(zeros(length(b)),g.Q,.!b,-1.)
    eps()*maximum(abs,g.Q)*maximum(abs,τ)<.01 || error("passage too slow to resolve")
    reshape(τ,size(g.states))
end

# F[i,j] is the net flow from cell i to j. Half of it times the displacement, summed over
# neighbors, averages the currents through opposite faces.
function cell_current(g,F)
    out = vec(sum(F;dims=2))
    ntuple(length(g.grid)) do k
        x = [u[k] for u in vec(g.states)]
        reshape((F*x .- x.*out)./2,size(g.states))
    end
end

"""
    probability_current(g, p)

Average the net flows `pᵢQᵢⱼ − pⱼQⱼᵢ` through opposite faces of each cell to estimate
`Jₖ = bₖp − ∂ₖ(Dₖp)`. Return one array per axis with the shape of p. A stationary current
vanishes for a reversible system and otherwise circulates without divergence.
"""
function probability_current(g,p)
    check_density(g,p)
    K = Diagonal(vec(p))*g.Q
    # Under detailed balance only roundoff is left, and it is not a current.
    cell_current(g,map((a,c)->abs(a-c)<=1e-12*(a+c) ? 0. : a-c,K,sparse(transpose(K))))
end

"""
    reactive_current(g, p, A, B)

[Transition path theory](https://doi.org/10.1137/070699500) keeps only the pieces of a
stationary path that last left A and next reach B. Their flow is
`pᵢq⁻ᵢQᵢⱼq⁺ⱼ − pⱼq⁻ⱼQⱼᵢq⁺ᵢ`. Here q⁺ is the `committor` and q⁻, the probability of having
come from A rather than B, is the committor of the time-reversed process with rates
`pⱼQⱼᵢ/pᵢ`. Only a reversible system has `q⁻ = 1 − q⁺`.

p must be the stationary density of g. Return the cell-centered current per axis, the
forward and backward committors, and the rate of A to B transitions per unit time. The
backward committor is NaN where p underflows to zero.
"""
function reactive_current(g,p,A,B)
    check_density(g,p)
    forward = committor(g,A,B)
    a,b = vec(A.(g.states)),vec(B.(g.states))
    # Solving for p q⁻ avoids dividing by the small densities in the tails.
    y = solve_outside!(vec(p).*a,sparse(transpose(g.Q)),.!(a .| b))
    # Without the parentheses this triple product would return a dense matrix.
    K = Diagonal(y)*(g.Q*Diagonal(vec(forward)))
    current = cell_current(g,K-sparse(transpose(K)))
    (;current,forward,backward=reshape(y,size(p))./p,rate=sum(K[a,:])*g.cell)
end

"""
    entropy_production(g, p)

[Schnakenberg's formula](https://doi.org/10.1103/RevModPhys.48.571) sums
`(Kᵢⱼ − Kⱼᵢ) log(Kᵢⱼ/Kⱼᵢ)` over neighboring pairs, with `Kᵢⱼ = pᵢQᵢⱼ`. For a stationary p
this measures irreversibility per unit time in units of Boltzmann's constant, and it is zero
under detailed balance.

Return the total and a density per unit volume, which gives half of each pair to each cell.
The grid value approaches the integral of `Σₖ Jₖ²/(Dₖp)` as h falls. It is infinite when
populated cells exchange probability in one direction only, as on an axis without noise or
where `abs(b)*h/D` exceeds 700.
"""
function entropy_production(g,p)
    check_density(g,p)
    K = Diagonal(vec(p))*g.Q
    density = zeros(size(p))
    least = 1e-20maximum(K)
    for (i,j,a) in zip(findnz(K)...)
        c = K[j,i]
        # Skip the diagonal, and empty tails where an underflow would look like a one-way rate.
        max(a,c)>least && (density[i] += (a-c)*log(a/c)/2)
    end
    (;total=sum(density)*g.cell,density)
end

"""
    drift_diffusion(t, U, edges...; min_count=10)

Estimate Ito coefficients from paths by
[Kramers–Moyal](https://en.wikipedia.org/wiki/Kramers%E2%80%93Moyal_expansion) conditional
moments. Among steps Δx starting in a bin, the drift is `ΣΔx/ΣΔt` and D is the mean of
`(Δx − drift*Δt)²/(2Δt)` with one degree of freedom removed.

U is one state by time matrix, or a vector of them sharing t or with one time vector each.
No step joins two paths. Supply increasing bin edges for one or two coordinates, with each
bin closed on the left. Return one drift and D array per axis, counts and bin centers.
Bins with fewer than min_count steps are `missing`.

Both estimates carry a bias of order Δt that more data does not remove, plus one from the
bin width. Compare several strides before trusting them. Noise correlated between axes is
not reported.
"""
function drift_diffusion(t,U,edges...;min_count::Int=10)
    d = length(edges)
    d in (1,2) && min_count>=2 &&
        all(e->length(e)>=2 && all(isfinite,e) && all(diff(e).>0),edges) ||
        throw(ArgumentError("supply one or two increasing edge vectors and min_count >= 2"))
    paths = U isa AbstractMatrix ? [U] : U
    times = first(t) isa Number ? fill(t,length(paths)) : t
    length(times)==length(paths) && all(zip(times,paths)) do (s,X)
        size(X)==(d,length(s)) && all(isfinite,X) && all(isfinite,s) && all(diff(s).>0)
    end || throw(ArgumentError("expected finite paths with one column per increasing time"))
    counts = zeros(Int,map(e->length(e)-1,edges))
    elapsed = zeros(size(counts))
    moved,squared = [[zeros(size(counts)) for _ in 1:d] for _ in 1:2]
    for (s,X) in zip(times,paths), i in 1:length(s)-1
        bin = ntuple(k->searchsortedlast(edges[k],X[k,i]),d)
        checkbounds(Bool,counts,bin...) || continue
        dt = s[i+1]-s[i]
        counts[bin...] += 1
        elapsed[bin...] += dt
        for k in 1:d
            dx = X[k,i+1]-X[k,i]
            moved[k][bin...] += dx
            squared[k][bin...] += dx^2/dt
        end
    end
    keep(x) = ifelse.(counts .>= min_count,x,missing)
    drift = ntuple(k->keep(moved[k]./elapsed),d)
    D = ntuple(k->keep((squared[k] .- moved[k].^2 ./elapsed)./(2 .* (counts .- 1))),d)
    (;drift,D,counts,grid=map(e->(e[1:end-1]+e[2:end])/2,edges))
end

"""
    landscape_plot(g, p; cap=12., current=nothing, q=nothing, paths=(), arrows=16)

Show the effective potential `−log(p/maximum(p))` of a planar density, capped at a finite
height so that empty regions stay on scale. Optionally draw arrows for a `current` from
`probability_current` or `reactive_current`, whose length grows as the square root of the
current, the level `q = 1/2` of a `committor`, and state by time `paths`. Arrows are scaled
to the largest one, so check its size before reading a pattern into a weak current. GR draws
heads of a fixed size, so keep `arrows` below about 18 per axis in small panels.

With constant noise D = ε, ε times this height approaches the
[Freidlin–Wentzell](https://en.wikipedia.org/wiki/Freidlin%E2%80%93Wentzell_theorem)
quasipotential only as ε vanishes. The scale is that of U when `b = −∇U`, half the value from
the action `∫abs(ẋ − b)²dt/2`. At finite noise it is an approximation, and in a nonreversible
system its gradient does not give the drift.
"""
function landscape_plot(g,p;cap=12.,current=nothing,q=nothing,paths=(),arrows::Int=16,
                        title="Effective potential")
    check_density(g,p)
    length(g.grid)==2 && 0<cap<Inf && arrows>0 ||
        throw(ArgumentError("expected a planar grid, a positive finite cap and arrows"))
    x,y = g.grid
    height = permutedims(min.(-log.(p./maximum(p)),cap))
    fig = plotInit(;title,xlabel="x",ylabel="y",xlims=extrema(x),ylims=extrema(y))
    heatmap!(fig,x,y,height;color=cgrad([cgrad(:magma)[s] for s in range(.8,0,length=128)]),
             clims=(0,cap),colorbar=true,colorbar_title="−log(p / max p)")
    contour!(fig,x,y,height;levels=range(0,cap,length=13)[2:end-1],color=LAVENDER,alpha=.3,
             lw=.7,colorbar_entry=false)
    for U in (paths isa AbstractMatrix ? (paths,) : paths)
        plot!(fig,U[1,:],U[2,:];color="#b47bf1",lw=1.2)
    end
    if !isnothing(q)
        contour!(fig,x,y,permutedims(q);levels=[.5],color="#fff1ac",lw=2.5,colorbar_entry=false)
    end
    isnothing(current) || current_arrows!(fig,x,y,current,arrows)
    fig
end

function current_arrows!(fig,x,y,current,n)
    i,j = [cld(s,2):s:length(r) for (r,s) in ((r,cld(length(r),n)) for r in (x,y))]
    X,Y = vec([a for a in x[i],_ in j]),vec([b for _ in i,b in y[j]])
    dx,dy = [vec(J[i,j]) for J in current]
    # Sizes are measured in gaps between arrows, so the axes may carry different units.
    gaps = max.(abs.(dx)./(step(i)*step(x)),abs.(dy)./(step(j)*step(y)))
    keep = findall(>(.02maximum(gaps)),gaps)
    isempty(keep) && return fig
    s = 1.1 ./ sqrt.(gaps[keep].*maximum(gaps))
    quiver!(fig,X[keep],Y[keep];quiver=(s.*dx[keep],s.*dy[keep]),color=LAVENDER,lw=1.4)
end
