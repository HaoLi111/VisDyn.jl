import Distances
import MultipleTesting
import Random
using LinearAlgebra: dot

# Inner product of two empirical Gaussian kernel mean embeddings. Block the
# distance matrix so doubling the observation window doesn't quadruple storage.
function path_kernel(X,Y,h)
    total = 0.0
    for i in 1:256:size(X,2), j in 1:256:size(Y,2)
        A = @view X[:,i:min(i+255,end)]
        B = @view Y[:,j:min(j+255,end)]
        D = Distances.pairwise(Distances.SqEuclidean(1e-12),A,B;dims=2)
        total += sum(d -> exp(-0.5*d/h/h),D)
    end
    total / (size(X,2)*size(Y,2))
end

# At each pooled anchor, ties go to the closed lower half. Use just the
# joint CDF above three dimensions to avoid exponentially many orthants.
function orthant_frequencies(paths,anchors)
    d = size(first(paths),1)
    bins = d <= 3 ? 2^d : 1
    F = zeros(bins*size(anchors,2),length(paths))
    for (j,X) in enumerate(paths), (i,a) in enumerate(eachcol(anchors))
        for x in eachcol(X)
            if bins == 1
                all(k -> x[k] <= a[k],1:d) || continue
                bin = 0
            else
                bin = 0
                for k in 1:d
                    bin |= (x[k] > a[k]) << (k-1)
                end
            end
            F[(i-1)*bins+bin+1,j] += 1
        end
    end
    for (j,X) in enumerate(paths)
        F[:,j] ./= size(X,2)
    end
    F
end

"""
    occupation_test(A, B; bandwidth, region=x->true, permutations=499,
                    maxanchors=256, seed=1)

The Gaussian kernel `exp(−‖x−y‖²/(2 bandwidth²))` assigns more weight to nearby states.
[Maximum mean discrepancy (MMD)](https://www.jmlr.org/papers/v13/gretton12a.html) is the square root of
`KAA + KBB − 2KAB`, where each K averages similarities over the indicated groups with equal
weight per path.

The [KS-style statistic](https://journal.r-project.org/articles/RJ-2023-067/) takes the
largest absolute probability gap among tested regions around pooled points. The permutation
p-value is `(1 + hits)/(1 + draws)`, counting shuffled statistics at least as large as
observed up to roundoff.

Compare two vectors of independent, equally sampled state-by-time matrices after burn-in.
Each trajectory has equal weight. Reports absolute visitation fraction gap, Gaussian MMD and
a pooled-anchor KS-style distance. Conditional distances are missing if any path misses the
region. Up to 3D use all orthants, otherwise only lower orthants. Set
maxanchors=typemax(Int) for all samples.

Raw Monte Carlo p-values assume exchangeable whole runs under the null. Passing two
matrices, fewer than two replicates per group, or permutations=0 gives descriptive distances
only. Agreement cannot establish ergodicity.
"""
function occupation_test(A::AbstractVector,B::AbstractVector; bandwidth,region=x->true,
                         permutations::Integer=499,maxanchors::Integer=256,seed=1)
    m,n = length(A),length(B)
    min(m,n)>0 || throw(ArgumentError("both groups need trajectories"))
    isfinite(bandwidth) && bandwidth>0 || throw(ArgumentError("expected positive bandwidth"))
    permutations>=0 && maxanchors>0 || throw(ArgumentError("invalid permutation or anchor count"))
    runs = vcat(A,B)
    d,t = size(first(runs))
    min(d,t)>0 || throw(ArgumentError("empty trajectory"))
    paths = map(runs) do X
        size(X)==(d,t) || throw(DimensionMismatch("use matching state and time dimensions"))
        all(isfinite,X) || throw(ArgumentError("nonfinite trajectory"))
        Matrix{Float64}(X[:,findall(region,eachcol(X))])
    end
    counts = size.(paths,2)
    fractions = counts ./ t
    rng = Random.Xoshiro(seed)
    conditional = all(>(0),counts)
    anchors = conditional ? min(maxanchors,sum(counts)) : 0
    if conditional
        pooled = reduce(hcat,paths)
        indices = Random.randperm(rng,size(pooled,2))[1:anchors]
        F = orthant_frequencies(paths,pooled[:,indices])
        K = zeros(m+n,m+n)
        for j in eachindex(paths), i in 1:j
            K[i,j] = K[j,i] = path_kernel(paths[i],paths[j],Float64(bandwidth))
        end
    end
    function distances(w)
        visit = abs(dot(w,fractions))
        conditional || return (;visit,mmd=missing,ks=missing)
        mmd = max(0.0,dot(w,K*w))
        ks = maximum(abs,F*w)
        (;visit,mmd,ks)
    end
    weights = vcat(fill(1/m,m),fill(-1/n,n))
    # Compare squared MMD to avoid magnifying roundoff near zero.
    observed = distances(weights)
    draws = min(m,n)>=2 ? permutations : 0
    hits = ones(Int,3)
    for _ in 1:draws
        Random.shuffle!(rng,weights)
        simulated = distances(weights)
        for i in 1:(conditional ? 3 : 1)
            # Include numerically tied statistics in the permutation tail.
            hits[i] += simulated[i] >= observed[i] - 1e-13
        end
    end
    statistic = merge(observed,(mmd=sqrt(observed.mmd),))
    tail(i) = draws==0 || ismissing(statistic[i]) ? missing : hits[i]/(draws+1)
    pvalue = (visit=tail(1),mmd=tail(2),ks=tail(3))
    (;statistic,pvalue,fractions=(A=fractions[1:m],B=fractions[m+1:end]),anchors,draws)
end

occupation_test(A::AbstractMatrix,B::AbstractMatrix;kwargs...) = occupation_test([A],[B];kwargs...)

"""
    occupation_history(A, B, windows; kwargs...)

For m tests, [Holm adjustment](https://en.wikipedia.org/wiki/Holm%E2%80%93Bonferroni_method)
orders the raw p-values from smallest to largest and multiplies the p-value at rank i by `m−i+1`. Take the
running maximum, cap at one and restore the original order.

Run `occupation_test` on increasing prefixes of each post-burn-in trajectory. Windows count
samples. Each result includes Holm-adjusted p-values across all three statistics and all
specified windows. Unavailable tests count toward the family size and retain missing values.
Choose the windows in advance.
"""
function occupation_history(A::AbstractVector,B::AbstractVector,windows;kwargs...)
    lengths = collect(windows)
    isempty(lengths) && throw(ArgumentError("provide at least one window"))
    previous = 0
    for n in lengths
        n isa Integer && n > previous || throw(ArgumentError("expected increasing positive sample counts"))
        previous = n
    end
    all(X -> size(X,2) >= last(lengths),Iterators.flatten((A,B))) ||
        throw(ArgumentError("window exceeds trajectory length"))
    results = map(lengths) do n
        prefix(group) = [view(X,:,1:n) for X in group]
        occupation_test(prefix(A),prefix(B);kwargs...)
    end
    # Nested windows reuse samples. Holm permits dependence between tests.
    raw = [coalesce(p,1.0) for r in results for p in r.pvalue]
    adjusted = MultipleTesting.adjust(raw,MultipleTesting.Holm())
    map(eachindex(results)) do i
        r = results[i]
        vals = ntuple(j -> ismissing(r.pvalue[j]) ? missing : adjusted[3*(i-1)+j],3)
        holm = NamedTuple{keys(r.pvalue)}(vals)
        (;samples=lengths[i],r...,holm)
    end
end

occupation_history(A::AbstractMatrix,B::AbstractMatrix,windows;kwargs...) =
    occupation_history([A],[B],windows;kwargs...)
