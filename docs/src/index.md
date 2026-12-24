# From equations to trajectories

Start with a rule for how a state changes. A continuous system gives its velocity,
while a discrete map gives its next state. Try the examples below from a Julia
session in this project. Use `?simulate` or `?cobweb` for the corresponding formula
and calling convention.

## How far does a state move?

For an ordinary differential equation, `u′ = f(u,t)` tells us the instantaneous
rate of change. A solver combines rates sampled over a short interval to estimate
the next state. For example, `u′ = −u` loses a constant fraction per unit of time.

```jldoctest
julia> using VisDyn

julia> t, U = simulate((u,t) -> -u, [1.0], (0.,1.); dt=0.01);

julia> round(U[1,end]; digits=4)
0.3679
```

The exact answer at time one is `exp(−1)`. Each column of U holds one state.
For measurements at recorded times, compare `U[:,i]` with the observation at
`t[i]`. Halving the step and repeating the solve helps reveal discretization error.

## How can I reuse a grid of trajectories?

The boundary of a three-by-three square has eight distinct starting points.
Each run preserves the order of its starting point, even on multiple threads.

```jldoctest
julia> using VisDyn

julia> starts = state_grid(-1:1, -1:1; region=:boundary);

julia> runs = ensemble(hopf, starts, (0,2); dt=0.01);

julia> length(runs)
8

julia> all(r.U[:,1] == u for (r,u) in zip(runs,starts))
true
```

Use `trajectory_plot(runs; show_starts=true)` to see the orbits together.
Switch to `trajectory_plot(runs; dims=(1,))` to compare the first coordinate
over time. To follow one run in both views, use `signal_phase_plot(first(runs))`.
You can also supply data from another solver as `(; t, U)`, with time samples
in `t` and the corresponding states in the columns of `U`.

## What does one iteration mean?

An ordinary difference equation can specify the increment `xₙ₊₁ − xₙ`.
VisDyn expects the full update `xₙ₊₁ = F(xₙ)` for a map. For example, losing
half the current value means `F(x) = x/2`.

```jldoctest
julia> using VisDyn

julia> cobweb(x -> x/2, 1.0; steps=3).states
4-element Vector{Float64}:
 1.0
 0.5
 0.25
 0.125
```

The [cobweb](https://en.wikipedia.org/wiki/Cobweb_plot) moves vertically to
the graph of F and horizontally to the diagonal. The horizontal move makes
the new output the next input. A fixed point satisfies `F(x) = x`, whereas
a continuous equilibrium satisfies `f(u) = 0` for an autonomous field.

## Which frequency dominates?

Sample a 5 Hz sine wave 64 times over one second. The Fourier transform
compares the signal with oscillations at each frequency. A full second
gives a bin spacing of 1 Hz, so the 5 Hz tone falls exactly on a bin.

```jldoctest
julia> using VisDyn

julia> t = (0:63) ./ 64;

julia> s = signal_spectrum(t, sinpi.(10 .* t));

julia> s.freq[argmax(s.amplitude[1,:])]
5.0
```

The tallest amplitude peak identifies the dominant frequency here.
A [spectrogram](https://docs.juliadsp.org/stable/periodograms/) repeats the
analysis on short windows to show when frequencies appear.

## Can the arrows reveal a hidden equilibrium?

Take `x′ = −y` and `y′ = x`. On the unit circle, the field points a quarter
turn ahead of the radius. As the radius turns once, so does the field.

```jldoctest
julia> using VisDyn

julia> winding_number((x,y) -> -y, (x,y) -> x)
1
```

The [winding number](https://en.wikipedia.org/wiki/Winding_number) counts net
turns of the field direction. If the field is continuous on the disk and
nonzero along the circle, a nonzero index guarantees a zero inside.
The numerical estimate can miss rapid turns, so repeat with larger `n`.

Let φᵢ be the angle of the field at sample i. Wrapping each angle difference
into the interval from −π to π keeps a crossing of the angle cut from looking
like an extra revolution.

```math
I = \frac{1}{2\pi}\sum_{i=1}^{n} \operatorname{wrap}(\varphi_{i+1}-\varphi_i)
```

The last sample repeats the first point. The right panel accumulates these
changes, ending at 1 even though the last arrow points the same way as the first.

```@example
using VisDyn
winding_plot((x,y) -> -y, (x,y) -> x)
```

## Does energy decrease?

For a damped oscillator, let `x′ = v`, `v′ = −x−0.3v` and
`V = (x²+v²)/2`. The chain rule gives `V′ = x v + v(−x−0.3v) = −0.3v²`.
At zero velocity the instantaneous loss is zero. At speed two the loss is 1.2 per unit time.

```jldoctest
julia> using VisDyn

julia> f(u,t) = [u[2], -u[1] - 0.3u[2]];

julia> V(u) = sum(abs2,u)/2;

julia> only(lyapunov_trace(f, V, [0.0], reshape([0.0, 2.0], 2, 1)).rates)
-1.2
```

This calculation checks one point. A [stability argument](https://underactuated.mit.edu/lyapunov.html)
requires the inequality throughout a neighborhood. Lyapunov exponents answer
a different question about how quickly neighboring solutions separate.

## What changes at a bifurcation?

For the [logistic map](https://mathworld.wolfram.com/LogisticMap.html)
`F(x) = r x (1−x)`, a small displacement from the nonzero fixed point is
multiplied by approximately `2−r` at each step. Its magnitude shrinks for
`1 < r < 3`. Just above 3, an attracting two-cycle appears.

```jldoctest
julia> using VisDyn

julia> s = bifurcation_scan(logistic_map, [2.8,3.2], [0.1]; keep=8);

julia> [length(unique(round.(s.samples[:,1,i]; digits=6))) for i in 1:2]
2-element Vector{Int64}:
 1
 2
```

Here rounding merges tiny numerical differences. Counts from a short orbit
can be misleading near a transition, where transients decay slowly.

## When is a whole curve the state?

A partial differential equation moves a function instead of a few numbers. Sample it
on a grid and each snapshot becomes one column of U. For heat on a ring of length 2π,
`uₜ = uₓₓ` shrinks the wave `sin(kx)` by the factor `exp(−k²t)`.

```jldoctest
julia> using VisDyn

julia> d = dispersion(k -> -k^2, 0:3);

julia> d.growth[1,:]
4-element Vector{Float64}:
  0.0
 -1.0
 -4.0
 -9.0
```

Short waves fade first, so heat flow smooths. A pattern can form when some band of
wavenumbers has positive growth. `shell_spectrum` then shows which waves carry the energy.

## Where does a noisy path settle?

With noise, ask for the probability of each state. Take `dX = −X dt + √2 dW`, a spring
pulling back against unit diffusion. The stationary density is the standard normal, whose
peak is `1/√(2π)`.

```jldoctest
julia> using VisDyn

julia> g = diffusion_generator(x -> -x, 1., -6:.05:6);

julia> p = stationary_density(g);

julia> round(maximum(p); digits=3)
0.399
```

The same generator gives the chance of reaching one set before another with `committor`,
and the waiting time with `mean_passage`.
