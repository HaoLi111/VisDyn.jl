# VisDyn.jl

Explore planar vector fields, integrate trajectories and compare dynamical systems in Julia.

![Lorenz parameter sweep](results/lorenz.gif)

## Run from this repository

Use Julia 1.10 or later. Project.toml defines the package and Manifest.toml records the environment used to generate the results. Run these commands from the repository root.

```sh
julia --project=. -e 'using Pkg; Pkg.instantiate()'
julia --project=. --threads=4 scripts/test.jl
julia --project=. --threads=4 scripts/examples.jl
julia --project=. --threads=4 scripts/animate.jl
julia --project=. scripts/metrics.jl
```

The scripts run headlessly and replace their outputs under [results](results/).
The standard Julia test command also works with
`julia --project=. -e 'using Pkg; Pkg.test()'`.
To use VisDyn from another project, run
`using Pkg; Pkg.develop(path="/absolute/path/to/VisDyn.jl")` in that environment.

## Trace a field around a circle

```julia
using VisDyn
fx(x,y) = -y
fy(x,y) = x
s = circle_scan(fx,fy; center=(0.,0.), r=1., n=512)
s.index, s.xzeros, s.yzeros
winding_plot(fx,fy; direction=1)
```

![Circle scan](results/winding.png)

The dashed curve starts at the rightmost point. Positive traversal is counterclockwise.
Arrows show field direction. Coral marks dx/dt = 0 and turquoise marks dy/dt = 0.
The second panel accumulates signed changes in field angle. Reversing traversal
reverses the index. For a continuous field with no boundary zeros, a nonzero
index implies an interior equilibrium. An index of zero can hide cancelling indices.

The scan bisects sign changes and includes exact sampled zeros. Tangencies,
closely spaced roots, boundary zeros and rapid rotations can be missed between
samples. Repeat with a finer grid and vary the radius. Sampled near-zero
vectors raise a DomainError. Use `plotVF!` and `plotNullCline!` on a
`plotInit()` canvas for a full phase portrait.

## Check a boundary and measure returns

```julia
disk_check(fx,fy; r=1.)
t,U = simulate_disk(fx,fy,[.75,0.],(0,20); dt=.005)
recurrence_times(t,U; ε=.01)
section_returns(t,U,u -> u[2])
```

![Return diagnostics](results/recurrence.png)

The example rotates at constant radius, since x dx/dt + y dy/dt = 0.
The white dots on the right mark upward section crossings. The
[return log](results/returns.txt) also records the first sample back in the
initial neighborhood after each exit. Small neighborhoods may require smaller time steps.
The disk guard checks outward normal velocity at sampled boundary angles
and rejects escaped saved states. It cannot certify behavior between samples.

A bounded dissipative flow can converge to a sink. The
[Poincaré recurrence theorem](https://math.vanderbilt.edu/peters10/teaching/Spring2011/Lecture%2017%20-%20Recurrence%20theorems.pdf)
requires a finite invariant measure and describes almost-everywhere returns.
Finite-time diagnostics alone cannot prove recurrence.

## Animate a parameter

```julia
using VisDyn
runs = animate_sweep(12:.5:36, "results/lorenz.gif";
                     parameter="Lorenz   ρ", threaded=true) do ρ
    simulate((u,t)->lorenz(u,t;ρ), [1.,1.,1.], (0,30); dt=.01)
end
```

Each frame starts afresh with the same initial state. Axes, camera and color limits
stay fixed. Set `dims=(1,3)` for an x–z projection. All trajectories are held
in memory to compute shared limits. The callback can also return
`(;t=sol.t, U=Array(sol))` for a vector-valued DifferentialEquations.jl solution.
Threaded callbacks should avoid shared mutable state. The
[frame table](results/lorenz_sweep.csv) lists ρ and selected extrema.

## Gallery and measurements

| Example | What to look for |
|---|---|
| [Lorenz](results/lorenz.png) and [Chua circuit](results/chua.png) | Magma colors track elapsed simulation time across both lobes. |
| [Hindmarsh–Rose](results/hindmarsh.png) | Fast spikes and slow recovery with [bursting parameters](https://repository.essex.ac.uk/28016/1/Thesis-BDNs%202020.pdf#page=102). |
| [Cardiovascular and neural signals](results/signals.png) | A two-element Windkessel driven by pulses, a Gaussian ECG template and an amplitude-modulated synthetic EEG. Colors encode amplitude. These are illustrative signals in arbitrary units. |
| [Hopfield ring](results/hopfield.png) | Four initial phases simulated on CPU threads. Symmetric cosine weights and tanh activation approximate a continuous ring attractor on 64 discrete neurons. |

`simulate` uses fixed-step classical RK4 for nonstiff problems. Each column
of U is one state. Use `ensemble(f, states, span; dt)` to run initial conditions
concurrently. To draw your own results, call
`plotTrajectory!(plotInit(), eachrow(U)...; t)` for up to three coordinates,
or `plotTrajectory!(plotInit(), U[1,:]; t, colorby=U[1,:])` for a signal.

The [metrics table](results/metrics.csv) compares three step sizes over t ∈ [0,2].
Times are the fastest of ten warmed serial solves in seconds, excluding rendering.
Error is the largest absolute component difference across all matching sample
times. Rotation uses the analytic solution. Other systems use RK4 with step
1/4096 as a numerical reference. Timings depend on the machine, and short-run
agreement does not imply long-run accuracy for chaotic trajectories.
