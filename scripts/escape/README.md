# Finite-horizon escape experiments

Run from the repository root. The [CPU demo](demo.jl) uses the main project.
CUDA is optional and has a separate environment for [backend comparisons](compare.jl).

```sh
julia --project=. -t8 scripts/escape/demo.jl
julia --project=scripts/escape -e 'using Pkg; Pkg.instantiate()'
julia --project=scripts/escape -t8 scripts/escape/compare.jl
```

## What is measured

`escape_times(f,points;steps,radius)` checks the Euclidean norm at step zero
and every completed step through the cutoff. An exact boundary hit is inside.
For a numeric matrix, each column is one state. A vector of numbers represents
separate scalar starts. Use `[u0]` for a single vector state. No full solution
history is retained. The output arrays preserve input order.

- `step[i]` is the first index outside the ball or numerically nonfinite.
  A survivor gets the sentinel `steps+1`.
- `survived[i]` reports whether all sampled states passed.
- `nonfinite[i]` flags NaN or infinite states, which should be investigated
  separately from regular exits. A boundary excludes such failed paths from
  the failure step onward. Check this mask before interpreting it.

For iterative maps use `f(u,k)`, starting with k = 0. To scan parameters
as in Mandelbrot, set `initial` to a common state and supply `f(u,k,p)`.
For a grid of initial conditions of a quadratic Julia set, capture the fixed
parameter in the map and omit `initial`.

For continuous time, pass `dt` to use RK4 and `f(u,t)`. Optionally set `t0`.
An observed exit at step k corresponds to `t0 + k*dt`. The solver can miss
between-step excursions. Check smaller step sizes, especially near a
boundary. Numerical instability can cause apparent escape.

```julia
using VisDyn
include("scripts/escape/models.jl")
states = zeros(32,512)
s = escape_times(neural_drift,states;steps=200,radius=2.,dt=.02,
                 diffusion=(u,t)->.08,seed=42,backend=:cpu)
fraction = count(s.survived)/length(s.step)
```

Providing `diffusion` selects fixed-step Euler–Maruyama for real Itô SDEs.
Return a scalar or vector of diagonal noise coefficients. Each coordinate
uses an independent normal draw. The generator for path i is seeded by
`seed+i`. Keep the same ordering for reproducibility. The example repeats
one starting state for 512 noise realizations. Its [CSV](../../results/escape/neural_survival.csv)
estimates survival probability across paths. One realization per grid cell
would give a random mask. To estimate a stochastic survival region, repeat
each start and choose an explicit probability threshold.

## Geometry

```julia
r = -1.6:.05:1.6
scan = escape_grid(rotating_flow,r,r,r;dt=.025,steps=120,radius=1.5)
m = escape_boundary(scan;k=120)
write_obj("survivors.obj",m)
mesh_plot(m;title="Survivors at t = 3")
```

The rotating example has q = x² + 2y² + 0.65z² and dq/dt = 2q(q−1).
Inside q = 1 the state approaches zero. Outside it moves outward. Points
just outside can still survive a short window. The displayed surfaces use
marching cubes or `method=:tetrahedra` at level 0.5 of the binary mask.
The midpoint estimate has grid-scale uncertainty. A uniformly classified
grid yields no interior boundary. Boundaries have no caps at the grid edges.

In higher dimensions, sample a two- or three-dimensional slice with a
`lift` that expands each grid point into the full initial state. For example,
`escape_grid(neural_drift,-1:.05:1,-1:.05:1;lift=p->vcat(collect(p),zeros(30)),dt=.02,steps=100,radius=2.)`
varies only the first two states while the test uses all 32.

## CPU, GPU and hybrid execution

`backend=:serial` is the reference. The default `:cpu` uses Julia threads.
Load `CUDA` alongside `VisDyn` in the optional environment for `:gpu` and
`:hybrid`. One CUDA thread follows one path, with early termination.
Paths in the same warp can exit at different steps, leaving inactive lanes.
The hybrid backend assigns the first `cpu_fraction` of paths (default 0.25)
to CPU workers and the rest to the device. It preserves input order and never
passes a state between processors during integration. Grid ordering affects
load balance. Try different splits on your own workload.

GPU paths require concrete scalar or static vector states, fixed-size results,
and allocation-free, device-compatible functions. See the static 32-state
ring in [compare.jl](compare.jl). Ordinary Julia arrays, arbitrary neural
network layers and adaptive solver objects may require a CPU run. For SDEs,
the CPU stages reproducible normal draws in batches targeting 64 MiB of
noise per batch, with at least one whole path per batch. A single very long
path can exceed that target. This adds host work and transfers even in GPU
mode. Deterministic paths only need input states and exit records transferred.

[Backend timings](../../results/escape/backends.csv) are medians of five
warmed calls with eight Julia threads on the i7-9700K and RTX 4090.
They include transfers and noise generation and exclude plotting and
construction of the input state arrays. The 3D benchmark uses a coarser
grid than the figure. The comparison records first-exit and survival
disagreements against serial execution. Roundoff can change chaotic paths
near boundaries, so agreement on this sample is not a general guarantee.
