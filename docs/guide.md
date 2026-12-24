# VisDyn examples and methods

[Back to the gallery](../README.md#gallery) · [From equations to trajectories](src/index.md)

## Look up a formula

In Julia, run `using VisDyn` and type `?winding_number` to read the formula,
interpretation and further reading. Use `@doc winding_number` in a notebook.
A script can print the same explanation with
`show(stdout, MIME"text/plain"(), @doc winding_number)`.
For the searchable function reference, run these commands from the repository root
and open `docs/build/reference.html` locally.

```sh
julia --project=docs -e 'using Pkg; Pkg.instantiate()'
julia --project=docs docs/make.jl
```

## Run from this repository

Use Julia 1.10 or later. From the repository root, install the dependencies and run the tests.

```sh
julia --project=. -e 'using Pkg; Pkg.instantiate()'
julia --project=. --threads=4 scripts/test.jl
```

To reproduce a figure or table, run the corresponding script.

```sh
julia --project=. --threads=4 scripts/examples.jl
julia --project=. scripts/biosignals.jl
julia --project=. scripts/biosignals.jl --animate
julia --project=. scripts/spectra.jl
julia --project=. --threads=4 scripts/ergodicity.jl
julia --project=. --threads=4 scripts/bifurcations.jl
julia --project=. scripts/stability.jl
julia --project=. scripts/cobweb.jl
julia --project=. --threads=4 scripts/animate.jl
julia --project=. scripts/metrics.jl
julia --project=. --threads=4 scripts/diagnostics.jl
julia --project=. --threads=4 scripts/dimensions.jl
julia --project=. scripts/surfaces.jl
```

The [field and noise studies](../scripts/fields/README.md) have their own environment.

The scripts run headlessly and replace their outputs under [results](../results/).
The standard Julia test command also works with
`julia --project=. -e 'using Pkg; Pkg.test()'`.
To use VisDyn from another project, run
`using Pkg; Pkg.develop(path="/absolute/path/to/VisDyn.jl")` in that environment.

## Cobweb plots

For a scalar map, start at (x₀, 0), go vertically to the curve and
horizontally to the diagonal. The logistic example approaches the fixed
point 1 − 1/2.75. Inspect the iterates in `s.states` and the drawing
coordinates in `s.path`. The last iterate is marked in white.

```julia
using VisDyn
h(x) = logistic_map(x, 2.75)
s = cobweb(h, .08)
cobweb_plot(h, .08, 0:.002:1; steps=20)
```

For two variables, evaluate **both** a = f(x,y) and b = g(x,y) at
the old state. The following paths join the same two base points.

| Move | Orange x path | Pink y path |
|---|---|---|
| Start | (x,y,0) | (x,y,0) |
| Reach the surface | (x,y,a) | (x,y,b) |
| Project onto the coordinate plane | (x,0,a) | (0,y,b) |
| Meet the diagonal | (a,0,a) | (0,b,b) |
| Drop to the base | (a,0,0) | (0,b,0) |
| Join at the new state | (a,b,0) | (a,b,0) |

Successive segments use perpendicular axes. Coincident endpoints produce
zero-length segments, for example at a fixed point. The drawing retains
them so each update occupies exactly five segments per path.

```julia
f(x,y) = .12 + .7y*(1-.4x)
g(x,y) = .15 + .7*(1-x)*(1-.4y)
start = (.16,.91)
grid = 0:.025:1
pair = cobweb(f,g,start)
pair.states[:,end]
cobweb_plot(f,g,start,grid,grid;steps=3,opacity=.24,camera=(38,28))
```

Both methods default to 512 updates. Choose `steps` independently of the
surface grid resolution. Column i of `pair.states` gives the input to step i.
Columns `5*(i-1)+1:5*i+1` of `pair.xpath` and `pair.ypath` hold its vertices.
Convergence from one start alone cannot establish stability.

Open the [standalone viewer](../results/cobweb/coupled.html) locally.
Drag to rotate, move the step slider, or enable **Show history**. Click a
legend entry to hide a layer. To export your own maps from the repository
root, instantiate the [renderer environment](../scripts/renderers/README.md)
and start `julia --project=scripts/renderers`.

```julia
include("scripts/renderers/cobweb.jl")
cobweb_html("results/custom.html", (x,y)->y/2, (x,y)->(1+x)/2,
            (.2,.8), 0:.025:1, 0:.025:1; steps=64)
```

## Bifurcations

[See the diagrams](../README.md#gallery) or run the [example](../scripts/bifurcations.jl).
A scan starts each parameter from the same collection of initial states.
For each trajectory, discard the first `burnin` iterates and store the next `keep`.
The array indices in `s.samples[k,j,i]` select iteration, initial state and parameter.
Use a uniformly increasing parameter grid for the heatmap. Bright bins have more visits.
A finite tail may still contain transients, particularly near a stability change.

```julia
using VisDyn
s = bifurcation_scan(logistic_map, 2.8:0.001:4, [0.13,0.41,0.77];
                     burnin=2500, keep=256, threaded=true)
bifurcation_plot(s; limits=(0,1), xlabel="Growth rate r")
```

For the [logistic map](https://mathworld.wolfram.com/LogisticMap.html),
the nonzero fixed point is 1 − 1/r. Its multiplier 2 − r crosses −1 at r = 3.
The attracting period-two orbit then loses stability at 1 + √6. The same
mechanism produces a cascade of doubled periods.

`feigenbaum_sequence(11)` follows the primary cascade from period 1 to 1024.
At a superstable parameter, the orbit passes through x = 1/2, where the
derivative vanishes. [Roots.jl](https://github.com/JuliaMath/Roots.jl) solves
fᵖ(1/2) = 1/2 by bisection for each new period p. These roots lie inside
the stable windows. The [CSV](../results/bifurcations/feigenbaum.csv) reports
successive gap ratios (rₙ₋₁ − rₙ₋₂)/(rₙ − rₙ₋₁), which approach
[Feigenbaum’s δ](https://mathworld.wolfram.com/FeigenbaumConstant.html).

The [supercritical Hopf normal form](https://www.ocw.mit.edu/courses/12-006j-nonlinear-dynamics-chaos-fall-2022/mit12_006jf22_lec10-11.pdf#page=5)
has radial velocity ρ(μ − ρ²) and angular velocity ω. With ω = 1 the period
of the stable cycle is 2π. The origin remains an equilibrium for every μ.
For μ > 0 it repels nearby trajectories, so start away from zero to see the cycle.

```julia
using VisDyn
hopf_plot(-0.5:0.05:1)  # analytic branches
solve(μ) = simulate((u,t)->hopf(u,t;μ), [1.2,0.], (0.,34.); dt=.025)
animate_sweep(solve,-0.5:0.05:1,"results/phase.gif"; dims=(1,2),parameter="μ")
```

## Lyapunov stability

Choose a differentiable, time-independent function V with a strict local
minimum of zero at the equilibrium. For a smooth autonomous system, if
**V̇ = ∇V ⋅ f ≤ 0** throughout a neighborhood, the equilibrium is Lyapunov
stable. Nearby trajectories stay nearby. A compact sublevel component
surrounding the equilibrium inside that neighborhood traps trajectories
that start there. Convexity is optional. For an increasing quantity H with
a strict local maximum, try V(u) = H(u★) − H(u).

For the oscillator x′ = y, y′ = −x − γy, take V = (x² + y²)/2.
Then V̇ = −γy². At γ = 0 the orbit conserves energy and generally never
reaches the origin. For γ > 0 the only trajectory that stays in y = 0
is the equilibrium. LaSalle’s invariance principle gives convergence.
See [Tedrake, Lyapunov Analysis](https://underactuated.mit.edu/lyapunov.html).

```julia
using VisDyn
V(u) = sum(abs2,u)/2
f(u,t) = [u[2], -u[1] - 0.24u[2]]
t,U = simulate(f,[1.4,0.],(0.,24.);dt=.01)
a = lyapunov_trace(f,V,t,U)
a.positive, a.increases, a.outside
axis = -1.5:.025:1.5
stability_plot(V,t,U,axis,axis)
```

`lyapunov_trace` uses [ForwardDiff.jl](https://github.com/JuliaDiff/ForwardDiff.jl)
unless you supply `gradient=u->...`. It returns `values`, `rates` and three
index lists. `positive` flags positive V̇, `increases` flags the later sample
of an upward step in V, and `outside` flags samples above `level` (default
initial V). Each comparison allows `atol`, default 10⁻⁹. A numerical
integrator can introduce drift even if the exact rate vanishes. **A sampled
path cannot verify the inequality throughout a neighborhood.**

For one state coordinate, pass one range to plot (x,V). In two dimensions
the dashed line traces the selected level on the graph. For a three-state
trajectory pass three ranges to draw a transparent level surface. Extract
the same geometry independently for other plots or export.

```julia
g(u,t) = [-u[2]-.12u[1], u[1]-.12u[2], -.16u[3]]
t,U = simulate(g,[1.1,0.,.8],(0.,24.);dt=.01)
r = -1.6:.08:1.6
stability_plot(V,t,U,r,r,r;level=1.,opacity=.16)
mesh = only(lyapunov_levels(V,r,r,r;levels=[1.]))
write_obj("results/energy.obj",mesh)
```

Here V̇ = −0.12(x² + y²) − 0.16z², strictly negative away from the origin.
The sphere V = 1 encloses the initial point. The mesh approximates this
sphere by interpolation. Use a larger grid if the level meets a grid edge.
With two ranges `lyapunov_levels` returns contour paths instead.

## Trace a field around a circle

```julia
using VisDyn
fx(x,y) = -y
fy(x,y) = x
s = circle_scan(fx,fy; center=(0.,0.), r=1., n=512)
s.index, s.xzeros, s.yzeros
winding_plot(fx,fy; direction=1)
```

![Circle scan](../results/winding.png)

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
[frame table](../results/lorenz_sweep.csv) lists ρ and selected extrema.

For custom frames, `animate_frames` takes a function that returns one plot per
item. This example reuses the runs above and marks each starting point.
The [cobweb demo](../scripts/cobweb.jl) uses the same helper for paired panels.

```julia
animate_frames(runs, "results/projections.gif"; fps=8) do run
    trajectory_plot(run; dims=(1,3), show_starts=true)
end
```

## Gallery and measurements

[View the gallery](../README.md#gallery). Each parameter sweep starts from the
same initial state. Purple marks early times and yellow marks later times.

| System | What to look for |
|---|---|
| Lorenz | As ρ increases, watch the orbit shift from spiraling toward one fixed point to switching between two lobes. [Frame table](../results/lorenz_sweep.csv). |
| Rössler | c from 2.5 to 6.5 with a = b = 0.2. A single loop doubles its period and becomes the spiral and fold of the [Rössler flow](https://mathworld.wolfram.com/RoesslerAttractor.html). Try `simulate(rossler,[5.,0.,0.],(0,180);dt=.01)` for the default c = 5.7. [Frame table](../results/rossler_sweep.csv). |
| Chua circuit | α from 9 to 15.6. A stable focus gives way to a limit cycle, a single scroll and finally the double scroll across both lobes. [Frame table](../results/chua_sweep.csv). |
| Hindmarsh–Rose | Input current I from 1.25 to 3.5. Rest gives way to fast spikes and slow recovery with [bursting parameters](https://repository.essex.ac.uk/28016/1/Thesis-BDNs%202020.pdf#page=102). [Frame table](../results/hindmarsh_sweep.csv). |
| Cardiovascular and neural signals | A two-element Windkessel driven by pulses, a Gaussian ECG template and an amplitude-modulated synthetic EEG. Colors encode amplitude. These are illustrative signals in arbitrary units. |
| Hopfield ring | Four initial phases simulated on CPU threads. Symmetric cosine weights and tanh activation approximate a continuous ring attractor on 64 discrete neurons. |

`simulate` uses fixed-step classical RK4 for nonstiff problems. Each column
of U is one state. Use `ensemble(f, states, span; dt)` to run initial conditions
concurrently. To draw your own results, call
`plotTrajectory!(plotInit(), eachrow(U)...; t)` for up to three coordinates,
or `plotTrajectory!(plotInit(), U[1,:]; t, colorby=U[1,:])` for a signal.

The [metrics table](../results/metrics.csv) compares three step sizes over t ∈ [0,2].
Times are the fastest of ten warmed serial solves in seconds, excluding rendering.
Error is the largest absolute component difference across all matching sample
times. Rotation uses the analytic solution. Other systems use RK4 with step
1/4096 as a numerical reference. Timings depend on the machine, and short-run
agreement does not imply long-run accuracy for chaotic trajectories.

## Reuse grids and trajectories

`state_grid` varies the first axis fastest. Use any number of axes for simulation,
then project onto up to three rows. A singleton axis fixes a starting coordinate.
It also puts every point on the boundary, so select the boundary of a planar
grid before appending a fixed coordinate if you only want the perimeter.

```julia
using VisDyn
starts = state_grid(-1:0.5:1, -1:0.5:1; region=:boundary)
runs = ensemble(hopf, starts, (0,4); dt=0.01)
p = vector_field_plot(hopf, -1.5:0.25:1.5, -1.5:0.25:1.5; aspect_ratio=:equal)
plotTrajectory!(p, first(runs); colorbar=false)
plotScatter!(plotInit(), first(runs); dims=(2,), markersize=2)
trajectory_plot(runs; dims=(1,), show_ends=true)
animate_signal_phase(first(runs), "orbit.gif"; frames=30, fps=10)
```

For a static pair of views use `signal_phase_plot(first(runs); upto=101)`.
White markers locate the same sample in each panel. Axis limits use the full
run so you can compare frames. Supply custom row names with `labels`.

For a slice at a fixed coordinate, call
`nullcline_slice_plot(lorenz, -20:20, -28:28, [25]; atol=[1.,.11,1.])`.
To inspect the hits directly, give `nullcline_scan` the same states as columns
with `stack(state_grid(-20:20, -28:28, [25]))`.

## Higher-dimensional diagnostics

Run [scripts/diagnostics.jl](../scripts/diagnostics.jl) to regenerate the panels
and [summary CSV](../results/diagnostics.csv). Sample matrices have one state per column.

### Nullclines and sections

```julia
using VisDyn
t,U = simulate(lorenz,ones(3),(0,400);dt=.005)
scan = nullcline_scan(lorenz,U;atol=[.1,.1,.2])
s = poincare_map(t,U,[0,0,1],27;direction=1)
section_plot(U[:,1:8000],s;axis=1,stride=3)
```

[Nullcline slices](../results/nullclines.png) show log₁₀(1 + |fᵢ|) on a grid
at z = 25. White samples satisfy the chosen component tolerance. Supply any
state matrix and a fixed time for a snapshot of a nonautonomous field.
`scan.hits[i,:]` tests one component and `scan.equilibria` indexes columns
passing every test. Refine the grid and tolerances before interpreting candidates.

![Lorenz orbit crossing the plane z = 27 and a return map of consecutive x coordinates](../results/section.png)

The left panel overlays upward crossings of z = 27
on a short trajectory excerpt. The right panel pairs each crossing’s x coordinate with the next one. Colors run
from early purple to late yellow. For a tilted plane, pass its normal and
offset in the equation **normal ⋅ u = offset**. Use direction = -1 for
downward crossings. The [crossing table](../results/crossings.csv) stores ambient
coordinates. The columns of `s.from` and `s.to` are paired visits in an
orthonormal basis of the plane. The map works in arbitrary dimensions.
Interpolation assumes transverse crossings resolved by the sampling interval.

### Scaling and instability

```julia
d = dimension_estimates(s.coords,exp2.(range(-2.5,1,length=16));w=2)
dimension_plot(d)
trace = divergence_trace(lorenz,ones(3),(0,200);dt=.005,every=20)
λ = lyapunov_spectrum(lorenz,ones(3);steps=1500)
lyapunov_plot(trace,λ)
```

The [dimension fits](../results/dimensions.png) use
[FractalDimensions.jl](https://github.com/JuliaDynamics/FractalDimensions.jl).
The Grassberger–Procaccia estimate fits log correlation sum against log radius,
excluding neighbors up to w sample indices apart. Box counting fits log occupied
boxes against log inverse box width, using order-zero Rényi entropy. Both
regressions use all supplied scales. Inspect the [scale table](../results/scales.csv)
and repeat with different ranges and sample sizes to check sensitivity.
The example estimates the section's dimensions. For the flow, pass a suitably
subsampled trajectory instead. Pair counting takes quadratic time.

The [Lyapunov panels](../results/lyapunov.png) show raw separation, a running
estimate from periodic rescaling and the tangent-space spectrum. The
[divergence CSV](../results/divergence.csv) samples both traces at each restart.
Raw distances can saturate. The rescaled estimate targets the leading rate
when the perturbation has a component in the fastest growing direction.
Change δ, direction, restart frequency and integration duration to check convergence.

[ChaosTools.jl](https://juliadynamics.github.io/ChaosTools.jl/stable/lyapunovs/)
uses QR orthogonalization with automatic differentiation of the field.
Pass `k=2` for only two leading rates in a larger system. The default retains
all exponents, including small and negative ones. The dashed horizontal line
on the running estimate is the first QR rate. The two methods use different
solvers and finite observation windows. Near-zero estimates need longer
runs before interpreting their sign.

Use an autonomous, differentiable field for the QR wrapper. Its default
maximum solver step is one tenth of the QR interval, since the adaptive
error norm tracks the base state and can miss tangent growth near equilibrium.
For a stiff tangent system, reduce the interval and check convergence.
The partial calculation starts with the first k coordinate directions.
If those span an invariant subspace missing the fastest mode, use the full
spectrum and inspect all entries.

## Bioelectric signals and biomechanics

Run `julia --project=. scripts/biosignals.jl` to generate the stills and CSV files.
Add `--animate` to render the six [gallery animations](../README.md#gallery)
with matching time markers and fixed axis limits.
The left panel maps color to signal amplitude and the right maps color to time.
Each CSV includes the time coordinate and all state variables.

| Function | Example | Data |
|---|---|---|
| `fitzhugh_nagumo` | [Voltage and recovery](https://www.scholarpedia.org/article/FitzHugh-Nagumo) alternate between slow recovery and rapid excitation. | [CSV](../results/fitzhugh_nagumo.csv) |
| `hodgkin_huxley` | [Ion-channel dynamics](https://neuronaldynamics.epfl.ch/online/Ch2.S2.html) under constant current. The phase plot pairs membrane voltage with potassium activation n. | [CSV](../results/hodgkin_huxley.csv) |
| `wilson_cowan` | A simplified [excitatory–inhibitory population model](https://pmc.ncbi.nlm.nih.gov/articles/PMC4733815/) with normalized firing rates. | [CSV](../results/wilson_cowan.csv) |
| `ecg_oscillator` | A constant-rate oscillator inspired by [ECGSYN](https://physionet.org/content/ecgsyn/1.0.0/). Five periodic peaks define the PQRST waveform. Start off the phase origin, for example at [0, −1, 0]. | [CSV](../results/ecg_oscillator.csv) |
| `rhythmic_joint` | A self-excited joint approaches a limit cycle through amplitude-dependent damping and cubic stiffness. | [CSV](../results/rhythmic_joint.csv) |
| `bistable_motion` | A driven Duffing oscillator switches between two preferred positions. The portrait projects out the forcing phase. | [CSV](../results/bistable_motion.csv) |

The mechanical examples are simplified oscillators inspired by [rhythmic movement modeling](https://pmc.ncbi.nlm.nih.gov/articles/PMC9405407/).
All six simulations are illustrative. The time unit varies by model, so compare
benchmark errors within each model. For an example stimulus, apply a current
pulse and plot the resulting action potential.

```julia
using VisDyn
stimulus(u,t) = hodgkin_huxley(u,t; I=5 <= t < 7 ? 15.0 : 0.0)
t,U = simulate(stimulus,[-65.,.053,.596,.318],(0,30);dt=.01)
plotTrajectory!(plotInit(),U[1,:];t,xlab="ms",ylab="voltage (mV)")
```

## 3D nullcline meshes

![Lorenz derivative zero surfaces](../results/surfaces.png)

Each panel is a triangle mesh of one signed component of the Lorenz field.
Color shows the height z of each triangle's centroid. The three zero surfaces
meet at equilibria. Download [dx/dt](../results/lorenz_nullcline_1.obj),
[dy/dt](../results/lorenz_nullcline_2.obj) or [dz/dt](../results/lorenz_nullcline_3.obj)
as Wavefront OBJ geometry.

```julia
using VisDyn
grid = (-20:1.:20, -28:1.:28, 0:1.:50)
m = nullcline_mesh(lorenz,grid...;component=2)
m.area, length(m.vertices), length(m.faces)
m.vertices[collect(first(m.faces))]  # three corners of the first triangle
write_obj("dy.obj",m)
mesh_plot(m)

band = nullcline_band(lorenz,grid...;component=2,atol=.05,method=:tetrahedra)
write_obj("lower.obj",band.lower)
write_obj("upper.obj",band.upper)
```

[Meshing.jl](https://juliageometry.github.io/Meshing.jl/dev/api/) extracts
triangles by marching cubes (default) or marching tetrahedra. The inputs are
increasing uniform ranges. Vertices use the supplied physical coordinates,
and faces hold one-based indices. Use `t` for a fixed-time snapshot or
`level` for any signed derivative value.

For a near-zero region |fᵢ| ≤ ε the two meshes represent fᵢ = −ε and
fᵢ = +ε. Sampling the signed field preserves crossings even when both ends
of an edge lie outside the tolerance band on opposite sides. These surfaces
are clipped to the sampling box and do not include caps along its walls.
The tolerance is in derivative units, so geometric thickness varies.

Run `julia --project=. scripts/surfaces.jl` to regenerate the meshes and
[area and residual table](../results/surfaces.csv). Area is the sum of triangle
areas in the supplied coordinates. The table checks |fᵢ| at vertices and
triangle centroids. Neither statistic bounds the error everywhere. Refine
the grid to check convergence. Small features, tangencies and surfaces
coinciding with the box boundary can be missed. An empty mesh means no
resolved triangles. A field equal to the level throughout the sampled grid
raises an error because it defines no unique surface there.

## When to use CPU threads

Start with **independent trajectories** when sweeping parameters, testing
initial conditions or mapping basins of attraction. For a single expensive
trajectory, try parallel work inside the derivative. A useful guide is how
much computation can run independently before the next synchronization.

![CPU speedups](../results/parallel.png)

On the eight-core Intel Core i7-9700K used here, the same eight 256-neuron
trajectories took **5.18 ms** with eight threads across runs and **14.77 ms**
with eight threads inside each derivative. For a single 4,096-neuron system
(16,384 state variables), four threads inside the derivative reduced the
median from 53.07 to 19.49 ms. Eight threads gave similar performance.
For 16 neurons even two threads made the solve slower.

### Where parallel work happens

- `simulate` advances time serially. Each RK4 stage needs the previous stage.
  The benchmark's coupled Hodgkin–Huxley ring reads a common state and writes
  disjoint neuron derivatives. This schedules work four times per time step.
  The example lives in [parallel.jl](../scripts/parallel.jl).
- `ensemble` schedules independent initial states on Julia threads.
  `animate_sweep(...; threaded=true)` does the same for parameter values.
  Rendering and GIF encoding follow the solves. The 4.20× speedup for 49
  Lorenz trajectories covers the simulation phase alone.
- `hopfield_ring` uses a dense matrix-vector multiply. BLAS can thread this
  operation independently of Julia's tasks. Increasing the BLAS thread
  count gave little benefit through 512 states and a modest gain at 2,048.
  For a threaded ensemble start with `OPENBLAS_NUM_THREADS=1`, then measure
  other settings. See [Julia's BLAS threading guidance](https://docs.julialang.org/en/v1/manual/performance-tips/#Multithreading-and-linear-algebra).
  The chart reports configured pool sizes. The library chooses how many
  threads a particular operation actually uses.

### Repeat the measurements

```sh
julia --project=. scripts/parallel.jl
julia --project=. scripts/parallel_plot.jl
```

The benchmark launches separate Julia processes with 2, 4 and 8 compute
threads and one GC thread. The recorded run used Julia 1.10.14 and OpenBLAS
ILP64. Each comparison runs the same fixed-step workload serially with one
BLAS thread and with the indicated parallel settings. After warmup the
script alternates execution order for 11 measured pairs. The [CSV](../results/parallel.csv)
reports medians, interquartile ranges, the ratio of medians and maximum
absolute differences over all saved states. Times include trajectory
allocation and exclude model setup, compilation, checks and plotting.
Each row has its own serial baseline. Compare absolute times for the same
workload. Very short timings, especially the two-step Lorenz control,
are noisy. Rerun on the target machine before choosing a thread count.

## Dimension convergence and the Kaplan–Yorke conjecture

Run `julia --project=. --threads=4 scripts/dimensions.jl` for the Lorenz
[dimension histories](../results/dimension_history.csv) and
[local estimates](../results/local_dimensions.csv).

![Flow and section estimates over increasing time windows](../results/dimension_history.png)

```julia
using VisDyn
tr = spectrum_trace(lorenz,ones(3),20480;interval=.1,substeps=10,warmup=300)
s = poincare_map(tr.t,tr.U,[0,0,1],27.)
r = exp2.(range(.5,2.2,length=12))
h = dimension_history(tr,640 .* 2 .^ (0:5),r;w=10,section=s,
                      section_radii=exp2.(range(-2.5,1,length=12)),section_w=2)
convergence_plot(h)
convergence_rate([a.time for a in h],[a.flow.information for a in h])
```

The calculation uses one orbit and its tangent frame. After 30 time units of
warmup, QR orthogonalization occurs every 0.1 units. Flow estimates use one
sample per block. Upward crossings use interpolation on the finer 0.01 grid.
The correlation sums exclude neighbors within ten flow samples or two
section visits. Box counting and Shannon information use the same grid
widths as the correlation radii within each dataset.

The [Kaplan–Yorke conjecture](https://arxiv.org/abs/1303.0030) motivates
comparing the natural measure's information dimension with the Lyapunov
dimension for typical systems under suitable assumptions. The latter is the
interpolated zero of the cumulative sum of descending Lyapunov exponents.
Use the full spectrum with `kaplan_yorke`. A largest exponent alone cannot
locate that zero. The comparison here uses the flow's information estimate.
The section samples a different measure. Its box and correlation estimates
are plotted separately.

The lower panels show |D(T) − D(T/2)| for [each doubling](../results/dimension_changes.csv).
The [rate table](../results/dimension_rates.csv) fits these changes to C T^(-p)
using log–log regression. Positive p indicates shrinking changes. Inspect R²
and the individual changes before interpreting p. Five increments from nested
windows are dependent, and stable estimates at fixed radii can remain biased.

![Local neighborhood slopes and tangent-space growth](../results/local_dimensions.png)

At one anchor per time unit, `local_dimensions` fits log neighborhood counts
against log radius over the full orbit, excluding samples within one time
unit of the anchor. It skips anchors with fewer than five eligible neighbors
at the smallest radius or constant counts. The scatter compares these slopes
to the growth of the first QR vector over the following time unit. This is
a finite-window directional growth rate. The conjecture makes no claim that
this rate predicts individual local slopes.

Local slopes can exceed the ambient dimension at finite resolution. In this
example the fitted box dimension falls below the correlation dimension,
another warning that sampling and scale choice affect the estimates.
Vary the radius range, observation time and temporal exclusion before drawing
conclusions. A small gap or a persistent discrepancy in these plots alone
cannot establish or refute the conjecture.

## Transparent nullclines and interactive attractors

Download [the standalone Plotly page](../results/renderers/nullclines.html) and
open it in a WebGL-capable browser. Rotate the Lorenz view, click the legend
to hide a surface, or use either opacity slider to reveal the orbit.
The 2D FitzHugh–Nagumo example shows where voltage and recovery reverse
direction. In 3D, the zero surfaces mark where each Lorenz coordinate changes
from increasing to decreasing or vice versa at a transverse crossing.
The fainter nonzero levels show nearby derivative values.

![Lorenz trajectory and transparent derivative surfaces](../results/renderers/gr_3d.png)

```julia
using VisDyn
p = plotInit()
for i in 1:2
    levels = i == 1 ? (-.4,0.,.4) : (-.06,0.,.06)
    for g in isocontours(fitzhugh_nagumo,-2.5:.025:2.5,-1:.025:2;
                        component=i,levels)
        plot_isocontour!(p,g;color=i==1 ? :turquoise : :plum,
                         opacity=g.level==0 ? .9 : .3)
    end
end
t,U = simulate(fitzhugh_nagumo,[-1.,0.],(0,80);dt=.04)
plotTrajectory!(p,eachrow(U)...;t)
```

Each call samples the selected derivative once for all levels. The returned
objects hold separate polyline paths in 2D or indexed triangles in 3D.
Pass three ranges for surfaces or pass a previous `nullcline_mesh` directly
to `plot_isocontour!`. Opacity runs from 0 (invisible) to 1 (opaque).
See [renderer setup, examples and memory measurements](../scripts/renderers/README.md).

## Escape times and survivor sets

![Mandelbrot escape times and boundaries at three iteration counts](../results/escape/mandelbrot.png)

Black marks parameters whose orbits stayed inside the closed radius-2 disk
for 160 iterations starting from zero. The right panel reuses the first
exit step to draw earlier boundaries without rerunning the map.

```julia
using VisDyn, StaticArrays
quadratic(z,k,c) = SVector(z[1]^2-z[2]^2+c[1],2*z[1]*z[2]+c[2])
s = escape_grid(quadratic,-2.15:.004:.85,-1.2:.004:1.2;
                initial=SVector(0.,0.),steps=160,radius=2.)
plot_isocontour!(plotInit(),escape_boundary(s;k=40);opacity=.9)
```

A **survivor set** contains starting points whose sampled states stayed
within the chosen radius through a specified horizon. A bounded orbit can
be unstable. To identify an attractor, one also needs evidence of invariance
and attraction of nearby states. A finite scan alone cannot prove perpetual
boundedness. Exiting the ball also does not imply mathematical blow-up.

![Finite-time ODE survivor mesh and planar slices](../results/escape/flow.png)

Run `julia --project=. -t8 scripts/escape/demo.jl` for the plots,
[3D OBJ mesh](../results/escape/survivors.obj) and
[neural SDE survival curves](../results/escape/neural_survival.png).
See the [escape guide](../scripts/escape/README.md) for CPU, CUDA and hybrid
execution, higher-dimensional slices and [timings](../results/escape/backends.csv).

## Fourier, power and energy spectra

Run `julia --project=. scripts/spectra.jl` to reproduce the figures and CSVs.
The package uses [FFTW.jl](https://github.com/JuliaMath/FFTW.jl) for Fourier
transforms and [DSP.jl](https://docs.juliadsp.org/stable/periodograms/) for
periodograms and time-frequency analysis.

![Two-channel comparison of intensity, Fourier amplitude, Welch power density and energy density](../results/spectra/channels.png)

The first channel contains 10 and 21 Hz tones. The second sweeps from 6 to
30 Hz. The intensity panel shows the first second. The spectra use all eight
seconds. See the [complex coefficients and spectra](../results/spectra/channels.csv)
or follow the sweep over time in the [spectrogram](../results/spectra/chirp.png).

### Analyze a trajectory

```julia
using VisDyn
t,U = simulate(ecg_oscillator,[0.,-1.,0.],(0,10);dt=.002)
s = signal_spectrum(t[1:end-1],U[3,1:end-1];segment=2500)
spectrum_plot(s;fmax=30)
```

The [synthetic ECG](../results/spectra/ecg.png) repeats at 1.2 Hz and contains
harmonics from its narrow peaks. Use a vector for one signal or a matrix
with one channel per row. Samples must be uniformly spaced. Resample an
adaptive solution on a uniform grid before using this API. For a record of
N samples, frequency bins are spaced by fs/N. The example omits the endpoint
at 10 seconds to keep exactly 5,000 samples. Times in seconds give Hz.
Convert milliseconds to seconds or use `timeunit="ms", frequnit="kHz"` when
plotting. These options change labels only.

| Output | Interpretation |
|---|---|
| `s.X` | Analyzed samples, optionally centered with `demean=true`. Intensity means squared amplitude here. |
| `s.coefficients`, `s.amplitude` | Raw complex real-input FFT and one-sided amplitude at `s.freq`. DC and the even-length Nyquist bin are counted once. |
| `s.psd` | Full-record periodogram. For each channel, summing the bins and multiplying by `s.df` gives mean square. |
| `s.energy_density` | Full-record PSD times N/fs. Its frequency integral gives signal energy, the sum of squared samples divided by fs. Physical energy in joules would require an appropriate physical model. |
| `s.spectrogram`, `s.welch` | Hann-windowed power densities and their average at `s.window_freq`. Complete windows only. Longer segments improve frequency resolution at the cost of time localization. |

Use `spectrogram_plot(s;channel=1,fmax=30)` with at least two windows.
The scale is dB relative to the selected channel's peak power. For data
with different units, plot the channels separately.

### Transform multiple axes

`field_spectrum(A;spacing=(dx,dt))` transforms both axes of a space–time
matrix. Supply one spacing per axis for higher-dimensional arrays. Frequencies
are centered and two-sided. Sum the density over all bins and multiply by
`frequency_cell` to recover mean square or total signal energy. The
[traveling-wave example](../results/spectra/waves.png) shows two waves moving
in opposite directions on a ring. Real fields give mirrored peak pairs.

### Separate solver error from sampling error

![Numerical convergence for a 5 Hz oscillator and aliasing of a 21 Hz tone](../results/spectra/errors.png)

- **Integration error.** The [step study](../results/spectra/step_error.csv)
  compares RK4 to an exact 5 Hz cosine over two seconds. All runs use the same
  32 Hz output grid. Increasing the internal rate from 32 to 128 steps per
  second reduced relative L2 error in the full-record PSD from 0.289 to
  0.000393. The energy column compares the integral to the exact value of 1.
- **Sampling error.** The [sampling study](../results/spectra/sampling_error.csv)
  samples an exact 21 Hz sine directly. At 32 samples per second the peak
  appears at 11 Hz. At 64 samples per second it appears at 21 Hz. Reducing
  the solver step alone cannot recover frequencies lost at the output grid.
  Sample above twice the highest frequency of interest and low-pass filter
  before downsampling signals that contain higher frequencies.

## Regional ergodicity diagnostics

Do trajectories from different starting neighborhoods spend similar fractions of
time in a region? When they visit, do they occupy the same parts of it?

```julia
using VisDyn, Random
rng = Xoshiro(42)
function sample_lobe(side, rng)
    starts = [[8side, 8side, 25.] + randn(rng,3) for _ in 1:8]
    runs = ensemble(lorenz, starts, (0.,160.); dt=.01)
    [r.U[:,3201:50:end-1] for r in runs]  # discard 32 units, sample every 0.5
end

A, B = sample_lobe(-1,rng), sample_lobe(1,rng)
result = occupation_test(A, B; region=u->u[3]>20, bandwidth=1.5,
                         permutations=999, seed=17)
result.fractions    # individual visit fractions for each group
result.statistic    # visit gap, Gaussian MMD, KS-style distance
result.pvalue       # raw whole-trajectory permutation p-values
```

![Average occupation densities from left and right starts for Lorenz and a driven double well](../results/ergodicity/density.png)

The [example](../scripts/ergodicity.jl) uses [KernelDensity.jl](https://github.com/JuliaStats/KernelDensity.jl)
to average Gaussian density estimates over runs, with a common color scale per row.
The top row shows the x–y projection of Lorenz states above z = 20. The tests use
all three coordinates. The bottom row shows position and velocity in a weakly
driven double well over the full state space. In the [recorded run](../results/ergodicity/comparison.csv),
both Lorenz groups spent about 60% of their time above the threshold. Neither
distribution test detected a difference. Both tests distinguished the two wells
(Bonferroni-adjusted p = 0.003 for each, correcting for three comparisons within each system).

### Reading the statistics

- **visit** measures the absolute gap in mean fractions of time inside the region.
  Each state-by-time matrix must have the same dimensions and sampling schedule.
  Every trajectory has equal weight. If any trajectory misses the region, only
  the visitation comparison is available.
- **mmd** compares the conditional empirical distributions using Gaussian
  maximum mean discrepancy ([Gretton et al., 2012](https://www.jmlr.org/papers/v13/gretton12a.html)).
  [Distances.jl](https://github.com/JuliaStats/Distances.jl) computes squared
  Euclidean distances in blocks. Choose a common coordinate scaling and kernel
  bandwidth before testing. Cost grows quadratically with retained sample count.
- **ks** measures the largest gap in probability across orthants at up to
  `maxanchors=256` randomly chosen pooled observations. Ties go to the lower
  side. This pooled maximum adapts the [Fasano–Franceschini method](https://journal.r-project.org/articles/RJ-2023-067/).
  Above three dimensions only the joint lower orthant is checked, which can
  miss differences in sparse data. Use `maxanchors=typemax(Int)` for all observations.

The null hypothesis is that independent runs are exchangeable between groups
after burn-in. [Permuting whole runs](https://pubmed.ncbi.nlm.nih.gov/26074200/)
keeps temporal dependence intact. A single pair of matrices gives distances
with missing p-values. Splitting a trajectory or repeating an identical deterministic
start does not create independent replicates. Correct for additional comparisons
if scanning several regions or time windows.

**These finite-time tests cannot establish ergodicity.** A difference can reflect
slow mixing, a remaining transient, or distinct basins. Agreement can also occur
when neither group has sampled another basin. Check longer windows, independent
starts and smaller integration steps before interpreting the result.

### Does the difference persist over time?

With the same post-burn-in ensembles `A` and `B`, choose observation windows
in advance. Each window counts samples starting at the first retained state.

```julia
rows = occupation_history(A, B, [16,32,64,128,256];
    region=u->u[3]>20, bandwidth=1.5, permutations=999, seed=17)
[(r.samples, r.statistic.mmd, r.holm.mmd) for r in rows]
```

![Lorenz distances generally decline as observation windows grow while double-well distances level off](../results/ergodicity/history.png)

The [window table](../results/ergodicity/history.csv) reports both raw and
Holm-adjusted p-values. [MultipleTesting.jl](https://github.com/juliangehring/MultipleTesting.jl)
adjusts across all 15 tests per system (three statistics at five nested windows).
The shortest Lorenz window gave a raw KS-style p-value of 0.012, which rose to
0.18 after correction. In the double well both distribution tests detected a
difference at every window (adjusted p = 0.015). Compare trends within each
system because the coordinate scales and Gaussian bandwidths differ.
The nested windows share observations and provide no extra independent runs.

## Fields and partial differential equations

A field history is an array with time on its last axis. Each column of `U[x,t]` is one
state, so the functions for trajectories also accept it. The package analyzes fields and
leaves solving to other packages. The [case studies](../scripts/fields/README.md) pair it
with FourierFlows, BifurcationKit, StochasticDiffEq and NeuralOperators.

| Question | Function | Example |
|---|---|---|
| Is energy or mass conserved? | `field_trace` | [Kinks](../results/fields/waves_sine_gordon.png) |
| Which waves grow? | `dispersion` | [Turing instability](../results/fields/patterns_turing.png) |
| Which scales hold the energy? | `shell_spectrum` | [Turbulence](../results/fields/chaos_turbulence.png) |
| Do a few shapes describe it? | `pod`, `dmd`, `spod` | [Meandering jet](../results/fields/chaos_modes.png) |
| Is it a moving shape? | `track_shift`, `comove` | [Meandering jet](../results/fields/chaos_modes.png) |
| Can decaying modes still amplify? | `pseudospectrum` | [Complex oscillator](../results/fields/waves_nonnormal.png) |
| Where is a wave in position and momentum? | `wigner`, `husimi`, `madelung` | [Solitons](../results/fields/waves_phase_space.png) |
| How chaotic is a solver or network? | `tangent_spectrum`, `covariant_vectors` | [Kuramoto–Sivashinsky](../results/fields/chaos_tangents.png) |
| Which equation made these data? | `distill` | [Four public records](../results/fields/distilled.png) |

```julia
using VisDyn
x = range(0,2π;length=65)[1:64]
t = 0:.05:2
U = [exp(-a)*sin(b)+exp(-9a)*sin(3b) for b in x, a in t]  # solves u_t = u_xx
field_trace(t,U;energy=u->sum(abs2,u)/2).increases         # empty, energy only falls
dmd(U,.05;rank=2).rates                                    # −9 and −1
```

For a linear equation `uₜ = Lu` replace each derivative by ik. The heat equation gives
growth −k² and `dispersion(k->k^2-k^4,ks)` describes the instability of a flame front.
For reactions with Jacobian J and diffusion matrix D use `dispersion(k->J-k^2*D,ks)`.

**A small one-step error does not make a good emulator.** Compare long rollouts through
`shell_spectrum`, `field_trace` and `tangent_spectrum` as well. For a chaotic field the
pointwise error saturates after several Lyapunov times even with an excellent model.

## Noise and probability

For `dX = b(X)dt + σ(X)dW` set `D = σ²/2`. On a grid, `diffusion_generator` turns b and D
into a matrix of jump rates between neighboring cells. Its solutions answer questions that
would otherwise need many long simulations.

```julia
using VisDyn
b(u) = [u[1]-u[1]^3, -u[2]]                    # two wells at x = ±1
g = diffusion_generator(b,.1,-2:.04:2,-1.6:.04:1.6)
p = stationary_density(g)
left(u) = u[1]<-.9
right(u) = u[1]>.9
q = committor(g,left,right)                    # chance of reaching the right well first
r = reactive_current(g,p,left,right)
landscape_plot(g,p;q,current=r.current)
mean_passage(g,right)[26,41]                   # mean waiting time from (−1,0)
```

`entropy_production` is zero when the drift is the gradient of a potential and the noise is
constant. A positive value means probability circulates, as in the
[Maier–Stein system](../results/fields/noise_nonreversible.png). For recorded paths,
`drift_diffusion` estimates b and D without a model.

Refine the grid until the answer settles. The noise must be strong enough for paths to
cross between wells at a rate that double precision can resolve, otherwise an error is
raised. With weak noise, D times the plotted height approaches the Freidlin–Wentzell
quasipotential on the scale of U.
