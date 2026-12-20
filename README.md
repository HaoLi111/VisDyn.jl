# VisDyn.jl

VisDyn.jl is a Julia package for visualizing and analyzing dynamical systems.
Explore how a parameter changes an orbit, trace nullclines in 2D and 3D,
and measure recurrence, Lyapunov exponents and attractor dimensions.

| Lorenz attractor · ρ = 12 to 36 | Hindmarsh–Rose neuron · I = 1.25 to 3.5 |
|:---:|:---:|
| ![Lorenz trajectories as the parameter ρ increases](results/lorenz.gif) | ![Neuronal firing patterns as the input current increases](results/hindmarsh.gif) |

Each frame starts from the same initial state with a new parameter value.
Purple marks the start of each trajectory and yellow marks the end.

[Browse the gallery](#gallery-and-measurements) · [Animate a parameter](#animate-a-parameter) · [Explore interactive nullclines](#transparent-nullclines-and-interactive-attractors)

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
julia --project=. --threads=4 scripts/animate.jl
julia --project=. scripts/metrics.jl
julia --project=. --threads=4 scripts/diagnostics.jl
julia --project=. --threads=4 scripts/dimensions.jl
julia --project=. scripts/surfaces.jl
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

| System | Figure | Parameter sweep | What to look for |
|---|---|---|---|
| Lorenz | <img src="results/lorenz.png" width="300" alt="Lorenz"> | <img src="results/lorenz.gif" width="300" alt="Lorenz sweep over ρ"> | As ρ increases, watch the orbit shift from spiraling toward one fixed point to switching between two lobes. [Frame table](results/lorenz_sweep.csv). |
| Rössler | <img src="results/rossler.png" width="300" alt="Rössler"> | <img src="results/rossler.gif" width="300" alt="Rössler sweep over c"> | c from 2.5 to 6.5 with a = b = 0.2. A single loop doubles its period and becomes the spiral and fold of the [Rössler flow](https://mathworld.wolfram.com/RoesslerAttractor.html). Try `simulate(rossler,[5.,0.,0.],(0,180);dt=.01)` for the default c = 5.7. [Frame table](results/rossler_sweep.csv). |
| Chua circuit | <img src="results/chua.png" width="300" alt="Chua circuit"> | <img src="results/chua.gif" width="300" alt="Chua sweep over α"> | α from 9 to 15.6. A stable focus gives way to a limit cycle, a single scroll and finally the double scroll across both lobes. [Frame table](results/chua_sweep.csv). |
| Hindmarsh–Rose | <img src="results/hindmarsh.png" width="300" alt="Hindmarsh–Rose"> | <img src="results/hindmarsh.gif" width="300" alt="Hindmarsh–Rose sweep over I"> | Input current I from 1.25 to 3.5. Rest gives way to fast spikes and slow recovery with [bursting parameters](https://repository.essex.ac.uk/28016/1/Thesis-BDNs%202020.pdf#page=102). [Frame table](results/hindmarsh_sweep.csv). |

| Example | Figure | What to look for |
|---|---|---|
| Cardiovascular and neural signals | <img src="results/signals.png" width="420" alt="Cardiovascular and neural signals"> | A two-element Windkessel driven by pulses, a Gaussian ECG template and an amplitude-modulated synthetic EEG. Colors encode amplitude. These are illustrative signals in arbitrary units. |
| Hopfield ring | <img src="results/hopfield.png" width="420" alt="Hopfield ring"> | Four initial phases simulated on CPU threads. Symmetric cosine weights and tanh activation approximate a continuous ring attractor on 64 discrete neurons. |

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

## Higher-dimensional diagnostics

Run [scripts/diagnostics.jl](scripts/diagnostics.jl) to regenerate the panels
and [summary CSV](results/diagnostics.csv). Sample matrices have one state per column.

### Nullclines and sections

```julia
using VisDyn
t,U = simulate(lorenz,ones(3),(0,400);dt=.005)
scan = nullcline_scan(lorenz,U;atol=[.1,.1,.2])
s = poincare_map(t,U,[0,0,1],27;direction=1)
section_plot(U[:,1:8000],s;axis=1,stride=3)
```

[Nullcline slices](results/nullclines.png) show log₁₀(1 + |fᵢ|) on a grid
at z = 25. White samples satisfy the chosen component tolerance. Supply any
state matrix and a fixed time for a snapshot of a nonautonomous field.
`scan.hits[i,:]` tests one component and `scan.equilibria` indexes columns
passing every test. Refine the grid and tolerances before interpreting candidates.

![Lorenz orbit crossing the plane z = 27 and a return map of consecutive x coordinates](results/section.png)

The left panel overlays upward crossings of z = 27
on a short trajectory excerpt. The right panel pairs each crossing’s x coordinate with the next one. Colors run
from early purple to late yellow. For a tilted plane, pass its normal and
offset in the equation **normal ⋅ u = offset**. Use direction = -1 for
downward crossings. The [crossing table](results/crossings.csv) stores ambient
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

The [dimension fits](results/dimensions.png) use
[FractalDimensions.jl](https://github.com/JuliaDynamics/FractalDimensions.jl).
The Grassberger–Procaccia estimate fits log correlation sum against log radius,
excluding neighbors up to w sample indices apart. Box counting fits log occupied
boxes against log inverse box width, using order-zero Rényi entropy. Both
regressions use all supplied scales. Inspect the [scale table](results/scales.csv)
and repeat with different ranges and sample sizes to check sensitivity.
The example estimates the section's dimensions. For the flow, pass a suitably
subsampled trajectory instead. Pair counting takes quadratic time.

The [Lyapunov panels](results/lyapunov.png) show raw separation, a running
estimate from periodic rescaling and the tangent-space spectrum. The
[divergence CSV](results/divergence.csv) samples both traces at each restart.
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

Run `julia --project=. scripts/biosignals.jl` to generate six paired figures.
The left panel maps color to signal amplitude and the right maps color to time.
Each CSV includes the time coordinate and all state variables.

| Function | Figure | Example | Data |
|---|---|---|---|
| `fitzhugh_nagumo` | <img src="results/fitzhugh_nagumo.png" width="360" alt="fitzhugh_nagumo"> | [Voltage and recovery](https://www.scholarpedia.org/article/FitzHugh-Nagumo) alternate between slow recovery and rapid excitation. | [CSV](results/fitzhugh_nagumo.csv) |
| `hodgkin_huxley` | <img src="results/hodgkin_huxley.png" width="360" alt="hodgkin_huxley"> | [Ion-channel dynamics](https://neuronaldynamics.epfl.ch/online/Ch2.S2.html) under constant current. The phase plot pairs membrane voltage with potassium activation n. | [CSV](results/hodgkin_huxley.csv) |
| `wilson_cowan` | <img src="results/wilson_cowan.png" width="360" alt="wilson_cowan"> | A simplified [excitatory–inhibitory population model](https://pmc.ncbi.nlm.nih.gov/articles/PMC4733815/) with normalized firing rates. | [CSV](results/wilson_cowan.csv) |
| `ecg_oscillator` | <img src="results/ecg_oscillator.png" width="360" alt="ecg_oscillator"> | A constant-rate oscillator inspired by [ECGSYN](https://physionet.org/content/ecgsyn/1.0.0/). Five periodic peaks define the PQRST waveform. Start off the phase origin, for example at [0, −1, 0]. | [CSV](results/ecg_oscillator.csv) |
| `rhythmic_joint` | <img src="results/rhythmic_joint.png" width="360" alt="rhythmic_joint"> | A self-excited joint approaches a limit cycle through amplitude-dependent damping and cubic stiffness. | [CSV](results/rhythmic_joint.csv) |
| `bistable_motion` | <img src="results/bistable_motion.png" width="360" alt="bistable_motion"> | A driven Duffing oscillator switches between two preferred positions. The portrait projects out the forcing phase. | [CSV](results/bistable_motion.csv) |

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

![Lorenz derivative zero surfaces](results/surfaces.png)

Each panel is a triangle mesh of one signed component of the Lorenz field.
Color shows the height z of each triangle's centroid. The three zero surfaces
meet at equilibria. Download [dx/dt](results/lorenz_nullcline_1.obj),
[dy/dt](results/lorenz_nullcline_2.obj) or [dz/dt](results/lorenz_nullcline_3.obj)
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
[area and residual table](results/surfaces.csv). Area is the sum of triangle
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

![CPU speedups](results/parallel.png)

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
  The example lives in [parallel.jl](scripts/parallel.jl).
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
script alternates execution order for 11 measured pairs. The [CSV](results/parallel.csv)
reports medians, interquartile ranges, the ratio of medians and maximum
absolute differences over all saved states. Times include trajectory
allocation and exclude model setup, compilation, checks and plotting.
Each row has its own serial baseline. Compare absolute times for the same
workload. Very short timings, especially the two-step Lorenz control,
are noisy. Rerun on the target machine before choosing a thread count.

## Dimension convergence and the Kaplan–Yorke conjecture

Run `julia --project=. --threads=4 scripts/dimensions.jl` for the Lorenz
[dimension histories](results/dimension_history.csv) and
[local estimates](results/local_dimensions.csv).

![Flow and section estimates over increasing time windows](results/dimension_history.png)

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

The lower panels show |D(T) − D(T/2)| for [each doubling](results/dimension_changes.csv).
The [rate table](results/dimension_rates.csv) fits these changes to C T^(-p)
using log–log regression. Positive p indicates shrinking changes. Inspect R²
and the individual changes before interpreting p. Five increments from nested
windows are dependent, and stable estimates at fixed radii can remain biased.

![Local neighborhood slopes and tangent-space growth](results/local_dimensions.png)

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

Download [the standalone Plotly page](results/renderers/nullclines.html) and
open it in a WebGL-capable browser. Rotate the Lorenz view, click the legend
to hide a surface, or use either opacity slider to reveal the orbit.
The 2D FitzHugh–Nagumo example shows where voltage and recovery reverse
direction. In 3D, the zero surfaces mark where each Lorenz coordinate changes
from increasing to decreasing or vice versa at a transverse crossing.
The fainter nonzero levels show nearby derivative values.

![Lorenz trajectory and transparent derivative surfaces](results/renderers/gr_3d.png)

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
See [renderer setup, examples and memory measurements](scripts/renderers/README.md).
