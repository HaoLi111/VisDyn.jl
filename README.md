# VisDyn.jl

Simulate dynamical systems in Julia and see how trajectories change with parameters, initial conditions and time.

| Lorenz · ρ from 12 to 36 | Hindmarsh–Rose · current from 1.25 to 3.5 |
|:---:|:---:|
| ![Lorenz attractor](results/lorenz.gif) | ![Hindmarsh–Rose neuron](results/hindmarsh.gif) |

Each frame starts from the same state. Purple marks early times and yellow marks later times.

## What you can do

- Simulate ODEs with RK4, run ensembles on CPU threads and [animate parameter sweeps](docs/guide.md#animate-a-parameter).
- Explore [bifurcations](#bifurcations) in iterated maps and planar flows.
- Plot vector fields, locate singularities by winding number and extract [nullcline curves and surfaces](#phase-space-geometry).
- Check [Lyapunov functions](#lyapunov-stability) along trajectories and visualize trapping regions.
- Measure recurrence, construct Poincaré maps and estimate [Lyapunov spectra and attractor dimensions](#chaos-and-recurrence).
- Compare [regional distributions](#regional-ergodicity-diagnostics) and map [escape times](#escape-times-and-survivor-sets) on CPUs or GPUs.
- Model [neurons, biosignals and motion](#bioelectric-signals-and-biomechanics) and analyze [Fourier and power spectra](#fourier-power-and-energy-spectra).

## Quick start

From the repository root with Julia 1.10 or later, run

```sh
julia --project=. -e 'using Pkg; Pkg.instantiate()'
julia --project=. -t4 scripts/test.jl
julia --project=. -t4 scripts/bifurcations.jl
```

For an interactive plot, start `julia --project=.` and enter

```julia
using VisDyn
t,U = simulate(lorenz, [1.,1.,1.], (0.,40.); dt=.01)
plotTrajectory!(plotInit(), eachrow(U)...; t)
```

[Examples and methods](docs/guide.md) · [Reproduce the figures](docs/guide.md#run-from-this-repository) · [Timing and accuracy](results/metrics.csv)

## Bifurcations

### Period doubling

![Logistic map with dashed lines at the first two period doublings](results/bifurcations/logistic.png)

Read each vertical slice as the late iterates of the [logistic map](https://mathworld.wolfram.com/LogisticMap.html) **xₙ₊₁ = r xₙ(1 − xₙ)**.
Brighter pixels received more visits across three starting points. At r = 3 the fixed point loses stability and an attracting two-cycle appears. At r = 1 + √6 the two-cycle gives way to a four-cycle.

```julia
s = bifurcation_scan(logistic_map, 2.8:0.001:4, [.13,.41,.77]; burnin=2500, keep=256)
bifurcation_plot(s; xlabel="Growth rate r", limits=(0,1))
```

The [superstable cycles](results/bifurcations/feigenbaum.csv) give a successive gap ratio of **4.669201** at period 1024, close to [Feigenbaum’s constant](https://mathworld.wolfram.com/FeigenbaumConstant.html).

### Supercritical Hopf bifurcation

![A selected Hopf branch in 3D and two simulated trajectories in its phase plane](results/bifurcations/hopf.gif)

Each plane on the left holds μ fixed. The solid line marks the attracting origin and the dashed line marks its unstable continuation. On the right, two trajectories approach the origin for μ ≤ 0, slowly at μ = 0. For μ > 0 they approach the circle **x² + y² = μ**. White dots on the right mark the final states.

[MIT lecture notes, p. 5](https://www.ocw.mit.edu/courses/12-006j-nonlinear-dynamics-chaos-fall-2022/mit12_006jf22_lec10-11.pdf#page=5) · [Julia examples](docs/guide.md#bifurcations) · [Figure script](scripts/bifurcations.jl)

## Gallery and measurements

| System | Trajectory | Sweep | Frame data |
|---|---|---|---|
| Lorenz | <img src="results/lorenz.png" width="300" alt="Lorenz"> | <img src="results/lorenz.gif" width="300" alt="Lorenz sweep over ρ"> | [ρ CSV](results/lorenz_sweep.csv) |
| Rössler | <img src="results/rossler.png" width="300" alt="Rössler"> | <img src="results/rossler.gif" width="300" alt="Rössler sweep over c"> | [c CSV](results/rossler_sweep.csv) |
| Chua circuit | <img src="results/chua.png" width="300" alt="Chua circuit"> | <img src="results/chua.gif" width="300" alt="Chua sweep over α"> | [α CSV](results/chua_sweep.csv) |
| Hindmarsh–Rose | <img src="results/hindmarsh.png" width="300" alt="Hindmarsh–Rose"> | <img src="results/hindmarsh.gif" width="300" alt="Hindmarsh–Rose sweep over I"> | [I CSV](results/hindmarsh_sweep.csv) |

[Model descriptions and parameters](docs/guide.md#gallery-and-measurements)

## Bioelectric signals and biomechanics

| Synthetic ECG, EEG and pressure | Hopfield ring attractor |
|---|---|
| ![Synthetic biosignals](results/signals.png) | ![Hopfield network](results/hopfield.png) |

The plots below pair amplitude-colored signals with time-colored phase portraits. Select a model name for its sample data.

| [FitzHugh–Nagumo](results/fitzhugh_nagumo.csv) | [Hodgkin–Huxley](results/hodgkin_huxley.csv) |
|---|---|
| ![Excitation and recovery](results/fitzhugh_nagumo.png) | ![Action potentials](results/hodgkin_huxley.png) |
| [Wilson–Cowan](results/wilson_cowan.csv) | [ECG oscillator](results/ecg_oscillator.csv) |
| ![Neural populations](results/wilson_cowan.png) | ![ECG waveform](results/ecg_oscillator.png) |
| [Rhythmic joint](results/rhythmic_joint.csv) | [Driven double well](results/bistable_motion.csv) |
| ![Joint motion](results/rhythmic_joint.png) | ![Bistable motion](results/bistable_motion.png) |

[Model references and stimulus example](docs/guide.md#bioelectric-signals-and-biomechanics)

## Phase space geometry

[Follow a vector field around a circle](docs/guide.md#trace-a-field-around-a-circle) to measure the net index of enclosed singularities.

![Circle scan and winding number](results/winding.png)

| [Derivative zero surfaces](docs/guide.md#3d-nullcline-meshes) | [Transparent contours](docs/guide.md#transparent-nullclines-and-interactive-attractors) |
|---|---|
| ![Lorenz nullclines](results/surfaces.png) | ![Orbit and transparent surfaces](results/renderers/gr_3d.png) |

[Download the interactive Plotly view](results/renderers/nullclines.html) · [GR, OpenGL and Plotly benchmarks](scripts/renderers/README.md)

## Lyapunov stability

![Conservative and damped orbits lifted onto an energy surface, a 3D spiral in a level set and energy histories](results/stability/stability.png)

Supply a scalar function `V(u)` to draw the trajectory at height V. The conservative oscillator stays on one contour. Damping makes the orbit descend. In three dimensions, the transparent surface marks the boundary of **V ≤ 1**.

[Stability conditions and usage](docs/guide.md#lyapunov-stability) · [Example](scripts/stability.jl) · [Energy and rate CSV](results/stability/energy.csv) · [3D mesh](results/stability/energy.obj)

## Chaos and recurrence

[Sample plane crossings](docs/guide.md#nullclines-and-sections) to turn a continuous trajectory into a return map.

![Lorenz section and return map](results/section.png)

Compare [Lyapunov growth](docs/guide.md#scaling-and-instability) and [dimension estimates](docs/guide.md#dimension-convergence-and-the-kaplanyorke-conjecture) across observation windows and locations.

![Flow and section dimensions](results/dimension_history.png)
![Local slopes and tangent growth](results/local_dimensions.png)

## Regional ergodicity diagnostics

Do different starting regions lead to similar long-run distributions? The Lorenz samples overlap, while the driven double well retains two distinct populations. Finite simulations cannot prove ergodicity.

![Regional occupation densities](results/ergodicity/density.png)
![Gaussian MMD and orthant KS distances over time](results/ergodicity/history.png)

[Methods and assumptions](docs/guide.md#regional-ergodicity-diagnostics) · [Adjusted p-values](results/ergodicity/history.csv)

## Escape times and survivor sets

Black marks orbits that stayed inside the disk for 160 iterations. For continuous systems, the same finite-time criterion defines a boundary in initial-state space.

![Mandelbrot escape times](results/escape/mandelbrot.png)
![ODE survivor mesh and slices](results/escape/flow.png)

[Map and ODE examples](docs/guide.md#escape-times-and-survivor-sets) · [CPU, CUDA and hybrid execution](scripts/escape/README.md)

## Fourier, power and energy spectra

Compare channels in time and frequency, then vary the integration step and sampling rate separately.

![Two-channel spectral analysis](results/spectra/channels.png)
![Integration error and aliasing](results/spectra/errors.png)

[Normalization and examples](docs/guide.md#fourier-power-and-energy-spectra) · [Multidimensional FFT](results/spectra/waves.png)

## When to use CPU threads

Start with independent trajectories for sweeps. For a single large system, benchmark parallel work inside the derivative.

![CPU speedups across system sizes](results/parallel.png)

[Hardware, measurements and reproduction steps](docs/guide.md#when-to-use-cpu-threads)
