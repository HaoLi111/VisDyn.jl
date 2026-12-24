# VisDyn.jl

Can the arrows along a circle reveal an equilibrium hidden inside? If the vector field is continuous throughout the disk, a nonzero [winding number](docs/guide.md#trace-a-field-around-a-circle) guarantees at least one.

VisDyn.jl uses Julia to visualize the geometry behind theorems in dynamical systems. Trace [nullclines](docs/guide.md#transparent-nullclines-and-interactive-attractors) to see where each variable’s rate of change is zero, use [Lyapunov functions](docs/guide.md#lyapunov-stability) to visualize regions that trap trajectories, and watch [bifurcations](#bifurcations) turn steady states into oscillations. The same tools follow [partial and stochastic differential equations](scripts/fields/README.md), including solvers and neural networks you bring yourself.

[Quick start](#quick-start) · [Gallery](#gallery) · [Phase portraits](#vector-fields-and-phase-portraits) · [Functions](#what-you-can-do) · [Guide](docs/guide.md) · [Bifurcations](#bifurcations)

## Quick start

Run `julia --project=.` from the repository root with Julia 1.10 or later. Try a single oscillating joint.

```julia
using Pkg
Pkg.instantiate()
using VisDyn

t, U = simulate(rhythmic_joint, [0.05, 0.0], (0, 9); dt=0.002)
plotTrajectory!(plotInit(), U[1,:], U[2,:]; t, xlab="Angle", ylab="Velocity")
```

## Gallery

The first animation shows the same motion in two ways. The left panel tracks the joint angle over time. The right plots velocity against angle. White dots mark the same instant in both views.

| **Rhythmic joint** · [CSV](results/rhythmic_joint.csv)<br><img src="results/rhythmic_joint.gif" width="440" alt="Rhythmic joint"> | **Driven double well** · [CSV](results/bistable_motion.csv)<br><img src="results/bistable_motion.gif" width="440" alt="Driven double well"> |
|:---:|:---:|
| **FitzHugh–Nagumo** · [CSV](results/fitzhugh_nagumo.csv)<br><img src="results/fitzhugh_nagumo.gif" width="440" alt="FitzHugh–Nagumo"> | **Hodgkin–Huxley** · [CSV](results/hodgkin_huxley.csv)<br><img src="results/hodgkin_huxley.gif" width="440" alt="Hodgkin–Huxley"> |
| **Wilson–Cowan** · [CSV](results/wilson_cowan.csv)<br><img src="results/wilson_cowan.gif" width="440" alt="Wilson–Cowan"> | **ECG oscillator** · [CSV](results/ecg_oscillator.csv)<br><img src="results/ecg_oscillator.gif" width="440" alt="ECG oscillator"> |
| **Pressure, ECG and EEG** · [Models](docs/guide.md#gallery-and-measurements)<br><img src="results/signals.png" width="440" alt="Pressure, ECG and EEG"> | **Hopfield ring** · [Model](docs/guide.md#gallery-and-measurements)<br><img src="results/hopfield.png" width="440" alt="Hopfield ring"> |
| **Fourier, power and energy spectra** · [Method](docs/guide.md#fourier-power-and-energy-spectra)<br><img src="results/spectra/channels.png" width="440" alt="Fourier, power and energy spectra"> | **Integration error and aliasing** · [Sampling](docs/guide.md#separate-solver-error-from-sampling-error)<br><img src="results/spectra/errors.png" width="440" alt="Integration error and aliasing"> |
| **Cobweb plots** · [Rotate in 3D](results/cobweb/coupled.html)<br><img src="results/cobweb/cobweb.gif" width="440" alt="The logistic map approaches a fixed point beside a coupled map with two update paths"> | **Vector field and winding number** · [Method](docs/guide.md#trace-a-field-around-a-circle)<br><img src="results/winding.png" width="440" alt="Vector field and winding number"> |
| **Derivative zero surfaces** · [Meshes](docs/guide.md#3d-nullcline-meshes)<br><img src="results/surfaces.png" width="440" alt="Derivative zero surfaces"> | **Transparent nullclines** · [Rotate in 3D](results/renderers/nullclines.html)<br><img src="results/renderers/gr_3d.png" width="440" alt="Transparent nullclines"> |
| **Lyapunov stability** · [Energy CSV](results/stability/energy.csv)<br><img src="results/stability/stability.png" width="440" alt="Lyapunov stability"> | **Poincaré section and return map** · [Method](docs/guide.md#nullclines-and-sections)<br><img src="results/section.png" width="440" alt="Poincaré section and return map"> |
| **CPU speedups** · [Benchmark](docs/guide.md#when-to-use-cpu-threads)<br><img src="results/parallel.png" width="440" alt="CPU speedups"> | **Lyapunov exponents** · [Method](docs/guide.md#scaling-and-instability)<br><img src="results/lyapunov.png" width="440" alt="Lyapunov exponents"> |
| **Dimension convergence** · [CSV](results/dimension_history.csv)<br><img src="results/dimension_history.png" width="440" alt="Dimension convergence"> | **Local dimensions and growth** · [CSV](results/local_dimensions.csv)<br><img src="results/local_dimensions.png" width="440" alt="Local dimensions and growth"> |
| **Mandelbrot escape times** · [Map](docs/guide.md#escape-times-and-survivor-sets)<br><img src="results/escape/mandelbrot.png" width="440" alt="Mandelbrot escape times"> | **Finite-time survivor sets** · [3D mesh](results/escape/survivors.obj)<br><img src="results/escape/flow.png" width="440" alt="Finite-time survivor sets"> |
| **Regional occupation densities** · [Tests](results/ergodicity/comparison.csv)<br><img src="results/ergodicity/density.png" width="440" alt="Regional occupation densities"> | **Distribution distances over time** · [Adjusted p-values](results/ergodicity/history.csv)<br><img src="results/ergodicity/history.png" width="440" alt="Distribution distances over time"> |
| **Lorenz · ρ from 12 to 36** · [ρ CSV](results/lorenz_sweep.csv)<br><img src="results/lorenz.gif" width="440" alt="Lorenz · ρ from 12 to 36"> | **Hindmarsh–Rose · I from 1.25 to 3.5** · [I CSV](results/hindmarsh_sweep.csv)<br><img src="results/hindmarsh.gif" width="440" alt="Hindmarsh–Rose · I from 1.25 to 3.5"> |
| **Rössler · c from 2.5 to 6.5** · [c CSV](results/rossler_sweep.csv)<br><img src="results/rossler.gif" width="440" alt="Rössler · c from 2.5 to 6.5"> | **Chua circuit · α from 9 to 15.6** · [α CSV](results/chua_sweep.csv)<br><img src="results/chua.gif" width="440" alt="Chua circuit · α from 9 to 15.6"> |
| **Eight Gray–Scott patterns** · [Model](scripts/fields/patterns.jl)<br><img src="results/fields/patterns_gray_scott.png" width="440" alt="Eight Gray–Scott patterns"> | **Dividing spots** · [Model](scripts/fields/patterns.jl)<br><img src="results/fields/patterns_division.gif" width="440" alt="Dividing spots"> |
| **Turing instability** · [Model](scripts/fields/patterns.jl)<br><img src="results/fields/patterns_turing.png" width="440" alt="Turing instability"> | **Localized patterns snake** · [Branch CSV](results/fields/snaking.csv)<br><img src="results/fields/snaking.png" width="440" alt="Localized patterns snake"> |
| **Vortex mergers** · [Model](scripts/fields/chaos.jl)<br><img src="results/fields/chaos_turbulence.gif" width="440" alt="Vortex mergers"> | **Turbulent decay and spectra** · [Model](scripts/fields/chaos.jl)<br><img src="results/fields/chaos_turbulence.png" width="440" alt="Turbulent decay and spectra"> |
| **Kuramoto–Sivashinsky chaos** · [Model](scripts/fields/chaos.jl)<br><img src="results/fields/chaos_front.png" width="440" alt="Kuramoto–Sivashinsky chaos"> | **Lyapunov exponents of a PDE** · [Model](scripts/fields/chaos.jl)<br><img src="results/fields/chaos_tangents.png" width="440" alt="Lyapunov exponents of a PDE"> |
| **Wigner function of two solitons** · [Model](scripts/fields/waves.jl)<br><img src="results/fields/waves_wigner.gif" width="440" alt="Wigner function of two solitons"> | **Sine-Gordon kinks and energy drift** · [Model](scripts/fields/waves.jl)<br><img src="results/fields/waves_sine_gordon.png" width="440" alt="Sine-Gordon kinks and energy drift"> |
| **Transitions without detailed balance** · [Model](scripts/fields/noise.jl)<br><img src="results/fields/noise_nonreversible.png" width="440" alt="Transitions without detailed balance"> | **Noise splits one peak into two** · [Model](scripts/fields/noise.jl)<br><img src="results/fields/noise_induced.png" width="440" alt="Noise splits one peak into two"> |
| **A call option as a heat equation** · [Model](scripts/fields/exact.jl)<br><img src="results/fields/exact_call.png" width="440" alt="A call option as a heat equation"> | **Neural operator against a solver** · [Scorecard](results/fields/surrogate.csv)<br><img src="results/fields/surrogate_forecast.png" width="440" alt="Neural operator against a solver"> |
| **Period doubling** · [Feigenbaum ratios](results/bifurcations/feigenbaum.csv)<br><img src="results/bifurcations/logistic.png" width="440" alt="The logistic map splits from one attracting value into two, then four and more"> | **Supercritical Hopf bifurcation** · [Model](docs/guide.md#bifurcations)<br><img src="results/bifurcations/hopf.gif" width="440" alt="Supercritical Hopf bifurcation"> |

[Original stills and data](results/) · [Reproduce the figures](docs/guide.md#run-from-this-repository) · [Timing and accuracy](results/metrics.csv) · [Renderer benchmarks](scripts/renderers/README.md)

## Vector fields and phase portraits

For `dx/dt = x − x³`, arrows on either side of zero point away from it. Follow them to the left or right and you reach a stable equilibrium at −1 or 1. Arrow length is fixed by default. Brighter colors indicate faster motion, and zeros leave gaps.

![Phase line with arrows converging toward minus one and one](results/phase_line.png)

The Hopf oscillator shows how local directions turn into orbits. On the right, white dots mark 25 starting points. Trajectories brighten with time as they approach the unit circle from both sides. The origin stays fixed.

![Hopf velocity field beside trajectories from a five by five grid](results/phase_hopf.png)

```julia
using VisDyn

vector_field_plot((u,t) -> [u[1] - u[1]^3], -1.5:0.125:1.5)
arrows = -1.5:0.25:1.5
starts = -1.5:0.75:1.5
vector_field_plot(hopf, arrows, arrows; aspect_ratio=:equal)
p = phase_portrait(hopf, starts, starts; span=(0,4), dt=0.01, aspect_ratio=:equal)
plotVF!(p, hopf, (arrows, arrows); map_speed=false)  # optional overlay
```

Each axis contributes all its values to the Cartesian product. For this grid, `region=:boundary` selects the 16 edge points, including corners, and `region=:interior` selects the other nine. The default `region=:all` uses both. For a time-dependent field, set `t` to choose the instant shown by the arrows.

In three dimensions, a one-element axis lets you start every orbit on the same plane. Here the Lorenz trajectories start at `z = 20` and then move freely in all three dimensions.

![Three-dimensional Lorenz arrows and trajectories from nine coplanar starts](results/phase_lorenz.png)

```julia
vector_field_plot(lorenz, -12:6:12, -12:6:12, 5:8:37)
phase_portrait(lorenz, [-10,0,10], [-10,0,10], [20]; span=(0,3), dt=0.005)
```

Run `julia --project=. -t auto scripts/phase.jl` to [reproduce these figures](scripts/phase.jl). The portrait uses `ensemble` to integrate independent starts on Julia threads. Use a thread-safe model or run with `-t 1`.

### Reuse saved trajectories

Solve once and change the view with `dims`. Each run contains a time vector `t` and a matrix `U` with one state per column. You can pass your own `(; t, U)` in the same format.

```julia
states = state_grid(-10:10:10, -10:10:10, [20])
runs = ensemble(lorenz, states, (0,3); dt=0.005)
trajectory_plot(runs; dims=(1,3), show_starts=true)
signal_phase_plot(first(runs); signal=2, dims=(1,3))
```

See the [guide](docs/guide.md#reuse-grids-and-trajectories) for overlays, animations and nullcline slices.

## What you can do

[Work through the equations](docs/src/index.md) or [look up a function](docs/guide.md#look-up-a-formula) in Julia with `?winding_number`, for example.

- **Simulate motion.** Use `simulate` for a single trajectory or `ensemble` for multiple starting points. Try [neural, cardiac and mechanical models](docs/guide.md#bioelectric-signals-and-biomechanics).
- **Analyze signals.** Find [dominant frequencies](docs/guide.md#fourier-power-and-energy-spectra) with `signal_spectrum` and see when they occur with `spectrogram_plot`.
- **Follow updates and flows.** Trace [map iterations](docs/guide.md#cobweb-plots) with `cobweb`, measure [winding](docs/guide.md#trace-a-field-around-a-circle) with `circle_scan`, or extract [nullcline curves and surfaces](docs/guide.md#transparent-nullclines-and-interactive-attractors) with `isocontours`.
- **Check stability.** Supply a [Lyapunov function](docs/guide.md#lyapunov-stability). Use `lyapunov_trace` to check its rate of change, `stability_plot` to follow an orbit and `lyapunov_levels` to extract contours or meshes.
- **Study recurrence and chaos.** Build [return maps](docs/guide.md#nullclines-and-sections) with `poincare_map`, estimate [Lyapunov exponents](docs/guide.md#scaling-and-instability) with `lyapunov_spectrum` and track [attractor dimensions](docs/guide.md#dimension-convergence-and-the-kaplanyorke-conjecture) with `dimension_history`.
- **Follow fields.** Iterate any `step(u)` with `rollout`, check conserved quantities with `field_trace` and find growing waves with `dispersion`. Split a field into [modes](docs/guide.md#fields-and-partial-differential-equations) with `pod`, `dmd` or `spod`.
- **Follow probability.** Turn a noisy equation into a [landscape](docs/guide.md#noise-and-probability) with `diffusion_generator`, then find transition paths with `committor` and `reactive_current`.
- **Test a neural model.** Score its forecasts with `field_score`, measure its [Lyapunov exponents](scripts/fields/README.md#test-a-neural-model) with `tangent_spectrum` and recover the equation it learned with `distill`.
- **Compare trajectories.** Map [escape times](scripts/escape/README.md) with `escape_grid`. Use `occupation_test` and `occupation_history` to compare [where trajectories spend time](docs/guide.md#regional-ergodicity-diagnostics).

## Bifurcations

The final gallery rows show what changes as you vary a parameter. Use `animate_sweep` to [animate the trajectories](docs/guide.md#animate-a-parameter), or collect the values a map keeps visiting after its initial transient.

```julia
scan = bifurcation_scan(logistic_map, 2.8:0.001:4, [0.13, 0.41, 0.77];
                        burnin=2500, keep=256)
bifurcation_plot(scan; xlabel="Growth rate r", limits=(0, 1))
```

In the logistic map, the fixed point loses stability at **r = 3** and a two-cycle emerges. Use `feigenbaum_sequence` to estimate the spacing ratios between successive superstable cycles. For a continuous flow, `hopf_plot` shows how a stable cycle emerges from an equilibrium.

[Models and references](docs/guide.md#bifurcations) · [Reproduce both examples](scripts/bifurcations.jl)
