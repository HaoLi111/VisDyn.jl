# VisDyn.jl

Explore dynamical systems in Julia. Simulate a trajectory, change a parameter, and see when a fixed point gives way to a cycle.

[Quick start](#quick-start) · [Gallery](#gallery) · [Functions](#what-you-can-do) · [Guide](docs/guide.md)

## Quick start

With Julia 1.10 or later, open the repository and run `julia --project=.`. At the Julia prompt, try the logistic map.

```julia
using Pkg
Pkg.instantiate()
using VisDyn

# Follow one starting point for 12 steps.
cobweb_plot(x -> logistic_map(x, 2.75), 0.08, 0:0.002:1; steps=12)

# Compare three starting points as the growth rate changes.
scan = bifurcation_scan(logistic_map, 2.8:0.001:4, [0.13, 0.41, 0.77];
                        burnin=2500, keep=256)
bifurcation_plot(scan; xlabel="Growth rate r", limits=(0, 1))
```

## Gallery

In the first animation, the staircase on the left closes in on a fixed point. In the diagram beside it, read each vertical slice as the values the map keeps visiting. At **r = 3**, the fixed point loses stability and a two-cycle emerges.

| **Cobweb plots** · [Rotate in 3D](results/cobweb/coupled.html)<br><img src="results/cobweb/cobweb.gif" width="440" alt="The logistic map approaches a fixed point beside a coupled map with two update paths"> | **Period doubling** · [Feigenbaum ratios](results/bifurcations/feigenbaum.csv)<br><img src="results/bifurcations/logistic.png" width="440" alt="The logistic map splits from one attracting value into two, then four and more"> |
|:---:|:---:|
| **Lorenz · ρ from 12 to 36** · [ρ CSV](results/lorenz_sweep.csv)<br><img src="results/lorenz.gif" width="440" alt="Lorenz · ρ from 12 to 36"> | **Hindmarsh–Rose · I from 1.25 to 3.5** · [I CSV](results/hindmarsh_sweep.csv)<br><img src="results/hindmarsh.gif" width="440" alt="Hindmarsh–Rose · I from 1.25 to 3.5"> |
| **Rössler · c from 2.5 to 6.5** · [c CSV](results/rossler_sweep.csv)<br><img src="results/rossler.gif" width="440" alt="Rössler · c from 2.5 to 6.5"> | **Chua circuit · α from 9 to 15.6** · [α CSV](results/chua_sweep.csv)<br><img src="results/chua.gif" width="440" alt="Chua circuit · α from 9 to 15.6"> |
| **Supercritical Hopf bifurcation** · [Model](docs/guide.md#bifurcations)<br><img src="results/bifurcations/hopf.gif" width="440" alt="Supercritical Hopf bifurcation"> | **Vector field and winding number** · [Method](docs/guide.md#trace-a-field-around-a-circle)<br><img src="results/winding.png" width="440" alt="Vector field and winding number"> |
| **FitzHugh–Nagumo** · [CSV](results/fitzhugh_nagumo.csv)<br><img src="results/fitzhugh_nagumo.gif" width="440" alt="FitzHugh–Nagumo"> | **Hodgkin–Huxley** · [CSV](results/hodgkin_huxley.csv)<br><img src="results/hodgkin_huxley.gif" width="440" alt="Hodgkin–Huxley"> |
| **Wilson–Cowan** · [CSV](results/wilson_cowan.csv)<br><img src="results/wilson_cowan.gif" width="440" alt="Wilson–Cowan"> | **ECG oscillator** · [CSV](results/ecg_oscillator.csv)<br><img src="results/ecg_oscillator.gif" width="440" alt="ECG oscillator"> |
| **Rhythmic joint** · [CSV](results/rhythmic_joint.csv)<br><img src="results/rhythmic_joint.gif" width="440" alt="Rhythmic joint"> | **Driven double well** · [CSV](results/bistable_motion.csv)<br><img src="results/bistable_motion.gif" width="440" alt="Driven double well"> |
| **Pressure, ECG and EEG** · [Models](docs/guide.md#gallery-and-measurements)<br><img src="results/signals.png" width="440" alt="Pressure, ECG and EEG"> | **Hopfield ring** · [Model](docs/guide.md#gallery-and-measurements)<br><img src="results/hopfield.png" width="440" alt="Hopfield ring"> |
| **Derivative zero surfaces** · [Meshes](docs/guide.md#3d-nullcline-meshes)<br><img src="results/surfaces.png" width="440" alt="Derivative zero surfaces"> | **Transparent nullclines** · [Rotate in 3D](results/renderers/nullclines.html)<br><img src="results/renderers/gr_3d.png" width="440" alt="Transparent nullclines"> |
| **Lyapunov stability** · [Energy CSV](results/stability/energy.csv)<br><img src="results/stability/stability.png" width="440" alt="Lyapunov stability"> | **Poincaré section and return map** · [Method](docs/guide.md#nullclines-and-sections)<br><img src="results/section.png" width="440" alt="Poincaré section and return map"> |
| **Dimension convergence** · [CSV](results/dimension_history.csv)<br><img src="results/dimension_history.png" width="440" alt="Dimension convergence"> | **Local dimensions and growth** · [CSV](results/local_dimensions.csv)<br><img src="results/local_dimensions.png" width="440" alt="Local dimensions and growth"> |
| **Regional occupation densities** · [Tests](results/ergodicity/comparison.csv)<br><img src="results/ergodicity/density.png" width="440" alt="Regional occupation densities"> | **Distribution distances over time** · [Adjusted p-values](results/ergodicity/history.csv)<br><img src="results/ergodicity/history.png" width="440" alt="Distribution distances over time"> |
| **Mandelbrot escape times** · [Map](docs/guide.md#escape-times-and-survivor-sets)<br><img src="results/escape/mandelbrot.png" width="440" alt="Mandelbrot escape times"> | **Finite-time survivor sets** · [3D mesh](results/escape/survivors.obj)<br><img src="results/escape/flow.png" width="440" alt="Finite-time survivor sets"> |
| **Fourier, power and energy spectra** · [Method](docs/guide.md#fourier-power-and-energy-spectra)<br><img src="results/spectra/channels.png" width="440" alt="Fourier, power and energy spectra"> | **Integration error and aliasing** · [Sampling](docs/guide.md#separate-solver-error-from-sampling-error)<br><img src="results/spectra/errors.png" width="440" alt="Integration error and aliasing"> |
| **Lyapunov exponents** · [Method](docs/guide.md#scaling-and-instability)<br><img src="results/lyapunov.png" width="440" alt="Lyapunov exponents"> | **CPU speedups** · [Benchmark](docs/guide.md#when-to-use-cpu-threads)<br><img src="results/parallel.png" width="440" alt="CPU speedups"> |

[Original stills and data](results/) · [Reproduce the figures](docs/guide.md#run-from-this-repository) · [Timing and accuracy](results/metrics.csv) · [Renderer benchmarks](scripts/renderers/README.md)

## What you can do

- **Simulate and animate.** Run one trajectory with `simulate`, multiple starts with `ensemble`, or a [parameter sweep](docs/guide.md#animate-a-parameter) with `animate_sweep`.
- **Explore maps and bifurcations.** Trace [scalar or coupled updates](docs/guide.md#cobweb-plots) with `cobweb`, estimate Feigenbaum ratios with `feigenbaum_sequence`, or plot [Hopf cycles](docs/guide.md#bifurcations) with `hopf_plot`.
- **Study phase space.** Measure [winding](docs/guide.md#trace-a-field-around-a-circle) with `circle_scan`, extract [nullclines and surfaces](docs/guide.md#transparent-nullclines-and-interactive-attractors) with `isocontours`, and build return maps with `poincare_map`.
- **Check stability.** Supply a [Lyapunov function](docs/guide.md#lyapunov-stability). Use `lyapunov_trace` to check its rate of change, `stability_plot` to follow an orbit, and `lyapunov_levels` to extract contours or meshes.
- **Measure chaos.** Estimate [Lyapunov exponents](docs/guide.md#scaling-and-instability) with `lyapunov_spectrum` and track [dimension estimates](docs/guide.md#dimension-convergence-and-the-kaplanyorke-conjecture) with `dimension_history`.
- **Compare starting points.** Use `occupation_test` and `occupation_history` to compare [where trajectories spend time](docs/guide.md#regional-ergodicity-diagnostics). Map [escape times](scripts/escape/README.md) on CPUs or GPUs with `escape_grid`.
- **Analyze signals.** Model [neurons, biosignals and motion](docs/guide.md#bioelectric-signals-and-biomechanics). Use `signal_spectrum` and `spectrogram_plot` to see [which frequencies dominate](docs/guide.md#fourier-power-and-energy-spectra) and when.
