# VisDyn.jl Documentary

A 12-chapter animated film (~3 min 44 s at 1280×720, 30 fps) telling the visual story of dynamical systems — from **discrete difference equations** to **ODE flows, hidden geometry, bifurcations, chaos, ergodicity, SDE probability landscapes, infinite-dimensional PDEs, and neural operator audits** — covering every idea and example in [`README.md`](../README.md).

Every frame is rendered with headless **EGL + OpenGL** (NVIDIA GPU via Slurm `--gres=gpu:1`, or Mesa `llvmpipe` via `--cpu-gl`), with crisp **FreeType2** typography, live equations, and **scholarly footnotes** baked directly into the bottom bar of every frame (and exported to `document_results/footnotes.md`).

All rendered videos, posters, and generated tables go to `document_results/`, which is gitignored.

## Quick start (via Slurm)

```bash
# Full 12-chapter HD render on the GPU via Slurm (1280×720 @ 30 fps)
./documentary/run_all.sh

# Render selected chapters only
./documentary/run_all.sh 1 4 11

# Custom resolution / FPS / quality
DOC_WIDTH=1920 DOC_HEIGHT=1080 DOC_FPS=30 DOC_CRF=18 ./documentary/run_all.sh

# Fast poster PNG preview (1 frame per chapter) on CPU OpenGL without waiting for GPU
./documentary/run_all.sh --poster --cpu-gl

# Monitor queue and logs
squeue --me
tail -f logs/documentary/visdyn_doc-*.log
```

## Story Arc & README Coverage

| # | Script | Act & Title | README.md Ideas & Examples Covered |
|---:|---|---|---|
| 01 | `01_prologue_winding.jl` | **Prologue:** Arrows on a Circle | Winding number (`circle_scan`), 1D phase line `x−x³`, 2D Hopf 5×5 (boundary vs interior), 3D Lorenz 9 coplanar starts (`z=20`) |
| 02 | `02_discrete_maps.jl` | **Act I:** Difference Equations & Cobwebs | 1D logistic cobweb, 2D coupled 3D cobweb (orange x / pink y), logistic bifurcation scan, Feigenbaum δ convergence |
| 03 | `03_continuous_flows.jl` | **Act II:** Living Oscillators & Ring Attractors | All 6 gallery models (`rhythmic_joint`, `bistable_motion`, `fitzhugh_nagumo`, `hodgkin_huxley`, `wilson_cowan`, `ecg_oscillator`), Pressure/ECG/EEG signals, 64-neuron `hopfield_ring` |
| 04 | `04_geometry_stability.jl` | **Act III:** Nullclines & Lyapunov Traps | 2D transparent nullclines (`isocontours`), 3D Lorenz zero-derivative surfaces (`nullcline_mesh`), Lyapunov bowl & 3D sphere `V=1` (`lyapunov_trace`, `lyapunov_levels`) |
| 05 | `05_bifurcations_zoo.jl` | **Act IV:** Bifurcations & Chaotic Attractors | Supercritical Hopf bifurcation + live sweeps of Lorenz (`ρ`), Hindmarsh–Rose (`I`), Rössler (`c`), and Chua (`α`) |
| 06 | `06_chaos_dimensions.jl` | **Act V:** Poincaré, Stretching & Dimensions | Poincaré slice `z=27` & return map, tangent ellipsoid & Lyapunov spectrum (`divergence_trace`, `lyapunov_spectrum`), `dimension_history` vs `kaplan_yorke`, `local_dimensions` |
| 07 | `07_escape_survivors.jl` | **Act VI:** Escape Times & Survivors | Mandelbrot escape times & nested boundaries, 3D rotating-flow survivor mesh, 32D neural SDE survival curves |
| 08 | `08_spectra_honesty.jl` | **Act VII:** Spectra, Aliasing & Speed | Two-channel FFT/Welch/spectrogram (10+21 Hz & chirp), RK4 solver error vs 21 Hz Nyquist aliasing, `results/parallel.csv` CPU speedups |
| 09 | `09_ergodicity.jl` | **Act VIII:** Regional Ergodicity | Lorenz left/right lobe occupation densities vs driven double well, `occupation_history` MMD/KS distances & Holm p-values |
| 10 | `10_sde_landscapes.jl` | **Act IX:** SDEs & Probability Landscapes | Double-well particle cloud → Fokker–Planck density, Maier–Stein nonreversible `committor` & `reactive_current`, noise-induced peak splitting |
| 11 | `11_pde_patterns_waves.jl` | **Act X:** PDEs, Patterns & Quantum Waves | Black–Scholes call = heat equation, Turing dispersion dome & Gray–Scott dividing spots, Swift–Hohenberg snaking, NLS two-soliton Wigner function (negative fringes!), Sine–Gordon kinks & energy trace |
| 12 | `12_turbulence_ai.jl` | **Act XI:** Turbulence & Neural Operator Audits | Kuramoto–Sivashinsky chaos, 2D Navier–Stokes vortex mergers & shell spectrum, `results/fields/surrogate.csv` FNO vs solver scorecard, distilled PDE law & epilogue |

## Files in `documentary/`

- `gl_engine.jl` — Headless EGL + OpenGL 4.x renderer, texture helpers, and `FFMPEG_jll` H.264 MP4 streaming pipe
- `gl_text.jl` — Pure-Julia `FreeType2_jll` Unicode math font renderer & glyph texture cache
- `footnotes.jl` — Complete chapter metadata, equations, scholarly footnotes, and Markdown exporter
- `common.jl` — Scientific colormaps (`magma`, `viridis`, `inferno`, `diverging`), 2D/3D primitives, HUD/footnote chrome, CSV loaders, and `run_chapter`
- `01_*.jl` … `12_*.jl` — Self-contained chapter animation scripts
- `assemble.jl` — Lossless concatenation into `document_results/visdyn_documentary.mp4`
- `render.slurm`, `assemble.slurm`, `run_all.sh` — Brief Slurm submission scripts
