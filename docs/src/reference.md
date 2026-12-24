```@meta
CurrentModule = VisDyn
```

# Function reference

Each entry describes the numerical rule or drawing operation. Unless otherwise
stated, `u` is one state, `t` is time and the columns of `U` are successive states.
Names ending in `!` add to an existing plot.

## Simulate a trajectory

```@docs
state_grid
simulate
ensemble
simulate_disk
animate_frames
animate_sweep
```

## Choose a model

Pass a field such as `lorenz` directly to `simulate`. For a parameter override
use a closure such as `(u,t) -> lorenz(u,t; ρ=18.)`. The ring constructor
returns a field once you choose a neuron count.

```@docs
lorenz
rossler
chua
hindmarsh_rose
hopfield_ring
fitzhugh_nagumo
hodgkin_huxley
wilson_cowan
ecg_oscillator
rhythmic_joint
bistable_motion
```

## Draw trajectories and fields

```@docs
plotInit
trajectory_plot
signal_phase_plot
animate_signal_phase
vector_field_plot
phase_portrait
plotTrajectory!
plotScatter!
plotTrace!
plotVF!
plotGradient!
plotValongCycle!
cNormalize
cMap
cMap_def
qcMap_def
```

## Analyze frequencies

```@docs
signal_spectrum
field_spectrum
spectrum_plot
spectrogram_plot
```

## Locate equilibria and level sets

```@docs
circularCycle
circle_scan
winding_number
winding_plot
nullcline_scan
nullcline_slice_plot
plotNullCline!
isocontours
plot_isocontour!
nullcline_mesh
nullcline_band
mesh_plot
write_obj
```

## Check trapping and stability

```@docs
disk_check
lyapunov_trace
lyapunov_levels
stability_plot
```

## Measure returns and escape

```@docs
recurrence_times
section_returns
poincare_map
section_plot
escape_times
escape_grid
escape_boundary
occupation_test
occupation_history
```

## Estimate growth and dimension

```@docs
divergence_trace
lyapunov_spectrum
lyapunov_plot
spectrum_trace
dimension_estimates
dimension_plot
kaplan_yorke
local_dimensions
local_dimension_growth
dimension_history
convergence_rate
convergence_plot
```

## Iterate maps and explore bifurcations

```@docs
cobweb
cobweb_plot
logistic_map
bifurcation_scan
bifurcation_plot
feigenbaum_sequence
hopf
hopf_plot
```

## Follow a field in space and time

A field history keeps time on its last axis, so `U[x,t]` has one state per column and
`U[x,y,t]` one image per time. `rollout` accepts any `step(u)`, whether it wraps a
solver, a map or a neural network.

```@docs
rollout
field_trace
field_score
shell_spectrum
dispersion
wigner
husimi
madelung
```

## Draw fields

```@docs
spacetime_plot
field_plot
animate_field
trace_plot
shell_plot
dispersion_plot
branch_plot
```

## Split a field into modes

```@docs
pod
dmd
spod
track_shift
comove
mode_plot
pseudospectrum
pseudospectrum_plot
```

## Perturb any stepper

```@docs
tangent_spectrum
covariant_vectors
tangent_plot
```

## Follow probability

For a stochastic equation `dX = b(X)dt + σ(X)dW`, pass the drift b and `D = σ²/2`.

```@docs
diffusion_generator
stationary_density
committor
mean_passage
probability_current
reactive_current
entropy_production
drift_diffusion
landscape_plot
```

## Recover an equation from data

```@docs
distill
```

## Alphabetical index

```@index
```
