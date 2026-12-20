```@meta
CurrentModule = VisDyn
```

# Function reference

Each entry describes the numerical rule or drawing operation. Unless otherwise
stated, `u` is one state, `t` is time and the columns of `U` are successive states.
Names ending in `!` add to an existing plot.

## Simulate a trajectory

```@docs
simulate
ensemble
simulate_disk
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

## Alphabetical index

```@index
```
