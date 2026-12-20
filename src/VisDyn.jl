module VisDyn

using Plots

export cMap, cMap_def, cNormalize, qcMap_def, plotInit
export plotTrace!, plotScatter!, plotTrajectory!, plotVF!, plotNullCline!, plotGradient!
export plotValongCycle!, circularCycle, circle_scan, winding_number, winding_plot
export disk_check, recurrence_times, section_returns
export simulate, simulate_disk, ensemble, lorenz, rossler, chua, hindmarsh_rose, hopfield_ring

include("analysis.jl")
include("simulation.jl")
include("biological.jl")
export fitzhugh_nagumo, hodgkin_huxley, wilson_cowan, ecg_oscillator
export rhythmic_joint, bistable_motion
include("colorMap.jl")
include("plotGradient.jl")
include("animation.jl")
include("bifurcations.jl")
include("cobweb.jl")
export cobweb, cobweb_plot
export logistic_map, bifurcation_scan, bifurcation_plot, feigenbaum_sequence, hopf, hopf_plot
export animate_sweep
include("diagnostics.jl")
include("dimensions.jl")
export convergence_rate, kaplan_yorke, spectrum_trace, local_dimensions, dimension_history
include("diagnostic_plots.jl")
include("surfaces.jl")
include("stability.jl")
export lyapunov_trace, lyapunov_levels, stability_plot
include("escape.jl")
include("spectra.jl")
include("occupation.jl")
export occupation_test, occupation_history
export signal_spectrum, field_spectrum, spectrum_plot, spectrogram_plot
export escape_times, escape_grid, escape_boundary
export nullcline_mesh, nullcline_band, mesh_plot, write_obj
export isocontours, plot_isocontour!
export section_plot, dimension_plot, lyapunov_plot, convergence_plot
export nullcline_scan, poincare_map, dimension_estimates, lyapunov_spectrum, divergence_trace

end
