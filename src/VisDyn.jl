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
include("trajectories.jl")
export state_grid, trajectory_plot, signal_phase_plot, animate_signal_phase
include("phase.jl")
export vector_field_plot, phase_portrait
include("animation.jl")
include("bifurcations.jl")
include("cobweb.jl")
export cobweb, cobweb_plot
export logistic_map, bifurcation_scan, bifurcation_plot, feigenbaum_sequence, hopf, hopf_plot
export animate_frames, animate_sweep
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
export nullcline_slice_plot, local_dimension_growth
export section_plot, dimension_plot, lyapunov_plot, convergence_plot
export nullcline_scan, poincare_map, dimension_estimates, lyapunov_spectrum, divergence_trace

include("fields.jl")
export rollout, field_trace, shell_spectrum, dispersion, wigner, husimi, madelung
include("field_plots.jl")
export spacetime_plot, field_plot, animate_field, trace_plot, shell_plot, dispersion_plot, branch_plot
include("modes.jl")
export pod, dmd, spod, track_shift, comove, mode_plot, pseudospectrum, pseudospectrum_plot
include("tangent.jl")
export tangent_spectrum, covariant_vectors, tangent_plot
include("stochastic.jl")
export diffusion_generator, stationary_density, committor, mean_passage, entropy_production
export probability_current, reactive_current, drift_diffusion, landscape_plot
include("distill.jl")
export distill, field_score

end
