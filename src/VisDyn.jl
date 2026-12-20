module VisDyn

using Plots

export cMap, cMap_def, cNormalize, qcMap_def, plotInit
export plotTrace!, plotScatter!, plotTrajectory!, plotVF!, plotNullCline!, plotGradient!
export plotValongCycle!, circularCycle, circle_scan, winding_number, winding_plot
export disk_check, recurrence_times, section_returns
export simulate, simulate_disk, ensemble, lorenz, chua, hindmarsh_rose, hopfield_ring

include("analysis.jl")
include("simulation.jl")
include("colorMap.jl")
include("plotGradient.jl")
include("animation.jl")
export animate_sweep

end
