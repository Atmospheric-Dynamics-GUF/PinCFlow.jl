"""
```julia
PinCFlowMakieExt
```

Makie.jl extension (using the `CairoMakie` backend).

# See also

  - [`PinCFlow.Macros`](@ref)
"""
module PinCFlowMakieExt

using HDF5
using CairoMakie
using LaTeXStrings
using PinCFlow.Macros

import PinCFlow: plot_output, set_visualization_theme!, symmetric_contours

include("add_contour_plot!.jl")
include("add_scatter_plot!.jl")
include("symmetric_step_range.jl")

include("plot_output.jl")
include("plot_snapshot!.jl")
include("set_visualization_theme!.jl")
include("symmetric_contours.jl")

end
