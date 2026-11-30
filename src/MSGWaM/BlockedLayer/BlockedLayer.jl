"""
```julia
BlockedLayer
```

Module for the blocked-layer scheme.

# See also

  - [`PinCFlow.MSGWaM.Interpolation`](@ref)

  - [`PinCFlow.Macros`](@ref)

  - [`PinCFlow.Types`](@ref)
"""
module BlockedLayer

using ..Interpolation
using ...Macros
using ...Types

include("blocked_fraction.jl")
include("compute_blocked_layer!.jl")
include("include_blocked_flow_drag!.jl")
include("orographic_wave_vector.jl")
include("reset_fields_in_blocked_layer!.jl")

export blocked_fraction,
    compute_blocked_layer!,
    include_blocked_flow_drag!,
    reset_fields_in_blocked_layer!

end
