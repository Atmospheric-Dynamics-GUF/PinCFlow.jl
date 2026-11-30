"""
```julia
WKBNamelist
```

Namelist for parameters used by MS-GWaM.

```julia
WKBNamelist(;
    nrx::Integer = 1,
    nry::Integer = 1,
    nrz::Integer = 1,
    nrk::Integer = 1,
    nrl::Integer = 1,
    nrm::Integer = 1,
    k_bins::Integer = 1,
    l_bins::Integer = 1,
    m_bins::Integer = 3,
    dkr_factor::Real = 1.0E-1,
    dlr_factor::Real = 1.0E-1,
    dmr_factor::Real = 1.0E-1,
    vertical_multiplication_factor::Integer = 2,
    branch::Integer = -1,
    merge_mode::Symbol = :ConstantWaveAction,
    filter_order::Integer = 2,
    smooth_tendencies::Bool = true,
    filter_type::Symbol = :ShapiroFilter,
    impact_altitude::Real = 0.0E+0,
    use_saturation::Bool = true,
    saturation_violated_message::Bool = false,
    saturation_threshold::Real = 1.0E+0,
    wkb_mode::Symbol = :NoWKB,
    orographic_flow::Symbol = :Average,
    blocking::Bool = false,
    long_threshold::Real = 2.5E-1,
    drag_coefficient::Real = 1.0E+0,
    reduction_coefficient::Real = 1.0E+0,
    orographic_weight_exponent::Real = 1.0E+0,
    wave_modes::Integer = 1,
    initial_wave_field::Function = (alpha, x, y, z) ->
        (0.0, 0.0, 0.0, 0.0, 0.0),
    elastic_mode_selection::Bool = false,
    minimum_mode_count::Integer = wave_modes,
    maximum_mode_count::Integer = wave_modes,
    minimum_power_fraction::Real = 1.0E+0,
    maximum_power_fraction::Real = 1.0E+0,
    turbulent_damping::Bool = false,
)::WKBNamelist
```

Construct a `WKBNamelist` instance with the given keyword arguments as properties, converting them to meet the type constraints.

# Fields/Keywords

  - `nrx::Int`: Number of ray-volumes launched per grid cell and wave mode in ``\\hat{x}``-direction.

  - `nry::Int`: Number of ray-volumes launched per grid cell and wave mode in ``\\hat{y}``-direction.

  - `nrz::Int`: Number of ray-volumes launched per grid cell and wave mode in ``\\hat{z}``-direction.

  - `nrk::Int`: Number of ray-volumes launched per grid cell and wave mode in ``k``-direction.

  - `nrl::Int`: Number of ray-volumes launched per grid cell and wave mode in ``l``-direction.

  - `nrm::Int`: Number of ray-volumes launched per grid cell and wave mode in ``m``-direction.

  - `k_bins::Int`: Number of ``k``-bins in the merging algorithm for single-column/multi-column mode (must be an odd number).

  - `l_bins::Int`: Number of ``l``-bins in the merging algorithm for single-column/multi-column mode (must be an odd number).

  - `m_bins::Int`: Number of ``m``-bins in the merging algorithm for single-column/multi-column mode (must be an odd number).

  - `dkr_factor::Float64`: Relative initial ray-volume extent in ``k``.

  - `dlr_factor::Float64`: Relative initial ray-volume extent in ``l``.

  - `dmr_factor::Float64`: Relative initial ray-volume extent in ``m``.

  - `vertical_multiplication_factor::Integer`: Factor that controls the size of the ray-volume arrays by accounting for ray-volume multiplication in the vertical.

  - `branch::Int`: Frequency branch.

  - `merge_mode::Symbol`: Ray-volume merging strategy (conserved quantity).

  - `filter_order::Int`: Order of the smoothing applied to the mean-flow tendencies.

  - `smooth_tendencies::Bool`: Switch for smoothing the mean-flow tendencies.

  - `filter_type::Symbol`: Filter to use for the smoothing of the mean-flow tendencies.

  - `impact_altitude::Float64`: Minimum altitude for ray-tracing and mean-flow impact.

  - `use_saturation::Bool`: Switch for the saturation scheme.

  - `saturation_violated_message::Bool`: Switch for printing a warning when the saturation criterion is locally violated directly after the saturation scheme was applied. Setting this to true when using multiple MPI processes can result in a jumbled standard output.

  - `saturation_threshold::Float64`: Relative saturation threshold.

  - `wkb_mode::Symbol`: Approximations used by MS-GWaM.

  - `orographic_flow::Symbol`: Method used to approximate quantities of the mountain-wave-generating background flow.

  - `blocking::Bool`: Switch for parameterizing blocking in WKB-mountain-wave simulations.

  - `long_threshold::Float64`: Long-number threshold used by the blocked-layer scheme.

  - `drag_coefficient::Float64`: Dimensionless drag coefficient used by the blocked-layer scheme.

  - `reduction_coefficient::Float64`: Dimensionless coefficient that regulates how much of the blocked layer contributes to a reduction of the wave amplitude.

  - `orographic_weight_exponent::Float64`: Exponent applied to orographic wave amplitudes in the weighted-average calculation of a single orographic wave vector for the blocked-flow drag.

  - `wave_modes::Int`: Number of wave modes per grid cell.

  - `initial_wave_field::FunctionWrapper{NTuple{5, Float64}, Tuple{Int, Float64, Float64, Float64}}`: Function used to set the initial wavenumbers, intrinsic frequency and wave-action density of each wave mode.

  - `elastic_mode_selection::Bool`: Switch for elastic mode selection in ray-volume sources.

  - `minimum_mode_count::Int`: Minimum number of modes selected by the elastic-mode-selection algorithm.

  - `minimum_mode_count::Int`: Maximum number of modes selected by the elastic-mode-selection algorithm.

  - `minimum_power_fraction::Float64`: Minimum power fraction retained by the elastic-mode-selection algorithm.

  - `maximum_power_fraction::Float64`: Maximum power fraction retained by the elastic-mode-selection algorithm.

  - `turbulent_damping::Bool`: Damping of wave-action density due to turbulence.

!!! danger "Experimental"
    The blocked-layer scheme is an experimental feature that hasn't been fully validated yet.

!!! danger "Experimental"
    The turbulent damping of wave-action density is an experimental feature that hasn't been validated yet.

!!! danger "Experimental"
    The elastic mode selection is an experimental feature adapted from [Banerjee (2026)](https://doi.org/10.5281/zenodo.20582010).
"""
struct WKBNamelist
    nrx::Int
    nry::Int
    nrz::Int
    nrk::Int
    nrl::Int
    nrm::Int
    k_bins::Int
    l_bins::Int
    m_bins::Int
    dkr_factor::Float64
    dlr_factor::Float64
    dmr_factor::Float64
    vertical_multiplication_factor::Int
    branch::Int
    merge_mode::Symbol
    filter_order::Int
    smooth_tendencies::Bool
    filter_type::Symbol
    impact_altitude::Float64
    use_saturation::Bool
    saturation_violated_message::Bool
    saturation_threshold::Float64
    wkb_mode::Symbol
    orographic_flow::Symbol
    blocking::Bool
    long_threshold::Float64
    drag_coefficient::Float64
    reduction_coefficient::Float64
    orographic_weight_exponent::Float64
    wave_modes::Int
    initial_wave_field::FunctionWrapper{
        NTuple{5, Float64},
        Tuple{Int, Float64, Float64, Float64},
    }
    elastic_mode_selection::Bool
    minimum_mode_count::Int
    maximum_mode_count::Int
    minimum_power_fraction::Float64
    maximum_power_fraction::Float64
    turbulent_damping::Bool
end

function WKBNamelist(;
    nrx::Integer = 1,
    nry::Integer = 1,
    nrz::Integer = 1,
    nrk::Integer = 1,
    nrl::Integer = 1,
    nrm::Integer = 1,
    k_bins::Integer = 1,
    l_bins::Integer = 1,
    m_bins::Integer = 3,
    dkr_factor::Real = 1.0E-1,
    dlr_factor::Real = 1.0E-1,
    dmr_factor::Real = 1.0E-1,
    vertical_multiplication_factor::Integer = 2,
    branch::Integer = -1,
    merge_mode::Symbol = :ConstantWaveAction,
    filter_order::Integer = 2,
    smooth_tendencies::Bool = true,
    filter_type::Symbol = :ShapiroFilter,
    impact_altitude::Real = 0.0E+0,
    use_saturation::Bool = true,
    saturation_violated_message::Bool = false,
    saturation_threshold::Real = 1.0E+0,
    wkb_mode::Symbol = :NoWKB,
    orographic_flow::Symbol = :Average,
    blocking::Bool = false,
    long_threshold::Real = 2.5E-1,
    drag_coefficient::Real = 1.0E+0,
    reduction_coefficient::Real = 1.0E+0,
    orographic_weight_exponent::Real = 1.0E+0,
    wave_modes::Integer = 1,
    initial_wave_field::Function = (alpha, x, y, z) ->
        (0.0, 0.0, 0.0, 0.0, 0.0),
    elastic_mode_selection::Bool = false,
    minimum_mode_count::Integer = wave_modes,
    maximum_mode_count::Integer = wave_modes,
    minimum_power_fraction::Real = 1.0E+0,
    maximum_power_fraction::Real = 1.0E+0,
    turbulent_damping::Bool = false,
)::WKBNamelist
    WKBNamelist(
        Int(nrx),
        Int(nry),
        Int(nrz),
        Int(nrk),
        Int(nrl),
        Int(nrm),
        Int(k_bins),
        Int(l_bins),
        Int(m_bins),
        Float64(dkr_factor),
        Float64(dlr_factor),
        Float64(dmr_factor),
        Int(vertical_multiplication_factor),
        Int(branch),
        merge_mode,
        Int(filter_order),
        smooth_tendencies,
        filter_type,
        Float64(impact_altitude),
        use_saturation,
        saturation_violated_message,
        Float64(saturation_threshold),
        wkb_mode,
        orographic_flow,
        blocking,
        Float64(long_threshold),
        Float64(drag_coefficient),
        Float64(reduction_coefficient),
        Float64(orographic_weight_exponent),
        Int(wave_modes),
        initial_wave_field,
        elastic_mode_selection,
        Int(minimum_mode_count),
        Int(maximum_mode_count),
        Float64(minimum_power_fraction),
        Float64(maximum_power_fraction),
        turbulent_damping,
    )
end
