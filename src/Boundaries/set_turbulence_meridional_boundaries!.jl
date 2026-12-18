"""
```julia
set_turbulence_meridional_boundaries!(
    state::State,
    variables::BoundaryPredictands,
)::Nothing
```

Enforce meridional boundary conditions for turbulence energies.

```julia
set_turbulence_meridional_boundaries!(
    state::State,
    variables::BoundaryReconstructions,
)::Nothing
```

Enforce meridional boundary conditions for reconstructions of turbulence energies.

```julia
set_turbulence_meridional_boundaries!(
    state::State,
    variables::AbstractBoundaryWKBVariables,
)::Nothing
```

Enforce meridional boundary conditions for turbulence WKB variables by dispatching to the appropriate method.

```julia
set_turbulence_meridional_boundaries!(
    state::State,
    variables::AbstractBoundaryWKBVariables,
    turbulence_scheme::Val{:NoTurbulence},
)::Nothing
```

Return for configurations without turbulence parameterization.

```julia
set_turbulence_meridional_boundaries!(
    state::State,
    variables::AbstractBoundaryWKBIntegrals,
    turbulence_scheme::Union{Val{:TKEScheme}, Val{:TTEScheme}},
)::Nothing
```

Return for turbulence WKB integrals as these are not needed in halo/boundary cells (see [`PinCFlow.MSGWaM.MeanFlowEffect.compute_gw_turbulence_tendencies!`](@ref)).

```julia
set_turbulence_meridional_boundaries!(
    state::State,
    variables::BoundaryWKBTendencies,
    turbulence_scheme::Union{Val{:TKEScheme}, Val{:TTEScheme}},
)::Nothing
```

Enforce meridional boundary conditions for turbulence WKB tendencies.

# Arguments

  - `state`: Model state.

  - `variables`: Boundary-variable category.

  - `turbulence_scheme`: General turbulence parameterization configuration.

# See also

  - [`PinCFlow.Boundaries.set_meridional_boundaries_of_field!`](@ref)
"""
function set_turbulence_meridional_boundaries! end

function set_turbulence_meridional_boundaries!(
    state::State,
    variables::BoundaryPredictands,
)::Nothing
    (; namelists, domain) = state
    (; tke, tape) = state.turbulence.turbulencepredictands
    (; turbulence_scheme) = state.namelists.turbulence

    set_meridional_boundaries_of_field!(tke, namelists, domain)

    if turbulence_scheme === :TTEScheme
        set_meridional_boundaries_of_field!(tape, namelists, domain)
    end

    nothing
end

function set_turbulence_meridional_boundaries!(
    state::State,
    variables::BoundaryReconstructions,
)::Nothing
    (; namelists, domain) = state
    (; tketilde, tapetilde) = state.turbulence.turbulencereconstructions
    (; turbulence_scheme) = state.namelists.turbulence

    set_meridional_boundaries_of_field!(tketilde, namelists, domain)

    if turbulence_scheme === :TTEScheme
        set_meridional_boundaries_of_field!(tapetilde, namelists, domain)
    end

    nothing
end

function set_turbulence_meridional_boundaries!(
    state::State,
    variables::AbstractBoundaryWKBVariables,
)::Nothing
    (; turbulence_scheme) = state.namelists.turbulence

    @dispatch_turbulence_scheme set_turbulence_meridional_boundaries!(
        state::State,
        variables::AbstractBoundaryWKBVariables,
        Val(turbulence_scheme),
    )

    nothing
end

function set_turbulence_meridional_boundaries!(
    state::State,
    variables::AbstractBoundaryWKBVariables,
    turbulence_scheme::Val{:NoTurbulence},
)::Nothing
    nothing
end

function set_turbulence_meridional_boundaries!(
    state::State,
    variables::BoundaryWKBIntegrals,
    turbulence_scheme::Union{Val{:TKEScheme}, Val{:TTEScheme}},
)::Nothing
    nothing
end

function set_turbulence_meridional_boundaries!(
    state::State,
    variables::BoundaryWKBTendencies,
    turbulence_scheme::Union{Val{:TKEScheme}, Val{:TTEScheme}},
)::Nothing
    (; namelists, domain) = state
    (;
        dtkedt0,
        shearq2,
        dtapedt0,
        convectiveq1,
        convectiveq2,
        buoyancyq1,
        buoyancyq0,
    ) = state.turbulence.turbulencewkbtendencies
    (; gw_coupling) = state.namelists.turbulence

    if !gw_coupling
        return nothing
    end

    set_meridional_boundaries_of_field!(dtkedt0, namelists, domain)
    set_meridional_boundaries_of_field!(shearq2, namelists, domain)
    set_meridional_boundaries_of_field!(buoyancyq1, namelists, domain)
    set_meridional_boundaries_of_field!(buoyancyq0, namelists, domain)

    if turbulence_scheme === Val(:TTEScheme)
        set_meridional_boundaries_of_field!(dtapedt0, namelists, domain)
        set_meridional_boundaries_of_field!(convectiveq1, namelists, domain)
        set_meridional_boundaries_of_field!(convectiveq2, namelists, domain)
    end
    nothing
end
