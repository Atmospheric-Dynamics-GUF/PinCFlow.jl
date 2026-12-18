"""
```julia
compute_volume_force(
    state::State,
    i::Integer,
    j::Integer,
    k::Integer,
    variable::Union{U, V, W, P, Chi},
)::AbstractFloat
```

Return the volume force in the equation specified by `variable`, by dispatching to an equation-and-WKB-mode specific method.

```julia
compute_volume_force(
    state::State,
    i::Integer,
    j::Integer,
    k::Integer,
    variable::Union{U, V, W, Chi, TKE, TAPE},
    wkb_mode::Val{:NoWKB},
)::AbstractFloat
```

Return ``0`` as the volume force in non-WKB configurations (for all variables except the mass-weighted potential temperature).

```julia
compute_volume_force(
    state::State,
    i::Integer,
    j::Integer,
    k::Integer,
    variable::U,
    wkb_mode::Union{Val{:SteadyState}, Val{:SingleColumn}, Val{:MultiColumn}},
)::AbstractFloat
```

Return the gravity-wave drag on the zonal momentum, interpolated to ``\\left(i + 1 / 2, j, k\\right)``.

```julia
compute_volume_force(
    state::State,
    i::Integer,
    j::Integer,
    k::Integer,
    variable::V,
    wkb_mode::Union{Val{:SteadyState}, Val{:SingleColumn}, Val{:MultiColumn}},
)::AbstractFloat
```

Return the gravity-wave drag on the meridional momentum, interpolated to ``\\left(i, j + 1 / 2, k\\right)``.

```julia
compute_volume_force(
    state::State,
    i::Integer,
    j::Integer,
    k::Integer,
    variable::W,
    wkb_mode::Union{Val{:SteadyState}, Val{:SingleColumn}, Val{:MultiColumn}},
)::AbstractFloat
```

Return the gravity-wave drag on the transformed vertical momentum, interpolated to ``\\left(i, j, k + 1 / 2\\right)``, as given by

```math
\\left(\\frac{\\partial \\hat{w}}{\\partial t}\\right)_\\mathrm{w} = \\left[G^{1 3} \\left(\\frac{\\partial u}{\\partial t}\\right)_\\mathrm{w}\\right]_{k + 1 / 2} + \\left[G^{2 3} \\left(\\frac{\\partial v}{\\partial t}\\right)_\\mathrm{w}\\right]_{k + 1 / 2}.
```

```julia
compute_volume_force(
    state::State,
    i::Integer,
    j::Integer,
    k::Integer,
    variable::P,
    wkb_mode::Val{:NoWKB},
)::AbstractFloat
```

Return the conductive heating.

```julia
compute_volume_force(
    state::State,
    i::Integer,
    j::Integer,
    k::Integer,
    variable::P,
    wkb_mode::Union{Val{:SteadyState}, Val{:SingleColumn}, Val{:MultiColumn}},
)::AbstractFloat
```

Return the sum of gravity-wave impact on the mass-weighted potential temperature and conductive heating.

```julia
compute_volume_force(
    state::State,
    i::Integer,
    j::Integer,
    k::Integer,
    variables::Chi,
    wkb_mode::Union{Val{:SteadyState}, Val{:SingleColumn}, Val{:MultiColumn}},
)::AbstractFloat
```

Return the tracer flux convergence due to gravity waves.

```julia
compute_volume_force(
    state::State,
    i::Integer,
    j::Integer,
    k::Integer,
    variables::TKE,
)::AbstractFloat
```

Return the mass-weighted impact of the large-scale shear ``\\mathcal{S}``, the buoyancy ``\\mathcal{B}`` and ``\\left(\\frac{\\partial e_\\mathrm{k}}{\\partial t}\\right)_\\mathrm{w}``, which is the impact of the gravity-wave shear,  on the TKE, given by

```math
\\left(\\frac{\\partial \\rho e_\\mathrm{k}}{\\partial t}\\right) = \\rho\\left[\\mathcal{S} + \\mathcal{B} + \\left(\\frac{\\partial e_\\mathrm{k}}{\\partial t}\\right)_\\mathrm{w}\\right]
```

with

```math
\\begin{align*}
\\mathcal{S} &= K_\\mathrm{M}\\left[\\left(\\frac{\\partial u}{\\partial \\hat{z}}\\right)^2 + \\left(\\frac{\\partial v}{\\partial \\hat{z}}\\right)^2\\right] \\;, \\\\
\\mathcal{B} &= -K_\\mathrm{H}\\left(N^2 + \\frac{1}{J}\\frac{\\partial b}{\\partial \\hat{z}}\\right) \\;,
\\end{align*}
```
where ``K_\\mathrm{M}`` and ``K_\\mathrm{H}`` represent the eddy diffusion coefficients for momentum and heat, respectively, and the turbulence impact of the gravity-wave shear ``\\left(\\frac{\\partial e_\\mathrm{k}}{\\partial t}\\right)_\\mathrm{w}`` is obtained by dispatching to a WKB-mode specific method. See [`PinCFlow.MSGWaM.MeanFlowEffect.compute_gw_turbulence_tendencies!`](@ref) for the documentation on the turbulence impact of the gravity-wave shear, and see [`PinCFlow.MSGWaM.MeanFlowEffect.compute_gw_turbulence_integrals!`](@ref) for the documentation on the gravity-wave shear.

```julia
compute_volume_force(
    state::State,
    i::Integer,
    j::Integer,
    k::Integer,
    variables::TKE,
    wkb_mode::Union{Val{:SteadyState}, Val{:SingleColumn}, Val{:MultiColumn}},
)::AbstractFloat
```

Return the turbulence impact of the gravity-wave shear.

# Arguments

  - `state`: Model state.

  - `i`: Zonal grid-cell index.

  - `j`: Meridional grid-cell index.

  - `k`: Vertical grid-cell index.

  - `variable`: Variable (equation) of choice.

  - `wkb_mode`: Approximations used by MS-GWaM.

# See also

  - [`PinCFlow.Update.conductive_heating`](@ref)

  - [`PinCFlow.Update.compute_momentum_diffusion_terms`](@ref)

  - [`PinCFlow.Update.turbulence_diffusion_coefficient`](@ref)
"""
function compute_volume_force end

function compute_volume_force(
    state::State,
    i::Integer,
    j::Integer,
    k::Integer,
    variable::Union{U, V, W, P, Chi},
)::AbstractFloat
    (; wkb_mode) = state.namelists.wkb

    @dispatch_wkb_mode compute_volume_force(
        state,
        i,
        j,
        k,
        variable,
        Val(wkb_mode),
    )
end

function compute_volume_force(
    state::State,
    i::Integer,
    j::Integer,
    k::Integer,
    variable::Union{U, V, W, Chi, TKE, TAPE},
    wkb_mode::Val{:NoWKB},
)::AbstractFloat
    0.0
end

@ivy function compute_volume_force(
    state::State,
    i::Integer,
    j::Integer,
    k::Integer,
    variable::U,
    wkb_mode::Union{Val{:SteadyState}, Val{:SingleColumn}, Val{:MultiColumn}},
)::AbstractFloat
    (; dudt) = state.wkb.tendencies

    (dudt[i, j, k] + dudt[i + 1, j, k]) / 2
end

@ivy function compute_volume_force(
    state::State,
    i::Integer,
    j::Integer,
    k::Integer,
    variable::V,
    wkb_mode::Union{Val{:SteadyState}, Val{:SingleColumn}, Val{:MultiColumn}},
)::AbstractFloat
    (; dvdt) = state.wkb.tendencies

    (dvdt[i, j, k] + dvdt[i, j + 1, k]) / 2
end

@ivy function compute_volume_force(
    state::State,
    i::Integer,
    j::Integer,
    k::Integer,
    variable::W,
    wkb_mode::Union{Val{:SteadyState}, Val{:SingleColumn}, Val{:MultiColumn}},
)::AbstractFloat
    (; jac, met13, met23) = state.grid
    (; dudt, dvdt) = state.wkb.tendencies

    (
        jac[i, j, k + 1] *
        (met13[i, j, k] * dudt[i, j, k] + met23[i, j, k] * dvdt[i, j, k]) +
        jac[i, j, k] * (
            met13[i, j, k + 1] * dudt[i, j, k + 1] +
            met23[i, j, k + 1] * dvdt[i, j, k + 1]
        )
    ) / (jac[i, j, k] + jac[i, j, k + 1])
end

function compute_volume_force(
    state::State,
    i::Integer,
    j::Integer,
    k::Integer,
    variable::P,
    wkb_mode::Val{:NoWKB},
)::AbstractFloat
    conductive_heating(state, i, j, k)
end

@ivy function compute_volume_force(
    state::State,
    i::Integer,
    j::Integer,
    k::Integer,
    variable::P,
    wkb_mode::Union{Val{:SteadyState}, Val{:SingleColumn}, Val{:MultiColumn}},
)::AbstractFloat
    (; dthetadt) = state.wkb.tendencies

    dthetadt[i, j, k] + conductive_heating(state, i, j, k)
end

@ivy function compute_volume_force(
    state::State,
    i::Integer,
    j::Integer,
    k::Integer,
    variable::Chi,
    wkb_mode::Union{Val{:SteadyState}, Val{:SingleColumn}, Val{:MultiColumn}},
)::AbstractFloat
    (; leading_order_impact) = state.namelists.tracer
    (; dchidt0) = state.tracer.tracerwkbtendencies
    (; model) = state.namelists.atmosphere

    impact = 0.0

    if leading_order_impact && model === :Compressible
        impact += dchidt0[i, j, k]
    end

    impact
end

@ivy function compute_volume_force(
    state::State,
    i::Integer,
    j::Integer,
    k::Integer,
    variable::TKE,
)::AbstractFloat
    (; shear_production, buoyancy_production) =
        state.turbulence.turbulenceauxiliaries
    (; rhop, rho) = state.variables.predictands
    (; rhobar, n2) = state.atmosphere
    (; g_ndim) = state.constants
    (; dz, jac) = state.grid
    (; wkb_mode) = state.namelists.wkb
    (; gw_coupling) = state.namelists.turbulence

    shear =
        turbulence_diffusion_coefficient(state, i, j, k, KM()) * (
            compute_momentum_diffusion_terms(state, i, j, k, U(), Z())^2.0 +
            compute_momentum_diffusion_terms(state, i, j, k, V(), Z())^2.0
        )

    shear_production[i, j, k] = shear

    bu = -g_ndim * rhop[i, j, k + 1] / (rho[i, j, k + 1] + rhobar[i, j, k + 1])
    bd = -g_ndim * rhop[i, j, k - 1] / (rho[i, j, k - 1] + rhobar[i, j, k - 1])

    dbdz = (bu - bd) / (jac[i, j, k] * 2.0 * dz)

    if wkb_mode === :NoWKB
        buoyancy =
            -turbulence_diffusion_coefficient(state, i, j, k, KH()) *
            (n2[i, j, k] + dbdz)

        buoyancy_production[i, j, k] = buoyancy
    else
        buoyancy =
            -turbulence_diffusion_coefficient(state, i, j, k, KH()) * dbdz

        buoyancy_production[i, j, k] = buoyancy
    end

    if gw_coupling
        @dispatch_wkb_mode dtkedt =
            compute_volume_force(state, i, j, k, variable, Val(wkb_mode))
    else
        dtkedt = 0.0
    end

    (rho[i, j, k] + rhobar[i, j, k]) * (shear + buoyancy + dtkedt)
end

@ivy function compute_volume_force(
    state::State,
    i::Integer,
    j::Integer,
    k::Integer,
    variable::TKE,
    wkb_mode::Union{Val{:SteadyState}, Val{:SingleColumn}, Val{:MultiColumn}},
)::AbstractFloat
    (; dtkedt0, shearq2, buoyancyq1, buoyancyq0, epsilon1) =
        state.turbulence.turbulencewkbtendencies
    (; gw_shear) = state.turbulence.turbulencewkbintegrals

    dtkedt =
    #turbulence_diffusion_coefficient(state, i, j, k, KM()) *
        gw_shear[i, j, k]

    dtkedt0[i, j, k] = dtkedt

    dtkedt + shearq2[i, j, k] + buoyancyq1[i, j, k] + buoyancyq0[i, j, k] - epsilon1[i, j, k]
end

@ivy function compute_volume_force(
    state::State,
    i::Integer,
    j::Integer,
    k::Integer,
    variable::TAPE,
)::AbstractFloat
    (; convective_production) = state.turbulence.turbulenceauxiliaries
    (; rhop, rho) = state.variables.predictands
    (; rhobar, n2) = state.atmosphere
    (; g_ndim) = state.constants
    (; dz, jac) = state.grid
    (; wkb_mode) = state.namelists.wkb
    (; gw_coupling) = state.namelists.turbulence

    bu = -g_ndim * rhop[i, j, k + 1] / (rho[i, j, k + 1] + rhobar[i, j, k + 1])
    bd = -g_ndim * rhop[i, j, k - 1] / (rho[i, j, k - 1] + rhobar[i, j, k - 1])

    dbdz = (bu - bd) / (jac[i, j, k] * 2.0 * dz)

    convective =
            turbulence_diffusion_coefficient(state, i, j, k, KH()) * dbdz /
            n2[i, j, k] * (n2[i, j, k] + dbdz)

    convective_production[i, j, k] = convective

    if wkb_mode === :NoWKB
        
        buoyancy =
            -turbulence_diffusion_coefficient(state, i, j, k, KH()) *
            (n2[i, j, k] + dbdz)
    else
        buoyancy =
            -turbulence_diffusion_coefficient(state, i, j, k, KH()) * dbdz
    end

    if gw_coupling
        @dispatch_wkb_mode dtapedt =
            compute_volume_force(state, i, j, k, variable, Val(wkb_mode))
    else
        dtapedt = 0.0
    end

    (rho[i, j, k] + rhobar[i, j, k]) * (convective - buoyancy + dtapedt)
end

@ivy function compute_volume_force(
    state::State,
    i::Integer,
    j::Integer,
    k::Integer,
    variable::TAPE,
    wkb_mode::Union{Val{:SteadyState}, Val{:SingleColumn}, Val{:MultiColumn}},
)::AbstractFloat
    (; dtapedt0, convectiveq2, buoyancyq0) =
        state.turbulence.turbulencewkbtendencies
    (; gw_convective) = state.turbulence.turbulencewkbintegrals

    dtapedt =
    #turbulence_diffusion_coefficient(state, i, j, k, KH()) *
        gw_convective[i, j, k]

    dtapedt0[i, j, k] = dtapedt

    dtapedt + convectiveq2[i, j, k] - buoyancyq0[i, j, k]
end
