"""
```julia
smooth_gw_tendencies!(state::State)::Nothing
```

Apply spatial smoothing to gravity-wave tendency fields by dispatching to a method specific for the chosen filter (`state.namelists.wkb.filter_type`) and dimensionality of the domain.

```julia
smooth_gw_tendencies!(
    output::AbstractArray{<:AbstractFloat, 3},
    state::State,
    filter_type::Val{:BoxFilter},
    direction::XYZ,
)::Nothing
```

Apply a 3D box filter to smooth in all spatial directions.

Applies the moving average

```math
\\tilde{\\phi}_{i, j, k} = \\left(\\sum\\limits_{\\lambda = i - N_\\mathrm{s}}^{i + N_\\mathrm{s}} \\sum\\limits_{\\mu = j - N_\\mathrm{s}}^{j + N_\\mathrm{s}} \\sum\\limits_{\\nu = k - N_\\mathrm{s}}^{k + N_\\mathrm{s}} J_{\\lambda, \\mu, \\nu}\\right)^{- 1} \\sum\\limits_{\\lambda = i - N_\\mathrm{s}}^{i + N_\\mathrm{s}} \\sum\\limits_{\\mu = j - N_\\mathrm{s}}^{j + N_\\mathrm{s}} \\sum\\limits_{\\nu = k - N_\\mathrm{s}}^{k + N_\\mathrm{s}} J_{\\lambda, \\mu, \\nu} \\phi_{\\lambda, \\mu, \\nu},
```

where ``N_\\mathrm{s}`` is the order of the filter (`state.namelists.wkb.filter_order`).

```julia
smooth_gw_tendencies!(
    output::AbstractArray{<:AbstractFloat, 3},
    state::State,
    filter_type::Val{:BoxFilter},
    direction::XZ,
)::Nothing
```

Apply a 2D box filter to smooth in ``\\hat{x}`` and ``\\hat{z}``.

Applies the moving average

```math
\\tilde{\\phi}_{i, j, k} = \\left(\\sum\\limits_{\\lambda = i - N_\\mathrm{s}}^{i + N_\\mathrm{s}} \\sum\\limits_{\\nu = k - N_\\mathrm{s}}^{k + N_\\mathrm{s}} J_{\\lambda, j, \\nu}\\right)^{- 1} \\sum\\limits_{\\lambda = i - N_\\mathrm{s}}^{i + N_\\mathrm{s}} \\sum\\limits_{\\nu = k - N_\\mathrm{s}}^{k + N_\\mathrm{s}} J_{\\lambda, j, \\nu} \\phi_{\\lambda, j, \\nu},
```

where ``N_\\mathrm{s}`` is the order of the filter (`state.namelists.wkb.filter_order`).

```julia
smooth_gw_tendencies!(
    output::AbstractArray{<:AbstractFloat, 3},
    state::State,
    filter_type::Val{:BoxFilter},
    direction::YZ,
)::Nothing
```

Apply a 2D box filter to smooth in ``\\hat{y}`` and ``\\hat{z}``.

Applies the moving average

```math
\\tilde{\\phi}_{i, j, k} = \\left(\\sum\\limits_{\\mu = j - N_\\mathrm{s}}^{j + N_\\mathrm{s}} \\sum\\limits_{\\nu = k - N_\\mathrm{s}}^{k + N_\\mathrm{s}} J_{i, \\mu, \\nu}\\right)^{- 1} \\sum\\limits_{\\mu = j - N_\\mathrm{s}}^{j + N_\\mathrm{s}} \\sum\\limits_{\\nu = k - N_\\mathrm{s}}^{k + N_\\mathrm{s}} J_{i, \\mu, \\nu} \\phi_{i, \\mu, \\nu},
```

where ``N_\\mathrm{s}`` is the order of the filter (`state.namelists.wkb.filter_order`).

```julia
smooth_gw_tendencies!(
    output::AbstractArray{<:AbstractFloat, 3},
    state::State,
    filter_type::Val{:BoxFilter},
    direction::Z,
)::Nothing
```

Apply a 1D box filter to smooth in ``\\hat{z}``.

Applies the moving average

```math
\\tilde{\\phi}_{i, j, k} = \\left(\\sum\\limits_{\\nu = k - N_\\mathrm{s}}^{k + N_\\mathrm{s}} J_{i, j, \\nu}\\right)^{- 1} \\sum\\limits_{\\nu = k - N_\\mathrm{s}}^{k + N_\\mathrm{s}} J_{i, j, \\nu} \\phi_{i, j, \\nu},
```

where ``N_\\mathrm{s}`` is the order of the filter (`state.namelists.wkb.filter_order`).

```julia
smooth_gw_tendencies!(
    output::AbstractArray{<:AbstractFloat, 3},
    state::State,
    filter_type::Val{:ShapiroFilter},
    direction::XYZ,
)::Nothing
```

Apply a 3D Shapiro filter to smooth in all spatial directions.

A 1D Shapiro filter is applied sequentially in ``\\hat{x}``, ``\\hat{y}`` and ``\\hat{z}``.

```julia
smooth_gw_tendencies!(
    output::AbstractArray{<:AbstractFloat, 3},
    state::State,
    filter_type::Val{:ShapiroFilter},
    direction::XZ,
)::Nothing
```

Apply a 2D Shapiro filter to smooth in ``\\hat{x}`` and ``\\hat{z}``.

A 1D Shapiro filter is applied sequentially in ``\\hat{x}`` and ``\\hat{z}``.

```julia
smooth_gw_tendencies!(
    output::AbstractArray{<:AbstractFloat, 3},
    state::State,
    filter_type::Val{:ShapiroFilter},
    direction::YZ,
)::Nothing
```

Apply a 2D Shapiro filter to smooth in ``\\hat{y}`` and ``\\hat{z}``.

A 1D Shapiro filter is applied sequentially in ``\\hat{y}`` and ``\\hat{z}``.

```julia
smooth_gw_tendencies!(
    output::AbstractArray{<:AbstractFloat, 3},
    state::State,
    filter_type::Val{:ShapiroFilter},
    direction::Z,
)::Nothing
```

Apply a 1D Shapiro filter to smooth in ``\\hat{z}``.

```julia
smooth_gw_tendencies!(
    output::AbstractArray{<:AbstractFloat, 3},
    state::State,
    filter_type::Val{:ShapiroFilter},
    direction::Y,
)::Nothing
```

Apply a 1D Shapiro filter to smooth in ``\\hat{y}``.

```julia
smooth_gw_tendencies!(
    output::AbstractArray{<:AbstractFloat, 3},
    state::State,
    filter_type::Val{:ShapiroFilter},
    direction::X,
)::Nothing
```

Apply a 1D Shapiro filter to smooth in ``\\hat{x}``.

```julia
smooth_gw_tendencies!(
    state::State,
    turbulence_scheme::Val{:NoTurbulence},
)::Nothing
```

Return for configurations without turbulence parameterization.

```julia
smooth_gw_tendencies!(
    state::State,
    turbulence_scheme::Union{Val{:TKEScheme}, Val{:TTEScheme}},
)::Nothing
```

Apply smoothing to turbulent kinetic energy tendencies.

```julia
smooth_gw_tendencies!(state::State, tracer_setup::Val{:TracerOn})::Nothing
```

Apply smoothing to tracer tendencies.

```julia
smooth_gw_tendencies!(state::State, tracer_setup::Val{:NoTracer})::Nothing
```

Return for configurations without tracer transport.

# Arguments

  - `state`: Model state.

  - `output`: Field to smooth.

  - `filter_type`: Filter type.

  - `direction`: Directions to smooth in.

  - `tracer_setup`: General tracer-transport configuration.

# See also

  - [`PinCFlow.MSGWaM.MeanFlowEffect.apply_shapiro_filter!`](@ref)
"""
function smooth_gw_tendencies! end

function smooth_gw_tendencies!(state::State)::Nothing
    (; x_size, y_size) = state.namelists.domain
    (; smooth_tendencies, filter_type) = state.namelists.wkb
    (; dudt, dvdt, dthetadt) = state.wkb.tendencies
    (; tracer_setup) = state.namelists.tracer
    (; turbulence_scheme, gw_coupling) = state.namelists.turbulence

    if !smooth_tendencies
        return nothing
    end

    @dispatch_filter_type if x_size == y_size == 1
        smooth_gw_tendencies!(dudt, state, Val(filter_type), Z())
        smooth_gw_tendencies!(dvdt, state, Val(filter_type), Z())
        smooth_gw_tendencies!(dthetadt, state, Val(filter_type), Z())
    elseif x_size == 1
        smooth_gw_tendencies!(dudt, state, Val(filter_type), YZ())
        smooth_gw_tendencies!(dvdt, state, Val(filter_type), YZ())
        smooth_gw_tendencies!(dthetadt, state, Val(filter_type), YZ())
    elseif y_size == 1
        smooth_gw_tendencies!(dudt, state, Val(filter_type), XZ())
        smooth_gw_tendencies!(dvdt, state, Val(filter_type), XZ())
        smooth_gw_tendencies!(dthetadt, state, Val(filter_type), XZ())
    else
        smooth_gw_tendencies!(dudt, state, Val(filter_type), XYZ())
        smooth_gw_tendencies!(dvdt, state, Val(filter_type), XYZ())
        smooth_gw_tendencies!(dthetadt, state, Val(filter_type), XYZ())
    end

    @dispatch_tracer_setup smooth_gw_tendencies!(state, Val(tracer_setup))

    if gw_coupling
        @dispatch_turbulence_scheme smooth_gw_tendencies!(
            state,
            Val(turbulence_scheme),
        )
    end

    nothing
end

@ivy function smooth_gw_tendencies!(
    output::AbstractArray{<:AbstractFloat, 3},
    state::State,
    filter_type::Val{:BoxFilter},
    direction::XYZ,
)::Nothing
    (; nbx, nby, nbz) = state.namelists.domain
    (; filter_order) = state.namelists.wkb
    (; i0, i1, j0, j1, k0, k1) = state.domain
    (; jac) = state.grid

    if nbx < filter_order
        error("Filter order is too large: nbx < filter_order!")
    end
    if nby < filter_order
        error("Filter order is too large: nby < filter_order!")
    end
    if nbz < filter_order
        error("Filter order is too large: nbz < filter_order!")
    end

    input = copy(output)
    for k in k0:k1, j in j0:j1, i in i0:i1
        output[i, j, k] =
            sum(
                input[ii, jj, kk] * jac[ii, jj, kk] for
                kk in (k - filter_order):(k + filter_order),
                jj in (j - filter_order):(j + filter_order),
                ii in (i - filter_order):(i + filter_order)
            ) / sum(
                jac[ii, jj, kk] for kk in (k - filter_order):(k + filter_order),
                jj in (j - filter_order):(j + filter_order),
                ii in (i - filter_order):(i + filter_order)
            )
    end

    nothing
end

@ivy function smooth_gw_tendencies!(
    output::AbstractArray{<:AbstractFloat, 3},
    state::State,
    filter_type::Val{:BoxFilter},
    direction::XZ,
)::Nothing
    (; nbx, nbz) = state.namelists.domain
    (; filter_order) = state.namelists.wkb
    (; i0, i1, j0, j1, k0, k1) = state.domain
    (; jac) = state.grid

    if nbx < filter_order
        error("Filter order is too large: nbx < filter_order!")
    end
    if nbz < filter_order
        error("Filter order is too large: nbz < filter_order!")
    end

    input = copy(output)
    for k in k0:k1, j in j0:j1, i in i0:i1
        output[i, j, k] =
            sum(
                input[ii, j, kk] * jac[ii, j, kk] for
                kk in (k - filter_order):(k + filter_order),
                ii in (i - filter_order):(i + filter_order)
            ) / sum(
                jac[ii, j, kk] for kk in (k - filter_order):(k + filter_order),
                ii in (i - filter_order):(i + filter_order)
            )
    end

    nothing
end

@ivy function smooth_gw_tendencies!(
    output::AbstractArray{<:AbstractFloat, 3},
    state::State,
    filter_type::Val{:BoxFilter},
    direction::YZ,
)::Nothing
    (; nby, nbz) = state.namelists.domain
    (; filter_order) = state.namelists.wkb
    (; i0, i1, j0, j1, k0, k1) = state.domain
    (; jac) = state.grid

    if nby < filter_order
        error("Filter order is too large: nby < filter_order!")
    end
    if nbz < filter_order
        error("Filter order is too large: nbz < filter_order!")
    end

    input = copy(output)
    for k in k0:k1, j in j0:j1, i in i0:i1
        output[i, j, k] =
            sum(
                input[i, jj, kk] * jac[i, jj, kk] for
                kk in (k - filter_order):(k + filter_order),
                jj in (j - filter_order):(j + filter_order)
            ) / sum(
                jac[i, jj, kk] for kk in (k - filter_order):(k + filter_order),
                jj in (j - filter_order):(j + filter_order)
            )
    end

    nothing
end

@ivy function smooth_gw_tendencies!(
    output::AbstractArray{<:AbstractFloat, 3},
    state::State,
    filter_type::Val{:BoxFilter},
    direction::Z,
)::Nothing
    (; nbz) = state.namelists.domain
    (; filter_order) = state.namelists.wkb
    (; i0, i1, j0, j1, k0, k1) = state.domain
    (; jac) = state.grid

    if nbz < filter_order
        error("Filter order is too large: nbz < filter_order!")
    end

    input = copy(output)
    for k in k0:k1, j in j0:j1, i in i0:i1
        output[i, j, k] =
            sum(
                input[i, j, kk] * jac[i, j, kk] for
                kk in (k - filter_order):(k + filter_order)
            ) /
            sum(jac[i, j, kk] for kk in (k - filter_order):(k + filter_order))
    end

    nothing
end

function smooth_gw_tendencies!(
    output::AbstractArray{<:AbstractFloat, 3},
    state::State,
    filter_type::Val{:ShapiroFilter},
    direction::XYZ,
)::Nothing
    smooth_gw_tendencies!(output, state, filter_type, X())
    smooth_gw_tendencies!(output, state, filter_type, Y())
    smooth_gw_tendencies!(output, state, filter_type, Z())
    nothing
end

function smooth_gw_tendencies!(
    output::AbstractArray{<:AbstractFloat, 3},
    state::State,
    filter_type::Val{:ShapiroFilter},
    direction::XZ,
)::Nothing
    smooth_gw_tendencies!(output, state, filter_type, X())
    smooth_gw_tendencies!(output, state, filter_type, Z())
    nothing
end

function smooth_gw_tendencies!(
    output::AbstractArray{<:AbstractFloat, 3},
    state::State,
    filter_type::Val{:ShapiroFilter},
    direction::YZ,
)::Nothing
    smooth_gw_tendencies!(output, state, filter_type, Y())
    smooth_gw_tendencies!(output, state, filter_type, Z())
    nothing
end

@ivy function smooth_gw_tendencies!(
    output::AbstractArray{<:AbstractFloat, 3},
    state::State,
    filter_type::Val{:ShapiroFilter},
    direction::Z,
)::Nothing
    (; nbz) = state.namelists.domain
    (; filter_order) = state.namelists.wkb
    (; nxx, nyy, k0, k1) = state.domain

    if nbz < filter_order
        error("Filter order is too large: nbz < filter_order!")
    end

    input = copy(output)
    @dispatch_filter_order for j in 1:nyy, i in 1:nxx
        apply_shapiro_filter!(
            output[i, j, :],
            input[i, j, :],
            k0:k1,
            Val(filter_order),
        )
    end

    nothing
end

@ivy function smooth_gw_tendencies!(
    output::AbstractArray{<:AbstractFloat, 3},
    state::State,
    filter_type::Val{:ShapiroFilter},
    direction::Y,
)::Nothing
    (; nby) = state.namelists.domain
    (; filter_order) = state.namelists.wkb
    (; nxx, nzz, j0, j1) = state.domain

    if nby < filter_order
        error("Filter order is too large: nby < filter_order!")
    end

    input = copy(output)
    @dispatch_filter_order for k in 1:nzz, i in 1:nxx
        apply_shapiro_filter!(
            output[i, :, k],
            input[i, :, k],
            j0:j1,
            Val(filter_order),
        )
    end

    nothing
end

@ivy function smooth_gw_tendencies!(
    output::AbstractArray{<:AbstractFloat, 3},
    state::State,
    filter_type::Val{:ShapiroFilter},
    direction::X,
)::Nothing
    (; nbx) = state.namelists.domain
    (; filter_order) = state.namelists.wkb
    (; nyy, nzz, i0, i1) = state.domain

    if nbx < filter_order
        error("Filter order is too large: nbx < filter_order!")
    end

    input = copy(output)
    @dispatch_filter_order for k in 1:nzz, j in 1:nyy
        apply_shapiro_filter!(
            output[:, j, k],
            input[:, j, k],
            i0:i1,
            Val(filter_order),
        )
    end

    nothing
end

function smooth_gw_tendencies!(
    state::State,
    tracer_setup::Val{:TracerOn},
)::Nothing
    (; x_size, y_size) = state.namelists.domain
    (; filter_type) = state.namelists.wkb
    (; dchidt0) = state.tracer.tracerwkbtendencies
    (; leading_order_impact) = state.namelists.tracer

    if !leading_order_impact
        return nothing
    end

    @dispatch_filter_type if x_size == y_size == 1
        smooth_gw_tendencies!(dchidt0, state, Val(filter_type), Z())
    elseif x_size == 1
        smooth_gw_tendencies!(dchidt0, state, Val(filter_type), YZ())
    elseif y_size == 1
        smooth_gw_tendencies!(dchidt0, state, Val(filter_type), XZ())
    else
        smooth_gw_tendencies!(dchidt0, state, Val(filter_type), XYZ())
    end

    nothing
end

function smooth_gw_tendencies!(
    state::State,
    tracer_setup::Val{:NoTracer},
)::Nothing
    nothing
end

function smooth_gw_tendencies!(
    state::State,
    turbulence_scheme::Val{:NoTurbulence},
)::Nothing
    nothing
end

function smooth_gw_tendencies!(
    state::State,
    turbulence_scheme::Union{Val{:TKEScheme}, Val{:TTEScheme}},
)::Nothing
    (; x_size, y_size) = state.namelists.domain
    (; filter_type) = state.namelists.wkb
    (;
        dtkedt0,
        dtapedt0,
        shearq2,
        convectiveq1,
        convectiveq2,
        buoyancyq1,
        buoyancyq0,
    ) = state.turbulence.turbulencewkbtendencies
    (; gw_shear, gw_convective) = state.turbulence.turbulencewkbintegrals

    @dispatch_filter_type if x_size == y_size == 1
        smooth_gw_tendencies!(dtkedt0, state, Val(filter_type), Z())
        smooth_gw_tendencies!(gw_shear, state, Val(filter_type), Z())
        smooth_gw_tendencies!(shearq2, state, Val(filter_type), Z())
        smooth_gw_tendencies!(buoyancyq1, state, Val(filter_type), Z())
        smooth_gw_tendencies!(buoyancyq0, state, Val(filter_type), Z())
    elseif x_size == 1
        smooth_gw_tendencies!(dtkedt0, state, Val(filter_type), YZ())
        smooth_gw_tendencies!(gw_shear, state, Val(filter_type), YZ())
        smooth_gw_tendencies!(shearq2, state, Val(filter_type), YZ())
        smooth_gw_tendencies!(buoyancyq1, state, Val(filter_type), YZ())
        smooth_gw_tendencies!(buoyancyq0, state, Val(filter_type), YZ())
    elseif y_size == 1
        smooth_gw_tendencies!(dtkedt0, state, Val(filter_type), XZ())
        smooth_gw_tendencies!(gw_shear, state, Val(filter_type), XZ())
        smooth_gw_tendencies!(shearq2, state, Val(filter_type), XZ())
        smooth_gw_tendencies!(buoyancyq1, state, Val(filter_type), XZ())
        smooth_gw_tendencies!(buoyancyq0, state, Val(filter_type), XZ())
    else
        smooth_gw_tendencies!(dtkedt0, state, Val(filter_type), XYZ())
        smooth_gw_tendencies!(gw_shear, state, Val(filter_type), XYZ())
        smooth_gw_tendencies!(shearq2, state, Val(filter_type), XYZ())
        smooth_gw_tendencies!(buoyancyq1, state, Val(filter_type), XYZ())
        smooth_gw_tendencies!(buoyancyq0, state, Val(filter_type), XYZ())
    end

    if turbulence_scheme === Val(:TTEScheme)
        @dispatch_filter_type if x_size == y_size == 1
            smooth_gw_tendencies!(dtapedt0, state, Val(filter_type), Z())
            smooth_gw_tendencies!(gw_convective, state, Val(filter_type), Z())
            smooth_gw_tendencies!(convectiveq1, state, Val(filter_type), Z())
            smooth_gw_tendencies!(convectiveq2, state, Val(filter_type), Z())
        elseif x_size == 1
            smooth_gw_tendencies!(dtapedt0, state, Val(filter_type), YZ())
            smooth_gw_tendencies!(gw_convective, state, Val(filter_type), YZ())
            smooth_gw_tendencies!(convectiveq1, state, Val(filter_type), YZ())
            smooth_gw_tendencies!(convectiveq2, state, Val(filter_type), YZ())
        elseif y_size == 1
            smooth_gw_tendencies!(dtapedt0, state, Val(filter_type), XZ())
            smooth_gw_tendencies!(gw_convective, state, Val(filter_type), XZ())
            smooth_gw_tendencies!(convectiveq1, state, Val(filter_type), XZ())
            smooth_gw_tendencies!(convectiveq2, state, Val(filter_type), XZ())
        else
            smooth_gw_tendencies!(dtapedt0, state, Val(filter_type), XYZ())
            smooth_gw_tendencies!(gw_convective, state, Val(filter_type), XYZ())
            smooth_gw_tendencies!(convectiveq1, state, Val(filter_type), XYZ())
            smooth_gw_tendencies!(convectiveq2, state, Val(filter_type), XYZ())
        end
    end

    nothing
end
