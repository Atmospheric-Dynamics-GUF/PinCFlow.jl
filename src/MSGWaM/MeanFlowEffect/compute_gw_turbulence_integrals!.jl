"""
```julia
compute_gw_turbulence_integrals!(state::State, parameters::NamedTuple)::Nothing
```

Compute the gravity-wave shear by dispatching to the appropriate method.

```julia
compute_gw_turbulence_integrals!(
    state::State,
    turbulence_scheme::Val{:NoTurbulence},
    parameters::NamedTuple,
)::Nothing
```

Return for configurations without turbulence parameterization.

```julia
compute_gw_turbulence_integrals!(
    state::State,
    turbulence_scheme::Val{:TKEScheme},
    parameters::NamedTuple,
)::Nothing
```

Compute the gravity-wave shear at ``\\left(i, j, k \\right)``, using

```math
    \\mathcal{S}_\\mathrm{w} = \\frac{m_r^4}{\\bar{\\rho}} \\frac{\\left(f^2 + \\hat{\\omega}_r^2\\right)}{\\hat{\\omega}_r \\left|\\boldsymbol{k}_r\\right|^2} \\mathcal{A}_r.
```

```julia
compute_gw_turbulence_integrals!(
    state::State,
    turbulence_scheme::Val{:TTEScheme},
    parameters::NamedTuple,
)::Nothing
```

Compute the gravity-wave shear at ``\\left(i, j, k \\right)`` (see above) and the gravity-wave convective production, using

```math
    \\mathcal{C}_\\mathrm{w} = \\frac{m_r^2}{\\bar{\\rho}} \\frac{N_r^2 k_{h, r}^2}{N_r^2 k_{h, r}^2 + f^2m_r^2} \\mathcal{A}_r.
```

# Arguments

  - `state`: Model state.

  - `turbulence_scheme`: General turbulence parameterization configuration.

  - `parameters`: Wave parameters.
"""
function compute_gw_turbulence_integrals! end

function compute_gw_turbulence_integrals!(
    state::State,
    parameters::NamedTuple,
)::Nothing
    (; turbulence_scheme) = state.namelists.turbulence

    @dispatch_turbulence_scheme compute_gw_turbulence_integrals!(
        state,
        Val(turbulence_scheme),
        parameters,
    )

    nothing
end

function compute_gw_turbulence_integrals!(
    state::State,
    turbulence_scheme::Val{:NoTurbulence},
    parameters::NamedTuple,
)::Nothing
    nothing
end

@ivy function compute_gw_turbulence_integrals!(
    state::State,
    turbulence_scheme::Union{Val{:TKEScheme}, Val{:TTEScheme}},
    parameters::NamedTuple,
)::Nothing
    (; rhobar) = state.atmosphere
    (; gw_shear, gw_convective) = state.turbulence.turbulencewkbintegrals
    (;
        shearq2,
        convectiveq1,
        convectiveq2,
        buoyancyq0,
        buoyancyq1,
        epsilon1,
        delta2,
    ) = state.turbulence.turbulencewkbtendencies
    (; gw_coupling) = state.namelists.turbulence
    (;
        fc,
        wadr,
        n2r,
        kr,
        lr,
        mr,
        omir,
        iray,
        jray,
        kray,
        dklm,
        dens,
        r,
        i,
        j,
        k,
        factor,
    ) = parameters
    (; lv, lb, ld) = state.turbulence.turbulenceconstants

    if !gw_coupling
        return nothing
    end

    (q0r, q1r, q2r) = compute_turbulent_velocity(state, r, i, j, k)

    # gw_shear[iray, jray, kray] +=
    #     lv * real(q0r) * mr^4 * wadr / rhobar[iray, jray, kray] *
    #     (fc^2 + omir^2) / (omir * (kr^2 + lr^2 + mr^2))

    bamp = sqrt(
        dklm * dens / rhobar[iray, jray, kray] * 2 * n2r^2 * (kr^2 + lr^2) /
        (omir * (kr^2 + lr^2 + mr^2)),
    )
    uamp =
        1im / mr / n2r * (omir^2 - n2r) / (omir^2 - fc^2) *
        (kr * omir + 1im * lr * fc) *
        bamp
    vamp =
        1im / mr / n2r * (omir^2 - n2r) / (omir^2 - fc^2) *
        (lr * omir - 1im * kr * fc) *
        bamp
    wamp = 1im * omir / n2r * bamp

    gw_shear[iray, jray, kray] +=
        lv * real(q0r) * mr^2 / 2 *
        (abs(uamp)^2 + abs(vamp)^2 + abs(wamp)^2) *
        factor

    shearq2[iray, jray, kray] -=
        lv * mr^2 / 4 * real(conj(q2r) * (uamp * uamp + vamp * vamp)) * factor

    buoyancyq1[iray, jray, kray] -=
        lb * mr / 2 * real(1im * bamp * conj(q1r)) * factor

    buoyancyq0[iray, jray, kray] -= lb * n2r * real(q0r) * factor

    k1 = 0.5 * (q0r * q1r + 0.5 * q2r * conj(q1r))
    k2 = 0.5 * q0r * q2r

    epsilon1[iray, jray, kray] += 1 / ld * (real(k1 * conj(q1r)) + real(k2 * conj(q2r))) * factor

    if turbulence_scheme === Val(:TTEScheme)
        gw_convective[iray, jray, kray] +=
            lb * real(q0r) / 2 * mr^2 / n2r * abs(bamp)^2 * factor

        convectiveq1[iray, jray, kray] +=
            lb * mr / 2 * real(1im * bamp * conj(q1r)) * factor

        convectiveq2[iray, jray, kray] -=
            lb * mr^2 / 4 * real(conj(q2r) * bamp * bamp / n2r) * factor
    end

    nothing
end
