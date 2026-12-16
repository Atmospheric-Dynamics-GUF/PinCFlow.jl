# src/Research/wkb_linear_tracer.jl

function wkb_linear_tracer(;
    output_file::AbstractString = "wkb_linear_tracer.h5",
    x_size::Integer = 50,
    y_size::Integer = 1,
    z_size::Integer = 50,
    a0::AbstractFloat = 0.5,
)
    lx = 4000.0e3
    ly = 300.0e3
    lz = 30.0e3

    parameters = (
        k = 0.0,
        l = 2 * pi / ly,
        m = 2 * pi / 1.0e3,
        a0 = a0,
        x0 = 0.0,
        y0 = 0.0,
        z0 = 15.0e3,
        rx = 1000.0e3,
        ry = 0.0,
        rz = 10.0e3,
    )
    (; k, l, m) = parameters

    model = :Boussinesq
    background = :StableStratification
    coriolis_frequency = 1.0e-4
    buoyancy_frequency = 2.0e-2

    domain = DomainNamelist(;
        lx,
        ly,
        lz,
        x_size,
        y_size,
        z_size,
        vertical_boundary_condition = :Periodic,
    )

    atmosphere = AtmosphereNamelist(;
        model,
        background,
        coriolis_frequency,
        buoyancy_frequency,
    )

    state = State(Namelists(; atmosphere, domain))

    wkb = WKBNamelist(;
        wkb_mode = :MultiColumn,
        initial_wave_field = (alpha, x, y, z) -> (
            k,
            l,
            m,
            omega(state, parameters, x, y, z),
            wave_action_density(state, parameters, x, y, z),
        ),
        turbulent_damping = false,
        use_saturation = false,
    )

    output = OutputNamelist(;
        output_file,
        output_interval = 36.0,
        output_variables = [
            :dchidt0,
            :u,
            :w,
            :e,
            :uchi0,
            :vchi0,
            :wchi0,
            :phichi,
        ],
        tmax = 360.0,
    )

    discretization = DiscretizationNamelist(; dtmax = 36.0)

    alpha = 1.0

    tracer = TracerNamelist(;
        tracer_setup = :TracerOn,
        background_tracer_gradient = alpha,
        initial_chi = (x, y, z) -> 0.0,
        leading_order_impact = true,
    )

    turbulence = TurbulenceNamelist(; turbulence_scheme = :NoTurbulence)

    integrate(
        Namelists(;
            atmosphere,
            wkb,
            domain,
            output,
            turbulence,
            tracer,
            discretization,
        ),
    )

    return
end
