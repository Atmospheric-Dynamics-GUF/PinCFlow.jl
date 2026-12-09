"""
```julia
add_scatter_plot!(figure::Figure, input::NamedTuple)::Nothing
```

Add a scatter plot to `figure` using the data in `input`.

# Arguments

  - `figure`: Figure to modify.

  - `input`: Data and specifications for the plot.

# See also

  - [`PinCFlow.symmetric_contours`](@ref)

  - [`PinCFlowMakieExt.symmetric_step_range`](@ref)
"""
function add_scatter_plot! end

@ivy function add_scatter_plot!(figure::Figure, input::NamedTuple)::Nothing
    (;
        colormap_name,
        color_tick_format,
        columns,
        dx,
        dy,
        label,
        mask,
        number,
        phi,
        row,
        title,
        x,
        x_label,
        xmax,
        xmin,
        x_tick_format,
        y,
        y_label,
        ymax,
        ymin,
        y_tick_format,
    ) = input

    delete!.(contents(figure[row, columns]))
    Axis(
        figure[row, columns[1]];
        title,
        xlabel = x_label,
        xticks = xmin .+ [0.1, 0.5, 0.9] .* (xmax .- xmin),
        xtickformat = x_tick_format,
        ylabel = y_label,
        yticks = ymin .+ [0.1, 0.5, 0.9] .* (ymax .- ymin),
        ytickformat = y_tick_format,
    )
    (levels, colormap) = symmetric_contours(
        minimum(phi[mask]; init = 0.0),
        maximum(phi[mask]; init = 0.0);
        number,
        colormap_name,
    )
    sorted = sortperm(abs.(phi[mask]))
    scatter!(
        x[mask][sorted],
        y[mask][sorted];
        color = phi[mask][sorted],
        colormap = cgrad(colormap; categorical = true),
        marker = Rect,
        markersize = collect(zip(dx[mask][sorted], dy[mask][sorted])),
        markerspace = :data,
    )
    Colorbar(
        figure[row, columns[2]];
        colormap = cgrad(colormap; categorical = true),
        label,
        limits = (levels[1], levels[end]),
        tickformat = color_tick_format,
        ticks = levels[symmetric_step_range(levels)],
    )
    xlims!(xmin, xmax)
    ylims!(ymin, ymax)

    nothing
end
