"""
```julia
symmetric_contours(
    minimum::Real,
    maximum::Real;
    colormap_name::Symbol = :seismic,
    digits::Integer = 2,
    number::Integer = 10,
)::Tuple{<:AbstractVector{<:Real}, <:Any}
```

Compute symmetric contour levels and return them and a correspondingly indexed colormap.

# Arguments

  - `minimum`: Smallest value to be plotted.

  - `maximum`: Largest value to be plotted.

# Keywords

    - `colormap_name`: Name under which the chosen colormap is registered.

    - `digits`: Number of digits of each level.

    - `number`: Number of contour levels.
"""
symmetric_contours

@ivy function symmetric_contours(
    minimum::Real,
    maximum::Real;
    colormap_name::Symbol = :seismic,
    digits::Integer = 2,
    number::Integer = 10,
)::Tuple{<:AbstractVector{<:Real}, <:Any}

    # Get the colormap and its length.
    colormap = to_colormap(colormap_name)
    colormap_length = length(colormap)

    # Check if the chosen number works for the chosen colormap.
    colormap_length % 2 != (number - 1) % 2 && error(
        "An $(colormap_length % 2 == 0 ? :even : :odd) colormap requires an $(colormap_length % 2 == 0 ? :odd : :even) number!",
    )

    # Set the precision.
    precision = 10.0^(-digits)

    # Add a tiny bit of noise if necessary.
    if minimum == maximum
        minimum -= precision
        maximum += precision
    elseif minimum == 0
        minimum -= precision
    elseif maximum == 0
        maximum += precision
    end

    # Determine the center.
    if sign(minimum) == sign(maximum)
        center = round((minimum + maximum) / 2; digits)
    else
        center = 0.0
    end

    # Determine the lower and upper level counts.
    lower_count =
        round(
            (center - minimum) / (maximum - minimum) * (number - 1) -
            ((number - 1) % 2) / 2,
        ) + ((number - 1) % 2) / 2
    upper_count = number - 1 - lower_count

    # Calculate the increment.
    increment = 0.0
    lower_count > 0 && (
        increment =
            max(increment, ceil((center - minimum) / lower_count; digits))
    )
    upper_count > 0 && (
        increment =
            max(increment, ceil((maximum - center) / upper_count; digits))
    )
    (number - 1) % 2 != 0 &&
        increment / 2 != round(increment / 2; digits) &&
        (increment += precision)

    # Set the levels.
    minimum = center - lower_count * increment
    maximum = center + upper_count * increment
    levels = round.(LinRange(minimum, maximum, number); digits)

    # Determine the indices for the colormap.
    midpoints = levels[1:(number - 1)] .+ (levels[2] .- levels[1]) ./ 2
    peak = max(abs(levels[1]), abs(levels[end]))
    indices = ceil.(Int, (1 .+ midpoints ./ peak) .* colormap_length ./ 2)

    (levels, cgrad(colormap[indices]; categorical = true))
end
