"""
```julia
orographic_wave_vector(
    state::State,
    i::Integer,
    j::Integer,
)::NTuple{2, <:AbstractFloat}
```

Return ``\\boldsymbol{k}_h = \\left(\\sum_\\alpha \\left|h_{\\mathrm{w}, \\alpha}\\right| \\boldsymbol{k}_{h, \\alpha}\\right) / \\left(\\sum_\\alpha \\left|h_{\\mathrm{w}, \\alpha}\\right|\\right)`` as an approximation of the local slope of the true orography.

# Arguments

  - `state`: Model state.

  - `i`: Zonal grid index.

  - `j`: Meridional grid index.
"""
function orographic_wave_vector end

@ivy function orographic_wave_vector(
    state::State,
    i::Integer,
    j::Integer,
)::NTuple{2, <:AbstractFloat}
    (; orographic_weight_exponent) = state.namelists.grid
    (; hw, kh, lh) = state.grid

    weight = a -> abs(a)^orographic_weight_exponent

    summed_weights = sum(weight, hw[:, i, j])

    (
        mapreduce((a, b) -> weight(a) * b, +, hw[:, i, j], kh[:, i, j]) /
        summed_weights,
        mapreduce((a, b) -> weight(a) * b, +, hw[:, i, j], lh[:, i, j]) /
        summed_weights,
    )
end
