"""
```julia
symmetric_step_range(
    levels::AbstractVector{<:Real},
)::OrdinalRange{<:Integer, <:Integer}
```

Return a symmetric `StepRange` for `v`.

```julia
symmetric_step_range(n::Integer)::StepRange{<:Integer, <:Integer}
```

Return a symmetric `StepRange` for the interval ``[1, n]``.

# Arguments

  - `v`: Abstract input vector for which the symmetric `StepRange` is determined.

  - `n`: Upper bound of the interval for which the symmetric `StepRange` is determined.
"""
function symmetric_step_range end

function symmetric_step_range(
    v::AbstractVector,
)::StepRange{<:Integer, <:Integer}
    symmetric_step_range(length(v))
end

function symmetric_step_range(n::Integer)::StepRange{<:Integer, <:Integer}
    m = 2
    if n > m
        while (n - 1) % m != 0
            m += 1
        end
        1:div(n - 1, m):n
    else
        1:1:n
    end
end
