## Description #############################################################################
#
# Function to compute the gravitational field derivative.
#
############################################################################################

"""
    gravitational_field_derivative(model::AbstractGravityModel, r::AbstractVector, time::Number = 0; kwargs...) -> RT, RT, RT
    gravitational_field_derivative(model::AbstractGravityModel, r::AbstractVector, time::DateTime; kwargs...) -> RT, RT, RT

Compute the gravitational field derivative with respect to the spherical coordinates
(`∂U/∂r`, `∂U/∂ϕ`, `∂U/∂λ`) using the `model` in the position `r` [m], represented in the
body-fixed frame (ITRF for Earth), at instant `time`. If the latter argument is omitted,
the J2000.0 epoch (2000-01-01T12:00:00) is used.

The return element type `RT` is obtained by promoting the type of the `model`
coefficients, the element type of `r`, and the type of `time`.

!!! info

    In this case, `ϕ` is the geocentric latitude and `λ` is the longitude.

# Arguments

- `model::AbstractGravityModel{T}`: Gravity model.
- `r::AbstractVector`: Position [m] in the body-fixed frame (ITRF for Earth) at which the
    derivative is computed.
- `time::Union{Number, DateTime}`: Time at which the derivative is computed, expressed as
    a `DateTime` object or the number of elapsed seconds [s] from the J2000.0 epoch.
    (**Default**: J2000.0 epoch)

# Keywords

- `max_degree::Int`: Maximum degree used in the spherical harmonics when computing the
    gravitational field derivative. If it is higher than the available number of
    coefficients in the `model`, it will be clamped. If it is lower than 0, it will be set
    to the maximum degree available.
    (**Default**: -1)
- `max_order::Int`: Maximum order used in the spherical harmonics when computing the
    gravitational field derivative. If it is higher than `max_degree`, it will be clamped.
    If it is lower than 0, it will be set to the same value as `max_degree`.
    (**Default**: -1)
- `workspace`: Ignored. It was used to reduce the allocations, which is not necessary
    anymore, and will be removed in the next breaking release.

# Returns

- `RT`: Derivative of the gravitational field w.r.t. the radius (`∂U/∂r`) [m/s²].
- `RT`: Derivative of the gravitational field w.r.t. the geocentric latitude (`∂U/∂ϕ`)
    [m²/s²].
- `RT`: Derivative of the gravitational field w.r.t. the longitude (`∂U/∂λ`) [m²/s²].
"""
function gravitational_field_derivative(
    model::AbstractGravityModel{T},
    r::AbstractVector{V},
    time::W = 0;
    max_degree::Int = -1,
    max_order::Int = -1,
    workspace::Union{Nothing, Workspace} = nothing,
) where {T <: Number, V <: Number, W <: Number}
    RT = promote_type(T, V, W)

    x, y, z = r₃ = _position(r, RT)
    gx, gy, gz = g = _evaluate(gradient, model, r₃, time, max_degree, max_order)

    # Distance from the polar axis. The longitude is undefined on the axis, where it is
    # defined as 0.
    ρ = √(x^2 + y^2)
    cos_λ, sin_λ = (ρ > 0) ? (x / ρ, y / ρ) : (one(ρ), zero(ρ))

    # The derivatives w.r.t. the angles are the components of the gradient along the local
    # north and east directions multiplied by `r` and `r ⋅ cos(ϕ)`, respectively.
    ∂U_∂r = (g ⋅ r₃) / norm(r₃)
    ∂U_∂ϕ = ρ * gz - z * (gx * cos_λ + gy * sin_λ)
    ∂U_∂λ = x * gy - y * gx

    return RT(∂U_∂r), RT(∂U_∂ϕ), RT(∂U_∂λ)
end

function gravitational_field_derivative(
    model::AbstractGravityModel{T},
    r::AbstractVector{V},
    time::DateTime;
    max_degree::Int = -1,
    max_order::Int = -1,
    workspace::Union{Nothing, Workspace} = nothing,
) where {T <: Number, V <: Number}
    return gravitational_field_derivative(
        model, r, _to_j2000_seconds(time); max_degree = max_degree, max_order = max_order
    )
end
