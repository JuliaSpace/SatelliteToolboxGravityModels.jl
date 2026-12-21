## Description #############################################################################
#
# Function to compute accelerations.
#
## References ##############################################################################
#
# [1] Barthelmes, F (2013). Definition of Functions of the Geopotential and Their
#     Calculation from Spherical Harmonic Models. Scientific Technical Report STR09/02.
#     GeoForschungsZentrum (GFZ).
#
############################################################################################

"""
    gravitational_acceleration(model::AbstractGravityModel, r::AbstractVector, time::Number = 0; kwargs...) -> SVector{3, RT}
    gravitational_acceleration(model::AbstractGravityModel, r::AbstractVector, time::DateTime; kwargs...) -> SVector{3, RT}

Compute the gravitational acceleration [m/s²] represented in the body-fixed frame (ITRF
for Earth) using the `model` in the position `r` [m], also represented in the body-fixed
frame, at instant `time`. If the latter argument is omitted, the J2000.0 epoch
(2000-01-01T12:00:00) is used.

The return element type `RT` is obtained by promoting the type of the `model`
coefficients, the element type of `r`, and the type of `time`.

!!! note

    Gravitational acceleration is the acceleration caused by the central body mass only,
    i.e., without considering the centrifugal potential.

See also: [`gravity_acceleration`](@ref)

# Arguments

- `model::AbstractGravityModel{T}`: Gravity model.
- `r::AbstractVector`: Position [m] in the body-fixed frame (ITRF for Earth) at which the
    acceleration is computed.
- `time::Union{Number, DateTime}`: Time at which the acceleration is computed, expressed
    as a `DateTime` object or the number of elapsed seconds [s] from the J2000.0 epoch.
    (**Default**: J2000.0 epoch)

# Keywords

- `max_degree::Int`: Maximum degree used in the spherical harmonics when computing the
    acceleration. If it is higher than the available number of coefficients in the
    `model`, it will be clamped. If it is lower than 0, it will be set to the maximum
    degree available.
    (**Default**: -1)
- `max_order::Int`: Maximum order used in the spherical harmonics when computing the
    acceleration. If it is higher than `max_degree`, it will be clamped. If it is lower
    than 0, it will be set to the same value as `max_degree`.
    (**Default**: -1)
- `workspace`: Ignored. It was used to reduce the allocations, which is not necessary
    anymore, and will be removed in the next breaking release.

# Returns

- `SVector{3, RT}`: Gravitational acceleration [m/s²] represented in the body-fixed frame
    (ITRF for Earth).

# References

- **[1]** Barthelmes, F (2013). *Definition of Functions of the Geopotential and Their
    Calculation from Spherical Harmonic Models*. Scientific Technical Report STR09/02.
    GeoForschungsZentrum (GFZ), p. 22.
"""
function gravitational_acceleration(
    model::AbstractGravityModel{T},
    r::AbstractVector{V},
    time::W = 0;
    max_degree::Int = -1,
    max_order::Int = -1,
    workspace::Union{Nothing, Workspace} = nothing,
) where {T <: Number, V <: Number, W <: Number}
    RT = promote_type(T, V, W)

    r₃ = _position(r, RT)

    return SVector{3, RT}(_evaluate(gradient, model, r₃, time, max_degree, max_order))
end

function gravitational_acceleration(
    model::AbstractGravityModel{T},
    r::AbstractVector{V},
    time::DateTime;
    max_degree::Int = -1,
    max_order::Int = -1,
    workspace::Union{Nothing, Workspace} = nothing,
) where {T <: Number, V <: Number}
    return gravitational_acceleration(
        model, r, _to_j2000_seconds(time); max_degree = max_degree, max_order = max_order
    )
end

"""
    gravity_acceleration(model::AbstractGravityModel, r::AbstractVector, time::Number = 0; kwargs...) -> SVector{3, RT}
    gravity_acceleration(model::AbstractGravityModel, r::AbstractVector, time::DateTime; kwargs...) -> SVector{3, RT}

Compute the gravity acceleration [m/s²] represented in the body-fixed frame (ITRF for
Earth) using the `model` in the position `r` [m], also represented in the body-fixed
frame, at instant `time`. If the latter argument is omitted, the J2000.0 epoch
(2000-01-01T12:00:00) is used.

The return element type `RT` is obtained by promoting the type of the `model`
coefficients, the element type of `r`, the type of `time`, and the type of the angular
speed `ω`.

!!! note

    Gravity acceleration is the compound acceleration caused by the central body mass and
    the centrifugal force due to the planet's rotation.

    The angular speed of the body is obtained from the `model` (see
    [`angular_speed`](@ref)) unless the keyword `ω` is provided.

See also: [`gravitational_acceleration`](@ref)

# Arguments

- `model::AbstractGravityModel{T}`: Gravity model.
- `r::AbstractVector`: Position [m] in the body-fixed frame (ITRF for Earth) at which the
    acceleration is computed.
- `time::Union{Number, DateTime}`: Time at which the acceleration is computed, expressed
    as a `DateTime` object or the number of elapsed seconds [s] from the J2000.0 epoch.
    (**Default**: J2000.0 epoch)

# Keywords

- `max_degree::Int`: Maximum degree used in the spherical harmonics when computing the
    acceleration. If it is higher than the available number of coefficients in the
    `model`, it will be clamped. If it is lower than 0, it will be set to the maximum
    degree available.
    (**Default**: -1)
- `max_order::Int`: Maximum order used in the spherical harmonics when computing the
    acceleration. If it is higher than `max_degree`, it will be clamped. If it is lower
    than 0, it will be set to the same value as `max_degree`.
    (**Default**: -1)
- `workspace`: Ignored. It was used to reduce the allocations, which is not necessary
    anymore, and will be removed in the next breaking release.
- `ω::Number`: Angular speed of the body [rad/s], which defaults to the value stored in
    the `model` (see [`angular_speed`](@ref)).
    (**Default**: `angular_speed(model)`)

# Returns

- `SVector{3, RT}`: Gravity acceleration [m/s²] represented in the body-fixed frame (ITRF
    for Earth).

# References

- **[1]** Barthelmes, F (2013). *Definition of Functions of the Geopotential and Their
    Calculation from Spherical Harmonic Models*. Scientific Technical Report STR09/02.
    GeoForschungsZentrum (GFZ), pp. 22-23.
"""
function gravity_acceleration(
    model::AbstractGravityModel{T},
    r::AbstractVector{V},
    time::Number = 0;
    max_degree::Int = -1,
    max_order::Int = -1,
    workspace::Union{Nothing, Workspace} = nothing,
    ω::Number = angular_speed(model),
) where {T <: Number, V <: Number}

    # == Gravitational Acceleration ========================================================

    grav_itrf = gravitational_acceleration(
        model, r, time; max_degree = max_degree, max_order = max_order
    )

    # == Centripetal acceleration ==========================================================
    #
    # The centripetal acceleration at the desired position lies in a plane parallel to the
    # Equatorial plane and points toward the Earth's rotation axes.
    #
    # Applying the centrifugal potential in eq. 124 [1, p. 23] into eq. 120 [1, p. 22] and
    # then converting from the UEN reference frame to ITRF, one gets:
    #
    #                   ┌                          ┐                  ┌           ┐
    #                   │ ω² r cos(ϕ_gc) cos(λ_gc) │                  │ cos(λ_gc) │
    #   α_centrifugal = │ ω² r cos(ϕ_gc) sin(λ_gc) │ = ω² r cos(ϕ_gc) │ sin(λ_gc) │,
    #                   │            0             │                  │    0      │
    #                   └                          ┘                  └           ┘
    #
    # where ω is the Earth rotation rate, cos(λ_gc) = r_x / √(r_x² + r_y²), and
    # sin(λ_gc) = r_y / √(r_x² + r_y²).
    #
    # Since r ⋅ cos(ϕ_gc) = ρ_gc = √(r_x² + r_y²), the expression above simplifies to:
    #
    #   α_centrifugal = [ω² ⋅ r_x, ω² ⋅ r_y, 0].
    #
    # This form avoids the division by ρ_gc, which is 0 at the poles.
    #
    # NOTE: The Earth rotation axes is not aligned with the Z-axis of ITRF. However, this
    # approximation provides a sufficient accuracy for most applications.
    ω² = ω^2

    centrifugal_accel_itrf = @SVector [ω² * r[1], ω² * r[2], zero(eltype(grav_itrf))]

    # Finally, compute the gravity acceleration.
    g_itrf = grav_itrf + centrifugal_accel_itrf

    return g_itrf
end

function gravity_acceleration(
    model::AbstractGravityModel{T},
    r::AbstractVector{V},
    time::DateTime;
    max_degree::Int = -1,
    max_order::Int = -1,
    workspace::Union{Nothing, Workspace} = nothing,
    ω::Number = angular_speed(model),
) where {T <: Number, V <: Number}
    return gravity_acceleration(
        model,
        r,
        _to_j2000_seconds(time);
        max_degree = max_degree,
        max_order = max_order,
        ω = ω,
    )
end
