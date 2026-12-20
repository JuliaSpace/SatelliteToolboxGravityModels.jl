## Description #############################################################################
#
# Function to compute the gravitational potential.
#
## References ##############################################################################
#
# [1] Barthelmes, F (2013). Definition of Functions of the Geopotential and Their
#     Calculation from Spherical Harmonic Models. Scientific Technical Report STR09/02.
#     GeoForschungsZentrum (GFZ).
#
############################################################################################

"""
    gravitational_potential(model::AbstractGravityModel, r::AbstractVector, time::Number = 0; kwargs...) -> RT
    gravitational_potential(model::AbstractGravityModel, r::AbstractVector, time::DateTime; kwargs...) -> RT

Compute the gravitational potential `U` [m²/s²] using the `model` in the position `r` [m],
represented in the body-fixed frame (ITRF for Earth), at instant `time`. If the latter
argument is omitted, the J2000.0 epoch (2000-01-01T12:00:00) is used.

The return type `RT` is obtained by promoting the type of the `model` coefficients, the
element type of `r`, and the type of `time`.

!!! note

    Gravitational potential is the potential caused by the central body mass only, i.e.,
    without considering the centrifugal potential.

# Arguments

- `model::AbstractGravityModel{T}`: Gravity model.
- `r::AbstractVector`: Position [m] in the body-fixed frame (ITRF for Earth) at which the
    potential is computed.
- `time::Union{Number, DateTime}`: Time at which the potential is computed, expressed as a
    `DateTime` object or the number of elapsed seconds [s] from the J2000.0 epoch.
    (**Default**: J2000.0 epoch)

# Keywords

- `max_degree::Int`: Maximum degree used in the spherical harmonics when computing the
    gravitational potential. If it is higher than the available number of coefficients in
    the `model`, it will be clamped. If it is lower than 0, it will be set to the maximum
    degree available.
    (**Default**: -1)
- `max_order::Int`: Maximum order used in the spherical harmonics when computing the
    gravitational potential. If it is higher than `max_degree`, it will be clamped. If it
    is lower than 0, it will be set to the same value as `max_degree`.
    (**Default**: -1)
- `workspace`: Ignored. It was used to reduce the allocations, which is not necessary
    anymore, and will be removed in the next breaking release.

# Returns

- `RT`: Gravitational potential `U` [m²/s²] at the position `r`.

# References

- **[1]** Barthelmes, F (2013). *Definition of Functions of the Geopotential and Their
    Calculation from Spherical Harmonic Models*. Scientific Technical Report STR09/02.
    GeoForschungsZentrum (GFZ), p. 19.
"""
function gravitational_potential(
    model::AbstractGravityModel{T},
    r::AbstractVector{V},
    time::W = 0;
    max_degree::Int = -1,
    max_order::Int = -1,
    workspace::Union{Nothing, Workspace} = nothing,
) where {T <: Number, V <: Number, W <: Number}
    RT = promote_type(T, V, W)

    r₃ = _position(r, RT)

    return RT(_evaluate((U, x) -> U(x), model, r₃, time, max_degree, max_order))
end

function gravitational_potential(
    model::AbstractGravityModel{T},
    r::AbstractVector{V},
    time::DateTime;
    max_degree::Int = -1,
    max_order::Int = -1,
    workspace::Union{Nothing, Workspace} = nothing,
) where {T <: Number, V <: Number}
    return gravitational_potential(
        model, r, _to_j2000_seconds(time); max_degree = max_degree, max_order = max_order
    )
end
