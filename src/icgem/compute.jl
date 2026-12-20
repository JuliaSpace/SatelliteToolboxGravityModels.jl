## Description #############################################################################
#
# Functions to compute the gravity model coefficients of a ICGEM file.
#
## References ##############################################################################
#
# [1] Barthelmes, F., Förste, C (2011). The ICGEM-format. GFZ Potsdam, Department 1
#     "Geodesy and Remote Sensing".
#
############################################################################################

"""
    icgem_coefficients(model::IcgemFile, degree::Int, order::Int, time::Number) -> RT, RT
    icgem_coefficients(model::IcgemFile, degree::Int, order::Int, time::DateTime) -> RT, RT

Compute the coefficients `Clm` and `Slm` [-] of the ICGEM `model` for the specified
`degree` and `order` at the instant `time`, expressed as a `DateTime` object or the number
of elapsed seconds [s] from the J2000.0 epoch (2000-01-01T12:00:00).

The function throws an `ArgumentError` if `order` is higher than `degree` or if `degree`
is higher than the maximum degree available in `model`.

The return type `RT` is `float(promote_type(T, typeof(time)))`, where `T` is the type of
the `model` coefficients.

# Arguments

- `model::IcgemFile{T}`: ICGEM model.
- `degree::Int`: Degree of the coefficients.
- `order::Int`: Order of the coefficients.
- `time::Union{Number, DateTime}`: Time at which the coefficients are computed, expressed
    as a `DateTime` object or the number of elapsed seconds [s] from the J2000.0 epoch.

# Returns

- `RT`: Coefficient `Clm` [-].
- `RT`: Coefficient `Slm` [-].
"""
function icgem_coefficients(
    model::IcgemFile{T}, degree::Int, order::Int, time::Number
) where {T <: Number}
    # First let's check if the degree and order is inside the expected range.
    order > degree &&
        throw(ArgumentError("`order` must be lower than or equal to `degree`."))
    degree > model.max_degree && throw(
        ArgumentError("The maximum degree available in the model is $(model.max_degree)."),
    )

    # Promote the coefficients beforehand so both return paths have the same type.
    RT = float(promote_type(T, typeof(time)))

    # Check if the coefficient is time-variable.
    if degree <= model.max_time_variable_degree
        k = @inbounds model.time_variable_index[degree + 1, order + 1]

        (k != 0) && return _compute_icgem_time_variable_coefficient(
            model.time_variable_coefficients, Int(k), time, RT
        )
    end

    # Otherwise, return the constant coefficient.
    coefficient = @inbounds model.data[degree + 1, order + 1]

    return RT(coefficient.clm), RT(coefficient.slm)
end

function icgem_coefficients(
    model::IcgemFile{T}, degree::Int, order::Int, time::DateTime
) where {T <: Number}
    return icgem_coefficients(model, degree, order, _to_j2000_seconds(time))
end

"""
    struct _IcgemSnapshot{T <: Number, Tm <: Number} <: AbstractMatrix{IcgemGfcCoefficient{T}}

Coefficients of a time-variable ICGEM model at a given instant.

# Fields

- `variable::LowerTriangularStorage{RowMajor, IcgemGfcCoefficient{T}}`: Coefficients of the
    degrees that contain time-variable terms, evaluated at the instant.
- `constant::LowerTriangularStorage{RowMajor, IcgemGfcCoefficient{Tm}}`: Storage of the
    model, used for all the other degrees.
"""
struct _IcgemSnapshot{T <: Number, Tm <: Number} <: AbstractMatrix{IcgemGfcCoefficient{T}}
    variable::LowerTriangularStorage{RowMajor, IcgemGfcCoefficient{T}}
    constant::LowerTriangularStorage{RowMajor, IcgemGfcCoefficient{Tm}}
end

Base.size(s::_IcgemSnapshot) = size(s.constant)

Base.@propagate_inbounds function Base.getindex(
    s::_IcgemSnapshot{T}, i::Int, j::Int
) where {T}
    (i <= s.variable.n) && return s.variable[i, j]
    c = s.constant[i, j]
    return IcgemGfcCoefficient{T}(c.clm, c.slm)
end

function GravityModels._with_coefficients(
    f::F, model::IcgemFile{T}, degree::Int, order::Int, time::W
) where {F, T <: Number, W <: Number}
    (model.max_time_variable_degree < 0) && return f(model.data)

    RT = float(promote_type(T, W))
    n_max = min(degree, model.max_time_variable_degree)
    variable = LowerTriangularStorage{RowMajor, IcgemGfcCoefficient{RT}}(n_max + 1)

    for i in eachindex(variable)
        c = model.data[i]
        variable[i] = IcgemGfcCoefficient{RT}(c.clm, c.slm)
    end

    # The time-variable coefficients are sorted by degree, order, and epoch. Hence, we can
    # stop at the first degree that is not required, and only the first object related to
    # each degree and order must be evaluated.
    for (k, c) in enumerate(model.time_variable_coefficients)
        (c.degree > n_max) && break
        (c.order > order) && continue
        (model.time_variable_index[c.degree + 1, c.order + 1] != k) && continue

        variable[c.degree + 1, c.order + 1] = IcgemGfcCoefficient(
            _compute_icgem_time_variable_coefficient(
                model.time_variable_coefficients, k, time, RT
            )...,
        )
    end

    return f(_IcgemSnapshot(variable, model.data))
end

############################################################################################
#                                    Private Functions                                     #
############################################################################################

"""
    _compute_icgem_time_variable_coefficient(coefficients::Vector{IcgemTimeVariableCoefficient{T}}, k::Int, t::Number, ::Type{RT}) -> RT, RT

Compute the coefficients `Clm` [-] and `Slm` [-] of the time-variable coefficient at the
instant `t`, expressed as the number of elapsed seconds [s] from the J2000.0 epoch
(2000-01-01T12:00:00), using the element type `RT`.

`k` must be the index in `coefficients` of the first object related to the desired degree
and order. The function selects the last object whose epoch `t₀` is not after `t`,
assuming that the objects related to the same degree and order are stored consecutively
and sorted by epoch. Hence, the end `t₁` of the validity intervals is not used: if `t` is
before the first epoch, the first object is used, and if `t` is after the last epoch or
inside a gap between two intervals, the previous object is extrapolated.

The coefficients are obtained by adding the linear trend and the periodic terms to the
values at the coefficient epoch, as described in the ICGEM format documentation [1]. The
elapsed time from the epoch is converted to Julian years (365.25 days).

# References

- **[1]** Barthelmes, F., Förste, C (2011). *The ICGEM-format*. GFZ Potsdam, Department 1
    "Geodesy and Remote Sensing".
"""
function _compute_icgem_time_variable_coefficient(
    coefficients::Vector{IcgemTimeVariableCoefficient{T}}, k::Int, t::Number, ::Type{RT}
) where {T <: Number, RT}
    @inbounds begin
        c = coefficients[k]

        # Select the last validity interval that starts before or at `t`.
        while (k < length(coefficients))
            c_next = coefficients[k + 1]

            ((c_next.degree != c.degree) || (c_next.order != c.order)) && break
            (t < c_next.t₀) && break

            k += 1
            c = c_next
        end
    end

    # Elapsed time from coefficients epoch [year], considering a Julian year with 365.25
    # days.
    Δt = RT((t - c.t₀) / (86400 * 365.25))

    # == Trend =============================================================================

    clm = RT(c.clm) + c.trend_clm * Δt
    slm = RT(c.slm) + c.trend_slm * Δt

    # == Periodic Terms ====================================================================

    for p in c.periodic_terms
        sin_ωt, cos_ωt = sincos(RT(2π) * Δt / p.period)

        clm += p.amplitude_sin_clm * sin_ωt + p.amplitude_cos_clm * cos_ωt
        slm += p.amplitude_sin_slm * sin_ωt + p.amplitude_cos_slm * cos_ωt
    end

    return clm, slm
end
