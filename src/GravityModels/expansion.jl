## Description #############################################################################
#
# Conversion of the gravity models to solid harmonic expansions, which are evaluated by
# SolidHarmonicExpansions.jl.
#
############################################################################################

"""
    _with_coefficients(f, model::AbstractGravityModel, degree::Int, order::Int, time::Number)

Call `f(storage)`, where `storage` is a matrix whose element `[n + 1, m + 1]`, for `m ≤ n`,
stores the coefficients `Clm` and `Slm` of `model` in its first two fields, for the `time`
expressed as the number of elapsed seconds [s] from the J2000.0 epoch. The matrix must be
valid up to `degree` and `order`.

This fallback calls [`coefficients`](@ref) once per element. Models that store their
coefficients in memory can pass the storage instead, which is faster since it is read
directly by the evaluation loop. The storage is passed to `f` instead of being returned so
that its type can depend on the model data without causing allocations.
"""
function _with_coefficients(
    f::F, model::AbstractGravityModel{T}, degree::Int, order::Int, time::W
) where {F, T <: Number, W <: Number}
    RT = float(promote_type(T, W))
    storage = LowerTriangularStorage{RowMajor, NTuple{2, RT}}(degree + 1)

    for n in 0:degree, m in 0:min(n, order)
        storage[n + 1, m + 1] = coefficients(model, n, m, time)
    end

    return f(storage)
end

"""
    struct _Component{K, T, S <: AbstractMatrix} <: AbstractMatrix{T}

View of the coefficients `Clm` (`K = 1`) or `Slm` (`K = 2`) in a `storage` provided by
[`_with_coefficients`](@ref).
"""
struct _Component{K, T, S <: AbstractMatrix} <: AbstractMatrix{T}
    storage::S
end

function _Component{K}(storage::AbstractMatrix{E}) where {K, E}
    return _Component{K, fieldtype(E, K), typeof(storage)}(storage)
end

Base.size(c::_Component) = size(c.storage)

Base.@propagate_inbounds function Base.getindex(
    c::_Component{K, T}, i::Int, j::Int
) where {K, T}
    # The central term is 1 by definition, even if the model does not provide it.
    (i == 1) && return T(K == 1)
    return getfield(c.storage[i, j], K)
end

"""
    _evaluate(f, model::AbstractGravityModel, r::AbstractVector, time::Number, max_degree::Int, max_order::Int)

Evaluate `f(U, r)`, where `U` is the solid harmonic expansion of the gravitational potential
[m²/s²] of `model` in the position `r` [m] at the instant `time`, expressed as the number of
elapsed seconds [s] from the J2000.0 epoch.

If `max_degree` is negative or higher than the maximum degree of `model`, it is clamped to
the latter. If `max_order` is negative or higher than the selected degree, it is set to the
selected degree.
"""
function _evaluate(
    f::F,
    model::AbstractGravityModel,
    r::AbstractVector,
    time::Number,
    max_degree::Int,
    max_order::Int,
) where {F}
    N = maximum_degree(model)

    degree = (max_degree < 0) ? N : min(max_degree, N)
    order  = (max_order < 0) ? degree : min(max_order, degree)

    norm = coefficient_norm(model)
    R₀ = radius(model)

    return _with_coefficients(model, degree, order, time) do model_storage
        storage = _normalize(norm, model_storage, degree, order)

        U = Irregular(
            _normalization(norm),
            _Component{1}(storage),
            _Component{2}(storage);
            radius = R₀,
            scale  = gravity_constant(model) / R₀,
            degree = degree,
            order  = order,
        )

        return f(U, r)
    end
end

"""
    _normalization(::Val) -> Normalization

Return the normalization in SolidHarmonicExpansions.jl of the coefficients provided by
[`_normalize`](@ref) for the value returned by [`coefficient_norm`](@ref).
"""
_normalization(::Val{:full}) = FullyNormalized
_normalization(::Val{:schmidt}) = Schmidt
_normalization(::Val{:unnormalized}) = Schmidt

"""
    _normalize(::Val, storage::AbstractMatrix, degree::Int, order::Int) -> AbstractMatrix

Return the coefficients in `storage` with a normalization supported by
SolidHarmonicExpansions.jl. Unnormalized coefficients are converted to the Schmidt
quasi-normalization, and all the others are returned as they are.
"""
_normalize(::Val, storage::AbstractMatrix, ::Int, ::Int) = storage

function _normalize(
    ::Val{:unnormalized}, storage::AbstractMatrix{E}, degree::Int, order::Int
) where {E}
    T = float(fieldtype(E, 1))
    schmidt = LowerTriangularStorage{RowMajor, NTuple{2, T}}(degree + 1)

    for n in 0:degree
        # √((n + m)! / (n - m)!), computed recursively to avoid the factorials.
        k = one(T)

        for m in 0:min(n, order)
            (m > 0) && (k *= √T((n + m) * (n - m + 1)))
            s = (m > 0) ? k / √T(2) : k
            c = storage[n + 1, m + 1]
            schmidt[n + 1, m + 1] = (s * getfield(c, 1), s * getfield(c, 2))
        end
    end

    return schmidt
end

"""
    _position(r::AbstractVector, ::Type{RT}) -> SVector{3, RT}

Convert the first three components of `r` to a static vector with element type `RT`.
"""
_position(r::AbstractVector, ::Type{RT}) where {RT} = SVector{3, RT}(r[1], r[2], r[3])
