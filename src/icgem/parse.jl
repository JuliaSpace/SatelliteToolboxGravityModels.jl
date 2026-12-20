## Description #############################################################################
#
# Functions to parse ICGEM files.
#
## References ##############################################################################
#
# [1] Barthelmes, F., Förste, C (2011). The ICGEM-format. GFZ Postdam, Department 1
#     "Geodesy and Remote Sensing".
#
############################################################################################

############################################################################################
#                                        Functions                                         #
############################################################################################

"""
    parse_icgem(filename::AbstractString, T::Type = Float64; kwargs...) -> IcgemFile
    parse_icgem(io::IO, T::Type = Float64; kwargs...) -> IcgemFile

Parse the ICGEM file `filename`, or the ICGEM data read from the stream `io`, using the
data type `T` and return an [`IcgemFile`](@ref) object with the parsed data. The file
`filename` is closed after parsing, whereas the stream `io` is left open.

This function supports ICGEM gravity model files for Earth and other celestial bodies
(Moon, planets, etc.). The parser automatically detects whether the file uses
`earth_gravity_constant` (for Earth models) or `gravity_constant` (for non-Earth models).
Both the ICGEM formats 1.0 and 2.0 are supported, including the time-variable
coefficients with validity intervals of the latter.

The function throws an [`IcgemParseError`](@ref) if the file does not conform to the ICGEM
format, and logs a warning for each invalid data line, which is skipped.

!!! note

    `T` is converted to float to obtain the output type.

# Keywords

- `angular_speed::Number`: Angular speed [rad/s] of the central body, which is not
    defined in the ICGEM file and is used to compute the centrifugal acceleration. It
    must be provided for models of bodies other than Earth.
    (**Default**: `EARTH_ANGULAR_SPEED`)

# References

- **[1]** Barthelmes, F., Förste, C (2011). *The ICGEM-format*. GFZ Potsdam, Department 1
    "Geodesy and Remote Sensing".
"""
function parse_icgem(
    filename::AbstractString,
    ::Type{T} = Float64;
    angular_speed::Number = EARTH_ANGULAR_SPEED,
) where {T}
    return open(filename, "r") do file
        return parse_icgem(file, T; angular_speed = angular_speed)
    end
end

function parse_icgem(
    file::IO, ::Type{T} = Float64; angular_speed::Number = EARTH_ANGULAR_SPEED
) where {T}
    Tf = float(T)

    # == Header ============================================================================

    keywords            = Dict{Symbol, String}()
    current_line        = 0
    begin_of_head_found = false
    end_of_head_found   = false

    # The header ends at the mandatory keyword `end_of_head`. The optional keyword
    # `begin_of_head` makes all previous lines to be ignored.
    while !eof(file)
        current_line += 1
        tokens = split(readline(file))

        length(tokens) < 1 && continue

        if tokens[1] == "begin_of_head"
            # We should not have two `begin_of_head`.
            begin_of_head_found && throw(
                IcgemParseError("Two `begin_of_head` keywords were found.", current_line),
            )

            begin_of_head_found = true
            empty!(keywords)

        elseif tokens[1] == "end_of_head"
            end_of_head_found = true
            break

        elseif length(tokens) >= 2
            # A keyword line has the keyword followed by its value. Lines with a single
            # token are skipped because old versions of ICGEM files do not define well
            # where the header starts and comments are allowed. The value is the first
            # token after the keyword, since some files append comments to it, e.g.
            # `errors formal (sigma calibration factor = 1.00)`.
            keywords[Symbol(tokens[1])] = tokens[2]
        end
    end

    # `end_of_head` keyword is mandatory.
    if !end_of_head_found
        throw(IcgemParseError("The mandatory keyword `end_of_head` was not found."))
    end

    # == Parse Mandatory Header Fields =====================================================

    mandatory_fields = (:product_type, :modelname, :radius, :max_degree, :errors)

    has_mandatory_fields = map(f -> haskey(keywords, f), mandatory_fields)

    if !all(has_mandatory_fields)
        missing_fields = mandatory_fields[findall(!, has_mandatory_fields)]
        throw(
            IcgemParseError("The following mandatory fields are missing: $missing_fields.")
        )
    end

    # The gravity constant is defined by `earth_gravity_constant` for Earth models or by
    # `gravity_constant` for models of other bodies.
    has_earth_gravity_constant = haskey(keywords, :earth_gravity_constant)
    has_gravity_constant = haskey(keywords, :gravity_constant)

    if !has_earth_gravity_constant && !has_gravity_constant
        throw(
            IcgemParseError(
                "The gravity constant field is missing. Expected either `earth_gravity_constant` or `gravity_constant`.",
            ),
        )
    end

    product_type = Symbol(keywords[:product_type])
    model_name   = keywords[:modelname]
    max_degree   = tryparse(Int, keywords[:max_degree])
    errors       = Symbol(keywords[:errors])

    # Parse the gravity constant field (whichever one exists)
    gravity_constant_key =
        has_earth_gravity_constant ? :earth_gravity_constant : :gravity_constant
    gravity_constant = _parse_icgem_float(Tf, keywords[gravity_constant_key])
    radius = _parse_icgem_float(Tf, keywords[:radius])

    isnothing(gravity_constant) &&
        throw(IcgemParseError("Could not parse the gravity constant to $Tf."))
    isnothing(radius) && throw(IcgemParseError("Could not parse the radius to $Tf."))
    isnothing(max_degree) &&
        throw(IcgemParseError("Could not parse the maximum degree to an integer."))

    # Check if some keywords are valid.
    gravity_constant <= 0 &&
        throw(IcgemParseError("The gravity constant must be positive."))

    radius <= 0 && throw(IcgemParseError("The radius must be positive."))

    max_degree < 0 && throw(IcgemParseError("The maximum degree must not be negative."))

    errors ∉ (:no, :calibrated, :calibrated_and_formal, :formal) &&
        throw(IcgemParseError("An invalid value was found for the keyword `errors`."))

    # == Parse Optional Keywords ===========================================================

    tide_system = haskey(keywords, :tide_system) ? Symbol(keywords[:tide_system]) : :unknown
    norm_str    = haskey(keywords, :norm) ? keywords[:norm] : "fully_normalized"

    # The format version defines how the epochs of the time-variable coefficients are
    # written. Only the versions 1.0 and 2.0 are supported.
    format_str = haskey(keywords, :format) ? keywords[:format] : "icgem1.0"

    is_format_2 = if format_str == "icgem1.0"
        false
    elseif format_str == "icgem2.0"
        true
    else
        throw(IcgemParseError("The format `$format_str` is not supported."))
    end

    # Convert the normalization to the value returned by `GravityModels.coefficient_norm`.
    norm = if norm_str == "fully_normalized"
        Val(:full)
    elseif norm_str == "unnormalized"
        Val(:unnormalized)
    else
        throw(IcgemParseError("An invalid value was found for the keyword `norm`."))
    end

    # == Data ==============================================================================

    # Since we now have the maximum degree, we can pre-allocate and initialize the data
    # matrix. The storage must be filled with zeros because the file can omit coefficients,
    # such as those of degree 1, which are zero by definition.
    data = zeros(LowerTriangularStorage{RowMajor, IcgemGfcCoefficient{Tf}}, max_degree + 1)

    # Time-variable coefficients found in the file.
    time_variable_coefficients = IcgemTimeVariableCoefficient{Tf}[]

    # State of the parsing algorithm.
    state = :new

    # Auxiliary variables to build the time-variable coefficients.
    deg = 0
    ord = 0
    clm = Tf(0)
    slm = Tf(0)
    t₀  = Tf(0)
    t₁  = Tf(Inf)

    trend_clm      = Tf(0)
    trend_slm      = Tf(0)
    periodic_terms = IcgemPeriodicTerm{Tf}[]

    read_new_line = true
    tokens        = split("")

    # NOTE: The coefficient built from a `gfct` section is flushed to the vector of
    # time-variable coefficients by pushing the auxiliary variables directly. A closure
    # would capture those variables, which are reassigned in the loop, making them boxed
    # and every operation with them dynamically typed.

    # Read the entire file and build the coefficients.
    while !eof(file)
        # Check if we need to read a new line from the file.
        if read_new_line
            # Read and tokenize each line.
            current_line += 1
            tokens = split(readline(file))
        end

        # Process the line according to the state.
        if state === :new
            # Every line processed in this state is consumed. Hence, we must read a new
            # line in the next iteration regardless of the outcome. Otherwise, we can
            # reach an infinite loop if this line was carried over from the end of a
            # `gfct` section.
            read_new_line = true

            if length(tokens) < 3
                @warn "[Line $current_line] Invalid data line."
                continue
            end

            # == `gfc` Data Line ===========================================================

            if tokens[1] == "gfc"
                ret = _parse_gfc_data_line(Tf, tokens, current_line)
                isnothing(ret) && continue

                deg, ord, clm, slm = ret
                _is_degree_and_order_valid(deg, ord, max_degree, current_line) || continue

                data[deg + 1, ord + 1] = IcgemGfcCoefficient(clm, slm)

                # == `gfct` Data Line ======================================================

            elseif tokens[1] == "gfct"
                ret = _parse_gfct_data_line(Tf, tokens, current_line, is_format_2)
                isnothing(ret) && continue

                deg, ord, clm, slm, t₀, t₁ = ret
                _is_degree_and_order_valid(deg, ord, max_degree, current_line) || continue

                # Now, we need to change the state to wait for the next terms.
                state = :gfct

                trend_clm = Tf(0)
                trend_slm = Tf(0)
                empty!(periodic_terms)
            end

        elseif state === :gfct
            # A blank line has no tokens and ends the `gfct` section like any other line
            # that does not belong to it. Hence, we must not access the first token here.
            key = isempty(tokens) ? "" : tokens[1]

            # == `trnd` Data Line of a `gfct` Section ======================================

            if key == "trnd"
                ret = _parse_trnd_data_line(Tf, tokens, current_line)
                if isnothing(ret)
                    read_new_line = true
                    continue
                end

                adeg, aord, trend_clm, trend_slm = ret

                ((adeg != deg) || (aord != ord)) && throw(
                    IcgemParseError(
                        "The degree or order of a `trnd` line is different from the corresponding `gfct` line.",
                        current_line,
                    ),
                )

                read_new_line = true

                # == `asin` and `acos` Data Lines of a `gfct` Section ======================

            elseif (key == "asin") || (key == "acos")
                ret = _parse_asin_acos_data_line(Tf, tokens, current_line)
                if isnothing(ret)
                    read_new_line = true
                    continue
                end

                adeg, aord, amplitude_clm, amplitude_slm, period = ret

                ((adeg != deg) || (aord != ord)) && throw(
                    IcgemParseError(
                        "The degree or order of a `$key` line is different from the corresponding `gfct` line.",
                        current_line,
                    ),
                )

                _add_periodic_term!(
                    periodic_terms, key == "asin", amplitude_clm, amplitude_slm, period
                )

                read_new_line = true

            else
                # If we reach this part, the `gfct` section is over. Thus, we should create
                # the element related to `gfct` and proceed with the new information.
                push!(
                    time_variable_coefficients,
                    IcgemTimeVariableCoefficient(
                        deg,
                        ord,
                        clm,
                        slm,
                        t₀,
                        t₁,
                        trend_clm,
                        trend_slm,
                        copy(periodic_terms),
                    ),
                )

                state = :new
                read_new_line = false
            end
        end
    end

    # If the file ended while we were processing a `gfct` section, we must flush the
    # pending coefficient. Otherwise, the last time-variable coefficient would be lost.
    if state === :gfct
        push!(
            time_variable_coefficients,
            IcgemTimeVariableCoefficient(
                deg, ord, clm, slm, t₀, t₁, trend_clm, trend_slm, copy(periodic_terms)
            ),
        )
    end

    # == Time-Variable Coefficients Index ==================================================

    # The time-variable coefficients are sorted by degree, order, and epoch so that the
    # validity intervals of the same coefficient are consecutive. The index maps the degree
    # and order to the first interval, and the static storage receives the values at the
    # epoch of the first interval.
    sort!(time_variable_coefficients; by = c -> (c.degree, c.order, c.t₀))

    max_time_variable_degree =
        isempty(time_variable_coefficients) ? -1 :
        maximum(c -> c.degree, time_variable_coefficients)

    time_variable_index = zeros(
        LowerTriangularStorage{RowMajor, Int32}, max(max_time_variable_degree + 1, 1)
    )

    for (k, c) in enumerate(time_variable_coefficients)
        (time_variable_index[c.degree + 1, c.order + 1] != 0) && continue

        time_variable_index[c.degree + 1, c.order + 1] = k
        data[c.degree + 1, c.order + 1] = IcgemGfcCoefficient(c.clm, c.slm)
    end

    # Create the ICGEM object.
    icgem_file = IcgemFile(
        product_type,
        model_name,
        gravity_constant,
        radius,
        Tf(angular_speed),
        max_degree,
        errors,
        tide_system,
        norm,
        data,
        max_time_variable_degree,
        time_variable_index,
        time_variable_coefficients,
    )

    return icgem_file
end

############################################################################################
#                                    Private Functions                                     #
############################################################################################

"""
    _parse_icgem_float(::Type{T}, input::AbstractString) -> Union{Nothing, T}

Parse the `input` to the float type `T`. If it fails, substitute all `D`s and `d`s by `e`
so that numbers in FORTRAN format can be converted and try again. If `input` still cannot
be parsed to `T`, return `nothing`.
"""
function _parse_icgem_float(::Type{T}, input::AbstractString) where {T}
    # Most files use the `e` exponent. Hence, we try to parse the input directly first,
    # avoiding the allocation of a new string for every number.
    value = tryparse(T, input)
    isnothing(value) || return value

    return tryparse(T, replace(input, 'D' => 'e', 'd' => 'e'))
end

"""
    _parse_icgem_epoch(input::AbstractString) -> Union{Nothing, Float64}

Parse the epoch `input`, written as `yyyymmdd` or `yyyymmdd.hhmm`, and return it as the
number of elapsed seconds [s] since the J2000.0 epoch (2000-01-01T12:00:00). If `input`
cannot be parsed, return `nothing`.

Some published files round the minutes without carrying them into the hours, e.g.
`20041226.0060` for 01:00 in EIGEN-GRGS.RL04.MEAN-FIELD. Hence, the hours are accepted up
to 24 and the minutes up to 60, and the overflow is carried to the next hour or day.
"""
function _parse_icgem_epoch(input::AbstractString)
    parts = split(input, '.')
    (length(parts) > 2) && return nothing

    date = tryparse(DateTime, parts[1], dateformat"yyyymmdd")
    isnothing(date) && return nothing

    if length(parts) == 2
        (length(parts[2]) != 4) && return nothing

        hour   = tryparse(Int, parts[2][1:2])
        minute = tryparse(Int, parts[2][3:4])
        (isnothing(hour) || isnothing(minute)) && return nothing
        ((hour < 0) || (hour > 24) || (minute < 0) || (minute > 60)) && return nothing

        # The addition carries the overflowing minutes and hours (see the docstring).
        date += Dates.Hour(hour) + Dates.Minute(minute)
    end

    return _to_j2000_seconds(date)
end

"""
    _is_degree_and_order_valid(degree::Int, order::Int, max_degree::Int, current_line::Int) -> Bool

Check if `degree` and `order` of a data line are valid, i.e. if `degree` is not higher than
`max_degree` and `order` is not higher than `degree`. If they are invalid, log a warning
with the `current_line` number and return `false`.
"""
function _is_degree_and_order_valid(
    degree::Int, order::Int, max_degree::Int, current_line::Int
)
    if (degree > max_degree) || (order > degree) || (order < 0)
        @warn "[Line $current_line] Invalid degree or order: $degree, $order."
        return false
    end

    return true
end

"""
    _add_periodic_term!(
        periodic_terms::Vector{IcgemPeriodicTerm{T}},
        is_sine::Bool,
        amplitude_clm::T,
        amplitude_slm::T,
        period::T
    ) -> Nothing

Add to `periodic_terms` the sine (`is_sine = true`) or cosine (`is_sine = false`) term with
the amplitudes `amplitude_clm` [-] and `amplitude_slm` [-] and the `period` [year]. If
`periodic_terms` already has a term with the same period, its amplitudes are updated.
Otherwise, a new term is pushed to the vector, which is modified in place.
"""
function _add_periodic_term!(
    periodic_terms::Vector{IcgemPeriodicTerm{T}},
    is_sine::Bool,
    amplitude_clm::T,
    amplitude_slm::T,
    period::T,
) where {T <: Number}
    k = findfirst(p -> p.period == period, periodic_terms)

    if isnothing(k)
        push!(periodic_terms, IcgemPeriodicTerm(zero(T), zero(T), zero(T), zero(T), period))
        k = lastindex(periodic_terms)
    end

    p = periodic_terms[k]

    periodic_terms[k] = if is_sine
        IcgemPeriodicTerm(
            amplitude_clm,
            amplitude_slm,
            p.amplitude_cos_clm,
            p.amplitude_cos_slm,
            period,
        )
    else
        IcgemPeriodicTerm(
            p.amplitude_sin_clm,
            p.amplitude_sin_slm,
            amplitude_clm,
            amplitude_slm,
            period,
        )
    end

    return nothing
end

# == Functions to Parse Data Lines =========================================================

"""
    _parse_degree_and_order(tokens::AbstractVector{<:AbstractString}, current_line::Int) -> Union{Nothing, Tuple{Int, Int}}

Parse the degree in `tokens[2]` and the order in `tokens[3]`. If any of them cannot be
parsed, log a warning with the `current_line` number and return `nothing`.

# Arguments

- `tokens::AbstractVector{<:AbstractString}`: Tokens of the data line.
- `current_line::Int`: Number of the line being parsed, used in the warning messages.

# Returns

- `Int`: Degree.
- `Int`: Order.
"""
function _parse_degree_and_order(
    tokens::AbstractVector{<:AbstractString}, current_line::Int
)
    deg = tryparse(Int, tokens[2])

    if isnothing(deg)
        @warn "[Line $current_line] Invalid degree: $(tokens[2])."
        return nothing
    end

    ord = tryparse(Int, tokens[3])

    if isnothing(ord)
        @warn "[Line $current_line] Invalid order: $(tokens[3])."
        return nothing
    end

    return deg, ord
end

"""
    _parse_gfc_data_line(Tf::Type, tokens::AbstractVector{<:AbstractString}, current_line::Int) -> Union{Nothing, Tuple}

Parse the `gfc` data line in `tokens` using the type `Tf` for the floating point fields.
If any field cannot be parsed, log a warning with the `current_line` number and return
`nothing`.

# Arguments

- `Tf::Type`: Type used to parse the floating point fields.
- `tokens::AbstractVector{<:AbstractString}`: Tokens of the data line.
- `current_line::Int`: Number of the line being parsed, used in the warning messages.

# Returns

- `Int`: Degree.
- `Int`: Order.
- `Tf`: Coefficient `Clm` [-].
- `Tf`: Coefficient `Slm` [-].
"""
function _parse_gfc_data_line(
    Tf::Type, tokens::AbstractVector{<:AbstractString}, current_line::Int
)
    if length(tokens) < 5
        @warn "[Line $current_line] Invalid `gfc` data line."
        return nothing
    end

    ret = _parse_degree_and_order(tokens, current_line)
    isnothing(ret) && return nothing
    deg, ord = ret

    clm = _parse_icgem_float(Tf, tokens[4])

    if isnothing(clm)
        @warn "[Line $current_line] Could not parse `Clm` to $Tf: $(tokens[4])."
        return nothing
    end

    slm = _parse_icgem_float(Tf, tokens[5])

    if isnothing(slm)
        @warn "[Line $current_line] Could not parse `Slm` to $Tf: $(tokens[5])."
        return nothing
    end

    return deg, ord, clm, slm
end

"""
    _parse_gfct_data_line(Tf::Type, tokens::AbstractVector{<:AbstractString}, current_line::Int, is_format_2::Bool) -> Union{Nothing, Tuple}

Parse the `gfct` data line in `tokens` using the type `Tf` for the floating point fields.
If any field cannot be parsed, log a warning with the `current_line` number and return
`nothing`.

In the ICGEM format 1.0 (`is_format_2 = false`), the last token is the epoch `t₀` of the
coefficients. In the ICGEM format 2.0 (`is_format_2 = true`), the last two tokens are the
epoch `t₀` and the end `t₁` of the validity interval.

# Arguments

- `Tf::Type`: Type used to parse the floating point fields.
- `tokens::AbstractVector{<:AbstractString}`: Tokens of the data line.
- `current_line::Int`: Number of the line being parsed, used in the warning messages.
- `is_format_2::Bool`: `true` if the file uses the ICGEM format 2.0, `false` otherwise.

# Returns

- `Int`: Degree.
- `Int`: Order.
- `Tf`: Coefficient `Clm` [-] at the epoch.
- `Tf`: Coefficient `Slm` [-] at the epoch.
- `Tf`: Epoch (`t₀`) of the coefficients, expressed as the number of elapsed seconds [s]
    since the J2000.0 epoch (2000-01-01T12:00:00).
- `Tf`: End (`t₁`) of the validity interval, expressed as the number of elapsed seconds [s]
    since the J2000.0 epoch (2000-01-01T12:00:00), or `Inf` in the ICGEM format 1.0.
"""
function _parse_gfct_data_line(
    Tf::Type, tokens::AbstractVector{<:AbstractString}, current_line::Int, is_format_2::Bool
)
    if length(tokens) < (is_format_2 ? 7 : 6)
        @warn "[Line $current_line] Invalid `gfct` data line."
        return nothing
    end

    # The first 4 tokens after the key are the same as in `gfc` line.
    ret = _parse_gfc_data_line(Tf, tokens, current_line)
    isnothing(ret) && return nothing
    deg, ord, clm, slm = ret

    # Parse the epoch and, in the format 2.0, the end of the validity interval.
    t₀ = _parse_icgem_epoch(tokens[is_format_2 ? end - 1 : end])

    if isnothing(t₀)
        @warn "[Line $current_line] Invalid epoch: $(tokens[is_format_2 ? end - 1 : end])."
        return nothing
    end

    if is_format_2
        t₁ = _parse_icgem_epoch(tokens[end])

        if isnothing(t₁)
            @warn "[Line $current_line] Invalid end of the validity interval: $(tokens[end])."
            return nothing
        end
    else
        t₁ = Inf
    end

    return deg, ord, clm, slm, Tf(t₀), Tf(t₁)
end

"""
    _parse_trnd_data_line(Tf::Type, tokens::AbstractVector{<:AbstractString}, current_line::Int) -> Union{Nothing, Tuple}

Parse the `trnd` data line in `tokens` using the type `Tf` for the floating point fields.
If any field cannot be parsed, log a warning with the `current_line` number and return
`nothing`.

# Arguments

- `Tf::Type`: Type used to parse the floating point fields.
- `tokens::AbstractVector{<:AbstractString}`: Tokens of the data line.
- `current_line::Int`: Number of the line being parsed, used in the warning messages.

# Returns

- `Int`: Degree.
- `Int`: Order.
- `Tf`: Linear trend of `Clm` [year⁻¹].
- `Tf`: Linear trend of `Slm` [year⁻¹].
"""
function _parse_trnd_data_line(
    Tf::Type, tokens::AbstractVector{<:AbstractString}, current_line::Int
)
    if length(tokens) < 5
        @warn "[Line $current_line] Invalid `trnd` data line."
        return nothing
    end

    # Parse the degree and order.
    ret = _parse_degree_and_order(tokens, current_line)
    isnothing(ret) && return nothing
    deg, ord = ret

    # Parse the other coefficients.
    trend_clm = _parse_icgem_float(Tf, tokens[4])

    if isnothing(trend_clm)
        @warn "[Line $current_line] Could not parse `trend_C` to $Tf: $(tokens[4])."
        return nothing
    end

    trend_slm = _parse_icgem_float(Tf, tokens[5])

    if isnothing(trend_slm)
        @warn "[Line $current_line] Could not parse `trend_S` to $Tf: $(tokens[5])."
        return nothing
    end

    return deg, ord, trend_clm, trend_slm
end

"""
    _parse_asin_acos_data_line(Tf::Type, tokens::AbstractVector{<:AbstractString}, current_line::Int) -> Union{Nothing, Tuple}

Parse the `asin` or `acos` data line in `tokens` using the type `Tf` for the floating
point fields. If any field cannot be parsed, log a warning with the `current_line` number
and return `nothing`.

# Arguments

- `Tf::Type`: Type used to parse the floating point fields.
- `tokens::AbstractVector{<:AbstractString}`: Tokens of the data line.
- `current_line::Int`: Number of the line being parsed, used in the warning messages.

# Returns

- `Int`: Degree.
- `Int`: Order.
- `Tf`: Amplitude of the periodic term for `Clm` [-].
- `Tf`: Amplitude of the periodic term for `Slm` [-].
- `Tf`: Period of the term [year].
"""
function _parse_asin_acos_data_line(
    Tf::Type, tokens::AbstractVector{<:AbstractString}, current_line::Int
)
    if length(tokens) < 6
        @warn "[Line $current_line] Invalid `asin` or `acos` data line."
        return nothing
    end

    # Parse the degree and order.
    ret = _parse_degree_and_order(tokens, current_line)
    isnothing(ret) && return nothing
    deg, ord = ret

    # Parse the other coefficients.
    amplitude_clm = _parse_icgem_float(Tf, tokens[4])

    if isnothing(amplitude_clm)
        @warn "[Line $current_line] Could not parse `Clm` amplitude to $Tf: $(tokens[4])."
        return nothing
    end

    amplitude_slm = _parse_icgem_float(Tf, tokens[5])

    if isnothing(amplitude_slm)
        @warn "[Line $current_line] Could not parse `Slm` amplitude to $Tf: $(tokens[5])."
        return nothing
    end

    period = _parse_icgem_float(Tf, tokens[end])

    if isnothing(period)
        @warn "[Line $current_line] Could not parse period to $Tf: $(tokens[end])."
        return nothing
    end

    return deg, ord, amplitude_clm, amplitude_slm, period
end
