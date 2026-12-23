"""
    RadarResidual{T, U} <: AbstractRadarResidual{T, U}

An astrometric radar observed minus computed residual.

# Fields

- `residual::U`: debiased time delay [us] or Doppler shift [Hz] observed minus
    computed residual.
- `weight::T`: statistical weight, i.e. the inverse of the variance of `residual`
    [same units as `residual`⁻²].
- `debias::T`: debiasing factor [same units as `residual`].
- `outlier::Bool`: whether the residual is an outlier or not.

!!! note
    A non-outlier residual contributes `w ξ²` to the chi-square, where
    `ξ = residual` and `w = weight`.

See also [`normalized_residual`](@ref).
"""
@auto_hash_equals struct RadarResidual{T, U} <: AbstractRadarResidual{T, U}
    residual::U
    weight::T
    debias::T
    outlier::Bool
    # Inner constructor
    function RadarResidual{T, U}(residual::U, weight::T, debias::T,
                                 outlier::Bool = false) where {T <: Real, U <:  Number}
        return new{T, U}(residual, weight, debias, outlier)
    end
end

# AbstractAstrometryResidual interface
residual(x::RadarResidual) = x.residual
weight(x::RadarResidual) = x.weight
debias(x::RadarResidual) = x.debias

dof(::Type{RadarResidual{T, U}}) where {T, U} = 1
chi2(x::RadarResidual) = isoutlier(x) ? zero(residual(x)) : weight(x) * residual(x)^2

"""
    normalized_residual(x::RadarResidual)

Return the normalized residual `√w ξ`, where `ξ = residual(x)` and `w = weight(x)`.
Hence, `normalized_residual(x)^2 == chi2(x)` for a non-outlier residual.
"""
normalized_residual(x::RadarResidual) = sqrt(weight(x)) * residual(x)

# Definition of zero RadarResidual
zero(::Type{RadarResidual{T, U}}) where {T, U} = RadarResidual{T, U}(
        zero(U), zero(T), zero(T), false)
iszero(x::RadarResidual{T, U}) where {T, U} = x == zero(RadarResidual{T, U})

# Print method for RadarResidual
function show(io::IO, x::RadarResidual)
    outlier_flag = isoutlier(x) ? " (outlier)" : ""
    print(io, "residual: ", @sprintf("%+.5f", cte(residual(x))), outlier_flag)
end

# Evaluate methods
evaluate(y::RadarResidual{T, TaylorN{T}}, x::Vector{T}) where {T <: Real} =
    RadarResidual{T, T}(y.residual(x), y.weight, y.debias, y.outlier)

(y::RadarResidual{T, TaylorN{T}})(x::Vector{T}) where {T <: Real} = evaluate(y, x)

function evaluate(y::AbstractVector{RadarResidual{T, TaylorN{T}}},
                  x::Vector{T}) where {T <: Real}
    z = Vector{RadarResidual{T, T}}(undef, length(y))
    for i in eachindex(z)
        z[i] = evaluate(y[i], x)
    end
    return z
end

(y::AbstractVector{RadarResidual{T, TaylorN{T}}})(x::Vector{T}) where {T <: Real} =
    evaluate(y, x)

"""
    normalized_residuals(::AbstractVector{RadarResidual})

Return a vector with the normalized residuals of the non-outliers.

See also [`normalized_residual`](@ref).
"""
function normalized_residuals(y::AbstractVector{RadarResidual{T, U}}) where {T, U}
    # Number of non outliers
    L = notout(y)
    # Vector of normalized residuals
    z = Vector{U}(undef, L)
    # Global counter
    k = 1
    # Fill residuals
    for i in eachindex(y)
        isoutlier(y[i]) && continue
        # Residual
        z[k] = normalized_residual(y[i])
        # Update global counter
        k += 1
    end

    return z
end

function init_radar_residuals(
        ::Type{U}, radar::AbstractRadarVector{T},
        outliers::AbstractVector{Bool}
    ) where {T <: Real, U <: Number}
    # Check consistency between arrays
    @assert length(radar) == length(outliers)
    # Initialize vector of residuals
    res = Vector{RadarResidual{T, U}}(undef, length(radar))
    for i in eachindex(radar)
        residual = zero(U)
        weight = 1 / rms(radar[i])^2
        bias = debias(radar[i])
        res[i] = RadarResidual{T, U}(residual, weight, bias, outliers[i])
    end

    return res
end

"""
    residuals(radar, [, outliers]; xva, kwargs...)  where {AstEph, T <: Real}

Compute the observed minus computed residuals for a vector of radar astrometry.
Corrections due to Earth orientation, LOD and polar motion are computed by default.

See also [`RadarResidual`](@ref) and [`radar_astrometry`](@ref).

# Arguments

- `radar::AbstractRadarVector{T}`: radar astrometry.
- `outliers::AbstractVector{Bool}`: outlier flags (default:
    `falses(length(radar))`).

# Keyword arguments

- `tc::Real`: time interval [sec] for computing Doppler shifts by differencing
    delays (default: `1.0`). Half the interval, rounded to the nearest
    millisecond, must be positive.
- `autodiff::Bool`: whether to compute Doppler shift via automatic diff
    of [`compute_delay`](@ref) or not (default: `true`).
- `tord::Int`: order of Taylor expansions (default: `10`).
- `niter`: light-time criterion or fixed number of corrections per leg
    (default: [`LightTimeTolerance()`](@ref LightTimeTolerance)).
- `xve`: Earth ephemeris.
- `xvs`: Sun ephemeris.
- `xva`: asteroid ephemeris.

`xvs` and `xve` must be `DensePropagation2` ephemerides [au, au/day] taking TDB days
since J2000, while `xva` must be a tuple with the backward and forward propagations
of the asteroid (see the taylorized method of [`compute_delay`](@ref)).
"""
function residuals(radar::AbstractRadarVector{T},
                   outliers::AbstractVector{Bool} = falses(length(radar));
                   xva::AstEph, tord::Int = 10, kwargs...) where {AstEph, T <: Real}
    # UTC time of first radar observation
    utc1 = date(radar[1])
    # TDB seconds since J2000.0 for first radar observation
    et1 = dtutc2et(utc1)
    # Asteroid ephemeris at et1
    a1_et1 = evaleph(xva, et1)[1]
    # Type of asteroid ephemeris
    U = typeof(a1_et1)
    # Buffer
    buffer = [RadarBuffer(a1_et1, x, tord) for x in radar]
    # Vector of residuals
    res = init_radar_residuals(U, radar, outliers)
    residuals!(res, radar, buffer; xva, kwargs...)

    return res
end

function residuals!(res::AbstractVector{RadarResidual{T, U}},
                    radar::AbstractRadarVector{T},
                    buffer::Vector{RadarBuffer{T, U}};
                    kwargs...) where {T <: Real, U <: Number}

    # Function barrier: the closure only captures the (never reassigned) arguments,
    # so none of its captured variables is boxed
    tforeach(eachindex(res, radar, buffer)) do i
        res[i] = radar_residual(res[i], radar[i], buffer[i]; kwargs...)
    end

    return nothing
end

# Observed minus computed residual of radar observation `x`; the weight, debiasing
# factor and outlier flag are taken from the previous residual `r`
function radar_residual(r::RadarResidual{T, U}, x::AbstractRadarAstrometry{T},
                        buffer::RadarBuffer{T, U}; kwargs...) where {T <: Real, U <: Number}
    # Statistical weight, debiasing factor and outlier flag
    w8, bias, outlier = weight(r), debias(r), isoutlier(r)
    # Observed time-delay or Doppler shift
    observed = measure(x)
    # Computed time-delay and Doppler shift
    delay, doppler = observables(x, buffer; kwargs...)
    computed = isdelay(x) ? delay : doppler
    # Observed minus computed residual
    return RadarResidual{T, U}(
        observed - computed - bias,
        w8,
        bias,
        outlier
    )
end
