"""
    OpticalBuffer{T <: Real, U <: Number} <: AbstractBuffer

Pre-allocated memory for [`compute_radec`](@ref) or [`optical_astrometry`](@ref).

# Fields

- `lighttime::LightTimeBuffer{U}`: buffer for the down-leg solution.
- `v0::Vector{U}`: array of scalar variables.
- `v1::Vector{Vector{U}}`: array of vector variables.
- `observer::Vector{T}`: geocentric state vector [km, km/sec] of the observer in
    inertial frame at the reception time.

# Constructors

    OpticalBuffer(x::U, optical::AbstractOpticalAstrometry)
    OpticalBuffer(x::U, observatory::ObservatoryMPC, date::DateTime)

where `x` fixes the type of the stored variables. For `optical_astrometry`
use a first-order `Taylor1` in time with the type of the asteroid state as
the type of its coefficients.

!!! note
    The observer's state vector depends only on the observatory and the date, so it
    is computed once, when the buffer is constructed, and reused by every call to
    [`compute_radec`](@ref) with the buffer. Hence, a buffer must only be used with
    the observation (or observatory and date) it was constructed with.
"""
struct OpticalBuffer{T <: Real, U <: Number} <: AbstractBuffer
    lighttime::LightTimeBuffer{U}
    v0::Vector{U}
    v1::Vector{Vector{U}}
    observer::Vector{T}
end

OpticalBuffer(x::Number, optical::AbstractOpticalAstrometry) =
    OpticalBuffer(x, observatory(optical), date(optical))

function OpticalBuffer(x::U, observatory::ObservatoryMPC{T},
                       date::DateTime) where {T <: Real, U <: Number}
    lighttime = LightTimeBuffer(() -> zero(x))
    v0 = [zero(x) for _ in 1:14]
    v1 = [[zero(x) for _ in 1:3] for _ in 1:8]
    # Geocentric state vector of the observer in inertial frame [km, km/sec]
    observer = Vector{T}(obsposvelECI(observatory, datetime2julian(date)))
    return OpticalBuffer{T, U}(lighttime, v0, v1, observer)
end

# Observer to asteroid (light-time corrected) position vector [km] computed by the
# last call to `compute_radec` with `buffer`
losvector(buffer::OpticalBuffer) = buffer.lighttime.ρ_vec

"""
    compute_radec(::AbstractOpticalAstrometry [, ::OpticalBuffer]; kwargs...)

Compute the astrometric right ascension and declination [arcsec] at the observatory
and date given by an optical observation. An optional buffer can be passed to recycle
memory; in that case, the observer's state vector cached in the buffer is used, so
the buffer must have been constructed with the same observation (see
[`OpticalBuffer`](@ref)). Corrections due to Earth orientation, LOD and polar motion
are considered.

# Keyword arguments

- `niter`: light-time criterion or fixed number of corrections
    (default: [`LightTimeTolerance()`](@ref LightTimeTolerance)).
- `deflection`: [`AbsoluteDeflection`](@ref) (default),
    [`DifferentialDeflection`](@ref) or [`NoDeflection`](@ref).
- `xve`: Earth ephemeris (default without a buffer: `earthposvel`).
- `xvs`: Sun ephemeris (default without a buffer: `sunposvel`).
- `xva`: asteroid ephemeris.

Without a buffer, the ephemerides take TDB seconds since J2000 and return
barycentric states in km and km/sec. With a buffer, `xvs` and `xve` must be
`DensePropagation2` ephemerides [au, au/day] taking TDB days since J2000, and
`xva` must be the backward and forward propagations of the asteroid. Taylor
series returned by this method are overwritten when the buffer is reused.

A `DomainError` is thrown if a solar deflection denominator vanishes to
working precision. For an asteroid directly between the observer and the
Sun, only [`DifferentialDeflection`](@ref) is singular, since it also
computes the deflection of the background star.
"""
compute_radec(x::AbstractOpticalAstrometry; kwargs...) =
    compute_radec(observatory(x), date(x); kwargs...)

compute_radec(x::AbstractOpticalAstrometry, buffer::OpticalBuffer; kwargs...) =
    compute_radec(observatory(x), date(x), buffer; kwargs...)

function compute_radec(
        observatory::ObservatoryMPC{T}, t_r_utc::DateTime;
        niter::LightTimeCriterion = LightTimeTolerance(),
        deflection::OpticalDeflection = AbsoluteDeflection(),
        xvs::SunEph = sunposvel, xve::EarthEph = earthposvel, xva::AstEph
    ) where {T <: Real, SunEph, EarthEph, AstEph}
    t_r = dtutc2et(t_r_utc)
    observer = obsposvelECI(observatory, datetime2julian(t_r_utc))
    return optical_model!(nothing, t_r, xve(t_r), xvs(t_r), observer, xva, xvs, niter, deflection)
end

function compute_radec(
        observatory::ObservatoryMPC{T}, t_r_utc::DateTime, buffer::OpticalBuffer{T, U};
        niter::LightTimeCriterion = LightTimeTolerance(),
        deflection::OpticalDeflection = AbsoluteDeflection(),
        xvs::DensePropagation2{T, T}, xve::DensePropagation2{T, T},
        xva::NTuple{2, DensePropagation2{T, U}}
    ) where {T <: Real, U <: Number}
    t_r = dtutc2et(t_r_utc)
    earth = auday2kmsec(xve(t_r / daysec))
    sun = auday2kmsec(xvs(t_r / daysec))
    return optical_model!(buffer, t_r, earth, sun, buffer.observer, xva, xvs, niter, deflection)
end

function optical_model!(buffer, t_r, earth, sun, observer, xva, xvs, niter, deflection)
    r_r, E_H_vec, E_H = receiverposition(earth, sun, observer)
    b = isnothing(buffer) ? nothing : buffer.lighttime
    leg = downleg!(b, t_r, r_r, E_H, xva, xvs, niter)
    # Use the final emission time, not the last trial, for the line of sight.
    geometry = downleg_geometry!(b, leg.rv_a, r_r, leg.r_s)
    return deflected_radec!(buffer, E_H_vec, E_H, geometry, deflection)
end

"""
    optical_astrometry(x::AbstractOpticalAstrometry [, buffer]; xva, xve, xvs, kwargs...)
    optical_astrometry(observatory, date [, buffer]; xva, xve, xvs, kwargs...)

Return astrometric right ascension and declination [arcsec] and their rates
at reception [arcsec/sec]. The right ascension rate is not multiplied by the
cosine of the declination. If the observer's velocity is unknown, both rates
are `NaN`.

As in [`radar_astrometry`](@ref), `xve` and `xvs` are dense ephemerides of
the Earth and Sun [au, au/day], and `xva` is the pair of backward and forward
propagations of the asteroid. Differentiate the same light-time solution and
deflection used by [`compute_radec`](@ref) with respect to reception time.
The keywords `niter` and `deflection` have the same meaning and defaults.

An optional [`OpticalBuffer`](@ref) can be constructed with
`OpticalBuffer(Taylor1([zero(q), one(q)], 1), x)`, where `q` is a component
of the asteroid state. Taylor series in the result are overwritten on reuse.
"""
optical_astrometry(x::AbstractOpticalAstrometry; kwargs...) =
    optical_astrometry(observatory(x), date(x); kwargs...)

optical_astrometry(x::AbstractOpticalAstrometry, buffer::OpticalBuffer; kwargs...) =
    optical_astrometry(observatory(x), date(x), buffer; kwargs...)

function optical_astrometry(obs::ObservatoryMPC, date::DateTime; xva, kwargs...)
    q = evaleph(xva, dtutc2et(date))[1]
    buffer = OpticalBuffer(Taylor1([zero(q), one(q)], 1), obs, date)
    return optical_astrometry(obs, date, buffer; xva, kwargs...)
end

function optical_astrometry(
        obs::ObservatoryMPC{T}, date::DateTime, buffer::OpticalBuffer{T, Taylor1{U}};
        niter::LightTimeCriterion = LightTimeTolerance(),
        deflection::OpticalDeflection = AbsoluteDeflection(),
        xvs::DensePropagation2{T, T}, xve::DensePropagation2{T, T},
        xva::NTuple{2, DensePropagation2{T, U}}
    ) where {T <: Real, U <: Number}
    b = buffer.lighttime
    @assert TS.order(b.τ) == 1 "Expected a first-order expansion in reception time"
    unit = one(b.τ[0])
    t_r = Taylor1([dtutc2et(date) * unit, unit], 1)
    # Use the velocity at reception, also for spacecraft whose reported
    # position alone does not describe their motion.
    rv = buffer.observer
    observer = [Taylor1([rv[i] * unit, rv[i+3] * unit], 1) for i in 1:3]
    # Evaluate the full polynomials before taking the first time derivative.
    # The down-leg reuses both vectors after forming the receiver position.
    earth, sun = b.r_a, b.r_s
    evaleph!(earth, t_r, xve, b.auxh)
    evaleph!(sun, t_r, xvs, b.auxh)
    α, δ = optical_model!(buffer, t_r, earth, sun, observer, xva, xvs, niter, deflection)
    return α[0], δ[0], α[1], δ[1]
end

# Project the RA rate at the predicted declination, not the observed one.
function projectedrates(prediction::NTuple{4, Real})
    _, δ, vα, vδ = prediction
    return vα * cos(arcsec2rad(δ)), vδ
end

"""
    skymotion(prediction)

Given the four values returned by [`optical_astrometry`](@ref), return the
eastward and northward components of the motion and the angular speed
[arcsec/sec], and the position angle [deg] east of north. The position
angle is undefined (`NaN`) for a stationary object.
"""
function skymotion(prediction::NTuple{4, Real})
    east, north = projectedrates(prediction)
    rate = hypot(east, north)
    pa = isfinite(rate) && !iszero(rate) ? mod(rad2deg(atan(east, north)), 360) : NaN
    return (; east, north, rate, pa)
end

# Expand atan about the larger component to avoid dividing by zero near
# 90 and 270 degrees. Interchanging x and y reverses the sign of the rates.
swapaxes(x, y) = abs(cte(cte(y))) > abs(cte(cte(x)))
rightascension(x, y) = mod2pi(atan(y, x))
rightascension(x::AbstractSeries, y::AbstractSeries) =
    mod2pi(swapaxes(x, y) ? π/2 - atan(x, y) : atan(y, x))

# Gravitational deflection of light (Explanatory Supplement to the
# Astronomical Almanac, 2014, section 7.4.1.4) and angles in arcsec.
function deflected_radec!(buffer, E_H_vec, E_H, geometry, deflection = AbsoluteDeflection())
    U_vec, U_norm = geometry
    # Observer covariance uses the original line of sight, before deflection.
    if !isnothing(buffer) && losvector(buffer) !== U_vec
        copyto!(losvector(buffer), U_vec)
    end
    deflection isa NoDeflection && return radec!(buffer, U_vec, U_norm)
    # See ESAA 2014, equation (7.115)
    e_vec = E_H_vec / E_H
    g1 = g1coeff / (E_H / au)
    u1_vec, u1_norm = deflected_direction!(buffer, geometry, e_vec, g1, deflection)
    return radec!(buffer, u1_vec, u1_norm)
end

# At conjunction the dot product of the unit vectors is -1 up to roundoff.
function check_deflection_denominator(g2)
    d = cte(cte(g2))
    d <= 4eps(one(d)) && throw(DomainError(d, "Solar deflection is undefined at conjunction"))
    return nothing
end

# ESAA 2014, equation (7.116). For a star at infinity q = u.
function solar_deflection(u_vec, q_vec, e_vec, g1)
    g2 = 1 + dot3D(q_vec, e_vec)
    check_deflection_denominator(g2)
    return (g1/g2) * (dot3D(u_vec, q_vec) * e_vec - dot3D(e_vec, u_vec) * q_vec)
end

function deflected_direction!(buffer, geometry, e_vec, g1, deflection)
    U_vec, U_norm, Q_vec, Q_norm = geometry
    u_vec = U_vec / U_norm
    q_vec = Q_vec / Q_norm
    u1_vec = u_vec + solar_deflection(u_vec, q_vec, e_vec, g1)
    if deflection isa DifferentialDeflection
        u1_vec -= solar_deflection(u_vec, u_vec, e_vec, g1)
    end
    u1_vec = U_norm * u1_vec
    return u1_vec, euclid3D(u1_vec)
end

function solar_deflection!(buffer, u_vec, q_vec, e_vec, g1)
    aux1 = buffer.lighttime.aux1
    q_dot_e, g2, u_dot_q, e_dot_u, g1_div_g2 = buffer.v0
    u_dot_q_e_vec, e_dot_u_q_vec, uqe_minus_euq, g12_uqe_vec = view(buffer.v1, 3:6)
    for ord in eachindex(g2)
        dot3D!(q_dot_e, q_vec, e_vec, aux1, ord)
        TS.add!(g2, 1, q_dot_e, ord)
        ord == 0 && check_deflection_denominator(g2)
        # Division of a scalar by a TaylorN accumulates into this coefficient.
        TS.zero!(g1_div_g2, ord)
        TS.div!(g1_div_g2, g1, g2, ord)
        dot3D!(u_dot_q, u_vec, q_vec, aux1, ord)
        dot3D!(e_dot_u, e_vec, u_vec, aux1, ord)
        for i in 1:3
            TS.zero!(e_dot_u_q_vec[i], ord)
            TS.mul!(e_dot_u_q_vec[i], e_dot_u, q_vec[i], ord)
            TS.zero!(u_dot_q_e_vec[i], ord)
            TS.mul!(u_dot_q_e_vec[i], u_dot_q, e_vec[i], ord)
            TS.subst!(uqe_minus_euq[i], u_dot_q_e_vec[i], e_dot_u_q_vec[i], ord)
            TS.zero!(g12_uqe_vec[i], ord)
            TS.mul!(g12_uqe_vec[i], g1_div_g2, uqe_minus_euq[i], ord)
        end
    end
    return g12_uqe_vec
end

function deflected_direction!(buffer::OpticalBuffer{T, U}, geometry, e_vec, g1,
                              deflection) where {T, U <: AbstractSeries}
    U_vec, U_norm, Q_vec, Q_norm = geometry
    aux1, aux2 = buffer.lighttime.aux1, buffer.lighttime.aux2
    u1_norm = buffer.v0[6]
    u_vec, q_vec = buffer.v1
    _u1_vec_, u1_vec = buffer.v1[7], buffer.v1[8]
    for ord in eachindex(U_norm), i in 1:3
        TS.div!(u_vec[i], U_vec[i], U_norm, ord)
        TS.div!(q_vec[i], Q_vec[i], Q_norm, ord)
    end
    shift = solar_deflection!(buffer, u_vec, q_vec, e_vec, g1)
    for ord in eachindex(U_norm), i in 1:3
        TS.add!(_u1_vec_[i], u_vec[i], shift[i], ord)
    end
    if deflection isa DifferentialDeflection
        shift = solar_deflection!(buffer, u_vec, u_vec, e_vec, g1)
        for ord in eachindex(U_norm), i in 1:3
            TS.subst!(_u1_vec_[i], _u1_vec_[i], shift[i], ord)
        end
    end
    for ord in eachindex(U_norm)
        for i in 1:3
            TS.zero!(u1_vec[i], ord)
            TS.mul!(u1_vec[i], U_norm, _u1_vec_[i], ord)
        end
        euclid3D!(u1_norm, u1_vec, aux1, aux2, ord)
    end

    return u1_vec, u1_norm
end

function radec!(buffer, u1_vec, u1_norm)
    x, y, z = u1_vec
    return rad2arcsec(rightascension(x, y)), rad2arcsec(asin(z/u1_norm))
end

function radec!(buffer::OpticalBuffer{T, U}, u1_vec, u1_norm) where {T, U <: AbstractSeries}
    ratio, α_aux, u13_div_u1_norm, δ_aux, α_rad, δ_rad, δ_as, α_as = view(buffer.v0, 7:14)
    x, y, z = u1_vec
    num, den, scale = swapaxes(x, y) ? (x, y, -onerad) : (y, x, onerad)
    for ord in eachindex(u1_norm)
        TS.div!(ratio, num, den, ord)
        TS.div!(u13_div_u1_norm, z, u1_norm, ord)
        TS.atan!(α_rad, ratio, α_aux, ord)
        TS.mul!(α_as, scale, α_rad, ord)
        TS.mul!(α_as, 3_600, α_as, ord)
        TS.asin!(δ_rad, u13_div_u1_norm, δ_aux, ord)
        TS.mul!(δ_as, onerad, δ_rad, ord)
        TS.mul!(δ_as, 3_600, δ_as, ord)
    end
    # Restore only the nominal angle. For rates the constant term in time
    # may itself carry derivatives with respect to the asteroid state.
    α = cte(α_as) isa AbstractSeries ? cte(α_as) : α_as
    α0 = rad2arcsec(rightascension(cte(cte(x)), cte(cte(y))))
    TS.constant_term!(α, convert(typeof(cte(α)), α0))
    return α_as, δ_as
end
