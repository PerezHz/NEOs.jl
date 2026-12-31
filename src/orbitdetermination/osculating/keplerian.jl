"""
    KeplerianElements{T, U} <: AbstractOsculatingElements{T, U}

A set of six keplerian elements at a given epoch.

# Fields

- `gm::T`: gravitational parameter of the central body [au³/day²].
- `epoch::T`: reference epoch [MJD TDB].
- `frame::Symbol`: reference plane, either `:equatorial` or `:ecliptic`.
- `elements::SVector{6, U}`: set of six keplerian elements.
- `covariance::SMatrix{6, 6, U, 36}`: covariance matrix.

# Extended help

The components of `elements` depend on the type of orbit. For an ellipse:
- `a::U`: semimajor axis [au].
- `e::U`: eccentricity.
- `i::U`: inclination [deg].
- `ω::U`: argument of pericentre [deg].
- `Ω::U`: longitude of ascending node [deg].
- `M::U`: mean anomaly [deg].
For a parabola or hyperbola:
- `q::U`: pericenter distance [au].
- `e::U`: eccentricity.
- `i::U`: inclination [deg].
- `ω::U`: argument of pericentre [deg].
- `Ω::U`: longitude of ascending node [deg].
- `tp::U`: time of pericenter passage [MJD TDB].
"""
@auto_hash_equals struct KeplerianElements{T, U} <: AbstractOsculatingElements{T, U}
    gm::T
    epoch::T
    frame::Symbol
    elements::SVector{6, U}
    covariance::SMatrix{6, 6, U, 36}
end

elementstype(::KeplerianElements) = :Keplerian

function elementsnames(x::KeplerianElements)
    flag = iselliptic(x)
    return [flag ? "a" : "q", "e", "i", "ω", "Ω", flag ? "M" : "tp"]
end

function elementsunits(x::KeplerianElements)
    flag = iselliptic(x)
    return ["au", "", "deg", "deg", "deg", flag ? "deg" : "MJD"]
end

isparabolic(x::KeplerianElements) = isone(cte(eccentricity(x)))
iselliptic(x::KeplerianElements) = 0 < cte(eccentricity(x)) < 1
ishyperbolic(x::KeplerianElements) = cte(eccentricity(x)) > 1

function semimajoraxis(x::KeplerianElements)
    iselliptic(x) && return x.elements[1]
    isparabolic(x) && return oftype(gm(x), Inf)
    # Pericenter distance [au] and eccentricity
    q, e = pericenter(x), eccentricity(x)
    # Semimajor axis [au]
    a = q / (1 - e)
    return a
end

function pericenter(x::KeplerianElements)
    !iselliptic(x) && return x.elements[1]
    # Semimajor axis [au] and eccentricity
    a, e = semimajoraxis(x), eccentricity(x)
    # Pericenter distance [au]
    q = a * (1 - e)
    return q
end

eccentricity(x::KeplerianElements) = x.elements[2]
inclination(x::KeplerianElements) = x.elements[3]
argperi(x::KeplerianElements) = x.elements[4]
longascnode(x::KeplerianElements) = x.elements[5]
meanmotion(x::KeplerianElements) = rad2deg(sqrt(gm(x) / abs(semimajoraxis(x))^3))

function meananomaly(x::KeplerianElements)
    iselliptic(x) && return x.elements[end]
    isparabolic(x) && throw(ArgumentError("Mean anomaly is not defined for a parabola"))
    # Mean motion [deg] and time of pericenter passage [MJD TDB]
    n, tp = meanmotion(x), timeperipass(x)
    # Mean anomaly [deg]
    M = n * (epoch(x) - tp)
    return M
end

function timeperipass(x::KeplerianElements)
    !iselliptic(x) && return x.elements[end]
    # Mean motion [deg] and mean anomaly [deg]
    n, M = meanmotion(x), meananomaly(x)
    # Time of pericenter passage [MJD TDB]
    tp = epoch(x) - M / n
    return tp
end

# Time since periapsis in units of 2sqrt(q^3 / (μ * (1 + e))).
# D = tan(ν/2), β = (e - 1)/(e + 1). Expand (1 - βD²)^(-2) in dt/dD
# near the parabola (Farnocchia et al. 2013, doi:10.1007/s10569-013-9476-9).
function barkertime(D, β)
    d2 = D^2
    z = β * d2
    z0 = abs(float(cte(z)))
    z0 <= 0.25 || return nothing
    # The m-th derivative of z^k can still contribute at k = m even
    # when the nominal orbit is exactly parabolic.
    m = z isa Union{Taylor1, TaylorN} ? TS.order(z) : 0
    s = one(z) + d2 / 3
    power = one(z)
    k = 1
    while k <= m || (k + 1.0)^(m + 1) * z0^(k - m) > eps(one(z0))
        power *= z
        s += (k + 1) * power * (one(z0) / (2k + 1) + d2 / (2k + 3))
        k += 1
    end
    return D * s
end

# Start at the real root of Barker's cubic and lift it to the full
# eccentricity and time jets. Outside the series use the ordinary anomaly.
function barkeranomaly(τ, β)
    d = 2 * sinh(asinh(3 * cte(τ) / 2) / 3)
    abs(cte(β)) * d^2 <= 0.125 || return nothing
    D = d * one(τ + β)
    m = D isa Union{Taylor1, TaylorN} ? TS.order(D) : 0
    for _ in 1:12
        t = barkertime(D, β)
        isnothing(t) && return nothing
        δ = (t - τ) * (1 - β * D^2)^2 / (1 + D^2)
        D -= δ
        if abs(cte(δ)) <= 4eps(one(d)) * max(one(d), abs(cte(D)))
            # Each Newton step doubles the number of correct jet degrees.
            m == 0 && return D
            m ÷= 2
        end
    end
    return nothing
end

"""
    cartesian2keplerian(x, t; kwargs...)

Convert a cartesian state vector `x` [au, au/day], referred to
an epoch `t` [MJD TDB], to keplerian elements [deg, au].

# Keyword arguments

- `μ::Real`: gravitational parameter of the central body
    [au³/day²] (default: `μ_S`).
- `cometary::Bool`: use `(q, e, i, ω, Ω, tp)` also for ellipses (default:
    `false`). Use this convention on both sides of the parabolic boundary
    when comparing derivatives. The time of periapsis is in MJD TDB.
"""
function cartesian2keplerian(x::AbstractVector{U}, t::Number;
                             μ::Real = μ_S, cometary::Bool = false) where {U <: Number}
    # Position and velocity vectors [au, au/day]
    r_vec, v_vec = x[1:3], x[4:6]
    r = euclid3D(r_vec)
    # Orbital momentum vector [au^2/day]
    h_vec = cross(r_vec, v_vec)
    h = euclid3D(h_vec)
    # Eccentricity vector
    e_vec = cross(v_vec, h_vec) / μ - r_vec / r
    e = euclid3D(e_vec)
    # Allow for roundoff in a parabolic state without erasing the jet.
    e0 = cte(e)
    if abs(e0 - 1) <= 16eps(one(e0))
        e += 1 - e0
    end
    # Orbit inclination [rad]
    i = acos(h_vec[3] / h)
    # Vector n pointing towards the ascending node [au^2/day]
    n_vec = [-h_vec[2], h_vec[1], zero(h)]
    # Use both components so the derivatives exist at zero argument.
    ω = rightascension(dot(n_vec, e_vec), h * e_vec[3])
    Ω = rightascension(n_vec[1], n_vec[2])
    i, ω, Ω = rad2deg(i), rad2deg(ω), rad2deg(Ω)
    elliptic = cte(e) < 1
    if cometary || !elliptic
        q = h^2 / (μ * (1 + e))
        # Signed tan(ν/2), regular at periapsis. At elliptic apoapsis
        # use the ordinary eccentric anomaly instead.
        den = h^2 + μ * r * (e - 1)
        if cte(den) > eps(one(e0)) * cte(h)^2 * 16
            D = h * dot(r_vec, v_vec) / den
            τ = barkertime(D, (e - 1) / (e + 1))
            if !isnothing(τ)
                tp = t - 2 * sqrt(q^3 / (μ * (1 + e))) * τ
                return SVector{6, U}(q, e, i, ω, Ω, tp)
            end
        end
    end
    a = 1 / (2/r - dot(v_vec, v_vec)/μ)
    # Outside the series, use the signed eccentric anomaly directly.
    rv = dot(r_vec, v_vec)
    if elliptic
        E = rightascension(1 - r/a, rv / sqrt(μ * a))
        cte(E) > π && (E -= 2π)
        M = E - e * sin(E)
        !cometary && return SVector{6, U}(a, e, i, ω, Ω, rad2deg(mod2pi(M)))
    else
        E = asinh(rv / (e * sqrt(-μ * a)))
        M = e * sinh(E) - E
    end
    # Time of pericenter passage [MJD TDB]
    tp = t - M / sqrt(μ / abs(a)^3)
    return SVector{6, U}(q, e, i, ω, Ω, tp)
end

"""
    keplerian2cartesian(x, t; kwargs...)

Convert a set of keplerian elements `x` [deg, au], referred to an
epoch `t` [MJD TDB], to a cartesian state vector [au, au/day].

# Keyword arguments

- `μ::Real`: gravitational parameter of the central body
    [au³/day²] (default: `μ_S`).
- `cometary::Bool`: interpret elliptic input as `(q, e, i, ω, Ω, tp)`
    instead of `(a, e, i, ω, Ω, M)` (default: `false`). Parabolic and
    hyperbolic input always uses `q` and `tp`.
"""
function keplerian2cartesian(x::AbstractVector{U}, t::Number;
                             μ::Real = μ_S, cometary::Bool = false) where {U <: Number}
    # Eccentricity
    e = x[2]
    # Boolean flag
    flag = 0 < cte(e) < 1
    # Inclination [rad], argument of pericentre [rad] and
    # longitude of ascending node [rad]
    i, ω, Ω = deg2rad(x[3]), deg2rad(x[4]), deg2rad(x[5])
    A = Rz(-Ω) * Rx(-i) * Rz(-ω)
    # Semimajor axis [au] and mean anomaly [rad]
    if flag && !cometary
        a, M = x[1], deg2rad(x[6])
    else
        q, tp = x[1], x[6]
        β = (e - 1) / (1 + e)
        τ = (t - tp) * sqrt(μ * (1 + e) / q^3) / 2
        D = barkeranomaly(τ, β)
        if !isnothing(D)
            # Perifocal state without a singular semimajor axis.
            z = β * D^2
            r_o = (q / (1 - z)) .* [1 - D^2, 2D, zero(D)]
            v_o = (sqrt(μ / (q * (1 + e))) / (1 + D^2)) .*
                  [-2D, (1 + e) * (1 + z), zero(D)]
            return SVector{6, U}((A * r_o)..., (A * v_o)...)
        end
        a = q / (1 - e)
        n = sqrt(μ / abs(a)^3)
        M = n * (t - tp)
    end
    # Eccentric anomaly [rad]
    E = deg2rad(eccentricanomaly(e, M, Val(flag)))
    # True anomaly [rad]
    f = deg2rad(trueanomaly(e, E, Val(flag)))
    # Distance to the central body [au]
    r = a * (1 - e^2) / (1 + e * cos(f))
    # Obtain position and velocity in the orbital frame [au, au/day]
    r_o = r .* [cos(f), sin(f), zero(f)]
    if flag
        v_o = (sqrt(μ * a) / r) .* [-sin(E), sqrt(1 - e^2) * cos(E), zero(E)]
    else
        v_o = (sqrt(-μ * a) / r) .* [-sinh(E), sqrt(e^2 - 1) * cosh(E), zero(E)]
    end
    # Transform r_o and v_o from the orbital to the inertial frame [au, au/day]
    r_i = A * r_o
    v_i = A * v_o
    # Cartesian state vector [au, au/day]
    rv_i = SVector{6, U}(r_i[1], r_i[2], r_i[3], v_i[1], v_i[2], v_i[3])

    return rv_i
end

# Convert a set of keplerian elements `x` [deg, au] to a cartesian state
# vector [au, au/day] at epoch `t` [MJD TDB] (default: `epoch(x)`).
function (x::KeplerianElements)(t::Number = epoch(x))
    # Keplerian elements [deg, au]
    kep = collect(elements(x))
    # Mean anomaly [deg]
    if iselliptic(x)
        kep[end] = meananomaly(x) + meanmotion(x) * (t - epoch(x))
    end
    # Cartesian state vector [au, au/day]
    rv = keplerian2cartesian(kep, t; μ = gm(x))

    return rv
end
