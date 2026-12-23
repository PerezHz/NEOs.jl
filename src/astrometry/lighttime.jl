raw"""
    shapiro_delay(e, p, q)

Return the relativistic (Shapiro) time-delay [sec].

See also [`shapiro_doppler`](@ref).

# Arguments

- `e`: heliocentric distance of the Earth.
- `p`: asteroid's heliocentric distance.
- `q`: asteroid's geocentric distance.

!!! reference
    See
    - https://doi.org/10.1103/PhysRevLett.13.789

# Extended help

The Shapiro time-delay is given by:
```math
\Delta\tau[\text{rel}] = \frac{2\mu_\odot}{c^3}\log\left|\frac{d_{E,S} +
    d_{A,S} + d_{A,E}}{d_{E,S}+d_{A,S}-d_{A, E}}\right|,
```
where ``\mu_\odot = GM_\odot`` is the gravitational parameter of the sun,
and ``d_{E,S}``, ``d_{A,S}`` and ``d_{A,E}`` are the heliocentric distance
of the Earth, the asteroid's heliocentric distance, and the asteroid's
geocentric distance, respectively.
"""
function shapiro_delay(e, p, q)
    # Ansatz
    shap = 0.0 # 2μ[1]/(c_au_per_day^2)
    # Shapiro time-delay [days]
    shap_del_days = (2μ_S / (c_au_per_day^3)) * log( (e+p+q+shap)/(e+p-q+shap) )
    # Shapiro time-delay [sec]
    return shap_del_days * daysec
end

"""
    LightTimeBuffer(makezero)

Pre-allocated memory for the light-time solution. Each call to `makezero()`
must return an independent zero of the type used for the calculation.
Positions are in km, velocities in km/sec and times in TDB seconds since J2000.
"""
struct LightTimeBuffer{U <: Number} <: AbstractBuffer
    aux1::U
    aux2::U
    auxh::U
    ρ::U
    τ::U
    t_b::U
    p::U
    correction::Vector{U}
    r_a::Vector{U}
    ρ_vec::Vector{U}
    rv_a::Vector{U}
    r_s::Vector{U}
    p_vec::Vector{U}
end

function LightTimeBuffer(makezero::F) where {F}
    zerosof(n) = [makezero() for _ in 1:n]
    return LightTimeBuffer(makezero(), makezero(), makezero(), makezero(), makezero(),
                           makezero(), makezero(), zerosof(7), zerosof(3), zerosof(3),
                           zerosof(6), zerosof(3), zerosof(3))
end

# Barycentric and heliocentric positions of the receiver at reception [km].
function receiverposition(earth, sun, observer)
    r_r = [earth[i] + observer[i] for i in 1:3]
    e_vec = [r_r[i] - sun[i] for i in 1:3]
    return r_r, e_vec, euclid3D(e_vec)
end

"""
    downleg!(buffer, t_r, r_r, e, xva, xvs, niter)

Solve for the travel time from the asteroid to the receiver, including
the Shapiro delay. At reception time `t_r`, the barycentric position of the
receiver is `r_r` and its heliocentric distance is `e`.

Return the delay, emission or bounce time, asteroid state and Sun position at
that time, and the last trial range vector used for the radar tropospheric
correction. Pass `nothing` for ephemeris functions in km and seconds.
Buffered results are overwritten when the buffer is reused.

See equations (1)-(4) of https://doi.org/10.1086/116062.
"""
function downleg!(b::LightTimeBuffer, t_r, r_r, e, xva, xvs, niter)
    evaleph!(b.r_a, t_r, xva[1], xva[2], b.auxh)
    return downleg!(b, t_r, r_r, e, b.r_a, xva, xvs, niter)
end

downleg!(::Nothing, t_r, r_r, e, xva, xvs, niter) =
    downleg!(nothing, t_r, r_r, e, xva(t_r)[1:3], xva, xvs, niter)

# Asteroid state and Sun position at the emission or bounce time.
bouncestate!(::Nothing, t_b, xva, xvs) = (xva(t_b), xvs(t_b)[1:3])

function bouncestate!(b::LightTimeBuffer, t_b, xva, xvs)
    evaleph!(b.rv_a, t_b, xva[1], xva[2], b.auxh)
    evaleph!(b.r_s, t_b, xvs, b.auxh)
    return b.rv_a, b.r_s
end

# Initial light time and emission time from the distance at reception.
function initialdelay!(b, t_r, r_r, r_a)
    ρ_vec = r_a - r_r
    τ = euclid3D(ρ_vec) / clightkms
    return ρ_vec, τ, t_r - τ
end

function initialdelay!(b::LightTimeBuffer{<:AbstractSeries}, t_r, r_r, r_a)
    for ord in eachindex(b.τ)
        for i in 1:3
            TS.subst!(b.ρ_vec[i], r_a[i], r_r[i], ord)
        end
        euclid3D!(b.ρ, b.ρ_vec, b.aux1, b.aux2, ord)
        TS.mul!(b.τ, c_kms_m1, b.ρ, ord)
        TS.subst!(b.t_b, t_r, b.τ, ord)
    end
    return b.ρ_vec, b.τ, b.t_b
end

# Position of the asteroid relative to the receiver and to the Sun.
function downleg_geometry!(b, rv_a, r_r, r_s)
    r_a = rv_a[1:3]
    ρ_vec, p_vec = r_a - r_r, r_a - r_s
    return ρ_vec, euclid3D(ρ_vec), p_vec, euclid3D(p_vec)
end

function downleg_geometry!(b::LightTimeBuffer{<:AbstractSeries}, rv_a, r_r, r_s)
    for ord in eachindex(b.ρ)
        for i in 1:3
            TS.subst!(b.ρ_vec[i], rv_a[i], r_r[i], ord)
            TS.subst!(b.p_vec[i], rv_a[i], r_s[i], ord)
        end
        euclid3D!(b.ρ, b.ρ_vec, b.aux1, b.aux2, ord)
        euclid3D!(b.p, b.p_vec, b.aux1, b.aux2, ord)
    end
    return b.ρ_vec, b.ρ, b.p_vec, b.p
end

maxcorrections(n::Int) = n
maxcorrections(c::LightTimeTolerance) = c.maxiter

delayconverged(::Int, k, Δτ, τ) = false

function delayconverged(c::LightTimeTolerance, k, Δτ, τ)
    k < c.miniter && return false
    # The time expansion can itself have Taylor coefficients in the orbit
    # variables. Compare only the nominal correction, in seconds.
    return abs(cte(cte(Δτ))) <= max(c.atol, eps(cte(cte(τ))))
end

# The range vector points from the station to the asteroid on both legs.
# Increasing the delay moves the asteroid back in time on the down-leg
# (dρ/dτ = -rate), but moves the station back on the up-leg (dρ/dτ = rate).
function correctdelay!(b, τ, t, t0, ρ_vec, ρ, v, delay; uplink = false)
    rate = dot3D(ρ_vec, v) / ρ
    den = uplink ? 1 - rate / clightkms : 1 + rate / clightkms
    Δτ = (τ - ρ / clightkms - delay) / den
    τ -= Δτ
    return τ, t0 - τ, Δτ
end

function correctdelay!(b::LightTimeBuffer{<:AbstractSeries}, τ, t, t0, ρ_vec, ρ, v,
                       delay; uplink = false)
    product, rate, τ_ρ, τ_v, den, numerator, Δt = b.correction
    for ord in eachindex(τ)
        dot3D!(product, ρ_vec, v, b.aux1, ord)
        TS.div!(rate, product, ρ, ord)
        TS.mul!(τ_ρ, c_kms_m1, ρ, ord)
        TS.mul!(τ_v, c_kms_m1, rate, ord)
        if uplink
            TS.subst!(den, 1, τ_v, ord)
        else
            TS.add!(den, 1, τ_v, ord)
        end
        TS.subst!(numerator, τ, τ_ρ, ord)
        TS.subst!(numerator, numerator, delay, ord)
        TS.div!(Δt, numerator, den, ord)
        TS.subst!(τ, τ, Δt, ord)
        TS.subst!(t, t0, τ, ord)
    end
    return τ, t, Δt
end

function downleg!(b, t_r, r_r, e, r_a, xva, xvs, niter)
    ρ_vec, τ, t_b = initialdelay!(b, t_r, r_r, r_a)
    for k in 1:maxcorrections(niter)
        rv_a, r_s = bouncestate!(b, t_b, xva, xvs)
        ρ_vec, ρ, _, p = downleg_geometry!(b, rv_a, r_r, r_s)
        delay = shapiro_delay(e, p, ρ)
        τ, t_b, Δτ = correctdelay!(b, τ, t_b, t_r, ρ_vec, ρ, view(rv_a, 4:6), delay)
        delayconverged(niter, k, Δτ, τ) && break
    end
    rv_a, r_s = bouncestate!(b, t_b, xva, xvs)
    return (; τ, t_b, rv_a, r_s, ρ_vec)
end
