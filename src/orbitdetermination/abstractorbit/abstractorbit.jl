"""
    AbstractOrbit{D, T <: Real, U <: Number}

Supertype for the orbits interface.

Every orbit has:
- a dynamical function of type `D`,
- a vector of variables of type `Vector{Int}`,
- a nongravitational model of type [`MarsdenModel{T}`](@ref),
- a vector of optical astrometry of type `O <: AbstractOpticalVector{T}`,
- a vector of optical tracklets of type `TrackletVector{T}`,
- a backward and a forward integration, both of type `DensePropagation2{T, U}`,
- a vector of optical residuals of type `Vector{OpticalResidual{T, U}}`,
"""
abstract type AbstractOrbit{D, T <: Real, U <: Number} end

# Abbreviations
const AbstractOrbitVector{D, T, U} = AbstractVector{<:AbstractOrbit{D, T, U}} where {D, T, U}

# Numeric types
numtypes(::AbstractOrbit{D, T, U}) where {D, T, U} = T, U

# Dynamical model
dynamicalmodel(x::AbstractOrbit) = x.dynamics

# Degrees of freedom
dof(x::AbstractOrbit) = dof(Val(dynamicalmodel(x)))

# Variables
variables(x::AbstractOrbit) = x.variables
numvars(x::AbstractOrbit) = length(x.variables)

"""
    marsden(orbit)

Return the nongravitational model of an `orbit`.

See also [`MarsdenModel`](@ref) and [`nongravcoeffs`](@ref).
"""
marsden(x::AbstractOrbit) = x.marsden

"""
    nongravcoeffs(orbit)

Return the (A2, A1, A3) nongravitational coefficients [au/day²] of an `orbit`,
i.e. the fitted values of the coefficients fitted in `orbit` and the values
of `marsden(orbit)` for the rest.
"""
function nongravcoeffs(orbit::AbstractOrbit)
    @unpack coeffs = marsden(orbit)
    dof(orbit) ≤ 6 && return coeffs
    q = initialcondition(orbit, constant_term.(orbit()))
    return (q[7], q[8], q[9])
end

# Last fitted value of each nongravitational coefficient in the history of `orbit`
# or, if it has never been fitted, the corresponding entry of `params.marsden_coeffs`
function marsdencoeffs(orbit::AbstractOrbit, params::Parameters)
    @unpack fitted = marsden(orbit)
    coeffs = nongravcoeffs(orbit)
    return ntuple(i -> fitted[i] ? coeffs[i] : params.marsden_coeffs[i], Val(3))
end

# Model of an orbit, fitting `variables`, computed from a previous `orbit`
MarsdenModel(orbit::AbstractOrbit, params::Parameters{T},
             variables::AbstractVector{Int}) where {T <: Real} =
    MarsdenModel{T}(marsdencoeffs(orbit, params), params.marsden_radial,
                    marsden(orbit).fitted .| fittedcoeffs(variables))

# `params` with the nongravitational model of `orbit`
orbitparams(orbit::AbstractOrbit, params::Parameters) = Parameters(params;
    marsden_coeffs = marsden(orbit).coeffs, marsden_radial = marsden(orbit).radial)

# Object designation
designation(x::AbstractOrbit) = designation(last(x.optical))

"""
    epoch(::AbstractOrbit)

Return the reference epoch of an orbit in TDB days since J2000.
"""
epoch(x::AbstractOrbit) = firsttime(x.bwd)

"""
    firsttime(::AbstractOrbit)

Return the earliest time covered by an orbit in TDB days since J2000.
"""
firsttime(x::AbstractOrbit) = min(lasttime(x.bwd), lasttime(x.fwd))

"""
    lasttime(::AbstractOrbit)

Return the latest time covered by an orbit in TDB days since J2000.
"""
lasttime(x::AbstractOrbit) = max(lasttime(x.bwd), lasttime(x.fwd))

# Number of observations
noptical(x::AbstractOrbit) = length(x.optical)
nradar(x::AbstractOrbit) = hasradar(x) ? length(x.radar) : 0
nobs(x::AbstractOrbit) = noptical(x) + nradar(x)
iscomplete(od::ODProblem, orbit::AbstractOrbit) = nobs(od) == nobs(orbit)

function notoutobs(x::AbstractOrbit)
    N = notoutobs(x.ores)
    if hasradar(x)
        N += notoutobs(x.rres)
    end
    return N
end

"""
    minmaxdates(::AbstractOrbit)

Return the dates of the earliest and latest observation of an orbit.
"""
function minmaxdates(x::AbstractOrbit)
    t0, tf = minmaxdates(x.optical)
    if hasradar(x)
        _t0_, _tf_ = minmaxdates(x.radar)
        t0, tf = min(t0, _t0_), max(tf, _tf_)
    end
    return t0, tf
end

# Timespan of the observation window in days
function numberofdays(x::AbstractOrbit)
    t0, tf = minmaxdates(x)
    return (tf - t0).value / daymillisec
end

function meandate(x::AbstractOrbit)
    T, _ = numtypes(x)
    t = Vector{T}(undef, noptical(x))
    w = Vector{T}(undef, noptical(x))
    for (i, (obs, res)) in enumerate(zip(optical(x), x.ores))
        δ = dec(obs)
        # Note: 1 / (Γ[1, 1] cos(δ)² + Γ[2, 2]) = det(W) / (W[2, 2] cos(δ)² + W[1, 1]),
        # with Γ = W⁻¹; observations with a degenerate weight matrix are ignored
        W = weight(res)
        detW = W[1, 1] * W[2, 2] - W[1, 2]^2
        t[i] = datetime2julian(obs) - PE.J2000
        w[i] = detW > 0 ? detW / (W[2, 2] * cos(δ)^2 + W[1, 1]) : zero(T)
    end
    tmean = mean(t, weights(w))
    return julian2datetime(tmean + PE.J2000)
end

"""
    meanepoch(::Union{ODProblem, AbstractOrbit})

Return the weighted mean optical observational epoch
in TDB days since J2000.

See also [`meandate`](@ref).

!!! reference
    See equation (15) of:
    - https://doi.org/10.1007/s10569-024-10225-z
"""
meanepoch(x) = dtutc2days(meandate(x))

# Return the optical astrometry in an orbit
optical(x::AbstractOrbit) = x.optical
radar(x::AbstractOrbit) = hasradar(x) ? x.radar : nothing

# Evaluation in time method
(x::AbstractOrbit)(t = epoch(x)) = t <= epoch(x) ? x.bwd(t) : x.fwd(t)

# Variables fitted via orbit determination
function fittedvariables(Ndof::Int, params::Parameters)
    @unpack marsden_scalings = params
    variables = collect(1:6)
    if Ndof > 6
        variables = vcat(variables, findall(!iszero, marsden_scalings) .+ 6)
    end
    return variables
end

# Initial condition and jet transport perturbation

# Expand a vector `q00` of fitted `variables` into a full state vector of length `Ndof`;
# the entries that are not fitted (i.e. not in `variables`) are the nongravitational
# coefficients `marsden_coeffs`
function initialcondition(q00::AbstractVector, variables::AbstractVector{Int},
                          Ndof::Int, marsden_coeffs::NTuple{3, <:Real})
    @assert !isempty(q00) "Initial condition `q00` must be non empty"
    if length(q00) == Ndof
        return q00
    elseif length(q00) < Ndof
        @assert length(q00) == length(variables) "The length of the initial condition \
            `q00` must match the number of fitted `variables`"
        q0 = [zero(q00[1]) for _ in 1:Ndof]
        q0[variables] .= q00
        for i in 7:Ndof
            i in variables && continue
            q0[i] = marsden_coeffs[i-6] * one(q0[i])
        end
        return q0
    else
        throw(ArgumentError("The number of degrees of freedom `Ndof` cannot be smaller \
            than the length of the initial condition `q00`"))
    end
end

initialcondition(q00::AbstractVector, variables::AbstractVector{Int}, Ndof::Int,
    params::Parameters) = initialcondition(q00, variables, Ndof, params.marsden_coeffs)

# Expand a vector `q` of the variables fitted in `orbit` into a full state vector
initialcondition(orbit::AbstractOrbit, q::AbstractVector) =
    initialcondition(q, variables(orbit), dof(orbit), marsden(orbit).coeffs)

# Full state vector of `orbit` at julian date `jd` [TDB]; outside the observational
# arc, `orbit` is propagated with its own nongravitational model
function initialcondition(orbit::AbstractOrbit, jd::Real, params::Parameters)
    @unpack bwdoffset, fwdoffset = params
    t = jd - PE.J2000
    d0, df = minmaxdates(orbit)
    t0, tf = dtutc2days(d0), dtutc2days(df)
    t0 ≤ t ≤ tf && return initialcondition(orbit, orbit(t))
    q00 = initialcondition(orbit, orbit())
    offset = t > epoch(orbit) ? fwdoffset : -bwdoffset
    nyears = (t - epoch(orbit) + offset) / yr
    prop = propagate(dynamicalmodel(orbit), q00, epoch(orbit) + PE.J2000, nyears,
                     orbitparams(orbit, params))
    return prop(t)
end

# Initial condition, at julian date `jd` [TDB] and with `Ndof` degrees of freedom, of an
# orbit determination that starts from `orbit`: the variables fitted in `orbit` keep
# their values and the other nongravitational coefficients are given by `marsdencoeffs`
function initialcondition(orbit::AbstractOrbit, jd::Real, Ndof::Int, params::Parameters)
    q = initialcondition(orbit, jd, params)
    vars = filter(≤(Ndof), variables(orbit))
    return initialcondition(q[vars], vars, Ndof, marsdencoeffs(orbit, params))
end

"""
    jtperturbation(sigmas, variables, Ndof, order, params)
    jtperturbation(orbit, variables, Ndof, order, params)

Construct jet transport perturbations for the state coordinates in `variables`.
The entries of `sigmas` follow the order of the fitted `variables`.
Missing or NaN entries use `1E-8` for Cartesian coordinates and
`params.marsden_scalings` for nongravitational coefficients.

For an `orbit`, match its fitted uncertainties to the corresponding state
coordinates. Coefficients not fitted in that orbit use the same defaults.
"""
function jtperturbation(sigmas::AbstractVector, variables::AbstractVector{Int},
                        Ndof::Int, order::Int, params::Parameters)
    @unpack marsden_scalings = params
    k = 1
    vars = TaylorSeries.variables(eltype(sigmas), order)
    dq = [zero(vars[1]) for _ in 1:Ndof]
    for i in eachindex(dq)
        !(i in variables) && continue
        scaling = 1 ≤ i ≤ 6 ? 1E-8 : marsden_scalings[i-6]
        if k ≤ length(sigmas) && !isnan(sigmas[k])
            scaling = sigmas[k]
        end
        dq[i] = scaling * vars[k]
        k += 1
    end
    return dq
end

# The uncertainties of `orbit` are rearranged to match `variables`, which may differ
# from the variables fitted in `orbit` (e.g. when adding a nongravitational parameter)
function jtperturbation(orbit::AbstractOrbit, variables::AbstractVector{Int}, Ndof::Int,
                        order::Int, params::Parameters)
    σs = sigmas(orbit)
    σv = fill(convert(eltype(σs), NaN), length(variables))
    for (k, i) in enumerate(variables)
        j = findfirst(==(i), orbit.variables)
        (isnothing(j) || j > length(σs)) && continue
        σv[k] = σs[j]
    end
    return jtperturbation(σv, variables, Ndof, order, params)
end

function jtinitialcondition(od::ODProblem, orbit::AbstractOrbit, jd0::Real,
                            params::Parameters)
    @unpack jtlsorder = params
    Ndof = dof(od)
    q00 = initialcondition(orbit, jd0, Ndof, params)
    variables = fittedvariables(Ndof, params)
    dq = jtperturbation(orbit, variables, Ndof, jtlsorder, params)
    return q00 + dq
end

# Number of outlier / non-outlier residuals
function nout(x::AbstractOrbit)
    y = nout(x.ores)
    if hasradar(x)
        y += nout(x.rres)
    end
    return y
end

function notout(x::AbstractOrbit)
    y = notout(x.ores)
    if hasradar(x)
        y += notout(x.rres)
    end
    return y
end

# Initialize a vector of optical residuals consistent with orbit
function init_optical_residuals(::Type{V}, orbit::AbstractOrbit{D, T, U}) where {D,
                                T <: Real, U <: Number, V <: Number}
    # Initialize vector of optical residuals
    res = Vector{OpticalResidual{T, V}}(undef, noptical(orbit))
    for (i, r) in enumerate(orbit.ores)
        res[i] = OpticalResidual{T, V}(zero(V), zero(V), weight(r), dra(r), ddec(r),
                                       isoutlier(r))
    end
    return res
end

# Initialize a vector of radar residuals consistent with orbit
function init_radar_residuals(::Type{V}, orbit::AbstractOrbit{D, T, U}) where {D,
                              T <: Real, U <: Number, V <: Number}
    # Initialize vector of radar residuals
    res = Vector{RadarResidual{T, V}}(undef, nradar(orbit))
    for i in eachindex(res)
        residual = zero(V)
        @unpack weight, debias, outlier = orbit.rres[i]
        res[i] = RadarResidual{T, V}(residual, weight, debias, outlier)
    end

    return res
end

init_residuals(::Type{U}, od::OpticalODProblem, orbit::AbstractOrbit) where {U <: Number} =
    init_optical_residuals(U, od, orbit)

init_residuals(::Type{U}, od::MixedODProblem, orbit::AbstractOrbit) where {U <: Number} =
    init_optical_residuals(U, od, orbit), init_radar_residuals(U, od, orbit)

# Target functions
function chi2(x::AbstractOrbit{D, T, U}) where {D, T <: Real, U <: Number}
    iszero(x) && return Inf * one(U)
    y = chi2(x.ores)
    if hasradar(x)
        y += chi2(x.rres)
    end
    return y
end

nms(x::AbstractOrbit) = chi2(x) / notoutobs(x)
nrms(x::AbstractOrbit) = sqrt(nms(x))

"""
    opticalrms(orbit::AbstractOrbit)

Return the unweighted RMS per optical coordinate [arcsec], excluding outliers
and radar residuals. Return `NaN` if no optical observations are retained.
"""
function opticalrms(orbit::AbstractOrbit{D, T, U}) where {D, T, U}
    S = zero(U)
    N = 0
    for res in orbit.ores
        isoutlier(res) && continue
        S += ra(res)^2 + dec(res)^2
        N += 2
    end
    return iszero(N) ? NaN * one(S) : sqrt(S / N)
end

"""
    critical_value(::AbstractOrbit)

Return the chi-square critical value corresponding to the normlized mean square
residual of an orbit.
"""
function critical_value(x::AbstractOrbit{D, T, U}) where {D, T <: Real, U <: Number}
    # Unsuccessful orbit
    iszero(x) && return one(T)
    # Chi square distribution with N degrees of freedom
    N = 2 * notout(x)
    χ2 = N * nms(x)
    d = Chisq(N)
    # Evaluate cumulative probability at χ2
    return cdf(d, χ2)
end

"""
    sigmas(::AbstractOrbit)

Return the uncertainties in barycentric cartesian coordinates at the reference epoch.
"""
function sigmas(orbit::AbstractOrbit{D, T, U}) where {D, T, U}
    iszero(orbit) && return Vector{T}(undef, 0)
    v = variances(orbit)
    y = NaN * one(T)
    for (i, x) in enumerate(v)
        v[i] = x < 0 ? y : sqrt(x)
    end
    return v
end

"""
    snr(::AbstractOrbit)

Return the signal-to-noise ratios in barycentric cartesian
coordinates at the reference epoch.
"""
function snr(orbit::AbstractOrbit{D, T, U}) where {D, T, U}
    iszero(orbit) && return Vector{U}(undef, 0)
    q0, ss = orbit(), sigmas(orbit)
    for i in eachindex(q0)
        q0[i] = abs(q0[i]) / ss[i]
    end
    return q0
end

# Update `x` iff `y` is complete and has a lower nrms
function updateorbit(x::AbstractOrbit{D, T, T}, y::AbstractOrbit{D, T, T},
                     optical::AbstractOpticalVector{T}) where {D, T <: Real}
    L1, L2, L = noptical(x), noptical(y), length(optical)
    # Both orbits are complete
    if L1 == L2 == L
        return nrms(x) <= nrms(y) ? x : y
    # Only x is complete
    elseif L1 == L
        return x
    # Only y is complete
    elseif L2 == L
        return y
    # Neither orbit is complete
    else
        return x
    end
end

#=
"""
    jplcompare(des::String, orbit::AbstractOrbit)

Return the absolute difference between `orbit` and JPL's orbit for object
`des` computed in barycentric cartesian coordinates at `epoch(orbit)` in
units of `sigmas(orbit)`.
"""
function jplcompare(des::String, orbit::AbstractOrbit)
    # Load Solar System ephemerides
    loadjpleph()
    # orbit's initial condition
    q1 = cte.(orbit())
    # Time of first (last) observation
    t0, tf = minmaxdates(orbit)
    # Download JPL ephemerides
    bsp = smb_spk("DES = $(des);", t0 - Minute(10), tf + Minute(10))
    # Object ID
    id = parse(Int, bsp[1:end-4])
    # Load JPL ephemerides
    furnsh(bsp)
    # Delete ephemerides file
    rm(bsp)
    # JPL barycentric state vector
    q2 = kmsec2auday(spkgeo(id, julian2etsecs(epoch(orbit) + PE.J2000),
        "J2000", 0)[1])
    # Absolute difference in sigma units
    return @. abs(q1 - q2) / sigmas(orbit)
end
=#

"""
    keplerian(orbit, params [, t])

Return the heliocentric ecliptic keplerian elements of an `orbit`
at time `t` [TDB days since J2000] (default: `epoch(orbit)`).

See also [`cartesian2keplerian`](@ref).

!!! warning
    This function may change the (global) `TaylorSeries` variables.
"""
function keplerian(orbit::AbstractOrbit{D, T, T}, params::Parameters{T},
                   t::T = epoch(orbit)) where {D, T <: Real}
    # Nongravitational model of the orbit
    params = orbitparams(orbit, params)
    # Unpack
    @unpack fwdoffset, bwdoffset, eph_su = params
    # Set jet transport variables
    Npar, Ndof = numvars(orbit), dof(orbit)
    set_od_order(T, 2, Npar)
    # Orbit reference epoch [days since J2000 TDB, julian days TDB]
    t0 = epoch(orbit)
    jd0 = t0 + PE.J2000
    # Jet transport initial condition
    q00 = initialcondition(orbit, jd0, params)
    dq = jtperturbation(ones(T, Npar), variables(orbit), Ndof, 2, params)
    q0 = q00 + dq
    if t != t0
        offset = t > t0 ? fwdoffset : -bwdoffset
        nyears = (t - t0 + offset) / yr
        prop = propagate(dynamicalmodel(orbit), q0, jd0, nyears, params)
        q0 = prop(t)
    end
    q0 = equatorial2ecliptic(q0[1:6] - eph_su(t))
    # Origin
    x0 = zeros(T, Npar)
    # Keplerian orbital elements
    elements = cartesian2keplerian(q0, t + MJD2000; μ = μ_S)
    Γ_kep = project(elements, covariance(orbit))
    kep = KeplerianElements{T, TaylorN{T}}(μ_S, t + MJD2000, :ecliptic, elements, Γ_kep)

    return evaldeltas(kep, x0)
end

"""
    keplerian(Val(:earth), params [, t])

Return the heliocentric ecliptic keplerian elements of the Earth
at time `t` [TDB days since J2000] (default: `0.0`).

See also [`cartesian2keplerian`](@ref).
"""
function keplerian(::Val{:earth}, params::Parameters{T}, t::T = 0.0) where {T <: Real}
    # Unpack
    @unpack eph_ea, eph_su = params
    # Keplerian orbital elements
    q0 = equatorial2ecliptic(eph_ea(t) - eph_su(t))
    elements = cartesian2keplerian(q0, t + MJD2000; μ = μ_S)
    Γ_kep = SMatrix{6, 6, T}(fill(NaN, 6, 6))
    kep = KeplerianElements{T, T}(μ_S, t + MJD2000, :ecliptic, elements, Γ_kep)
    return kep
end

"""
    equinoctial(orbit, params [, t])

Return the heliocentric ecliptic equinoctial elements of an `orbit`
at time `t` [TDB days since J2000] (default: `epoch(orbit)`).

See also [`cartesian2equinoctial`](@ref).

!!! warning
    This function may change the (global) `TaylorSeries` variables.
"""
function equinoctial(orbit::AbstractOrbit{D, T, T}, params::Parameters{T},
                     t::T = epoch(orbit)) where {D, T <: Real}
    # Nongravitational model of the orbit
    params = orbitparams(orbit, params)
    # Unpack
    @unpack fwdoffset, bwdoffset, eph_su = params
    # Set jet transport variables
    Npar, Ndof = numvars(orbit), dof(orbit)
    set_od_order(T, 2, Npar)
    # Orbit reference epoch [days since J2000 TDB, julian days TDB]
    t0 = epoch(orbit)
    jd0 = t0 + PE.J2000
    # Jet transport initial condition
    q00 = initialcondition(orbit, jd0, params)
    dq = jtperturbation(ones(T, Npar), variables(orbit), Ndof, 2, params)
    q0 = q00 + dq
    if t != t0
        offset = t > t0 ? fwdoffset : -bwdoffset
        nyears = (t - t0 + offset) / yr
        prop = propagate(dynamicalmodel(orbit), q0, jd0, nyears, params)
        q0 = prop(t)
    end
    q0 = equatorial2ecliptic(q0[1:6] - params.eph_su(t))
    # Origin
    x0 = zeros(T, Npar)
    # Equinoctial orbital elements
    elements = cartesian2equinoctial(q0; μ = μ_S)
    Γ_eqn = project(elements, covariance(orbit))
    eqn = EquinoctialElements{T, TaylorN{T}}(μ_S, t + MJD2000, :ecliptic, elements, Γ_eqn)

    return evaldeltas(eqn, x0)
end

"""
    attributable(orbit, params [, t])

Return the geocentric equatorial attributable elements of an `orbit`
at time `t` [TDB days since J2000] (default: `epoch(orbit)`).

See also [`cartesian2attributable`](@ref).

!!! warning
    This function may change the (global) `TaylorSeries` variables.
"""
function attributable(orbit::AbstractOrbit{D, T, T}, params::Parameters{T},
                      t::T = epoch(orbit)) where {D, T <: Real}
    # Nongravitational model of the orbit
    params = orbitparams(orbit, params)
    # Unpack
    @unpack fwdoffset, bwdoffset, eph_ea = params
    # Set jet transport variables
    Npar, Ndof = numvars(orbit), dof(orbit)
    set_od_order(T, 2, Npar)
    # Orbit reference epoch [days since J2000 TDB, julian days TDB]
    t0 = epoch(orbit)
    jd0 = t0 + PE.J2000
    # Jet transport initial condition
    q00 = initialcondition(orbit, jd0, params)
    dq = jtperturbation(ones(T, Npar), variables(orbit), Ndof, 2, params)
    q0 = q00 + dq
    if t != t0
        offset = t > t0 ? fwdoffset : -bwdoffset
        nyears = (t - t0 + offset) / yr
        prop = propagate(dynamicalmodel(orbit), q0, jd0, nyears, params)
        q0 = prop(t)
    end
    q0 = q0[1:6] - eph_ea(t)
    # Origin
    x0 = zeros(T, Npar)
    # Attributable elements
    elements = cartesian2attributable(q0)
    Γ_attr = project(elements, covariance(orbit))
    attr = AttributableElements{T, TaylorN{T}}(μ_E, t + MJD2000, :equatorial,
        elements, Γ_attr)

    return evaldeltas(attr, x0)
end

"""
    uncertaintyparameter(orbit, params)

Return the Minor Planet Center uncertainty parameter of an `orbit`.

!!! warning
    This function may change the (global) `TaylorSeries` variables.

!!! reference
    See:
    - https://www.minorplanetcenter.net/iau/info/UValue.html
"""
function uncertaintyparameter(orbit::AbstractOrbit{D, T, T},
                              params::Parameters{T}) where {D, T <: Real}
    # Set jet transport variables
    Npar = numvars(orbit)
    set_od_order(T, 2, Npar)
    # Reference epoch [MJD TDB]
    t = epoch(orbit)
    mjd0 = t + MJD2000
    # Jet transport initial condition
    q0 = orbit(t) + TaylorSeries.variables(T, 2)
    q0 = equatorial2ecliptic(q0[1:6] - params.eph_su(t))
    # Origin
    x0 = zeros(T, Npar)
    # Keplerian orbital elements
    elements = cartesian2keplerian(q0, mjd0; μ = μ_S)
    Γ_kep = project(elements, covariance(orbit))
    kep = KeplerianElements{T, TaylorN{T}}(μ_S, mjd0, :ecliptic, elements, Γ_kep)
    iselliptic(kep) || throw(ArgumentError("Uncertainty parameter requires an elliptic orbit"))
    # Semimajor axis [au], eccentricity and time of perihelion passage [MJD TDB]
    a = semimajoraxis(kep)
    e = eccentricity(kep)
    tp::TaylorN{T} = timeperipass(kep)
    # Gauss gravitational constant [deg]
    k_0 = 180 * k_gauss / π
    # Orbital period [days]
    P = 2π * sqrt(a^3 / μ_S)
    # Projected covariance matrix
    t_car2kep = TS.jacobian([tp, P], x0)
    Γ_kep = t_car2kep * covariance(orbit) * t_car2kep'
    # Uncertainties
    dtp, dP = sqrt.(diag(Γ_kep))
    # Convert orbital period to years
    P = P / yr
    # In-orbit longitude runoff [arcsec / decade]
    runoff = (dtp * e(x0) + 10 * dP / P(x0)) * (k_0 / P(x0)) * 3_600 * 3
    # Uncertainty parameter
    C = log(648_000) / 9
    U = floor(Int, log(runoff) / C) + 1

    return clamp(U, 0, 9)
end

"""
    absolutemagnitude(orbit, params)

Return the absolute magnitude of an orbit, as well as its standard error,
following the Bowell et al. (1989) H-G photometric model for asteroids.
Return `(NaN, NaN)` if no usable magnitudes are available.
For a list of parameters, see the `Physical properties` section of
[`Parameters`](@ref).

!!! reference
    See:
    - https://ui.adsabs.harvard.edu/abs/1989aste.conf..524B/abstract
"""
absolutemagnitude(orbit::AbstractOrbit, params::Parameters) =
    absolutemagnitude(orbit, orbit.optical, params)

function absolutemagnitude(orbit, optical::AbstractOpticalVector, params::Parameters)
    # Unpack
    @unpack eph_su, eph_ea, slope = params
    # Convert observed magnitudes to V band
    Vs = @. mag(optical) + vconversion(optical)
    # Observation times [DateTime UTC, days since J2000 TDB, Julian days UTC]
    ds = date.(optical)
    ts = dtutc2days.(ds)
    jds = datetime2julian.(ds)
    # Observing stations
    obs = observatory.(optical)
    # (B)ody, (S)un and (O)bserver positions [au]
    p_B = [orbit(t)[1:3] for t in ts]
    p_S = [eph_su(t)[1:3] for t in ts]
    p_O = [eph_ea(t)[1:3] + kmsec2auday(obsposvelECI(o, j))[1:3]
           for (t, o, j) in zip(ts, obs, jds)]
    # Distances between (B)ody, (S)un and (O)bserver [au]
    d_BS = @. norm(p_B - p_S)
    d_BO = @. norm(p_B - p_O)
    d_OS = @. norm(p_O - p_S)
    # Absolute magnitudes
    Hs = @. absolutemagnitude(Vs, d_BS, d_BO, d_OS; slope)
    # Eliminate NaNs
    mask = @. isnan(Hs)
    deleteat!(Vs, mask)
    deleteat!(Hs, mask)
    isempty(Hs) && return (NaN, NaN)
    # Mean and standard error
    H = mean(Hs)
    dH = nrms(Hs .- H)
    return H, dH
end

"""
    diameter(H, p)

Return the diameter [m] of an object with absolute magnitude `H`
and albedo `p`.

!!! reference
    - https://doi.org/10.1006/icar.2002.6910
"""
diameter(H::Real, p::Real) = 1.329E6 * 10^(-0.2H) / sqrt(p)

"""
    diameter(orbit, params)

Return the diameter [m] of an object given its `orbit`.
For a list of parameters, see the `Physical properties`
section of [`Parameters`](@ref).

!!! reference
    - https://doi.org/10.1006/icar.2002.6910
"""
diameter(orbit::AbstractOrbit, params::Parameters) =
    diameter(absolutemagnitude(orbit, params)[1], params.albedo)

"""
    mass(ρ, D)

Return the mass [kg] of an object with density `ρ` [kg/m³] and
diameter `D` [m], assuming a homogeneous spherical object.

!!! reference
    - https://doi.org/10.1006/icar.2002.6910
"""
mass(ρ::Real, D::Real) = (π/6) * ρ * D^3

"""
    mass(orbit, params [, ρ [, p]])

Return the mass [kg] of an object, given its `orbit`.
For a list of parameters, see the `Physical properties`
section of [`Parameters`](@ref).

!!! reference
    - https://doi.org/10.1006/icar.2002.6910
"""
mass(orbit::AbstractOrbit, params::Parameters) =
    mass(params.density, diameter(orbit, params))

"""
    earthmoid(orbit, params [, t])

Return the Minimum Orbit Intersection Distance (MOID) [au] between `orbit`
and the Earth at time t [TDB days since J2000] (default: `epoch(orbit)`).

!!! reference
    This function uses the algorithm by Wiśniowski & Rickman (2013) as
    implemented in AstroMOID.jl. For a description of the method see:
    - https://ui.adsabs.harvard.edu/abs/2013AcA....63..293W
"""
function earthmoid(orbit::AbstractOrbit, params::Parameters, t::Real = epoch(orbit))
    # Asteroid's keplerian elements
    kepA = keplerian(orbit, params, t)
    isparabolic(kepA) && throw(ArgumentError("MOID calculation requires a finite semimajor axis"))
    # Earth's keplerian elements
    kepB = keplerian(Val(:earth), params, t)
    # MOID [au]
    return wisric_moid(
        semimajoraxis(kepA), eccentricity(kepA), deg2rad(argperi(kepA)),
        deg2rad(longascnode(kepA)), deg2rad(inclination(kepA)),
        semimajoraxis(kepB), eccentricity(kepB), deg2rad(argperi(kepB)),
        deg2rad(longascnode(kepB)), deg2rad(inclination(kepB)),
    )
end

"""
    print_mpec_residuals([io::IO], orbit)

Print to `io` the optical residuals of an `orbit` in the MPEC format.
"""
print_mpec_residuals(x::AbstractOrbit) = print_mpec_residuals(x.optical, x.ores)
print_mpec_residuals(io::IO, x::AbstractOrbit) = print_mpec_residuals(io, x.optical, x.ores)

"""
    print_mpec_elements([io::IO], orbit, params [, t])

Print to `io` the keplerian elements of an `orbit` at time `t`
[TDB days since J2000] in the MPEC format.
"""
print_mpec_elements(orbit::AbstractOrbit, params::Parameters, t::Real = epoch(orbit)) =
    print_mpec_elements(stdout, orbit, params, t)

function print_mpec_elements(io::IO, orbit::AbstractOrbit, params::Parameters,
                             t::Real = epoch(orbit))
    jdt = t + PE.J2000 + ttmtdb(t) / daysec
    dt = julian2datetime(jdt)
    fd = day(dt) + Dates.value(dt - DateTime(Date(dt))) / (daysec * 1000)
    kep = keplerian(orbit, params, t)
    if isparabolic(kep)
        # A parabola has no orbital period or mean anomaly.
        write(io, "Orbital elements:\n", string(designation(orbit)), "\n",
            @sprintf("Epoch %s %.8f TT = JDT %.8f\n", Dates.format(dt, "yyyy U"), fd, jdt),
            @sprintf("T %.8f MJD TDB     Peri. %11.5f\n", timeperipass(kep), argperi(kep)),
            @sprintf("q %12.7f            Node  %11.5f\n", pericenter(kep), longascnode(kep)),
            @sprintf("e %12.7f            Incl. %11.5f\n", eccentricity(kep), inclination(kep)))
        return nothing
    end
    G = params.slope
    H = absolutemagnitude(orbit, params)[1]
    U = uncertaintyparameter(orbit, params)
    n = meanmotion(kep)
    M = meananomaly(kep)
    e = eccentricity(kep)
    a = semimajoraxis(kep)
    i = inclination(kep)
    ω = argperi(kep)
    Ω = longascnode(kep)
    P = (2π / yr) * sqrt(a^3 / μ_S)
    R = Rx(deg2rad(ϵ0_deg))'
    P_vec = R * [
        cosd(ω)*cosd(Ω) - sind(ω)*sind(Ω)*cosd(i),
        cosd(ω)*sind(Ω) + sind(ω)*cosd(Ω)*cosd(i),
        sind(ω)*sind(i)
    ]
    Q_vec = R * [
        -sind(ω)*cosd(Ω) - cosd(ω)*sind(Ω)*cosd(i),
        -sind(ω)*sind(Ω) + cosd(ω)*cosd(Ω)*cosd(i) ,
        cosd(ω)*sind(i)
    ]
    write(
        io,
        "Orbital elements:\n",
        @sprintf("%-56sEarth MOID = %.4f AU\n", designation(orbit), earthmoid(orbit, params, t)),
        @sprintf("Epoch %s %.8f TT = JDT %.8f%3sNEOs.jl\n", Dates.format(dt, "yyyy U"), fd, jdt, ""),
        @sprintf("M%10.5f%14s(2000.0)%12sP%15sQ\n", M, "", "", ""),
        @sprintf("n%13.8f%5sPeri.%11.5f%5s%+11.8f%5s%+11.8f\n", n, "", ω, "", P_vec[1], "", Q_vec[1]),
        @sprintf("a%12.7f%6sNode %11.5f%5s%+11.8f%5s%+11.8f\n", a, "", Ω, "", P_vec[2], "", Q_vec[2]),
        @sprintf("e%12.7f%6sIncl.%11.5f%5s%+11.8f%5s%+11.8f\n", e, "", i, "", P_vec[3], "", Q_vec[3]),
        @sprintf("P%7.2f%11sH%8.2f%10sG%7.2f%11sU%4d\n", P, "", H, "", G, "", U),
    )
    return nothing
end

"""
    print_mpec_ephemeris([io::IO], orbit, params [, ts])

Print to `io` the geocentric ephemeris of an `orbit` at `ts`,
a vector of time periods relative to the orbit's epoch
(default: `-Day(7):Day(1):Day(7)`), in the MPEC format.
"""
print_mpec_ephemeris(orbit::AbstractOrbit, params::Parameters) =
    print_mpec_ephemeris(stdout, orbit, params)

function print_mpec_ephemeris(io::IO, orbit::AbstractOrbit, params::Parameters,
                              ts::AbstractVector{T} = -Day(7):Day(1):Day(7)) where {T <: Period}
    @unpack eph_su, eph_ea, slope = params
    desig = designation(orbit)
    kep = keplerian(orbit, params)
    a = semimajoraxis(kep)
    e = eccentricity(kep)
    i = inclination(kep)
    q = pericenter(kep)
    H = absolutemagnitude(orbit, params)[1]
    d0 = DateTime(Date(days2dtutc(epoch(orbit))))
    lines = Vector{String}(undef, length(ts))
    for i in eachindex(lines)
        d = d0 + ts[i]
        t = dtutc2days(d)
        p_S = eph_su(t)[1:3]
        p_O = eph_ea(t)[1:3]
        p_B = ecliptic2equatorial(kep(t + MJD2000))[1:3] + p_S
        p_BS = p_B - p_S
        p_BO = p_B - p_O
        p_OS = p_O - p_S
        d_BS = norm(p_BS)
        d_BO = norm(p_BO)
        d_OS = norm(p_OS)
        hms = rad2hms(mod2pi(atan(p_BO[2], p_BO[1])))
        dms = rad2dms(asin(p_BO[3] / d_BO))
        elong = elongation_angle(d_BS, d_BO, d_OS)
        phase = phase_angle(d_BS, d_BO, d_OS)
        V = apparentmagnitude(H, d_BS, d_BO, d_OS; slope)
        lines[i] = @sprintf(
            "%-14s%02d %02d %04.1f %s%02d %02d %02d%3s%6.4f%8.4f%8.1f%8.1f%8.1f\n",
            Dates.format(d, "yyyy mm dd"), hms[1], hms[2], hms[3],
            dms[1] ≥ 0 ? "+" : "-", abs(dms[1]), dms[2], dms[3], "",
            d_BO, d_BS, rad2deg(elong), rad2deg(phase), V
        )
    end
    header = isparabolic(kep) ?
        @sprintf("%-25sq,e,i = %.4f, %.2f, %d    T = %.5f MJD TDB\n", desig, q, e, i, timeperipass(kep)) :
        @sprintf("%-25sa,e,i = %.2f, %.2f, %d%19sq = %.4f\n", desig, a, e, i, "", q)
    write(
        io,
        "Ephemeris:\n", header,
        "Date    TT    R. A. (2000) Decl.     Delta      r    Elong.  Phase     V\n",
        join(lines)
    )
    return nothing
end

"""
    print_mpec([io::IO], orbit, params [, ts])

Print to `io` the Minor Planet Electronic Circular (MPEC) corresponding
to `orbit` with geocentric ephemeris at `ts`, a vector of time periods
relative to the orbit's epoch (default: `-Day(7):Day(1):Day(7)`).
"""
print_mpec(orbit::AbstractOrbit, params::Parameters, ts::AbstractVector{T} =
    -Day(7):Day(1):Day(7)) where {T <: Period} = print_mpec(stdout, orbit, params, ts)

# TO DO: Print observations in 80-column format at the top of the MPEC
function print_mpec(io::IO, orbit::AbstractOrbit, params::Parameters,
                    ts::AbstractVector{T} = -Day(7):Day(1):Day(7)) where {T <: Period}
    x = IOBuffer()
    print_mpec_elements(x, orbit, params)
    print(x, '\n')
    print_mpec_residuals(x, orbit)
    print(x, '\n')
    print_mpec_ephemeris(x, orbit, params, ts)
    print(io, String(take!(x)))
    return nothing
end

function summary(orbit::AbstractOrbit)
    O = nameof(typeof(orbit))
    T, U = numtypes(orbit)
    D = dynamicalmodel(orbit)
    Nobs, Nout = nobs(orbit), nout(orbit)
    Ndays = @sprintf("%.8f", numberofdays(orbit))
    t0 = epoch(orbit) + PE.J2000
    d0 = julian2datetime(t0)
    Q = nrms(orbit)
    q0, σ0 = orbit(), sigmas(orbit)
    sq0 = [rpad(@sprintf("%+.12E", q0[i]), 25) for i in eachindex(q0)]
    sσ0 = [rpad(@sprintf("%+.12E", σ0[i]), 25) for i in eachindex(σ0)]
    names = ["x", "y", "z", "vx", "vy", "vz", "A2", "A1", "A3"]
    units = ["au", "au", "au", "au/day", "au/day", "au/day", "au/day²",
             "au/day²", "au/day²"]
    s1 = string(
        "$O{$T, $U}\n",
        repeat('-', 69), "\n",
        "Dynamical model: $D\n",
        "Astrometry: $Nobs observations ($Nout outliers) spanning $Ndays days\n",
        "Epoch: $t0 JDTDB ($d0 TDB)\n",
        "Optical RMS: $(opticalrms(orbit)) arcsec\n",
        "NRMS: $Q\n",
        repeat('-', 69), "\n",
        "Variable    Nominal value            Uncertainty              Units\n",
    )
    s2 = Vector{String}(undef, numvars(orbit))
    for (i, k) in enumerate(variables(orbit))
        s2[i] = string(rpad(names[k], 12), sq0[i], sσ0[i], units[k], "\n")
    end
    return string(s1, join(s2))
end
