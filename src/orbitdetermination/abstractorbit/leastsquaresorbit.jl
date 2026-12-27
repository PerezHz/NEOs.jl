"""
    AbstractLeastSquaresOrbit{D, T, U} <: AbstractOrbit{D, T, U}

Supertype for the least squares orbits interface.

Every least squares orbit has:
- a dynamical function of type `D`,
- a vector of variables of type `Vector{Int}`,
- a nongravitational model of type [`MarsdenModel{T}`](@ref),
- a vector of optical astrometry of type `O <: AbstractOpticalVector{T}`,
- a vector of optical tracklets of type `TrackletVector{T}`,
- a vector of radar astrometry of type `R <: Union{Nothing, AbstractRadarVector{T}}`,
- a copy of the optical astrometry weighting scheme used in the fit, of type
    `CustomWeights{T}`,
- a backward and a forward integration, both of type `DensePropagation2{T, U}`,
- a vector of optical residuals of type `Vector{OpticalResidual{T, U}}`,
- a vector of radar residuals of type
    `RR <: Union{Nothing, Vector{RadarResidual{T, U}}}`,
- a least squares fit of type `LeastSquaresFit{T}`,
- a history of initial conditions of type `Matrix{T}`,
- a history of the target function of type `Vector{T}`.
"""
abstract type AbstractLeastSquaresOrbit{D, T, U} <: AbstractOrbit{D, T, U} end

# AbstractOrbit interface
hasradar(x::AbstractLeastSquaresOrbit) = !isnothing(x.radar)

covariance(x::AbstractLeastSquaresOrbit) = x.fit.Γ

# Covariance matrices [arcsec²] of the optical astrometry used in the fit
covariances(x::AbstractLeastSquaresOrbit) = covariances(x.weights)

variances(x::AbstractLeastSquaresOrbit) = diag(covariance(x))

# Initialize a vector of optical residuals consistent with od and orbit
function init_optical_residuals(::Type{U}, od::ODProblem,
                                orbit::AbstractLeastSquaresOrbit) where {U <: Number}
    # Scalar type
    T = scalartype(od)
    # Optical astrometry
    optical1, optical2 = optical(od), optical(orbit)
    # Covariance matrices, debiasing factors and outliers
    Γs, bias, outs = covariances(od), debias(od), outliers(od)
    # Initialize vector of optical residuals
    res = Vector{OpticalResidual{T, U}}(undef, length(optical1))
    for i in eachindex(optical1)
        j = findfirst(==(optical1[i]), optical2)
        outlier = isnothing(j) ? outs[i] : isoutlier(orbit.ores[j])
        res[i] = OpticalResidual{T, U}(zero(U), zero(U), weightmatrix(Γs[i]),
                                       bias[i]..., outlier)
    end
    return res
end

function init_radar_residuals(::Type{U}, od::MixedODProblem,
                              orbit::AbstractLeastSquaresOrbit) where {U <: Number}
    # Orbit does not have radar observations
    !hasradar(orbit) && return init_radar_residuals(U, od)
    # Scalar type
    T = scalartype(od)
    # Radar astrometry
    radar1, radar2 = radar(od), radar(orbit)
    # Initialize vector of radar residuals
    res = Vector{RadarResidual{T, U}}(undef, length(radar1))
    for i in eachindex(radar1)
        residual = zero(U)
        weight = 1 / rms(radar1[i])^2
        bias = debias(radar1[i])
        j = findfirst(==(radar1[i]), radar2)
        outlier = isnothing(j) ? false : isoutlier(orbit.rres[j])
        res[i] = RadarResidual{T, U}(residual, weight, bias, outlier)
    end

    return res
end

"""
    LeastSquaresOrbit{D, T, U,
                      O <: AbstractOpticalVector{T},
                      R <: Union{Nothing, AbstractRadarVector{T}},
                      RR <: Union{Nothing, Vector{RadarResidual{T, U}}}
                      } <: AbstractLeastSquaresOrbit{D, T, U}

An asteroid least squares orbit.

# Fields

- `dynamics::D`: dynamical model.
- `variables::Vector{Int}`: vector of variables.
- `marsden::MarsdenModel{T}`: nongravitational model.
- `optical::O`: vector of optical astrometry.
- `tracklets::TrackletVector{T}`: vector of optical tracklets.
- `radar::R`: vector of radar astrometry.
- `weights::CustomWeights{T}`: copy of the optical astrometry weighting scheme
    used in the fit (one covariance matrix per element of `optical`).
- `bwd/fwd::DensePropagation2{T, U}`: backward (forward) integration.
- `ores::Vector{OpticalResidual{T, U}}`: vector of optical residuals.
- `rres::RR`: vector of radar residuals.
- `fit::LeastSquaresFit{T}`: least squares fit.
- `qs::Matrix{T}`: history of initial conditions.
- `Qs::Vector{T}`: history of the target function.
"""
@auto_hash_equals struct LeastSquaresOrbit{D, T, U,
                                           O <: AbstractOpticalVector{T},
                                           R <: Union{Nothing, AbstractRadarVector{T}},
                                           RR <: Union{Nothing, Vector{RadarResidual{T, U}}}
                                           } <: AbstractLeastSquaresOrbit{D, T, U}
    dynamics::D
    variables::Vector{Int}
    marsden::MarsdenModel{T}
    optical::O
    tracklets::TrackletVector{T}
    radar::R
    weights::CustomWeights{T}
    bwd::DensePropagation2{T, U}
    fwd::DensePropagation2{T, U}
    ores::Vector{OpticalResidual{T, U}}
    rres::RR
    fit::LeastSquaresFit{T}
    qs::Matrix{T}
    Qs::Vector{T}
    # Inner constructor
    function LeastSquaresOrbit{D, T, U, O, R, RR}(
            dynamics::D, variables::Vector{Int}, marsden::MarsdenModel{T}, optical::O,
            tracklets::TrackletVector{T}, radar::R, weights::CustomWeights{T},
            bwd::DensePropagation2{T, U},
            fwd::DensePropagation2{T, U}, ores::Vector{OpticalResidual{T, U}}, rres::RR,
            fit::LeastSquaresFit{T}, qs::Matrix{T}, Qs::Vector{T}
        ) where {
            D, T <: Real, U <: Number, O <: AbstractOpticalVector{T},
            R <: Union{Nothing, AbstractRadarVector{T}},
            RR <: Union{Nothing, Vector{RadarResidual{T, U}}}
        }
        @assert firsttime(bwd) == firsttime(fwd) "Backward and forward integration initial \
            times must match"
        @assert length(optical) == length(ores) "Number of observations must \
            match number of residuals"
        @assert length(optical) == nobs(weights) "Number of observations must \
            match number of covariance matrices"
        cols = length(variables) < size(bwd.p, 2) ? variables : axes(bwd.p, 2)
        _bwd_ = TaylorSolution(bwd.t, collect(view(bwd.p, :, cols)))
        _fwd_ = TaylorSolution(fwd.t, collect(view(fwd.p, :, cols)))
        return new{D, T, U, O, R, RR}(dynamics, variables, marsden, optical, tracklets,
                                      radar, weights, _bwd_, _fwd_, ores, rres, fit, qs, Qs)
    end
end

# Abbreviations
const OpticalLeastSquaresOrbit{D, T, U, O} = LeastSquaresOrbit{D, T, U, O, Nothing, Nothing}
const MixedLeastSquaresOrbit{D, T, U, O, R} = LeastSquaresOrbit{D, T, U, O, R, Vector{RadarResidual{T, U}}}

# Outer constructor
function LeastSquaresOrbit(
        dynamics::D, variables::Vector{Int}, marsden::MarsdenModel{T}, optical::O,
        tracklets::TrackletVector{T}, radar::R, weights::CustomWeights{T},
        bwd::DensePropagation2{T, U},
        fwd::DensePropagation2{T, U}, ores::Vector{OpticalResidual{T, U}}, rres::RR,
        fit::LeastSquaresFit{T}, qs::Matrix{T}, Qs::Vector{T}
    ) where {
        D, T <: Real, U <: Number, O <: AbstractOpticalVector{T},
        R <: Union{Nothing, AbstractRadarVector{T}},
        RR <: Union{Nothing, Vector{RadarResidual{T, U}}}
    }
    return LeastSquaresOrbit{D, T, U, O, R, RR}(dynamics, variables, marsden, optical,
                                                tracklets, radar, weights, bwd, fwd, ores,
                                                rres, fit, qs, Qs)
end

function LeastSquaresOrbit(od::OpticalODProblem{D, T, O}, q00::Vector{T}, jd0::T,
                           params::Parameters{T}) where {D, T <: Real, O}
    # Unpack
    @unpack dynamics, optical, tracklets, radar = od
    # Number of degrees of freedom
    Ndof = dof(od)
    # Set jet transport variables
    Npar = numvars(Val(dynamics), params)
    set_od_order(T, 2, Npar)
    # Jet transport initial condition
    variables = fittedvariables(Ndof, params)
    q00 = initialcondition(q00, variables, Ndof, params)
    dq = jtperturbation(fill(1E-8, 6), variables, Ndof, 2, params)
    q0 = q00 + dq
    # Nongravitational model (non-fitted coefficients as propagated)
    coeffs = Ndof > 6 ? (q00[7], q00[8], q00[9]) : params.marsden_coeffs
    marsden = MarsdenModel{T}(coeffs, params.marsden_radial, fittedcoeffs(variables))
    # Propagation and residuals
    bwd, fwd, res = propres(od, q0, jd0, params)
    # Least squares fit
    x0 = zeros(T, Npar)
    Q = nms(res)
    C = (notoutobs(res) / 2) * TS.hessian(Q, x0)
    Γ = project(q0[variables], x0, inv(C))
    fit = LeastSquaresFit{T}(true, x0, Γ, Newton{T})
    # History of initial conditions and target function
    qs = reshape(q00[variables], Npar, 1)
    Qs = [nrms(res, fit)]

    return evalfit(LeastSquaresOrbit(
        dynamics, variables, marsden, optical, tracklets, nothing,
        CustomWeights(od.weights), bwd, fwd, res, nothing, fit, qs, Qs
    ))
end

function LeastSquaresOrbit(od::MixedODProblem{D, T, O, R}, q00::Vector{T}, jd0::T,
                           params::Parameters{T}) where {D, T <: Real, O, R}
    # Unpack
    @unpack dynamics, optical, tracklets, radar = od
    # Number of degrees of freedom
    Ndof = dof(od)
    # Set jet transport variables
    Npar = numvars(Val(dynamics), params)
    set_od_order(T, 2, Npar)
    # Jet transport initial condition
    variables = fittedvariables(Ndof, params)
    q00 = initialcondition(q00, variables, Ndof, params)
    dq = jtperturbation(fill(1E-8, 6), variables, Ndof, 2, params)
    q0 = q00 + dq
    # Nongravitational model (non-fitted coefficients as propagated)
    coeffs = Ndof > 6 ? (q00[7], q00[8], q00[9]) : params.marsden_coeffs
    marsden = MarsdenModel{T}(coeffs, params.marsden_radial, fittedcoeffs(variables))
    # Propagation and residuals
    bwd, fwd, res = propres(od, q0, jd0, params)
    # Least squares fit
    x0 = zeros(T, Npar)
    Q = nms(res)
    C = (notoutobs(res) / 2) * TS.hessian(Q, x0)
    Γ = project(q0[variables], x0, inv(C))
    fit = LeastSquaresFit{T}(true, x0, Γ, Newton{T})
    # History of initial conditions and target function
    qs = reshape(q00[variables], Npar, 1)
    Qs = [nrms(res, fit)]

    return evalfit(LeastSquaresOrbit(
        dynamics, variables, marsden, optical, tracklets, radar,
        CustomWeights(od.weights), bwd, fwd, res[1], res[2], fit, qs, Qs
    ))
end

# Print method for LeastSquaresOrbit
show(io::IO, x::LeastSquaresOrbit) = print(io, "Least squares orbit with ", nobs(x),
                                           " residuals")

# Definition of zero LeastSquaresOrbit
function zero(::Type{LeastSquaresOrbit{D, T, U, O, R, RR}}) where {D, T, U, O, R, RR}
    dynamics = D.instance
    variables = Vector{Int}(undef, 0)
    marsden = zero(MarsdenModel{T})
    optical = O()
    tracklets = TrackletVector{T}()
    radar = R == Nothing ? nothing : R()
    weights = CustomWeights(Vector{SMatrix{2, 2, T, 4}}(undef, 0))
    bwd = zero(DensePropagation2{T, U})
    fwd = zero(DensePropagation2{T, U})
    ores = Vector{OpticalResidual{T, U}}(undef, 0)
    rres = RR == Nothing ? nothing : RR()
    fit = zero(LeastSquaresFit{T})
    qs = Matrix{T}(undef, 0, 0)
    Qs = Vector{T}(undef, 0)
    return LeastSquaresOrbit(dynamics, variables, marsden, optical, tracklets, radar,
                             weights, bwd, fwd, ores, rres, fit, qs, Qs)
end

iszero(x::LeastSquaresOrbit) = x == zero(typeof(x))

# Like JTLS, use a vector for the result even when the observations are a
# view. A view cannot be constructed without its parent array.
function zerolsorbit(od::OpticalODProblem{D, T}) where {D, T}
    return zero(OpticalLeastSquaresOrbit{D, T, T, Vector{opticaltype(od)}})
end

# Evaluate integrations and residuals in fit deltas
function evalfit(orbit::OpticalLeastSquaresOrbit{D, T, TaylorN{T}, O}) where {D, T, O}
    # Fit δs
    δs = orbit.fit.x
    # Evaluate integrations
    new_bwd_p = evaluate.(orbit.bwd.p, Ref(δs))
    new_bwd = TaylorSolution(orbit.bwd.t, new_bwd_p)
    new_fwd_p = evaluate.(orbit.fwd.p, Ref(δs))
    new_fwd = TaylorSolution(orbit.fwd.t, new_fwd_p)
    # Evaluate residuals
    new_ores = orbit.ores(δs)

    return LeastSquaresOrbit(
        orbit.dynamics, orbit.variables, orbit.marsden, orbit.optical, orbit.tracklets,
        orbit.radar, orbit.weights, new_bwd, new_fwd, new_ores, orbit.rres,
        orbit.fit, orbit.qs, orbit.Qs
    )
end

function evalfit(orbit::MixedLeastSquaresOrbit{D, T, TaylorN{T}, O, R}) where {D, T, O, R}
    # Fit δs
    δs = orbit.fit.x
    # Evaluate integrations
    new_bwd_p = evaluate.(orbit.bwd.p, Ref(δs))
    new_bwd = TaylorSolution(orbit.bwd.t, new_bwd_p)
    new_fwd_p = evaluate.(orbit.fwd.p, Ref(δs))
    new_fwd = TaylorSolution(orbit.fwd.t, new_fwd_p)
    # Evaluate residuals
    new_ores = orbit.ores(δs)
    new_rres = orbit.rres(δs)

    return LeastSquaresOrbit(
        orbit.dynamics, orbit.variables, orbit.marsden, orbit.optical, orbit.tracklets,
        orbit.radar, orbit.weights, new_bwd, new_fwd, new_ores, new_rres,
        orbit.fit, orbit.qs, orbit.Qs
    )
end

"""
    shiftepoch(orbit, jdnew, params; beyondarc = false)

Shift the reference epoch of an `orbit` to `jdnew` [julian date TDB]. For a
list of parameters see the `Propagation` section of [`Parameters`](@ref).

# Keyword arguments

- `beyondarc::Bool`: allow `jdnew` outside the observational arc (default: `false`).
    Large epoch shifts may fail if the requested propagation cannot be completed
    with the current propagation parameters.
"""
function shiftepoch(orbit::LeastSquaresOrbit{D, T, T, O, R, RR}, jdnew::T,
                    params::Parameters; beyondarc::Bool = false) where {D, T, O, R, RR}
    isfinite(jdnew) || throw(ArgumentError("Reference epoch must be finite"))
    tnew = jdnew - PE.J2000
    d0, df = minmaxdates(orbit)
    t0, tf = dtutc2days(d0) - params.bwdoffset, dtutc2days(df) + params.fwdoffset
    if beyondarc
        t0, tf = min(t0, tnew - params.bwdoffset), max(tf, tnew + params.fwdoffset)
    else
        @assert t0 ≤ tnew ≤ tf "New epoch must be within the observational arc"
    end
    # Nongravitational model of the orbit
    params = orbitparams(orbit, params)
    # Unpack
    @unpack coeffstol, eph_su, eph_ea, radariter, radarord = params
    @unpack dynamics, variables, optical, tracklets, radar = orbit
    # Number of degrees of freedom
    Ndof = dof(orbit)
    # Set jet transport variables
    Npar = length(variables)
    set_od_order(T, 2, Npar)
    # Scalar initial condition
    q00::Vector{T} = if !beyondarc || firsttime(orbit) ≤ tnew ≤ lasttime(orbit)
        initialcondition(orbit, orbit(tnew))
    else
        initialcondition(orbit, jdnew, params)
    end
    # Backward (forward) integration
    nyears_bwd = -(tnew - t0) / yr
    nyears_fwd = (tf - tnew) / yr
    pbuffer = PropagationBuffer(dynamics, q00, jdnew, (t0, tf), params)
    bwd = _propagate(dynamics, q00, jdnew, nyears_bwd, pbuffer, params)
    fwd = _propagate(dynamics, q00, jdnew, nyears_fwd, pbuffer, params)
    # O-C residuals
    ores = init_optical_residuals(T, orbit)
    obuffer = [OpticalBuffer(q00[1], x) for x in optical]
    residuals!(ores, optical, obuffer, covariances(orbit), params, (bwd, fwd))
    if hasradar(orbit)
        rres = init_radar_residuals(T, orbit)
        rbuffer = [RadarBuffer(q00[1], x, radarord) for x in radar]
        residuals!(rres, radar, rbuffer; niter = radariter, xvs = eph_su,
                   xve = eph_ea, xva = (bwd, fwd))
        Q = nrms((ores, rres))
    else
        rres = nothing
        Q = nrms(ores)
    end
    # History of initial conditions and target function
    qs = reshape(q00[variables], Npar, 1)
    Qs = [Q]
    # Propagate covariance matrix
    q00 = initialcondition(orbit, orbit())
    dq = jtperturbation(ones(T, Ndof), variables, Ndof, 2, params)
    q0 = q00 + dq
    offset = tnew > epoch(orbit) ? params.fwdoffset : -params.bwdoffset
    nyears = (tnew - epoch(orbit) + offset) / yr
    prop = propagate(dynamics, q0, epoch(orbit) + PE.J2000, nyears, params)
    x0 = zeros(T, Npar)
    Γ = project(prop(tnew)[variables], x0, covariance(orbit))
    fit = LeastSquaresFit{T}(issuccess(orbit.fit), x0, Γ, orbit.fit.routine)

    return LeastSquaresOrbit(
        dynamics, variables, marsden(orbit), optical, tracklets, radar, orbit.weights,
        bwd, fwd, ores, rres, fit, qs, Qs
    )
end
