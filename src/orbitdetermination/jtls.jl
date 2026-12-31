"""
    JTLSBuffer{
        D,
        T <: Real,
        R <: AbstractResidualSet{T, TaylorN{T}},
        O <: AbstractOrbitVector{D, T, T},
        P <: PropresBuffer{T, TaylorN{T}, T}
    } <: AbstractBuffer

Pre-allocated memory for [`jtls`](@ref).

# Fields

- `res::R`:set of astrometric residuals.
- `orbits::Vector{O}`: orbit history.
- `Qs::Vector{T}`: nrms history.
- `q00s::Matrix{T}`: initial conditions history.
- `outs::Union{Nothing, Vector{Int}}`: number of non rejected observations history.
- `prbuffer::P`: buffer for [`propres`](@ref).
- `lscache::LeastSquaresCache{T}`: buffer for [`leastsquares!`](@ref).
- `orcache::Union{Nothing, OutlierRejectionCache{T}}`:  buffer for
    [`outlier_rejection!`](@ref).

`JTLSBuffer(od, orbit, params; jd0 = meanepoch(od) + PE.J2000)` constructs the
buffer at reference epoch `jd0` [Julian date TDB].
"""
struct JTLSBuffer{
        D,
        T <: Real,
        R <: AbstractResidualSet{T, TaylorN{T}},
        O <: AbstractOrbitVector{D, T, T},
        P <: PropresBuffer{T, TaylorN{T}, T}
    } <: AbstractBuffer
    res::R
    orbits::O
    Qs::Vector{T}
    q00s::Matrix{T}
    outs::Union{Nothing, Vector{Int}}
    prbuffer::P
    lscache::LeastSquaresCache{T}
    orcache::Union{Nothing, OutlierRejectionCache{T}}
end

# Abbreviation
const AbstractJTLSBuffer{D, T} = JTLSBuffer{D, T, R, O, P} where {R, O, P}

# Constructor
function JTLSBuffer(od::AbstractODProblem{D, T}, orbit::AbstractOrbit,
                    params::Parameters; jd0::T = meanepoch(od) + PE.J2000) where {D, T <: Real}
    isfinite(jd0) || throw(ArgumentError("Reference epoch must be finite"))
    q0 = jtinitialcondition(od, orbit, jd0, params)
    return JTLSBuffer(od, orbit, q0, jd0, params)
end

# Reuse the initial condition already computed by jtls at its reference epoch.
function JTLSBuffer(od::AbstractODProblem{D, T}, orbit::AbstractOrbit,
                    q0::Vector{TaylorN{T}}, jd0::T, params::Parameters) where {D, T <: Real}
    @unpack jtlsiter, lsiter, outrej = params
    Ndof = dof(od)
    Npar = numvars(Val(od.dynamics), params)
    # Memory allocation
    res = init_residuals(TaylorN{T}, od, orbit)
    O, R = Vector{opticaltype(od)}, Vector{radartype(od)}
    orbits = Vector{hasradar(od) ? MixedLeastSquaresOrbit{D, T, T, O, R} :
        OpticalLeastSquaresOrbit{D, T, T, O}}(undef, jtlsiter)
    Qs = Vector{T}(undef, jtlsiter + 1)
    q00s = Matrix{T}(undef, Ndof, jtlsiter+1)
    outs = outrej ? Vector{Int}(undef, jtlsiter) : nothing
    prbuffer = PropresBuffer(od, q0, jd0, params)
    lscache = LeastSquaresCache(zeros(T, Npar), 1:Npar, lsiter)
    orcache = OutlierRejectionCache(T, noptical(od))
    P = typeof(prbuffer)
    return JTLSBuffer{D, T, typeof(res), typeof(orbits), P}(res, orbits, Qs, q00s, outs,
        prbuffer, lscache, orcache)
end

# The ephemerides in a pre-allocated buffer cover the observations, but not
# necessarily a new reference epoch and its propagation offsets.
function coversepoch(buffer::JTLSBuffer, jd0::Real, params::Parameters)
    @unpack sseph, acceph, poteph = buffer.prbuffer.prop.dparams
    t = jd0 - PE.J2000
    for buf in (sseph, acceph, poteph)
        isnothing(buf) && continue
        firsttime(buf.eph) <= t - params.bwdoffset || return false
        t + params.fwdoffset <= lasttime(buf.eph) || return false
    end
    return true
end

# Initial subset of optical astrometry for jtls
function _initialtracklets(trksa::AbstractTrackletVector{T},
                           trksb::AbstractTrackletVector{T},
                           optical::AbstractOpticalVector{T}) where {T <: Real}
    # Starting tracklets
    trksin = sort!(intersect(trksa, trksb))
    # Remaining tracklets
    trksout = sort!(setdiff(trksa, trksb))
    # Consistency check
    # Note: do not compare the order, since two tracklets may have the same date
    @assert length(trksin) + length(trksout) == length(trksa)
    # jtls needs at least three non-deprecated observations
    while count(i -> !isdeprecated(optical[i]), opticalindices(trksin)) < 3 &&
          !isempty(trksout)
        tracklet = popfirst!(trksout)
        push!(trksin, tracklet)
        sort!(trksin)
    end
    # Starting indices
    oidxs = opticalindices(trksin)
    # Sort trksout by absolute time to trksin
    et = mean(@. dtutc2et(date(trksin)))
    dts = @. abs(dtutc2et(date(trksout)) - et)
    permute!(trksout, sortperm(dts))

    return trksin, trksout, oidxs
end

# Initial subset of radar astrometry for jtls
function _initialradar(od::MixedODProblem, orbit::AbstractOrbit)
    # Get radar astrometry
    radara = od.radar
    radarb = hasradar(orbit) ? orbit.radar : od.radar # empty(radara)
    # Starting radar observations
    radarin = sort!(intersect(radara, radarb))
    # Remaining radar observations
    radarout = sort!(setdiff(radara, radarb))
    # Consistency check
    @assert sort!(union(radarin, radarout)) == radara
    # Starting indices
    ridxs::Vector{Int} = indexin(radarin, od.radar)
    # Sort radarout by absolute time to radarin
    et = mean(@. dtutc2et(date(radarin)))
    dts = @. abs(dtutc2et(date(radarout)) - et)
    permute!(radarout, sortperm(dts))

    return radarin, radarout, ridxs
end

# Decide whether q is suitable for jtls
function isjtlsfit(od::OpticalODProblem, q::Vector{<:Number},
                   jd0::Number, params::Parameters; checkregions::Bool = true)
    # Unpack
    @unpack eph_ea = params
    @unpack tracklets, optical = od
    # Try plain propagation and residuals
    bwd, fwd, res = propres(od, cte.(q), jd0, params)
    isempty(res) && return false
    # Check that orbit crosses all admissible regions
    eph(t) = bwdfwdeph(t, bwd, fwd, false, false)
    if checkregions
        for trk in tracklets
            # Positions alone suffice for the residuals, but not for the range rate.
            hasvelocity(observatory(trk)) || continue
            # Deprecated observations do not constrain the orbit.
            isdeprecated(trk, optical) && continue
            A = AdmissibleRegion(trk, params)
            iszero(A) && return false
            At0 = dtutc2days(A.date)
            q0 = eph(At0)
            ρ, v_ρ = bary2topo(A, q0)
            ρmin, ρmax = A.ρ_domain
            (isnan(trk.mag) ? R_EA : ρmin) ≤ ρ ≤ ρmax || return false
            y_range = rangerates(A, ρ, :outer)
            length(y_range) == 2 && y_range[1] ≤ v_ρ ≤ y_range[2] || return false
        end
    end
    # Check that orbit stays out of Earth's radius
    ts = find_zeros(t -> rvelea(eph, params, t), lasttime(bwd) + 0.007,
        lasttime(fwd) - 0.007)
    ds = map(t -> euclid3D(eph(t) - eph_ea(t)), ts)
    mask = ds .> R_EA

    return all(mask)
end

# Incrementally add observations to fit

# Add as much tracklets as possible per iteration
function addoptical!(
        ::Val{true}, oidxs::Vector{Int}, fit::LeastSquaresFit{T},
        lscache::LeastSquaresCache{T}, lsmethods::Tuple,
        trksin::TrackletVector{T}, trksout::TrackletVector{T},
        res::Vector{OpticalResidual{T, TaylorN{T}}},
        x0::Vector{T}, params::Parameters{T};
        e::Union{Nothing, TaylorN{T}} = nothing
    ) where {T <: Real}
    @unpack lspenalty = params
    Qtol, Mtol = params.lsQtol, params.lsMtol
    penalty = lspenalty > 0 ? zero(TaylorN{T}) : nothing
    while !isempty(trksout)
        extra = opticalindices(trksout[1])
        subres = view(res, oidxs ∪ extra)
        if lspenalty > 0
            penalty = (lspenalty / notout(subres)) * eccentricitypenalty(e)
        end
        fit_new = tryls(subres, x0, lscache, lsmethods; penalty, Qtol, Mtol)
        !issuccess(fit_new) && break
        fit = fit_new
        tracklet = popfirst!(trksout)
        push!(trksin, tracklet)
        sort!(trksin)
        oidxs = vcat(oidxs, extra)
        sort!(oidxs)
    end

    return oidxs, fit
end

# Add at most one tracklet per iteration
function addoptical!(
        ::Val{false}, oidxs::Vector{Int}, fit::LeastSquaresFit{T},
        lscache::LeastSquaresCache{T}, lsmethods::Tuple,
        trksin::TrackletVector{T}, trksout::TrackletVector{T},
        res::Vector{OpticalResidual{T, TaylorN{T}}},
        x0::Vector{T}, params::Parameters{T};
        e::Union{Nothing, TaylorN{T}} = nothing
    ) where {T <: Real}
    @unpack lspenalty = params
    Qtol, Mtol = params.lsQtol, params.lsMtol
    penalty = lspenalty > 0 ? zero(TaylorN{T}) : nothing
    if critical_value(view(res, oidxs), fit) < params.significance && !isempty(trksout)
        extra = opticalindices(trksout[1])
        subres = view(res, oidxs ∪ extra)
        if lspenalty > 0
            penalty = (lspenalty / notout(subres)) * eccentricitypenalty(e)
        end
        fit_new = tryls(subres, x0, lscache, lsmethods; penalty, Qtol, Mtol)
        !issuccess(fit_new) && return oidxs, fit
        fit = fit_new
        tracklet = popfirst!(trksout)
        push!(trksin, tracklet)
        sort!(trksin)
        oidxs = vcat(oidxs, extra)
        sort!(oidxs)
    end

    return oidxs, fit
end

function addobservations!(
        od::MixedODProblem, oidxs::Vector{Int}, ridxs::Vector{Int},
        fit::LeastSquaresFit{T}, lscache::LeastSquaresCache{T}, lsmethods::Tuple,
        trksin::TrackletVector{T}, trksout::TrackletVector{T},
        radarin::AbstractRadarVector{T}, radarout::AbstractRadarVector{T},
        res::AbstractResidualSet{T, TaylorN{T}}, x0::Vector{T}, params::Parameters{T};
        e::Union{Nothing, TaylorN{T}} = nothing
    ) where {T <: Real}
    @unpack lspenalty = params
    Qtol, Mtol = params.lsQtol, params.lsMtol
    penalty = lspenalty > 0 ? zero(TaylorN{T}) : nothing
    # Add optical astrometry
    while !isempty(trksout)
        extra = opticalindices(trksout[1])
        subres = (view(res[1], oidxs ∪ extra), view(res[2], ridxs))
        if lspenalty > 0
            penalty = (lspenalty / notout(subres)) * eccentricitypenalty(e)
        end
        fit_new = tryls(subres, x0, lscache, lsmethods; penalty, Qtol, Mtol)
        !issuccess(fit_new) && break
        fit = fit_new
        tracklet = popfirst!(trksout)
        push!(trksin, tracklet)
        sort!(trksin)
        oidxs = vcat(oidxs, extra)
        sort!(oidxs)
    end
    # Add radar astrometry
    while !isempty(radarout)
        extra = findfirst(==(radarout[1]), od.radar)
        isnothing(extra) && break
        subres = (view(res[1], oidxs), view(res[2], ridxs ∪ extra))
        if lspenalty > 0
            penalty = (lspenalty / notout(subres)) * eccentricitypenalty(e)
        end
        fit_new = tryls(subres, x0, lscache, lsmethods; penalty, Qtol, Mtol)
        !issuccess(fit_new) && break
        fit = fit_new
        radar = popfirst!(radarout)
        push!(radarin, radar)
        sort!(radarin)
        ridxs = vcat(ridxs, extra)
        sort!(ridxs)
    end

    return oidxs, ridxs, fit
end

function projectregion!(x, q0, t0, params::Parameters{T}) where {T <: Real}
    # Only the Cartesian coordinates enter the admissible region.
    q0cart = view(q0, 1:6)
    attr = cartesian2attributable(q0cart(x) - params.eph_ea(t0))
    ρ, v_ρ = attr[5], attr[6]
    h = params.H_max + 5 * log10(R_EA)
    # Admissible region
    A = AdmissibleRegion(
        days2dtutc(t0), deg2rad(attr[1]), deg2rad(attr[2]), deg2rad(attr[3]),
        deg2rad(attr[4]), h, search_observatory_code("500"), params
    )
    (iszero(A) || (ρ, v_ρ) in A) && return false
    ρ, v_ρ = boundary_projection(A, ρ, v_ρ)
    q1 = attributable2cartesian(SVector{6, T}(attr[1], attr[2], attr[3],
            attr[4], ρ, v_ρ)) + params.eph_ea(t0)
    @. x[1:6] = (q1 - cte(q0cart)) / scalingfactor(q0cart)
    return true
end

function updateorbit(orbit::AbstractOrbit{D, T, TaylorN{T}}, lsmethods::Tuple,
                     params::Parameters{T}) where {D, T <: Real}
    !params.jtlsproject && return evalfit(orbit)
    q0, fit = orbit(), orbit.fit
    if projectregion!(fit.x, q0, epoch(orbit), params)
        for method in lsmethods
            if typeof(method) == fit.routine
                # The new normal matrix is in the jet transport variables.
                C = normalmatrix(method, fit.x)
                # The orbit already stores just the fitted variables, in fit order.
                fit.Γ .= project(q0, fit.x, inv(C))
            end
        end
    end
    # Evaluate deltas
    return evalfit(orbit)
end

function sameoutliers(a, b)
    return all(j -> isoutlier(a.ores[j]) == isoutlier(b.ores[j]), eachindex(a.ores, b.ores))
end

# After two alternating selections A, B, A, B, reject only the worst new
# outlier at each iteration. Adding observations starts a new sequence.
function rejectioncycle(orbits, i, n, limited)
    i > 4 && nobs(orbits[i-1]) == n || return false
    limited && return true
    # The set of observations can only grow during JTLS.
    nobs(orbits[i-4]) == n || return false
    return !sameoutliers(orbits[i-1], orbits[i-2]) &&
           sameoutliers(orbits[i-1], orbits[i-3]) && sameoutliers(orbits[i-2], orbits[i-4])
end

function convergenceconditions(i::Int, Qs::AbstractVector, outs, params::Parameters)
    @unpack outrej = params
    if i > 1
        C1 = abs(Qs[i-1] - Qs[i]) < 0.01
        C2 = outrej ? (outs[i-1] == outs[i]) : true
        return C1 && C2
    end
    return false
end

# A small change in NRMS can also mean that a damped correction stalled.
# Check the undamped step in the metric of the fitted observations.
function jtlsstep(res, x0, penalty)
    v = normalized_residuals(res)
    length(v) >= length(x0) || return nothing
    J = TS.jacobian(v)
    y = cte.(v)
    all(isfinite, J) && all(isfinite, y) || return nothing
    if isnothing(penalty)
        F = qr(J)
        R = UpperTriangular(F.R)
        # Test independence without depending on the scale of each jet variable.
        scales = norm.(eachcol(R))
        all(x -> isfinite(x) && x > 0, scales) || return nothing
        rank(R ./ scales') == length(x0) || return nothing
        step = -(F \ y)
    else
        # As in DCVB, the penalty refers to the mean square.
        P = (length(v) / 2) * penalty
        F = cholesky(Symmetric(J' * J + TS.hessian(P, x0)); check = false)
        issuccess(F) || return nothing
        R = F.U
        step = -(F \ (J' * y + TS.gradient(P)(x0)))
    end
    all(isfinite, step) || return nothing
    return (; step, R)
end

function checkjtls!(orbit, next, q0, od, jd0, params, buffer, subres, x0)
    TS.constant_term!.(q0, next)
    res = buffer.res
    propres!(res, od, q0, jd0, params; buffer = buffer.prbuffer)
    (hasradar(od) ? any(isempty, res) : isempty(res)) && return nothing
    penalty = nothing
    if params.lspenalty > 0
        q = equatorial2ecliptic(q0 - params.eph_su(jd0 - PE.J2000))
        e = eccentricity(q..., μ_S, zero(eltype(x0)))
        penalty = (params.lspenalty / notout(subres)) * eccentricitypenalty(e)
    end
    correction = jtlsstep(subres, x0, penalty)
    isnothing(correction) && return nothing
    @unpack step, R = correction
    params.jtlsproject && projectregion!(step, q0, jd0 - PE.J2000, params)
    if norm(R * step) <= params.lsMtol * sqrt(length(step))
        # The last correction used a different expansion point. Project the
        # covariance from the new linearization into the fitted variables.
        L = TS.jacobian(q0[orbit.variables]) / R
        covariance(orbit) .= L * L'
        return true
    end
    # Recenter the next propagation without rejecting data on a trial step.
    TS.evaluate!(q0, step, next)
    return false
end

"""
    boundjtls(od, orbit, params)

Refine a six-parameter optical fit subject to the heliocentric constraint
`1/a >= 1/params.a_max` at the epoch of `orbit`. Set `a_max = Inf` to allow
the parabolic boundary. Keep the same observations and outliers. Return
`nothing` if the constrained correction fails.

The returned covariance describes the local, unconstrained astrometric
fit at the new state. The bound is not a measurement of the semimajor axis.
"""
function boundjtls(od::OpticalODProblem{D, T}, orbit::OpticalLeastSquaresOrbit{D, T, T},
                   params::Parameters{T}) where {D, T <: Real}
    dof(od) == 6 || return nothing
    params.a_max > 0 || return nothing
    iszero(orbit) && return nothing
    od.optical == orbit.optical || return nothing
    αmin = inv(params.a_max)
    jd0 = epoch(orbit) + PE.J2000
    sun = params.eph_su(epoch(orbit))
    set_od_order(T, 1)
    q = collect(orbit())
    q0 = q + jtperturbation(orbit, orbit.variables, 6, 1, params)
    x0 = zeros(T, 6)
    res = init_optical_residuals(TaylorN{T}, od, opticalindices(od), isoutlier.(orbit.ores))
    buffer = PropresBuffer(od, q0, jd0, params)
    for _ in 1:params.jtlsiter
        TS.constant_term!.(q0, q)
        bwd, fwd = propres!(res, od, q0, jd0, params; buffer)
        isempty(res) && return nothing
        correction = jtlsstep(res, x0, nothing)
        isnothing(correction) && return nothing
        @unpack step, R = correction
        # Project the correction onto the linearized energy boundary in
        # the least squares metric, using the same QR factorization.
        h = q0 - sun
        v = h[4:6]
        r = euclid3D(h)
        α = 2 / r - dot(v, v) / μ_S
        g = TS.gradient(α)(x0)
        deficit = αmin - cte(α) - dot(g, step)
        if deficit > 0
            z = R' \ g
            step .+= (deficit / dot(z, z)) .* (R \ z)
        end
        all(isfinite, step) || return nothing
        # At escape 1/a vanishes by cancellation of terms of order 1/r.
        atol = iszero(αmin) ? 8eps(T) / cte(r) : zero(T)
        feasible = deficit > 0 ? isapprox(cte(α), αmin; atol) : cte(α) >= αmin
        if feasible && norm(R * step) <= params.lsMtol * sqrt(length(step))
            L = TS.jacobian(q0) / R
            Γ = Matrix(Symmetric(L * L'))
            isposdefcov(Γ) || return nothing
            fit = LeastSquaresFit(true, x0, Γ, DifferentialCorrections{T})
            return evalfit(LeastSquaresOrbit(od.dynamics, orbit.variables, marsden(orbit),
                od.optical, od.tracklets, nothing, CustomWeights(od.weights), bwd, fwd,
                res, nothing, fit, reshape(q, 6, 1), [nrms(res, fit)]))
        end
        TS.evaluate!(q0, step, q)
    end
    return nothing
end

"""
    jtls(od, orbit, params [, mode::Bool]; kwargs...)

Given an orbit determination problem `od`, return a `LeastSquaresOrbit`
computed via the Jet Transport Least Squares method, starting from a
preliminary `orbit`. For a list of parameters, see the `Least Squares`
section of [`Parameters`](@ref).

The `mode` optional argument determines how many tracklets are added
to the fit per iteration, either as much as possible (`true`, default)
or one (`false`).

If two different sets of optical outliers alternate twice, reject at most
one new outlier per iteration until more observations are added. Recovery
and the maximum rejection percentage are unchanged.

When the NRMS and the number of retained observations stabilize, check that
the undamped correction per fitted parameter is below `lsMtol` in units of
the formal uncertainty. Otherwise recenter the next propagation.

If the final covariance matrix is not finite or not positive definite,
return the orbit with a warning.

# Keyword arguments

- `buffer::Union{Nothing, JTLSBuffer}`: pre-allocated memory (default: `nothing`).
    A new buffer is used if the supplied ephemerides do not cover `jd0` and
    the propagation offsets.
- `jd0::T`: reference epoch [Julian date TDB] (default: weighted mean epoch
    of the observations in `od`). The initial condition and propagation buffer
    use this same epoch.
"""
function jtls(
        od::OpticalODProblem{D, T, O}, orbit::AbstractOrbit,
        params::Parameters{T}, mode::Bool = true;
        buffer::Union{Nothing, AbstractJTLSBuffer{D, T}} = nothing,
        jd0::T = meanepoch(od) + PE.J2000
    ) where {D, T <: Real, O <: AbstractOpticalVector{T}}
    isfinite(jd0) || throw(ArgumentError("Reference epoch must be finite"))
    # Set jet transport variables
    Ndof = dof(od)
    Npar = numvars(Val(od.dynamics), params)
    set_od_order(params, Npar)
    # Jet transport initial condition
    q0 = jtinitialcondition(od, orbit, jd0, params)
    # Buffer
    if isnothing(buffer) || !coversepoch(buffer, jd0, params)
        buffer = JTLSBuffer(od, orbit, q0, jd0, params)
    end
    # Unpack
    Qtol, Mtol = params.lsQtol, params.lsMtol
    @unpack jtlsorder, jtlsiter, outrej, jtlsmask, lspenalty, eph_su,
            χ2_rec, χ2_rej, fudge, max_per = params
    @unpack orbits, res, Qs, q00s, outs, prbuffer, lscache, orcache = buffer
    # Nongravitational model
    variables = fittedvariables(Ndof, params)
    marsden = MarsdenModel(orbit, params, variables)
    # Least squares methods
    x0 = zeros(T, Npar)
    lsmethods = _lsmethods(res, x0, 1:Npar)
    e, penalty = lspenalty > 0 ? (zero(TaylorN{T}), zero(TaylorN{T})) : (nothing, nothing)
    # Initial subset of astrometry for orbit fit
    trksin, trksout, oidxs = _initialtracklets(od.tracklets, orbit.tracklets, od.optical)
    # Jet Transport Least Squares
    limited = false
    TS.evaluate!(q0, x0, view(q00s, :, 1))
    for i in 1:jtlsiter
        # Initial conditions
        TS.constant_term!.(q0, view(q00s, :, i))
        # Decide whether q0 is suitable for jtls
        if jtlsmask
            # Individual admissible regions can exclude a distant orbit
            # already determined from the parallax over the entire arc.
            checkregions = !(orbit isa BKOrbit && orbit.regime == :full)
            isjtlsfit(od, q0, jd0, params; checkregions) || break
        end
        # Propagation & residuals
        bwd, fwd = propres!(res, od, q0, jd0, params; buffer = prbuffer)
        isempty(res) && break
        # Orbit fit
        subres = view(res, oidxs)
        if lspenalty > 0
            _q0_ = equatorial2ecliptic(q0 - eph_su(jd0 - PE.J2000))
            e = eccentricity(_q0_..., μ_S, zero(T))
            penalty = (lspenalty / notout(subres)) * eccentricitypenalty(e)
        end
        fit = tryls(subres, x0, lscache, lsmethods; penalty, Qtol, Mtol)
        !issuccess(fit) && break
        # Incrementally add observations to fit
        oidxs, fit = addoptical!(Val(mode), oidxs, fit, lscache, lsmethods,
                                 trksin, trksout, res, x0, params; e)
        # The residual derivatives and covariance must refer to the same
        # jet transport variables during outlier rejection.
        if outrej
            limited = rejectioncycle(orbits, i, length(oidxs), limited)
            mro = view(outliers(od), oidxs)
            outlier_rejection!(view(res, oidxs), fit.x, fit.Γ, orcache;
                mro, χ2_rec, χ2_rej, fudge, max_per, max_new = limited ? 1 : length(oidxs))
        end
        # Update orbit
        fit.Γ .= project(q0[variables], fit)
        orbits[i] = updateorbit(LeastSquaresOrbit(
            od.dynamics, variables, marsden, od.optical[oidxs], trksin, nothing,
            CustomWeights(od.weights, oidxs), bwd, fwd, res[oidxs], nothing, fit,
            q00s[variables, 1:i], Qs[1:i]
        ), lsmethods, params)
        Qs[i] = orbits[i].Qs[end] = nrms(orbits[i])
        if outrej
            outs[i] = notout(orbits[i])
        end
        # Convergence conditions
        next = view(q00s, :, i+1)
        TS.evaluate!(q0, fit.x, next)
        if convergenceconditions(i, Qs, outs, params)
            limited && !sameoutliers(orbits[i], orbits[i-1]) && continue
            subres = view(res, oidxs)
            converged = checkjtls!(orbits[i], next, q0, od, jd0, params, buffer, subres, x0)
            isnothing(converged) && break
            converged || continue
            isposdefcov(covariance(orbits[i])) || @warn "Final covariance matrix \
                is not positive-definite"
            return orbits[i]
        end
    end
    return zero(eltype(orbits))
end

function jtls(
        od::MixedODProblem{D, T, O, R}, orbit::AbstractOrbit,
        params::Parameters{T}, mode::Bool = true;
        buffer::Union{Nothing, AbstractJTLSBuffer{D, T}} = nothing,
        jd0::T = meanepoch(od) + PE.J2000
    ) where {D, T <: Real, O <: AbstractOpticalVector{T}, R <: AbstractRadarVector{T}}
    isfinite(jd0) || throw(ArgumentError("Reference epoch must be finite"))
    # Set jet transport variables
    Ndof = dof(od)
    Npar = numvars(Val(od.dynamics), params)
    set_od_order(params, Npar)
    # Jet transport initial condition
    q0 = jtinitialcondition(od, orbit, jd0, params)
    # Buffer
    if isnothing(buffer) || !coversepoch(buffer, jd0, params)
        buffer = JTLSBuffer(od, orbit, q0, jd0, params)
    end
    # Unpack
    Qtol, Mtol = params.lsQtol, params.lsMtol
    @unpack jtlsorder, jtlsiter, outrej, jtlsmask, lspenalty, eph_su,
            χ2_rec, χ2_rej, fudge, max_per = params
    @unpack orbits, res, Qs, q00s, outs, prbuffer, lscache, orcache = buffer
    # Nongravitational model
    variables = fittedvariables(Ndof, params)
    marsden = MarsdenModel(orbit, params, variables)
    # Least squares methods
    x0 = zeros(T, Npar)
    lsmethods = _lsmethods(res, x0, 1:Npar)
    e, penalty = lspenalty > 0 ? (zero(TaylorN{T}), zero(TaylorN{T})) : (nothing, nothing)
    # Initial subset of astrometry for orbit fit
    trksin, trksout, oidxs = _initialtracklets(od.tracklets, orbit.tracklets, od.optical)
    radarin, radarout, ridxs = _initialradar(od, orbit)
    # Jet Transport Least Squares
    limited = false
    TS.evaluate!(q0, x0, view(q00s, :, 1))
    for i in 1:jtlsiter
        # Initial conditions
        TS.constant_term!.(q0, view(q00s, :, i))
        # Decide whether q0 is suitable for jtls
        # if jtlsmask
        #     isjtlsfit(od, q0, jd0, params) || break
        # end
        # Propagation & residuals
        bwd, fwd = propres!(res, od, q0, jd0, params; buffer = prbuffer)
        any(isempty, res) && break
        # Orbit fit
        subres = (view(res[1], oidxs), view(res[2], ridxs))
        if lspenalty > 0
            _q0_ = equatorial2ecliptic(q0 - eph_su(jd0 - PE.J2000))
            e = eccentricity(_q0_..., μ_S, zero(T))
            penalty = (lspenalty / notout(subres)) * eccentricitypenalty(e)
        end
        fit = tryls(subres, x0, lscache, lsmethods; penalty, Qtol, Mtol)
        !issuccess(fit) && break
        # Incrementally add observations to fit
        oidxs, ridxs, fit = addobservations!(od, oidxs, ridxs, fit, lscache, lsmethods,
            trksin, trksout, radarin, radarout, res, x0, params; e)
        # The residual derivatives and covariance must refer to the same
        # jet transport variables during outlier rejection.
        if outrej
            limited = rejectioncycle(orbits, i, length(oidxs) + length(ridxs), limited)
            mro = view(outliers(od), oidxs)
            outlier_rejection!(view(res[1], oidxs), fit.x, fit.Γ, orcache;
                mro, χ2_rec, χ2_rej, fudge, max_per, max_new = limited ? 1 : length(oidxs))
        end
        # Update orbit
        fit.Γ .= project(q0[variables], fit)
        orbits[i] = updateorbit(LeastSquaresOrbit(
            od.dynamics, variables, marsden, od.optical[oidxs], trksin, od.radar[ridxs],
            CustomWeights(od.weights, oidxs), bwd, fwd, res[1][oidxs], res[2][ridxs],
            fit, q00s[variables, 1:i], Qs[1:i]
        ), lsmethods, params)
        Qs[i] = orbits[i].Qs[end] = nrms(orbits[i])
        if outrej
            outs[i] = notout(orbits[i])
        end
        # Convergence conditions
        next = view(q00s, :, i+1)
        TS.evaluate!(q0, fit.x, next)
        if convergenceconditions(i, Qs, outs, params)
            limited && !sameoutliers(orbits[i], orbits[i-1]) && continue
            subres = (view(res[1], oidxs), view(res[2], ridxs))
            converged = checkjtls!(orbits[i], next, q0, od, jd0, params, buffer, subres, x0)
            isnothing(converged) && break
            converged || continue
            isposdefcov(covariance(orbits[i])) || @warn "Final covariance matrix \
                is not positive-definite"
            return orbits[i]
        end
    end
    return zero(eltype(orbits))
end

"""
    linkage(od, orbit, params; kwargs...)

Fit an orbit to an orbit determination problem `od` by successively
scaling the weights of the observations in `od` with large residuals
with respect to a preliminary `orbit`. The final fit uses the original
weights. For a list of parameters, see the `Least Squares` section of
[`Parameters`](@ref).

# Keyword arguments

- `maxiter::Int`: maximum number of iterations with scaled weights before
    the final fit (default: `10`).
- `jd0::Union{Nothing, T}`: reference epoch [Julian date TDB] for every
    least squares fit during linkage. With `nothing` (default), use the weighted
    mean epoch of `od`, as in [`jtls`](@ref).
"""
function linkage(
        od::OpticalODProblem{D, T, O}, porbit::AbstractOrbit, params::Parameters{T};
        maxiter::Int = 10, jd0::Union{Nothing, T} = nothing
    ) where {D, T <: Real, O <: AbstractOpticalVector{T}}
    isnothing(jd0) || isfinite(jd0) || throw(ArgumentError("Reference epoch must be finite"))
    fit_epoch = isnothing(jd0) ? (;) : (; jd0)
    # Unpack
    @unpack verbose = params
    @unpack tracklets = od
    # Pre-allocate orbit
    orbit = zero(OpticalLeastSquaresOrbit{D, T, T, O})
    maxiter <= 0 && return orbit
    # Initialize buffer and set of residuals
    Ndof = dof(od)
    # The residual buffer must also cover the epoch of the subsequent fits.
    jd = something(jd0, epoch(porbit) + PE.J2000)
    q00 = initialcondition(porbit, jd, Ndof, params)
    buffer = PropresBuffer(od, q00, jd, params)
    res = init_residuals(T, od, porbit)
    propres!(res, od, q00, jd, params; buffer)
    if isempty(res)
        verbose && @warn("Linkage did not converge within the given parameters \
            or could not fit all the astrometry")
        return orbit
    end
    # Select first scaling factor
    kmin, kmax = typemin(Int), typemax(Int)
    k = kmax
    mask = BitVector(undef, length(tracklets))
    mags = Vector{Int}(undef, length(tracklets))
    for (i, trk) in enumerate(tracklets)
        x = maximum(log10chi, view(res, opticalindices(trk)))
        mags[i] = ceil(Int, clamp(x, kmin, kmax))
        # The initial exponent is the smallest selected mags[i] minus one.
        # Including mags[i] == 1 would disable scaling for all tracklets.
        mask[i] = mags[i] > 1
        k = mask[i] ? min(k, mags[i]) : k
    end
    k = k == kmax ? 0 : k - 1
    idxs = opticalindices(view(tracklets, mask))
    # Use the fits with scaled weights only as preliminary orbits.
    Γs = copy(covariances(od))
    i = 0
    try
        while k > 0 && i < maxiter
            i += 1
            for j in idxs
                covariances(od)[j] = Γs[j] * exp10(T(2k))
            end
            porbit = jtls(od, porbit, params; fit_epoch...)
            if !(nrms(porbit) <= 10)
                verbose && @warn("Linkage did not converge within the given parameters \
                    or could not fit all the astrometry")
                return orbit
            end
            i == maxiter && break
            # Scale up weights
            jd = epoch(porbit) + PE.J2000
            q00 = initialcondition(porbit, jd, Ndof, params)
            propres!(res, od, q00, jd, params; buffer)
            if isempty(res)
                verbose && @warn("Linkage did not converge within the given parameters \
                    or could not fit all the astrometry")
                return orbit
            end
            for (j, trk) in enumerate(tracklets)
                x = maximum(log10chi, view(res, opticalindices(trk)))
                mags[j] = ceil(Int, clamp(x, kmin, kmax))
            end
            k += min(-1, minimum(view(mags, mask)))
        end
    finally
        covariances(od) .= Γs
    end

    # Restoring the weights in od does not change the residuals of a previous fit.
    orbit = jtls(od, porbit, params; fit_epoch...)
    if nrms(orbit) < 10 && nobs(orbit) == nobs(od)
        verbose && println("* Linkage converged in $(i + 1) iterations to: \n\n", summary(orbit))
    else
        verbose && @warn("Linkage did not converge within the given parameters \
            or could not fit all the astrometry")
    end

    return orbit
end
