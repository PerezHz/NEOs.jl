"""
    JTLSBuffer{
        D,
        T <: Real,
        R <: AbstractResidualSet{T, TaylorN{T}},
        O <: AbstractOrbitVector{D, T, T},
        P <: Val
    } <: AbstractBuffer

Pre-allocated memory for [`jtls`](@ref).

# Fields

- `res::R`:set of astrometric residuals.
- `orbits::Vector{O}`: orbit history.
- `Qs::Vector{T}`: nrms history (as predicted by the jet transport fits).
- `q00s::Matrix{T}`: initial conditions history.
- `prbuffer::PropresBuffer{T, TaylorN{T}, T, P}`: buffer for [`propres`](@ref).
- `lscache::LeastSquaresCache{T}`: buffer for [`leastsquares!`](@ref).
- `orcache::Union{Nothing, OutlierRejectionCache{T}}`:  buffer for
    [`outlier_rejection!`](@ref).
"""
struct JTLSBuffer{
        D,
        T <: Real,
        R <: AbstractResidualSet{T, TaylorN{T}},
        O <: AbstractOrbitVector{D, T, T},
        P <: Val
    } <: AbstractBuffer
    res::R
    orbits::O
    Qs::Vector{T}
    q00s::Matrix{T}
    prbuffer::PropresBuffer{T, TaylorN{T}, T, P}
    lscache::LeastSquaresCache{T}
    orcache::Union{Nothing, OutlierRejectionCache{T}}
end

# Abbreviation
const AbstractJTLSBuffer{D, T} = JTLSBuffer{D, T, R, O, P} where {R, O, P}

# Constructor
function JTLSBuffer(od::AbstractODProblem{D, T}, orbit::AbstractOrbit,
                    params::Parameters) where {D, T <: Real}
    # Unpack
    @unpack jtlsiter, lsiter = params
    # Jet transport initial condition
    Ndof = dof(od)
    Npar = numvars(Val(od.dynamics), params)
    jd0 = epoch(orbit) + PE.J2000
    q0 = jtinitialcondition(od, orbit, jd0, params)
    # Memory allocation
    res = init_residuals(TaylorN{T}, od, orbit)
    O, R = Vector{opticaltype(od)}, Vector{radartype(od)}
    orbits = Vector{hasradar(od) ? MixedLeastSquaresOrbit{D, T, T, O, R} :
        OpticalLeastSquaresOrbit{D, T, T, O}}(undef, jtlsiter)
    Qs = Vector{T}(undef, jtlsiter + 1)
    q00s = Matrix{T}(undef, Ndof, jtlsiter+1)
    prbuffer = PropresBuffer(od, q0, jd0, params)
    lscache = LeastSquaresCache(zeros(T, Npar), 1:Npar, lsiter)
    orcache = OutlierRejectionCache(T, noptical(od))
    P = typeof(prbuffer.prop.cache.parse_eqs)
    return JTLSBuffer{D, T, typeof(res), typeof(orbits), P}(res, orbits, Qs, q00s,
        prbuffer, lscache, orcache)
end

# Initial subset of optical astrometry for jtls
function _initialtracklets(trksa::AbstractTrackletVector{T},
                           trksb::AbstractTrackletVector{T}) where {T <: Real}
    # Starting tracklets
    trksin = sort!(intersect(trksa, trksb))
    # Remaining tracklets
    trksout = sort!(setdiff(trksa, trksb))
    # Consistency check
    @assert sort!(union(trksin, trksout)) == trksa
    # jtls needs at least three observations
    while nobs(trksin) < 3 && !isempty(trksout)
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
                   jd0::Number, params::Parameters)
    # Unpack
    @unpack eph_ea = params
    @unpack tracklets = od
    # Try plain propagation and residuals
    bwd, fwd, res = propres(od, cte.(q), jd0, params)
    isempty(res) && return false
    # Check that orbit crosses all admissible regions
    eph(t) = bwdfwdeph(t, bwd, fwd, false, false)
    mask = BitVector(undef, length(tracklets))
    for i in eachindex(tracklets)
        A = AdmissibleRegion(tracklets[i], params)
        At0 = dtutc2days(A.date)
        q0 = eph(At0)
        ρ, v_ρ = bary2topo(A, q0)
        ρmin, ρmax = A.ρ_domain
        c1 = (isnan(tracklets[i].mag) ? R_EA : ρmin) ≤ ρ ≤ ρmax
        y_range = rangerates(A, ρ, :outer)
        c2 = (length(y_range) == 2) && (y_range[1] ≤ v_ρ ≤ y_range[2])
        mask[i] = c1 && c2
    end
    all(mask) || return false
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
    covtype, covrtol = params.covtype, params.covrtol
    penalty = lspenalty > 0 ? zero(TaylorN{T}) : nothing
    while !isempty(trksout)
        extra = opticalindices(trksout[1])
        subres = view(res, oidxs ∪ extra)
        if lspenalty > 0
            penalty = (lspenalty / notout(subres)) * eccentricitypenalty(e)
        end
        fit_new = tryls(subres, x0, lscache, lsmethods; penalty, Qtol, Mtol,
            covtype, covrtol)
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
    covtype, covrtol = params.covtype, params.covrtol
    penalty = lspenalty > 0 ? zero(TaylorN{T}) : nothing
    if critical_value(view(res, oidxs), fit) < params.significance && !isempty(trksout)
        extra = opticalindices(trksout[1])
        subres = view(res, oidxs ∪ extra)
        if lspenalty > 0
            penalty = (lspenalty / notout(subres)) * eccentricitypenalty(e)
        end
        fit_new = tryls(subres, x0, lscache, lsmethods; penalty, Qtol, Mtol,
            covtype, covrtol)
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
    covtype, covrtol = params.covtype, params.covrtol
    penalty = lspenalty > 0 ? zero(TaylorN{T}) : nothing
    # Add optical astrometry
    while !isempty(trksout)
        extra = opticalindices(trksout[1])
        subres = (view(res[1], oidxs ∪ extra), view(res[2], ridxs))
        if lspenalty > 0
            penalty = (lspenalty / notout(subres)) * eccentricitypenalty(e)
        end
        fit_new = tryls(subres, x0, lscache, lsmethods; penalty, Qtol, Mtol,
            covtype, covrtol)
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
        fit_new = tryls(subres, x0, lscache, lsmethods; penalty, Qtol, Mtol,
            covtype, covrtol)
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

function updateorbit(orbit::AbstractOrbit{D, T, TaylorN{T}}, lsmethods::Tuple,
                     params::Parameters{T}) where {D, T <: Real}
    # Unpack parameters
    @unpack jtlsproject, H_max = params
    # Projection onto the admissible region
    !jtlsproject && return evalfit(orbit)
    # Reference epoch
    t0 = epoch(orbit)
    # Lest squares fit
    @unpack fit = orbit
    # Barycentric initial condition
    q0 = orbit()
    # Geocentric attributable elements
    attr = cartesian2attributable(q0(fit.x) - params.eph_ea(t0))
    ρ, v_ρ = attr[5], attr[6]
    h = H_max + 5 * log10(R_EA)
    # Admissible region
    A = AdmissibleRegion(
        days2dtutc(t0), deg2rad(attr[1]), deg2rad(attr[2]), deg2rad(attr[3]),
        deg2rad(attr[4]), h, search_observatory_code("500"), params
    )
    iszero(A) && return evalfit(orbit)
    # Projection onto the admissible region
    if !((ρ, v_ρ) in A)
        ρ, v_ρ = boundary_projection(A, ρ, v_ρ)
        # Barycentric initial condition
        q1 = attributable2cartesian(SVector{6, T}(attr[1], attr[2], attr[3],
                attr[4], ρ, v_ρ)) + params.eph_ea(t0)
        # New deltas and covariance matrix
        # Note: the covariance matrix is projected onto barycentric cartesian
        # coordinates, consistently with the rest of `jtls`
        @. fit.x = (q1 - cte(q0)) / scalingfactor(q0)
        for method in lsmethods
            typeof(method) == fit.routine || continue
            Γx, covtype, curvature = lscovariance(method, fit.x;
                covtype = params.covtype, rtol = params.covrtol)
            Γ = covtype == :singular ? Γx : project(q0, fit.x, Γx)
            newfit = LeastSquaresFit(fit.success, fit.x, Γ, fit.routine, covtype,
                                     curvature)
            orbit = LeastSquaresOrbit(
                orbit.dynamics, orbit.variables, orbit.marsden, orbit.optical,
                orbit.tracklets, orbit.radar, orbit.weights, orbit.bwd, orbit.fwd,
                orbit.ores, orbit.rres, newfit, orbit.qs, orbit.Qs
            )
        end
    end
    # Evaluate deltas
    return evalfit(orbit)
end

# Indices and outlier flags of the astrometry fitted at a jtls iteration
@auto_hash_equals struct JTLSSnapshot
    oidxs::Vector{Int}
    omask::Vector{Bool}
    ridxs::Vector{Int}
    rmask::Vector{Bool}
end

JTLSSnapshot() = JTLSSnapshot(Int[], Bool[], Int[], Bool[])

JTLSSnapshot(res::AbstractVector, oidxs::AbstractVector{Int}, ::AbstractVector{Int}) =
    JTLSSnapshot(collect(oidxs), [isoutlier(res[i]) for i in oidxs], Int[], Bool[])

JTLSSnapshot(res::Tuple, oidxs::AbstractVector{Int}, ridxs::AbstractVector{Int}) =
    JTLSSnapshot(collect(oidxs), [isoutlier(res[1][i]) for i in oidxs],
                 collect(ridxs), [isoutlier(res[2][i]) for i in ridxs])

notout(x::JTLSSnapshot) = count(!, x.omask) + count(!, x.rmask)

# Chi-square of the constant terms of a residual, regardless of its outlier flag
function _ctechi2(x::OpticalResidual)
    ξ_α, ξ_δ, W = cte(ra(x)), cte(dec(x)), weight(x)
    return W[1, 1] * ξ_α^2 + 2 * W[1, 2] * ξ_α * ξ_δ + W[2, 2] * ξ_δ^2
end

_ctechi2(x::RadarResidual) = weight(x) * cte(residual(x))^2

# Chi-square of the constant terms of res[idxs], skipping the residuals flagged in
# mask, and the corresponding number of observations
function _ctechi2(::Type{T}, res::AbstractVector, idxs::AbstractVector{Int},
                  mask::AbstractVector{Bool}) where {T <: Real}
    χ2, n = zero(T), 0
    for (i, outlier) in zip(idxs, mask)
        outlier && continue
        χ2 += _ctechi2(res[i])
        n += 1
    end
    return χ2, dof(eltype(res)) * n
end

# Normalized mean square of the constant terms of the residuals fitted at the jtls
# iteration described by s, i.e. the true (non polynomial) nms of that fit evaluated
# at the current expansion point
function _truenms(::Type{T}, res::AbstractVector, s::JTLSSnapshot) where {T <: Real}
    χ2, n = _ctechi2(T, res, s.oidxs, s.omask)
    return χ2 / n
end

function _truenms(::Type{T}, res::Tuple, s::JTLSSnapshot) where {T <: Real}
    χ2_o, n_o = _ctechi2(T, res[1], s.oidxs, s.omask)
    χ2_r, n_r = _ctechi2(T, res[2], s.ridxs, s.rmask)
    return (χ2_o + χ2_r) / (n_o + n_r)
end

# True target function (nms plus eccentricity penalty) of the fit described by s
# evaluated at the current expansion point
function _truetarget(::Type{T}, res::AbstractResidualSet, s::JTLSSnapshot,
                     e::Union{Nothing, TaylorN{T}}, lspenalty::T) where {T <: Real}
    Q = _truenms(T, res, s)
    if lspenalty > 0
        Q += (lspenalty / notout(s)) * eccentricitypenalty(cte(e))
    end
    return Q
end

# Mahalanobis distance between the expansion point (x = 0) of a jtls iteration and
# the least squares solution x, measured with the Gauss-Newton normal matrix of the
# normalized residuals at x. Consistently with `leastsquares!`, the squared distance
# is divided by the number of parameters
function _jtlsdistance(res::AbstractResidualSet{T, TaylorN{T}},
                       x::AbstractVector{T}) where {T <: Real}
    R = gnfactor(normalized_residuals(res), x, eachindex(x))
    return sqrt(sum(abs2, R * x) / length(x))
end

# Whether a jtls iterate has a valid (positive-definite) covariance matrix
function _isvalidjtls(orbit::AbstractOrbit)
    fit = orbit.fit
    return issuccess(fit) && fit.covtype in (:hessian, :gaussnewton) &&
        all(isfinite, sigmas(orbit))
end

# Optical / mixed specializations for jtls

_initialsubsets(od::OpticalODProblem, orbit::AbstractOrbit) =
    (_initialtracklets(od.tracklets, orbit.tracklets)..., nothing, nothing, Int[])

_initialsubsets(od::MixedODProblem, orbit::AbstractOrbit) =
    (_initialtracklets(od.tracklets, orbit.tracklets)..., _initialradar(od, orbit)...)

_isjtlsfit(od::OpticalODProblem, q0, jd0, params::Parameters) =
    !params.jtlsmask || isjtlsfit(od, q0, jd0, params)

# Note: isjtlsfit is not used in the mixed (optical + radar) case
_isjtlsfit(::MixedODProblem, q0, jd0, params::Parameters) = true

_isemptyres(res::AbstractVector) = isempty(res)
_isemptyres(res::Tuple) = any(isempty, res)

_opticalres(res::AbstractVector) = res
_opticalres(res::Tuple) = res[1]

_subres(res::AbstractVector, oidxs::Vector{Int}, ::Vector{Int}) = view(res, oidxs)
_subres(res::Tuple, oidxs::Vector{Int}, ridxs::Vector{Int}) =
    (view(res[1], oidxs), view(res[2], ridxs))

function _addobservations!(
        ::OpticalODProblem, mode::Bool, oidxs, ridxs, fit, lscache, lsmethods,
        trksin, trksout, radarin, radarout, res, x0, params; e = nothing
    )
    oidxs, fit = addoptical!(Val(mode), oidxs, fit, lscache, lsmethods, trksin,
                             trksout, res, x0, params; e)
    return oidxs, ridxs, fit
end

# Note: in the mixed case, all the remaining astrometry is added at once
_addobservations!(od::MixedODProblem, ::Bool, args...; e = nothing) =
    addobservations!(od, args...; e)

_jtlsorbit(od::OpticalODProblem, variables, marsden, oidxs, ridxs, trksin, bwd, fwd,
           res, fit, qs, Qs) = LeastSquaresOrbit(
    od.dynamics, variables, marsden, od.optical[oidxs], copy(trksin), nothing,
    CustomWeights(od.weights, oidxs), bwd, fwd, res[oidxs], nothing, fit, qs, Qs
)

_jtlsorbit(od::MixedODProblem, variables, marsden, oidxs, ridxs, trksin, bwd, fwd,
           res, fit, qs, Qs) = LeastSquaresOrbit(
    od.dynamics, variables, marsden, od.optical[oidxs], copy(trksin), od.radar[ridxs],
    CustomWeights(od.weights, oidxs), bwd, fwd, res[1][oidxs], res[2][ridxs],
    fit, qs, Qs
)

"""
    jtls(od, orbit, params [, mode::Bool]; kwargs...)

Given an orbit determination problem `od`, return a `LeastSquaresOrbit`
computed via the Jet Transport Least Squares method, starting from a
preliminary `orbit`. For a list of parameters, see the `Least Squares`,
`Jet Transport Least Squares` and `Outlier Rejection` sections of
[`Parameters`](@ref).

The `mode` optional argument determines how many tracklets are added
to the fit per iteration, either as much as possible (`true`, default)
or one (`false`). Radar astrometry, if any, is always added as much as
possible.

# Algorithm

Each iteration expands the residuals around the current initial condition,
fits them via [`tryls`](@ref), incrementally adds the remaining astrometry
and, if `outrej`, rejects / recovers outliers. The least squares solution
becomes the next initial condition (expansion point). A new expansion point
is accepted only if the true (i.e. non polynomial) target function of the
previous fit does not increase there; otherwise, the step is halved up to
`jtlsbacktrack` times. The iterations converge when an iteration neither
adds astrometry nor changes the outlier flags, and the Mahalanobis distance
between the expansion point and the least squares solution is below
`jtlsMtol`.

If the iterations do not converge, the last iterate with a positive-definite
covariance matrix is returned; if there is none, a zero orbit is returned.

# Keyword arguments

- `buffer::Union{Nothing, JTLSBuffer}`: pre-allocated memory (default: `nothing`).
"""
function jtls(
        od::AbstractODProblem{D, T}, orbit::AbstractOrbit,
        params::Parameters{T}, mode::Bool = true;
        buffer::Union{Nothing, AbstractJTLSBuffer{D, T}} = nothing
    ) where {D, T <: Real}
    # Set jet transport variables
    Ndof = dof(od)
    Npar = numvars(Val(od.dynamics), params)
    set_od_order(params, Npar)
    # Buffer
    if isnothing(buffer)
        buffer = JTLSBuffer(od, orbit, params)
    end
    # Unpack
    Qtol, Mtol = params.lsQtol, params.lsMtol
    covtype, covrtol = params.covtype, params.covrtol
    @unpack jtlsiter, jtlsMtol, jtlsbacktrack, outrej, lspenalty, eph_su,
            χ2_rec, χ2_rej, fudge, max_per = params
    @unpack orbits, res, Qs, q00s, prbuffer, lscache, orcache = buffer
    # Reference epoch [Julian days TDB]
    jd0 = meanepoch(od) + PE.J2000
    # Jet transport initial condition
    variables = fittedvariables(Ndof, params)
    q0 = jtinitialcondition(od, orbit, jd0, params)
    # Nongravitational model
    marsden = MarsdenModel(orbit, params, variables)
    # Least squares methods
    x0 = zeros(T, Npar)
    lsmethods = _lsmethods(res, x0, 1:Npar)
    e, penalty = lspenalty > 0 ? (zero(TaylorN{T}), zero(TaylorN{T})) : (nothing, nothing)
    # Initial subsets of astrometry for orbit fit
    trksin, trksout, oidxs, radarin, radarout, ridxs = _initialsubsets(od, orbit)
    # Astrometry fitted at the previous iteration and its true target function
    # at the previous expansion point
    snap, Qtrue = JTLSSnapshot(), T(Inf)
    # Last iterate with a positive-definite covariance matrix
    ivalid = 0
    # Jet Transport Least Squares
    TS.evaluate!(q0, x0, view(q00s, :, 1))
    for i in 1:jtlsiter
        local bwd, fwd
        # Accept the new expansion point iff the true target function of the
        # previous fit does not increase; otherwise, backtrack
        accepted = false
        for j in 0:(i == 1 ? 0 : jtlsbacktrack)
            # Halve the step from the previous expansion point
            if j > 0
                q1, q2 = view(q00s, :, i-1), view(q00s, :, i)
                @. q2 = (q1 + q2) / 2
            end
            # Initial conditions
            TS.constant_term!.(q0, view(q00s, :, i))
            # Decide whether q0 is suitable for jtls
            _isjtlsfit(od, q0, jd0, params) || continue
            # Propagation & residuals
            bwd, fwd = propres!(res, od, q0, jd0, params; buffer = prbuffer)
            _isemptyres(res) && continue
            # Eccentricity
            if lspenalty > 0
                _q0_ = equatorial2ecliptic(q0 - eph_su(jd0 - PE.J2000))
                e = eccentricity(_q0_..., μ_S, zero(T))
            end
            # Sufficient decrease (up to roundoff) condition
            if i == 1 || _truetarget(T, res, snap, e, lspenalty) <=
                    Qtrue * (1 + sqrt(eps(T)))
                accepted = true
                break
            end
        end
        accepted || break
        # Astrometry fitted at the beginning of the iteration
        snap0 = JTLSSnapshot(res, oidxs, ridxs)
        # Orbit fit
        subres = _subres(res, oidxs, ridxs)
        if lspenalty > 0
            penalty = (lspenalty / notout(subres)) * eccentricitypenalty(e)
        end
        fit = tryls(subres, x0, lscache, lsmethods; penalty, Qtol, Mtol,
            covtype, covrtol)
        !issuccess(fit) && break
        # Incrementally add observations to fit
        oidxs, ridxs, fit = _addobservations!(od, mode, oidxs, ridxs, fit, lscache,
            lsmethods, trksin, trksout, radarin, radarout, res, x0, params; e)
        subres = _subres(res, oidxs, ridxs)
        # Fitted astrometry and its true target function at the expansion point
        snap = JTLSSnapshot(res, oidxs, ridxs)
        Qtrue = _truetarget(T, res, snap, e, lspenalty)
        # Mahalanobis distance between the expansion point and the fit
        d = _jtlsdistance(subres, fit.x)
        # Covariance matrix in barycentric cartesian coordinates
        fit.Γ .= project(q0[variables], fit)
        # Outlier rejection
        if outrej
            mro = view(outliers(od), oidxs)
            outlier_rejection!(view(_opticalres(res), oidxs), fit.x, fit.Γ, orcache;
                mro, χ2_rec, χ2_rej, fudge, max_per)
        end
        # Update orbit
        orbits[i] = updateorbit(_jtlsorbit(od, variables, marsden, oidxs, ridxs,
            trksin, bwd, fwd, res, fit, q00s[variables, 1:i], Qs[1:i]), lsmethods, params)
        Qs[i] = orbits[i].Qs[end] = nrms(orbits[i])
        _isvalidjtls(orbits[i]) && (ivalid = i)
        # Convergence conditions: the fitted astrometry did not change and the
        # expansion point is statistically indistinguishable from the fit
        if snap0 == JTLSSnapshot(res, oidxs, ridxs) && d < jtlsMtol
            any(isnan, sigmas(orbits[i])) && @warn "Final covariance matrix \
                is not positive-definite"
            return orbits[i]
        end
        # Update initial condition
        TS.evaluate!(q0, fit.x, view(q00s, :, i+1))
    end
    # The iterations did not converge: return the last valid iterate (if any)
    iszero(ivalid) && return zero(eltype(orbits))
    @debug "jtls did not converge, returning iteration $ivalid"
    return orbits[ivalid]
end

"""
    linkage(od, orbit, params; kwargs...)

Fit an orbit to an orbit determination problem `od` by successively
scaling the weights of the observations in `od` with large residuals
with respect to a preliminary `orbit`. For a list of parameters, see
the `Least Squares` section of [`Parameters`](@ref).

# Keyword arguments

- `maxiter::Int`: maximum number of iterations (default: `10`).
"""
function linkage(
        od::OpticalODProblem{D, T, O}, porbit::AbstractOrbit, params::Parameters{T};
        maxiter::Int = 10
    ) where {D, T <: Real, O <: AbstractOpticalVector{T}}
    # Unpack
    @unpack verbose = params
    @unpack tracklets = od
    # Pre-allocate orbit
    orbit = zero(OpticalLeastSquaresOrbit{D, T, T, O})
    # Original covariance matrices
    Γs = copy(covariances(od.weights))
    # Initialize buffer and set of residuals
    Ndof = dof(od)
    jd0 = epoch(porbit) + PE.J2000
    q00 = initialcondition(porbit, jd0, Ndof, params)
    buffer = PropresBuffer(od, q00, jd0, params)
    res = init_residuals(T, od, porbit)
    propres!(res, od, q00, jd0, params; buffer)
    if isempty(res)
        verbose && @warn("Linkage did not converge within the given parameters \
            or could not fit all the astrometry")
        covariances(od.weights) .= Γs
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
        mask[i] = mags[i] > 0
        k = mask[i] ? min(k, mags[i]) : k
    end
    k = k == kmax ? 0 : k - 1
    idxs = opticalindices(view(tracklets, mask))
    # Main cycle
    for i in 1:maxiter
        # Scale down weights (i.e. scale up covariance matrices)
        # Note: the weight matrices of the residuals are assembled from these
        # covariance matrices every time the residuals are computed
        for j in idxs
            covariances(od.weights)[j] = Γs[j] * exp10(T(2k))
        end
        # Jet transport least squares
        if i == 1
            orbit = jtls(od, porbit, params)
        else
            orbit = jtls(od, orbit, params)
        end
        # Break conditions
        if iszero(k) || nrms(orbit) > 10
            if nrms(orbit) < 10 && nobs(orbit) == nobs(od)
                verbose && println(
                    "* Linkage converged in $i iterations to: \n\n",
                    summary(orbit)
                )
            else
                verbose && @warn("Linkage did not converge within the \
                    given parameters or could not fit all the astrometry")
            end
            break
        end
        # Scale up weights
        jd0 = epoch(orbit) + PE.J2000
        q00 = initialcondition(orbit, jd0, Ndof, params)
        propres!(res, od, q00, jd0, params; buffer)
        if isempty(res)
            verbose && @warn("Linkage did not converge within the given parameters \
                or could not fit all the astrometry")
            break
        end
        for (i, trk) in enumerate(tracklets)
            x = maximum(log10chi, view(res, opticalindices(trk)))
            mags[i] = ceil(Int, clamp(x, kmin, kmax))
        end
        k += min(-1, minimum(view(mags, mask)))
        k = max(0, k)
    end
    # Return covariance matrices to original
    covariances(od.weights) .= Γs

    return orbit
end
