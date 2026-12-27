# The observation set is fixed for a solve, including when a trial fails.
struct ShortArcContext{O, P, A, T}
    od::O
    params::P
    anchor::A
    jd::T
    idxs::Vector{Int}
end

function shortarctracklet(obs, ids, tod)
    return OpticalTracklet((; date = date.(obs), ra = ra.(obs), dec = dec.(obs),
        observatory = observatory.(obs), mag = mag.(obs), indices = ids,
        timeofday = fill(tod, length(ids))))
end

# Recompute the motion if only part of the tracklet is used.
function acceptedtracklet(od, trk, mask)
    ids = filter(j -> mask[j], opticalindices(trk))
    obs = view(od.optical, ids)
    length(ids) > 1 && date(first(obs)) != date(last(obs)) || return nothing
    length(ids) == nobs(trk) && return trk
    return shortarctracklet(obs, ids, trk.timeofday)
end

function timingweights(od::OpticalODProblem{D,T}, timing_sigma) where {D,T}
    σ = if timing_sigma === :reported
        T[o isa OpticalADES && !isnan(o.rmstime) ? o.rmstime : 0 for o in od.optical]
    elseif timing_sigma isa Real
        fill(T(timing_sigma), noptical(od))
    elseif timing_sigma isa AbstractVector{<:Real}
        length(timing_sigma) == noptical(od) ||
            throw(DimensionMismatch("Expected one timing uncertainty per optical observation"))
        collect(T, timing_sigma)
    else
        throw(ArgumentError("Expected :reported or timing uncertainties in seconds"))
    end
    all(x -> isfinite(x) && x >= 0, σ) ||
        throw(ArgumentError("Expected finite nonnegative timing uncertainties"))
    w = CustomWeights(od.weights)
    mask = .!outliers(od)
    σ[.!mask] .= 0
    for trk in od.tracklets
        ids = opticalindices(trk)
        all(iszero, view(σ, ids)) && continue
        t = acceptedtracklet(od, trk, mask)
        if isnothing(t)
            σ[ids] .= 0
            continue
        end
        # Fixed tangent-plane rate [arcsec/sec], independent of the trial orbit.
        v = rad2arcsec(one(T)) / daysec * SVector(t.vra * cos(t.dec), t.vdec)
        for i in opticalindices(t)
            iszero(σ[i]) && continue
            Γ = covariances(w, i) + σ[i]^2 * (v * v')
            all(isfinite, Γ) && isposdefcov(Γ) ||
                throw(ArgumentError("Invalid timing covariance at observation $i"))
            covariances(w)[i] = Γ
        end
    end
    return w, σ
end

"""
    ShortArcContext(od, params; anchor = nothing, prefer_full_arc = false)

Use the midpoint of the accepted receiving epochs [JD TDB] as the common
epoch. Use the first tracklet with distinct observing times and a known
observer velocity, or specify its index in `od.tracklets`.
If no tracklet is selected automatically and all accepted positions are
from one satellite without velocities, use a geocentric range and range rate.
With `prefer_full_arc = true`, combine the accepted satellite observations
also when a pair supplies an estimated velocity but spans only part of the
arc. Use the combined tracklet's velocity if available before falling back
to the geocenter.
"""
function ShortArcContext(od::OpticalODProblem, params::Parameters; anchor = nothing,
                         prefer_full_arc::Bool = false)
    dof(od) == 6 || throw(ArgumentError("Expected a six-dimensional dynamical model"))
    mask = .!outliers(od)
    idxs = findall(mask)
    isempty(idxs) && throw(ArgumentError("No accepted observations"))
    obs = view(od.optical, idxs)
    t0, tf = minmaxdates(obs)
    jd = (dtutc2jdtdb(t0) + dtutc2jdtdb(tf)) / 2
    if !isnothing(anchor)
        anchor isa Int && checkbounds(Bool, od.tracklets, anchor) ||
            throw(ArgumentError("Invalid anchor index"))
    end
    site = observatory(first(obs))
    satellite_arc = isnothing(anchor) && t0 < tf && issatellite(site) &&
        all(o -> o.code == site.code && hascoord(o) && !hasvelocity(o), observatory.(obs))
    candidates = isnothing(anchor) ? eachindex(od.tracklets) : (anchor,)
    for i in candidates
        trk = acceptedtracklet(od, od.tracklets[i], mask)
        isnothing(trk) && continue
        hasvelocity(observatory(trk)) || continue
        # A short pair can supply the satellite velocity but give a poor
        # angular rate for the boundary of the admissible region.
        if prefer_full_arc && satellite_arc && nobs(trk) == 2 &&
           minmaxdates(view(od.optical, opticalindices(trk))) != (t0, tf)
            break
        end
        return ShortArcContext(od, params, trk, jd, idxs)
    end
    isnothing(anchor) || throw(ArgumentError("Unusable anchor tracklet"))
    if satellite_arc
        t = shortarctracklet(obs, idxs, TimeOfDay(:satellite, t0, tf, 0))
        if prefer_full_arc && hasvelocity(observatory(t))
            return ShortArcContext(od, params, t, jd, idxs)
        end
        # Only the ranging coordinates are geocentric. Use the apparent motion
        # as an initial guess and retain the satellite positions in the residuals.
        geo = search_observatory_code("500")
        anchor = OpticalTracklet(geo, TimeOfDay(geo, date(t)), date(t), t.ra, t.dec,
                                 t.vra, t.vdec, t.mag, t.nobs, t.indices)
    end
    return ShortArcContext(od, params, anchor, jd, idxs)
end

"""Independent Gaussian optical residuals with the full per-observation covariance."""
struct OpticalGaussian end

"""
    loglikelihood(::OpticalGaussian, res, ctx)

Log density of the accepted O-C residuals [arcsec]. Include the normalization
because observer position uncertainties can change the weights with range.
Return minus infinity if any required observation was lost.
"""
function loglikelihood(::OpticalGaussian, res::AbstractVector{<:OpticalResidual}, ctx::ShortArcContext)
    length(res) == length(ctx.idxs) || return -Inf
    l = -length(res) * log(2π)
    for r in res
        isoutlier(r) && return -Inf
        F = cholesky(Symmetric(weight(r)); check = false)
        issuccess(F) || return -Inf
        l += (logdet(F) - cte(chi2(r))) / 2
    end
    return isfinite(l) ? l : -Inf
end

# A state at the common epoch may require more light time than the
# short-arc propagation offset allows.
function lighttimeparams(ctx::ShortArcContext, state)
    ρ = norm(state[1:3] - ctx.params.eph_ea(ctx.jd - JD_J2000)[1:3])
    return Parameters(ctx.params; bwdoffset = ctx.params.bwdoffset + ρ / c_au_per_day)
end

function loglikelihood(model, state::AbstractVector{<:Real}, ctx::ShortArcContext)
    length(state) == 6 || throw(DimensionMismatch("Expected a six-dimensional state"))
    all(isfinite, state) || return -Inf
    _, _, res = propres(ctx.od, collect(state), ctx.jd, lighttimeparams(ctx, state); idxs = ctx.idxs)
    return loglikelihood(model, res, ctx)
end

"""
    to_state(A::AdmissibleRegion, z, ctx)

Convert (RA, Dec, RA rate, Dec rate, range, range rate) [rad, rad/day,
au, au/day] to a barycentric equatorial state at the common epoch. The
initial state refers to emission, not reception. Return `nothing` for
invalid coordinates or an unsuccessful propagation.
"""
function to_state(A::AdmissibleRegion, z, ctx::ShortArcContext)
    length(z) == 6 || throw(DimensionMismatch("Expected six attributable elements"))
    !iszero(A) && all(isfinite, cte.(z)) && cte(z[5]) > 0 && abs(cte(z[2])) < π/2 ||
        return nothing
    q = attr2bary(A, z)
    t = dtutc2jdtdb(date(A)) - z[5] / c_au_per_day
    dt = ctx.jd - cte(t)
    tlim = minmax(cte(t), ctx.jd) .- JD_J2000
    buffer = PropagationBuffer(ctx.od.dynamics, q, cte(t), tlim, ctx.params)
    if t isa TaylorN
        emissionstate!(q, t, ctx.od.dynamics, buffer)
    end
    iszero(dt) && return q
    sol = _propagate(ctx.od.dynamics, q, cte(t), dt / yr, buffer, ctx.params)
    target = ctx.jd - JD_J2000
    issuccessfulprop(sol, target; tol = ctx.params.coeffstol) || return nothing
    return sol(target)
end

# Refer a first-order jet at a varying emission epoch to its constant epoch:
# the initial-state differential is dx - f(x,t) dt.
function emissionstate!(q, t::TaylorN, dynamics, buffer)
    TS.order(t) == 1 || throw(ArgumentError("Expected first-order derivatives"))
    buffer.dparams.jd0 = cte(t)
    x = [Taylor1([v], 1) for v in q]
    dx = similar(x)
    dynamics(dx, x, buffer.dparams, Taylor1(typeof(cte(t)), 1))
    dt = t - cte(t)
    for i in eachindex(q)
        q[i] -= cte(cte(dx[i])) * dt
    end
    return q
end

function stateandlogjac(A::AdmissibleRegion, z::AbstractVector{T}, ctx::ShortArcContext) where {T <: Real}
    length(z) == 6 || throw(DimensionMismatch("Expected six attributable elements"))
    scale = min(one(T), z[5])
    scale > 0 || return nothing, -Inf
    set_od_order(T, 1)
    x = to_state(A, [z[i] + scale * TaylorN(T, i, order = 1) for i in 1:6], ctx)
    isnothing(x) && return nothing, -Inf
    return cte.(x), first(logabsdet(TS.jacobian(x))) - 6log(scale)
end

"""Log absolute Jacobian of [`to_state`](@ref) in physical attributable coordinates."""
logabsdetjac(A::AdmissibleRegion, z::AbstractVector, ctx::ShortArcContext) =
    last(stateandlogjac(A, z, ctx))

"""Flat density per unit range and range rate within finite limits [au, au/day]."""
struct FlatRangePrior{T}
    ρ::Tuple{T, T}
    vρ::Tuple{T, T}
    function FlatRangePrior(ρ::Tuple{T, T}, vρ::Tuple{T, T}) where {T <: Real}
        all(isfinite, (ρ..., vρ...)) && 0 <= ρ[1] < ρ[2] && vρ[1] < vρ[2] ||
            throw(ArgumentError("Invalid range or range-rate limits"))
        return new{T}(ρ, vρ)
    end
end

insupport(p::FlatRangePrior, s, ctx) = length(s) == 2 &&
    p.ρ[1] <= s[1] <= p.ρ[2] && p.vρ[1] <= s[2] <= p.vρ[2]

"""
    PowerLawRangePrior(domain::FlatRangePrior, exponent)

Density proportional to range raised to `exponent` per au and au/day on
`domain`. Use -1 for uniform log range and 0 for uniform range. Nonzero
exponents require a strictly positive lower range limit.
"""
struct PowerLawRangePrior{T,K}
    domain::FlatRangePrior{T}
    exponent::K
    function PowerLawRangePrior(domain::FlatRangePrior{T}, exponent::K) where {T,K <: Real}
        isfinite(exponent) || throw(ArgumentError("Expected a finite exponent"))
        iszero(exponent) || first(domain.ρ) > 0 ||
            throw(ArgumentError("Expected a positive lower range limit"))
        new{T,K}(domain, exponent)
    end
end

insupport(p::PowerLawRangePrior, s, ctx) = insupport(p.domain, s, ctx)

function logprior(p::PowerLawRangePrior, s, ctx)
    insupport(p, s, ctx) || return -Inf
    return iszero(p.exponent) ? 0.0 : p.exponent * log(s[1])
end

"""Flat Cartesian density on a heliocentric shell and velocity ball [au, au/day]."""
struct BoundedCartesianPrior{T}
    rmin::T
    rmax::T
    vmax::T
    bound::Bool
    function BoundedCartesianPrior(; rmin, rmax, vmax, bound::Bool = false)
        a, b, v = promote(rmin, rmax, vmax)
        0 <= a < b && 0 < v && isfinite(b) && isfinite(v) ||
            throw(ArgumentError("Invalid heliocentric limits"))
        return new{typeof(a)}(a, b, v, bound)
    end
end

function insupport(p::BoundedCartesianPrior, state, ctx::ShortArcContext)
    x = state .- ctx.params.eph_su(ctx.jd - JD_J2000)
    r, v = norm(view(x, 1:3)), norm(view(x, 4:6))
    return p.rmin <= r <= p.rmax && v <= p.vmax && (!p.bound || r * v^2 < 2μ_S)
end

"""Log prior up to a constant in the prior's native coordinates."""
logprior(p::Union{FlatRangePrior, BoundedCartesianPrior}, x, ctx) =
    insupport(p, x, ctx) ? 0.0 : -Inf
