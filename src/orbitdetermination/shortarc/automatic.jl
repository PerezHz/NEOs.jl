"""
    AutomaticNominal(; max_range_fraction = 0.1)

Set `nominal = AutomaticNominal()` in [`shortarcod`](@ref) to try an unconstrained
six-parameter fit at the sample epoch. Retain the ensemble in all cases.
Require at least two tracklets, positive residual degrees of freedom, an
acceptable chi-square at the configured significance, negative heliocentric
energy and a positive-definite covariance. The formal geocentric range
uncertainty divided by range must be below `max_range_fraction`.
If each of two disconnected admissible range intervals carries at least
5% of the sample weight, keep the ensemble instead (`:multiple_ranges`).
For statistical, profile and MCMC ranging with a bound prior, check geocentric
ranges at the common epoch.

Also look for local minima by fitting range rate and the four angular
coordinates at 64 logarithmically spaced ranges at the anchor. The
range limits guide the search, not the final unconstrained correction.
`sol.nominal.modes` contains the distinct
bound fits with acceptable chi-square, in increasing chi-square order.
Each entry contains the orbit with its covariance, chi-square (`chi2`)
and fractional range uncertainty (`fraction`). Keep the ensemble
(`:multiple_modes`) if another minimum falls within the two-parameter
delta chi-square threshold at the configured significance. This is a
finite search, not an estimate of the probability of each mode.

Inspect `sol.nominal.status` and `sol.nominal.score` for the decision and
range fraction. [`nominalorbit`](@ref) returns a `LeastSquaresOrbit` or `nothing`.
"""
struct AutomaticNominal <: AbstractNominalSelector
    max_range_fraction::Float64
    function AutomaticNominal(; max_range_fraction = 0.1)
        isfinite(max_range_fraction) && max_range_fraction > 0 ||
            throw(ArgumentError("Expected a positive fractional range uncertainty"))
        return new(max_range_fraction)
    end
end

boundranging(method) = false
boundranging(::ManifoldOfVariations) = true
boundranging(m::SystematicRanging) = m.bound
boundranging(m::StatisticalRanging) = m.prior isa PopulationPrior ||
    (m.prior isa Union{AttributablePrior, BoundedCartesianPrior} && m.prior.bound)
boundranging(m::Union{MCMCRanging, AttributableMCMC, ProfileRanging}) = boundranging(m.initial)

# Use the angles fitted to the entire arc, not just the anchor tracklet.
# Only the heliocentric escape boundary matters outside the MOV.
function rangingintervals(sol::ShortArcSolution, params::Parameters{T}, earth = nothing) where {T}
    if !isnothing(earth)
        state = argmin(x -> x.chi2, orbits(sol)).state
        t, site = jdtdb2dtutc(epoch(sol)), search_observatory_code("500")
        angles = deg2rad.(cartesian2attributable(state - earth)[1:4])
    elseif hasproperty(sol.payload, :region)
        return rangedomain(sol.payload.region)
    elseif hasproperty(sol.payload, :raster)
        nodes = sol.payload.raster.nodes
        isempty(nodes) && return T[]
        anchor = diagnostics(sol).anchor
        t, site = date(anchor), observatory(anchor)
        angles = argmin(x -> x.orbit.chi2, nodes).z[1:4]
    else
        return T[]
    end
    A = AdmissibleRegion(t, angles..., T(NaN), site, Parameters(params; a_max = T(Inf)))
    return rangedomain(A)
end

function rangecomponents(sol::ShortArcSolution, params::Parameters)
    weights = sampleweights(sol)
    isnothing(weights) && return nothing
    method = get(diagnostics(sol), :method, nothing)
    boundranging(method) || return nothing
    # Endpoint ranges and anchor ranges refer to different observers and epochs.
    earth = method isa Union{StatisticalRanging, ProfileRanging, MCMCRanging, AttributableMCMC} ?
        SVector{6}(params.eph_ea(epoch(sol) - JD_J2000)) : nothing
    intervals = rangingintervals(sol, params, earth)
    length(intervals) == 4 && intervals[2] < intervals[3] || return nothing
    method isa SystematicRanging && intervals[3] >= last(method.domain.ρ) && return nothing
    split = (intervals[2] + intervals[3]) / 2
    # Draws and MOV nodes are in sample order. Raster sampling keeps only
    # positive-mass nodes, identified by their original cell indices.
    p = sol.payload
    near = far = zero(split)
    for (i, w) in enumerate(weights)
        ρ = if !isnothing(earth)
            euclid3D(orbits(sol)[i].state - earth)
        elseif method isa ManifoldOfVariations
            p.nodes[i].z[5]
        elseif isnothing(p.origins)
            p.raster.cells[orbits(sol)[i].id].range
        else
            p.origins[i].range
        end
        if ρ < split
            near += w
        else
            far += w
        end
    end
    return (; split, near, far)
end

# The observations, their weights and the reference epoch are the same as
# for ranging. Do not reject a tracklet to make a local solution acceptable.
function shortarccorrection(ctx, seed::ShortArcOrbit{T}) where {T}
    @unpack od, jd, idxs = ctx
    set_od_order(T, 1)
    variables = collect(1:6)
    scale = T(1e-6)
    dq = [scale * TaylorN(T, i, order = 1) for i in variables]
    q = collect(seed.state)
    previous = copy(q)
    params = lighttimeparams(ctx, q)
    buffer = PropresBuffer(od, dq, jd, idxs, params)
    res = init_optical_residuals(TaylorN{T}, od, idxs)
    best = T(Inf)
    for _ in 1:32
        bwd, fwd = propres!(res, od, q .+ dq, jd, params; buffer, idxs)
        (isempty(res) || any(isoutlier, res)) && return nothing
        V = normalized_residuals(res)
        v = cte.(V)
        cost = norm(v)
        isfinite(cost) || return nothing
        if cost > best + T(1e-7)
            @. q = (q + previous) / 2
            continue
        end
        J = TS.jacobian(V)
        all(isfinite, J) || return nothing
        F = qr(J)
        rank(F.R) == 6 || return nothing
        step = F \ v
        all(isfinite, step) || return nothing
        if norm(F.R * step) <= 1e-4 * max(one(T), cost)
            R = scale * inv(UpperTriangular(F.R))
            C = Matrix(Symmetric(R * R'))
            isposdefcov(C) || return nothing
            x = q[1:3] - params.eph_ea(jd - JD_J2000)[1:3]
            fraction = norm(R[1:3,:]' * x) / dot(x, x)
            fit = LeastSquaresFit(true, zeros(T, 6), C, DifferentialCorrections{T})
            # Tracklet indices must refer to the astrometry stored in the orbit.
            optical, tracklets = od.optical, od.tracklets
            if length(idxs) != noptical(od)
                optical = optical[idxs]
                tracklets = reduce_tracklets(optical; satellite_gap = od.satellite_gap)
            end
            orbit = evalfit(LeastSquaresOrbit(od.dynamics, variables, MarsdenModel(params, variables),
                optical, tracklets, nothing, CustomWeights(od.weights, idxs), bwd, fwd, res,
                nothing, fit, reshape(q, 6, 1), [nrms(res, fit)]))
            return (; orbit, fraction, chi2 = cost^2, bound = rangebound(q, ctx))
        end
        best = cost
        copyto!(previous, q)
        q .-= scale .* step
    end
    return nothing
end

# A narrow minimum may receive no draws, even within one admissible
# interval. Look for changes of sign of the derivative of the profile.
function profileseeds!(seeds, sol, ctx)
    isnothing(ctx.anchor) && return
    info = diagnostics(sol)
    method = get(info, :method, nothing)
    if hasproperty(sol.payload, :region)
        lo, hi = extrema(rangedomain(sol.payload.region))
        limits = (-Inf, Inf)
    else
        domain = method isa SystematicRanging ? method.domain : get(info, :domain, nothing)
        isnothing(domain) && return
        lo, hi = domain.ρ
        limits = domain.vρ
    end
    A = RangingFrame(ctx)
    ctx, buffer = rangingbuffer(ctx, A, hi, OpticalGaussian(), map)
    # A linear input grid can include zero, which is not a physical range.
    iszero(lo) && (lo = min(first(DEFAULT_RANGING_DOMAIN.ρ), hi / 64))
    ranges = exp10.(Base.range(log10(lo), log10(hi); length = 64))
    previous = nothing
    for r in ranges
        result = fitrate!(buffer, ctx, A, r, clamp(zero(r), limits...), limits, 10)
        if isnothing(result)
            previous = nothing
            continue
        end
        fit = result.fit
        slope = dot(view(rangejacobian(fit), :, 1), fit.residuals)
        if !isnothing(previous) && previous.slope < 0 <= slope
            best = previous.fit.S < fit.S ? previous.fit : fit
            push!(seeds, ShortArcOrbit(0, best.state, best.S, best.l))
        end
        previous = (; fit, slope)
    end
end

function selectnominal(sol::ShortArcSolution, rule::AutomaticNominal, ctx::ShortArcContext)
    isempty(orbits(sol)) && return emptyselection(sol, :no_members; rule)
    @unpack od, idxs = ctx
    epoch(sol) == ctx.jd && sol.dynamics === od.dynamics && sol.info.mask == idxs ||
        throw(ArgumentError("Expected the observation context used for ranging"))
    ndof = 2length(idxs) - 6
    ndof > 0 || return emptyselection(sol, :degrees_of_freedom; rule)
    count(t -> !isdisjoint(opticalindices(t), idxs), od.tracklets) >= 2 ||
        return emptyselection(sol, :one_tracklet; rule)
    # Use fitted nodes as well as the best draw, which can include
    # conditional angular errors in systematic ranging.
    seeds = [argmin(x -> x.chi2, orbits(sol))]
    if hasproperty(sol.payload, :raster)
        raster = sol.payload.raster
        supported = (x.orbit for (x, w) in zip(raster.nodes, raster.masses) if w > 0)
        isempty(supported) || push!(seeds, argmin(x -> x.chi2, supported))
    end
    profileseeds!(seeds, sol, ctx)
    fits = filter(!isnothing, map(seed -> shortarccorrection(ctx, seed), unique(seeds)))
    isempty(fits) && return emptyselection(sol, :nonconverged; rule)
    sort!(fits; by = x -> x.chi2)
    best = first(fits)
    modes = empty(fits)
    for fit in fits
        cdf(Chisq(ndof), fit.chi2) > ctx.params.significance && break
        fit.bound || continue
        # Several seeds can converge to the same orbit. Compare their
        # states at the common epoch in units of the combined uncertainty.
        duplicate = any(modes) do mode
            dx = fit.orbit() - mode.orbit()
            C = covariance(fit.orbit) + covariance(mode.orbit)
            F = cholesky(Symmetric(C); check = false)
            issuccess(F) && norm(F.L \ dx) <= 1
        end
        duplicate || push!(modes, fit)
    end
    competing = length(modes) > 1 &&
        cdf(Chisq(2), modes[2].chi2 - best.chi2) <= ctx.params.significance
    status = !best.bound ? :unbound :
        isempty(modes) ? :poor_fit :
        competing ? :multiple_modes :
        !(best.fraction < rule.max_range_fraction) ? :uncertain_range : :success
    if status == :success
        components = rangecomponents(sol, ctx.params)
        if !isnothing(components) && min(components.near, components.far) >= 0.05
            status = :multiple_ranges
        end
    end
    if status != :success
        return NominalSelection(status, nothing, :none, rule, best.fraction, epoch(sol), modes)
    end
    return NominalSelection(status, best.orbit, :derived, rule, best.fraction, epoch(sol), modes)
end
