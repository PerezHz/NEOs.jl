"""
    AutomaticNominal(; max_range_fraction = 0.1)

Set `nominal = AutomaticNominal()` in [`shortarcod`](@ref) to try an unconstrained
six-parameter fit at the sample epoch. Retain the ensemble in all cases.
Require at least two tracklets, positive residual degrees of freedom, an
acceptable chi-square at the configured significance, negative heliocentric
energy and a positive-definite covariance. The formal geocentric range
uncertainty divided by range must be below `max_range_fraction`.

This is a local precision check, not a test of unimodality or a guarantee
of linear predictions at later epochs. Reconsider it on each new arc.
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

# The observations, their weights and the reference epoch are the same as
# for ranging. Do not reject a tracklet to make a local solution acceptable.
function shortarccorrection(ctx, seed::ShortArcOrbit{T}) where {T}
    @unpack od, jd, params, idxs = ctx
    set_od_order(T, 1)
    variables = collect(1:6)
    scale = T(1e-6)
    dq = [scale * TaylorN(T, i, order = 1) for i in variables]
    q = collect(seed.state)
    previous = copy(q)
    # Allow for light travel time beyond the default short-arc offsets.
    ρ = norm(q[1:3] - params.eph_ea(jd - JD_J2000)[1:3])
    params = Parameters(params; bwdoffset = params.bwdoffset + ρ / c_au_per_day)
    buffer = PropresBuffer(od, dq, jd, params)
    res = init_optical_residuals(TaylorN{T}, od)
    best = T(Inf)
    for _ in 1:32
        bwd, fwd = propres!(res, od, q .+ dq, jd, params; buffer)
        isempty(res) && return nothing
        findall(!isoutlier, res) == idxs || return nothing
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
            orbit = evalfit(LeastSquaresOrbit(od.dynamics, variables, MarsdenModel(params, variables),
                od.optical, od.tracklets, nothing, CustomWeights(od.weights), bwd, fwd, res,
                nothing, fit, reshape(q, 6, 1), [nrms(res, fit)]))
            return (; orbit, fraction, chi2 = cost^2, bound = rangebound(q, ctx))
        end
        best = cost
        copyto!(previous, q)
        q .-= scale .* step
    end
    return nothing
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
    best = nothing
    for seed in unique(seeds)
        fit = shortarccorrection(ctx, seed)
        isnothing(fit) && continue
        if isnothing(best) || fit.chi2 < best.chi2
            best = fit
        end
    end
    isnothing(best) && return emptyselection(sol, :nonconverged; rule)
    status = !best.bound ? :unbound :
        cdf(Chisq(ndof), best.chi2) > ctx.params.significance ? :poor_fit :
        !(best.fraction < rule.max_range_fraction) ? :uncertain_range : :success
    if status != :success
        return NominalSelection(status, nothing, :none, rule, best.fraction, epoch(sol))
    end
    return NominalSelection(status, best.orbit, :derived, rule, best.fraction, epoch(sol))
end
