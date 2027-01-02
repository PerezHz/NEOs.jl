"""
    ProfileRanging(; domain, prior = AttributablePrior(domain), trials = 1000, nsigma = 5)

Draw independent importance samples in the coordinates of [`AttributableMCMC`](@ref).
Fit the four angular coordinates and range rate along a logarithmic range grid.
Use the conditional angular covariance to estimate the probability of a bound
orbit near the solar escape speed. This affects only the proposal. Evaluate
the observations, prior and escape condition again for each sampled orbit.

Use the domain and endpoint limits of [`AttributableMCMC`](@ref). The lower
range limit must be positive. As in [`StatisticalRanging`](@ref), `trials`
counts all draws, including those outside the support.
"""
struct ProfileRanging{S <: SystematicRanging,P} <: AbstractShortArcMethod
    initial::S
    prior::P
    trials::Int
    nsigma::Float64
    function ProfileRanging(; domain = DEFAULT_RANGING_DOMAIN, prior = AttributablePrior(domain),
                            trials::Int = 1000, nsigma = 5)
        trials > 0 || throw(ArgumentError("Expected a positive number of trials"))
        grid = MOVGrid(size = (64, 48))
        initial = attributableinitial(domain, prior, grid, nsigma; maxiter = 12)
        return new{typeof(initial),typeof(prior)}(initial, prior, trials, nsigma)
    end
end

Parameters(m::ProfileRanging; kwargs...) = Parameters(m.initial; kwargs...)

# Differentiate along the minimum in rate. At a domain edge the fitted
# rate stays fixed, but the unrestricted minimum still sets the rate density.
function profilenode(fit, line, limits)
    @unpack z, sensitivity, S = fit
    r = z[5]
    slope = limits[1] < line.rate < limits[2] ? line.slope : zero(r)
    tangent = SVector(r, r * slope)
    d = SVector((sensitivity * tangent)..., tangent[2])
    J = rangejacobian(fit)
    dl = -r * dot(fit.residuals, view(J, :, 1))
    width = inv(norm(J * SVector(r, r * line.slope)))
    F = cholesky(Symmetric(fit.covariance); check = false)
    issuccess(F) || return nothing
    L = SMatrix{4,4}(F.L)
    u = log(r)
    volume = log(line.sigma) + sum(log, diag(L)) + 2log(cos(z[2])) + u
    offset = (line.rate - z[6]) / line.sigma
    return (; u, z, S, d, dl, width, L, volume, offset, line.sigma, g = sensitivity[:, 2])
end

# Interpolate the fitted coordinates and log likelihood with their slopes
# in log range. Interpolate the Cholesky factor, not the covariance inverse.
function profilesection(profile, u)
    @unpack nodes, knots = profile
    i = clamp(searchsortedlast(knots, u), 1, length(knots)-1)
    a, b = nodes[i], nodes[i+1]
    h = b.u - a.u
    t = clamp((u - a.u) / h, 0, 1)
    x, y = (1 + 2t) * (1-t)^2, t^2 * (3 - 2t)
    l, r = h * t * (1-t)^2, h * t^2 * (t-1)
    k = SVector(1, 2, 3, 4, 6)
    # Take the short way across zero right ascension.
    dz = b.z[k] - a.z[k]
    z = a.z[k] + y * Base.setindex(dz, rem2pi(dz[1], RoundNearest), 1) + l * a.d + r * b.d
    g = (1-t) * a.g + t * b.g
    L = (1-t) * a.L + t * b.L
    sigma = (1-t) * a.sigma + t * b.sigma
    offset = (1-t) * a.offset + t * b.offset
    logmass = -(x * a.S + y * b.S)/2 + l * a.dl + r * b.dl +
              (1-t) * a.volume + t * b.volume
    return (; z, g, L, sigma, offset, logmass)
end

# Linearize speed minus escape speed in the four standardized angular
# errors. The fitted angular rates also change with range rate.
function escapespeedmodel(A, a, ρ, dz)
    z = SVector(a.z[1], a.z[2], a.z[3], a.z[4], ρ, a.z[5])
    jet = attr2bary(A, z .+ dz)
    J = SMatrix{6,6}(TS.jacobian(jet))
    state = SVector{6}(cte.(jet) .- A.sun)
    r, v = SVector(1, 2, 3), SVector(4, 5, 6)
    pos, vel = state[r], state[v]
    D = J[:, SVector(1, 2, 3, 4)] * a.L
    dv = J[v, :] * SVector(a.g..., 0, 1)
    escape = sqrt(2μ_S / norm(pos))
    gradient = (escape / (2dot(pos, pos))) * (D[r, :]' * pos)
    return (; vel, dv, escape, gradient, angular = D[v, :])
end

function boundprobability(model, delta)
    v = model.vel + delta * model.dv
    speed = norm(v)
    iszero(speed) && return one(speed)
    sigma = norm(model.angular' * (v / speed) + model.gradient)
    iszero(sigma) && return oftype(speed, speed < model.escape)
    return cdf(Normal(), (model.escape - speed) / sigma)
end

function profilebuffer(A::RangingFrame{T}, m) where {T}
    n = 4m.grid.size[2] + 1
    set_od_order(T, 1)
    dz = [TaylorN(T, i, order = 1) for i in 1:6]
    return (; dz, edges = zeros(T, n), cumulative = zeros(T, n))
end

# Concentrate quadrature points on either side of both escape roots.
# If the mean orbit never binds, the two roots coincide at minimum speed.
function rateintegral!(work, A, a, ρ, m, scale)
    @unpack edges, cumulative, dz = work
    lo, hi = m.domain.vρ
    v = a.z[5]
    model = m.bound ? escapespeedmodel(A, a, ρ, dz) : nothing
    left, right = lo, hi
    if !isnothing(model)
        d = dot(model.dv, model.dv)
        if d > 0
            t = -dot(model.vel, model.dv) / d
            radius = sqrt(max(0, (model.escape^2 - sum(abs2, model.vel + t * model.dv)) / d))
            left = clamp(v + t - radius, lo, hi)
            right = clamp(v + t + radius, lo, hi)
        end
    end
    center = (left + right) / 2
    n = m.grid.size[2]
    resize!(edges, 4n+1)
    edges[1], edges[n+1], edges[2n+1], edges[3n+1], edges[end] = lo, left, center, right, hi
    for k in 1:n-1
        t = (k/n)^2
        edges[n+1-k] = left + (lo-left) * t
        edges[n+1+k] = left + (center-left) * t
        edges[3n+1-k] = right + (center-right) * t
        edges[3n+1+k] = right + (hi-right) * t
    end
    # A narrow rate peak can fall between the escape quadrature points.
    # Resolve it without losing the points on either side of the roots.
    span = 6 * scale * a.sigma
    if 2span < hi - lo
        peak = clamp(v + a.offset * a.sigma, lo, hi)
        append!(edges, Base.range(max(lo, peak-span), min(hi, peak+span); length = n+1))
        sort!(edges; alg = QuickSort)
    end
    resize!(cumulative, length(edges))
    for k in 1:length(edges)-1
        width = edges[k+1] - edges[k]
        delta = (edges[k] + edges[k+1])/2 - v
        prob = isnothing(model) ? 1 : boundprobability(model, delta)
        area = width * prob * exp(-0.5 * ((delta/a.sigma - a.offset)/scale)^2)
        cumulative[k+1] = cumulative[k] + area
    end
    return last(cumulative)
end

# Use the very same bin masses for inversion and for the mixture density.
function profilerate!(work, A, a, ρ, m, scale, y)
    @unpack edges, cumulative = work
    mass = rateintegral!(work, A, a, ρ, m, scale)
    lo, hi = m.domain.vρ
    mass > 0 || return lo + (hi-lo) * y, inv(hi-lo)
    f = m.broad
    if y < f
        v = lo + (hi-lo) * (y/f)
        k = searchsortedlast(edges, min(v, prevfloat(hi)))
    else
        u = min(mass * ((y-f)/(1-f)), prevfloat(mass))
        k = searchsortedlast(cumulative, u)
        t = (u - cumulative[k]) / (cumulative[k+1] - cumulative[k])
        v = edges[k] + (edges[k+1] - edges[k]) * t
    end
    density = ((cumulative[k+1] - cumulative[k]) / mass) / (edges[k+1] - edges[k])
    return v, f/(hi-lo) + (1-f) * density
end

function profileproposal(ctx, A, m, work, nchunks, mapchunks)
    lo, hi = m.domain.ρ
    limits = m.domain.vρ
    n = m.grid.size[1]
    ranges = exp.(Base.range(log(lo), log(hi); length = n))
    set_od_order(typeof(ctx.jd), 1)
    parts = mapchunks(Iterators.partition(ranges, cld(n, nchunks))) do chunk
        local buffer = isnothing(work) ? AttributableBuffer(ctx, A) : work
        map(chunk) do r
            result = fitrate!(buffer, ctx, A, r, clamp(zero(r), limits...), limits,
                              m.maxiter; constrained = true)
            isnothing(result) && return nothing
            node = profilenode(result.fit, result.line, limits)
            isnothing(node) && return nothing
            return (; node..., bound = !m.bound || rangebound(result.fit.state, ctx))
        end
    end
    nodes = filter(!isnothing, reduce(vcat, parts))
    length(nodes) >= 2 || return nothing
    # Resolve narrow minima between knots and give each a local proposal.
    best = minimum(x -> x.S, nodes)
    modes = Normal{Float64}[]
    for i in 2:length(nodes)-1
        a = nodes[i]
        a.bound && a.S < best + 30 && nodes[i-1].S > a.S < nodes[i+1].S || continue
        seed = (; a.z, orbit = (; chi2 = a.S))
        correction = correctrange(work, ctx, A, seed, m.domain, 18; gain = -1e-3, tol = 3e-4)
        if !isnothing(correction) && (!m.bound || rangebound(correction.fit.state, ctx))
            line = rateridge(correction.fit)
            node = isnothing(line) ? nothing : profilenode(correction.fit, line, limits)
            if !isnothing(node)
                a = node
                push!(nodes, (; a..., bound = true))
            end
        end
        isfinite(a.width) && a.width > 0 && push!(modes, Normal(a.u, 1.2a.width))
    end
    sort!(nodes; by = x -> x.u)
    unique!(x -> x.u, nodes)
    length(nodes) >= 2 || return nothing
    profile = (; nodes, knots = [x.u for x in nodes])
    # Integrate the conditional rate density at subinterval midpoints.
    edges = Base.range(first(profile.knots), last(profile.knots); length = 12(length(nodes)-1)+1)
    quadrature = profilebuffer(A, m)
    logs = map(1:length(edges)-1) do i
        u = edges[i] + step(edges)/2
        a = profilesection(profile, u)
        mass = rateintegral!(quadrature, A, a, exp(u), m, 1)
        return a.logmass + a.offset^2/2 + log(mass/(a.sigma * sqrt(2π)))
    end
    peak = maximum(logs)
    cumulative = isfinite(peak) ? accumulate(+, exp.(logs .- peak)) : collect(1.0:length(logs))
    cumulative ./= last(cumulative)
    return (; profile..., modes, edges, cumulative)
end

function profilerange(profile, domain, c, y, d, a)
    @unpack edges, cumulative, modes = profile
    lo, hi = log.(domain.ρ)
    # Mix a broad log-uniform draw with the profile and local minima.
    f = min(0.05, 0.45 / max(1, length(modes)))
    mix = 0.9 - f * length(modes)
    if c < 0.1
        u = lo + (hi-lo) * y
    elseif c < 0.1 + f * length(modes)
        i = min(floor(Int, (c-0.1)/f)+1, length(modes))
        u = modes[i].μ + modes[i].σ * a
    else
        i = searchsortedlast(cumulative, y) + 1
        u = edges[i] + step(edges) * d
    end
    density = 0.1/(hi-lo) + f * sum(x -> pdf(x, u), modes; init = 0.0)
    if first(edges) <= u < last(edges)
        i = searchsortedlast(edges, u)
        mass = cumulative[i] - (i == 1 ? 0 : cumulative[i-1])
        density += mix * mass / step(edges)
    end
    return u, density
end

function profiledraw!(score, work, A, m, profile, i, point)
    c, y, d, a, rate, noise = point
    u, density = profilerange(profile, m.domain, c, y, d, a)
    ρ = exp(u)
    first(m.domain.ρ) <= ρ <= last(m.domain.ρ) || return :outside
    section = profilesection(profile, u)
    scale = 1.05
    v, ratepdf = profilerate!(work, A, section, ρ, m, scale, rate)
    center = section.z[SVector(1, 2, 3, 4)] + section.g * (v - section.z[5])
    delta = scale * section.L * noise
    angles = center + delta
    abs(delta[1]) < π && abs(angles[2]) < π/2 || return :outside
    fit = score(chaincoordinates(A, SVector(angles..., ρ, v)))
    fit isa Symbol && return fit
    # The proposal uses RA rate, whereas the target uses east rate.
    # The escape probability enters the proposal only through ratepdf.
    logdet = sum(log, diag(section.L)) + 4log(scale)
    logproposal = log(density) + log(ratepdf) - logdet - 2log(2π) - sum(abs2, noise)/2
    w = fit.logdensity + log(cos(angles[2])) - logproposal
    isfinite(w) || return :weight
    orbit = ShortArcOrbit(i, fit.state, fit.chi2, fit.loglikelihood)
    return (; orbit, w, origin = (; range = ρ, rate = v, fit.first_range, logproposal))
end

"""
    shortarcod(od, [params,] method::ProfileRanging; retry_outlier = false, kwargs...)

Use the same timing, batching, domain extension and nominal selection options
as [`StatisticalRanging`](@ref). Inspect `diagnostics(sol)` for the effective
sample size and `sol.payload.origins` for the sampled anchor ranges and
rates, first topocentric ranges and log proposal densities.

With `retry_outlier = true`, allow a single observation to be held out if
sampling fails or yields fewer than ten effective samples. Require a poor
full fit, a unique successful omission with a residual above five standard
deviations in the full fit, and at least ten effective samples on retry.
Inspect `diagnostics(sol).outlier` for its original index (`nothing` if none)
and `diagnostics(sol).mask` for the indices actually fitted. The input
observations and weights are not modified.
"""
shortarcod(od::OpticalODProblem, method::ProfileRanging; kwargs...) =
    shortarcod(od, Parameters(method), method; kwargs...)

function rangingtrial(od, params, method::ProfileRanging, anchor, timing_sigma, rng, nchunks, mapchunks)
    base, timing_sigma = rangingcontext(od, params, anchor, timing_sigma, nchunks)
    isnothing(base.anchor) && throw(ArgumentError("ProfileRanging requires a ranging anchor"))
    m = method.initial
    A = RangingFrame(base)
    ctx, work = rangingbuffer(base, A, last(m.domain.ρ), OpticalGaussian(), mapchunks)
    endpoints = endpointproposal(ctx, m)
    profile = profileproposal(ctx, A, m, work, nchunks, mapchunks)
    T = typeof(ctx.jd)
    samples, logweights = ShortArcOrbit{T}[], T[]
    origins = NamedTuple{(:range, :rate, :first_range, :logproposal), NTuple{4,T}}[]
    failures = Dict{Symbol,Int}()
    trials = isnothing(profile) ? 0 : method.trials
    if !isnothing(profile)
        # Generate the variates in trial order, independently of batching.
        points = [(rand(rng), rand(rng), rand(rng), randn(rng), rand(rng),
                   SVector(ntuple(_ -> randn(rng), 4))) for _ in 1:trials]
        chunks = Iterators.partition(enumerate(points), cld(trials, nchunks))
        results = mapchunks(chunks) do chunk
            buffer = profilebuffer(A, m)
            score = attributablescore(ctx, A, endpoints, method)
            [profiledraw!(score, buffer, A, m, profile, i, point) for (i, point) in chunk]
        end
        for x in Iterators.flatten(results)
            if x isa Symbol
                failures[x] = get(failures, x, 0) + 1
                continue
            end
            push!(samples, x.orbit)
            push!(logweights, x.w)
            push!(origins, x.origin)
        end
    end
    outside = pop!(failures, :outside, 0)
    weights = isempty(samples) ? nothing : exp.(logweights .- maximum(logweights))
    effective = isnothing(weights) ? nothing : sum(weights)^2 / sum(abs2, weights)
    status = isempty(samples) ? :no_solution : isempty(failures) ? :success : :partial
    # Keep only the starting point for a possible single-mode refit.
    seed = if !isnothing(profile) && length(profile.modes) == 1
        node = argmin(x -> x.S, profile.nodes)
        node.bound ? node.z : nothing
    end
    info = (; status, measure = :cartesian_posterior, method, timing_sigma, mask = ctx.idxs,
             anchor = ctx.anchor, trials, accepted = length(samples), effective, outside,
             failures, bwdoffset = ctx.params.bwdoffset, outlier = nothing, profile_seed = seed)
    return ShortArcSolution(od.dynamics, ctx.jd, samples, info; weights, payload = (; origins)), ctx
end

# Compare omissions in the same frame and at the same epoch. Rebuild the
# anchor and timing weights only for the actual resampling.
function profileoutlier(ctx, params, info)
    idxs = ctx.idxs
    n = length(idxs)
    n >= 5 && info.trials >= 100 && something(info.effective, 0) < 10 || return nothing
    isempty(info.failures) && !isnothing(info.profile_seed) || return nothing
    # The trial context already reserves the light time to the outer edge.
    # The frame adds the light time at the fitted range to the original offset.
    A = RangingFrame(ShortArcContext(ctx.od, params, ctx.anchor, ctx.jd, idxs))
    m = info.method.initial
    function refit(c, z)
        seed = (; z, orbit = (; chi2 = Inf))
        result = correctrange(nothing, c, A, seed, m.domain, 2m.maxiter;
                              tol = 1e-3, angular_atol = 1e-4)
        isnothing(result) && return nothing
        m.bound && !rangebound(result.fit.state, c) && return nothing
        return result.fit
    end
    fit = refit(ctx, info.profile_seed)
    isnothing(fit) && return nothing
    cdf(Chisq(2n - 6), fit.S) > params.significance || return nothing
    # Whitened east residuals precede the north residuals.
    candidate = nothing
    for (i, j) in enumerate(idxs)
        hypot(fit.residuals[i], fit.residuals[i+n]) > 5 || continue
        c = ShortArcContext(ctx.od, params, ctx.anchor, ctx.jd, setdiff(idxs, j))
        trial = refit(c, fit.z)
        isnothing(trial) && return nothing
        cdf(Chisq(2n - 8), trial.S) <= params.significance || continue
        isnothing(candidate) || return nothing
        candidate = j
    end
    return candidate
end

function retryprofile(od, params, ctx, info, anchor; kwargs...)
    i = profileoutlier(ctx, params, info)
    isnothing(i) && return nothing
    w = CustomWeights(od.weights)
    setoutlier!(w, i, true)
    problem = ODProblem(od.dynamics, od.optical, od.tracklets, nothing, w, od.debias, od.satellite_gap)
    if isnothing(anchor)
        isnothing(ShortArcContext(problem, params).anchor) && return nothing
    else
        trk = acceptedtracklet(problem, od.tracklets[anchor], .!outliers(w))
        (isnothing(trk) || !hasvelocity(observatory(trk))) && return nothing
    end
    retry = shortarcod(problem, params, info.method; anchor, kwargs...)
    d = diagnostics(retry)
    d.status == :success && d.effective >= 10 || return nothing
    return ShortArcSolution(retry.dynamics, retry.jd, retry.samples, retry.masses,
                            (; d..., outlier = i), retry.payload, retry.nominal)
end
