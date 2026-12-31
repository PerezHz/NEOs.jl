"""
    SystematicRanging(; grid, domain, prior = domain, bound = true, sampler = :importance,
                      samples = 1000, maxtrials = 10samples, conditional = true,
                      broad = 0.02, chi = 5, maxiter = 10, proposal_dynamics = nothing)

Fit the four angular coordinates at fixed topocentric range and range rate.
The prior weights the profile likelihood in physical range and range rate,
not the six-dimensional Cartesian density. Use `PowerLawRangePrior(domain, k)`
for a density proportional to range raised to k.
The default prior is uniform per au and au/day on
`FlatRangePrior((0.0001, 5.0), (-0.05, 0.05))`. By default assign zero mass
to heliocentrically unbound *fits*, before drawing the angles. The magnitude
and semimajor axis limits of the admissible region do not apply.

Use a 48 by 48 adaptive [`MOVGrid`](@ref) by default. The `chi` threshold
controls refinement only. For `:importance`, draw continuous points from
the raster mixed with a fraction `broad` of uniform proposals, refit each
point and correct for the proposal density. When `bound = true`, also sample
cells with unbound centers next to bound fits, testing each draw for
boundness after refitting. With adaptive sampling, fixed
weights and a flat prior, also try a local correction of the best fitted
node. If the likelihood increases at least tenfold, draw 75% of the points
from a Gaussian about the corrected minimum and 25% from the original
proposal. If this correction fails and only one coarse range column was
selected, try fitting the rate at each range. Use the same mixture to
follow a narrow correlation extending beyond the refined interval if
the likelihood improves at least tenfold over the coarse grid. If neither
proposal applies, also use the Gaussian when the local correction converges
and the marginal uncertainty in topocentric range is below 10% of the range.
For such narrow fits, search the range profile for additional minima and
divide the local proposal equally among the distinct, competitive fits.
Use `broad = 1` for uniform proposals alone.

For `:importance`, set `proposal_dynamics` to a six-dimensional dynamical
model such as [`sunearthmoon!`](@ref) to build and refine the proposal grid.
By default use the dynamics of the orbit determination problem. In either
case refit each draw and compute its weight with the original dynamics.

Use `:rejection` for uniform proposals with acceptance probability
exp(-χ²/2) under fixed Gaussian
weights and the flat prior. Both methods draw conditional Gaussian angular
errors unless `conditional = false`. Use `:raster` for the weighted fitted
nodes alone. No surface or conditional covariance determinant is applied.
"""
struct SystematicRanging{P,D} <: AbstractShortArcMethod
    grid::MOVGrid
    domain::FlatRangePrior{Float64}
    prior::P
    bound::Bool
    sampler::Symbol
    samples::Int
    maxtrials::Int
    conditional::Bool
    broad::Float64
    chi::Float64
    maxiter::Int
    proposal_dynamics::D
    function SystematicRanging(; grid = MOVGrid(size = (48, 48), adaptive = true),
                               domain = FlatRangePrior((0.0001, 5.0), (-0.05, 0.05)),
                               prior = domain, bound = true, sampler = :importance,
                               samples::Int = 1000, maxtrials::Int = 10samples,
                               conditional = true, broad = 0.02, chi = 5, maxiter::Int = 10,
                               proposal_dynamics = nothing)
        sampler in (:importance, :rejection, :raster) || throw(ArgumentError("Unknown sampler"))
        if !isnothing(proposal_dynamics)
            sampler == :importance ||
                throw(ArgumentError("Proposal dynamics require importance sampling"))
            model = Val(proposal_dynamics)
            applicable(dof, model) && dof(model) == 6 ||
                throw(ArgumentError("Expected a six-dimensional proposal model"))
        end
        prior = rangeprior(prior)
        sampler == :rejection && prior != domain &&
            throw(ArgumentError("Rejection requires a flat prior on the search domain"))
        grid.scale == :log && first(domain.ρ) <= 0 &&
            throw(ArgumentError("Logarithmic ranges must be positive"))
        0 < broad <= 1 && 0 < samples <= maxtrials ||
            throw(ArgumentError("Invalid sample count or uniform fraction"))
        isfinite(chi) && chi > 0 && maxiter > 0 || throw(ArgumentError("Invalid fit limits"))
        new{typeof(prior),typeof(proposal_dynamics)}(grid, domain, prior, bound, sampler,
            samples, maxtrials, conditional, broad, chi, maxiter, proposal_dynamics)
    end
end

Parameters(::SystematicRanging; kwargs...) = Parameters(ManifoldOfVariations(); kwargs...)

# Test the fitted state at the common epoch, not the initial angular guess.
function rangebound(state, ctx)
    x = state .- ctx.params.eph_su(ctx.jd - JD_J2000)
    return norm(view(x, 1:3)) * sum(abs2, view(x, 4:6)) < 2μ_S
end

function rangeprofile(node, ctx, method)
    bound = rangebound(node.orbit.state, ctx)
    lp = logprior(method.prior, (node.z[5], node.z[6]), ctx)
    logdensity = node.orbit.loglikelihood + lp
    score = method.bound && !bound ? -Inf : logdensity
    return (; score, bound, logdensity)
end

# A cell centered on an unbound fit can straddle the escape boundary.
# For the proposal only, use half the smaller of its density and the
# largest density of a touching bound cell. Only extend one cell out.
function boundaryproposals!(logs, cells, nodes, profile)
    # Within each pass both range edges are ordered. Use physical edges
    # across the coarse and fine grids, including staggered rate intervals.
    dr = 16eps(maximum(c -> c.right, cells))
    dv = 16eps(maximum(c -> max(abs(c.bottom), abs(c.top)), cells))
    for pass in 1:2
        idxs = findall(i -> nodes[i].pass == pass && isfinite(profile[i].score),
                       eachindex(nodes))
        isempty(idxs) && continue
        left = [cells[nodes[i].orbit.id].left for i in idxs]
        right = [cells[nodes[i].orbit.id].right for i in idxs]
        for (i, p) in enumerate(profile)
            (p.bound || !isfinite(p.logdensity)) && continue
            c = cells[nodes[i].orbit.id]
            lo = searchsortedfirst(right, c.left - dr)
            hi = searchsortedlast(left, c.right + dr)
            best = -Inf
            for k in lo:hi
                j = idxs[k]
                t = cells[nodes[j].orbit.id]
                max(c.bottom, t.bottom) <= min(c.top, t.top) + dv || continue
                best = max(best, profile[j].score)
            end
            isfinite(best) || continue
            logs[i] = max(logs[i], min(p.logdensity, best) + log(c.area / 2))
        end
    end
    return logs
end

function localrangemode(correction)
    @unpack fit, R = correction
    # Broaden the proposal, but compare modes with the fitted covariance.
    C = Symmetric(R * R')
    Σ = 1.5^2 * C
    all(isfinite, Σ) && isposdef(Σ) || return nothing
    z = fit.z[5:6]
    return (; z, fit.S, C, dist = MvNormal(collect(z), Σ))
end

# Compare the separation in units of the combined uncertainty.
function samemode(dx, C)
    F = cholesky(Symmetric(C); check = false)
    return issuccess(F) && norm(F.L \ dx) <= 1
end

# Correct only the proposal, leaving the raster and target density intact.
function localrangeproposal(correction, seed, work, ctx, A, method, narrow)
    mode = localrangemode(correction)
    isnothing(mode) && return nothing
    modes = [mode]
    if narrow
        buffer = isnothing(work) ? AttributableBuffer(ctx, A) : work
        domain = method.domain
        # Resolve angles to the same precision as the range correction.
        # Smaller steps can stall on roundoff and erase a profile bracket.
        tol = 1e-3
        foreachprofileminimum(buffer, ctx, A, domain.ρ..., domain.vρ, method.maxiter;
                              angular_atol = tol) do a, b
            # The better endpoint may fail to converge. Try the other
            # side of the bracket before discarding this minimum.
            for x in (a, b)
                node = (; x.z, orbit = (; chi2 = x.S))
                c = correctrange(buffer, ctx, A, node, domain, method.maxiter;
                                 bound = method.bound, gain = -1e-3, tol, angular_atol = tol)
                isnothing(c) && continue
                method.bound && !rangebound(c.fit.state, ctx) && continue
                candidate = localrangemode(c)
                isnothing(candidate) && continue
                duplicate = any(m -> samemode(candidate.z - m.z, candidate.C + m.C), modes)
                duplicate || push!(modes, candidate)
                break
            end
        end
    end
    best = minimum(m -> m.S, modes)
    components = [m.dist for m in modes if m.S <= best + method.chi^2]
    dist = length(components) == 1 ? only(components) : MixtureModel(components)
    return (; dist, fraction = 0.75, chi2 = best, seed = seed.orbit.id)
end

# Within each column draw uniformly in physical range and follow the
# fitted rate at that range, with the same broadening as the local fit.
struct RateProposal{T}
    ranges::Vector{Uniform{T}}
    lines::Vector{MOVRidge{T}}
    cdf::Vector{T}
end

function Base.rand(rng::AbstractRNG, p::RateProposal)
    i = searchsortedlast(p.cdf, rand(rng)) + 1
    r = rand(rng, p.ranges[i])
    line = p.lines[i]
    return r, rand(rng, Normal(line(r), 1.5 * line.sigma))
end

function pdf(p::RateProposal, x::AbstractVector)
    r, v = x
    for (i, interval) in enumerate(p.ranges)
        minimum(interval) <= r < maximum(interval) || continue
        line = p.lines[i]
        mass = i == 1 ? p.cdf[i] : p.cdf[i] - p.cdf[i-1]
        return mass * pdf(interval, r) * pdf(Normal(line(r), 1.5 * line.sigma), v)
    end
    return zero(r)
end

# Correct only the rate. Refit the angles at each step, as in correctrange.
function fitrate!(buffer, ctx, A, r, v, limits, maxiter; constrained = false, angular_atol = 0)
    lo, hi = limits
    for _ in 1:maxiter
        fit = fitattributable!(buffer, ctx, A, r, v; maxiter, angular_atol)
        fit isa Symbol && return nothing
        line = rateridge(fit)
        isnothing(line) && return nothing
        constrained || lo < line.rate < hi || return nothing
        rate = clamp(line.rate, lo, hi)
        tol = constrained ? min(1e-3 * line.sigma, 1e-6) : 1e-3 * line.sigma
        abs(rate - v) <= tol && return (; fit, line)
        v = rate
    end
    return nothing
end

# A narrow minimum may receive no draws, even within one admissible
# interval. Bracket it by a change of sign in the profile derivative.
function foreachprofileminimum(f, buffer, ctx, A, lo, hi, limits, maxiter; angular_atol = 0)
    # A linear input grid can include zero, which is not a physical range.
    iszero(lo) && (lo = min(first(DEFAULT_RANGING_DOMAIN.ρ), hi / 64))
    ranges = exp10.(Base.range(log10(lo), log10(hi); length = 64))
    previous = nothing
    for r in ranges
        result = fitrate!(buffer, ctx, A, r, clamp(zero(r), limits...), limits, maxiter;
                          angular_atol)
        if isnothing(result)
            previous = nothing
            continue
        end
        fit = result.fit
        slope = dot(view(rangejacobian(fit), :, 1), fit.residuals)
        if !isnothing(previous) && previous.slope < 0 <= slope
            a, b = previous.fit, fit
            a.S < b.S ? f(a, b) : f(b, a)
        end
        previous = (; fit, slope)
    end
end

function fitrate!(buffer, ctx, A, method, seed)
    limits = method.domain.vρ
    result = fitrate!(buffer, ctx, A, seed.z[5], seed.z[6], limits, method.maxiter)
    isnothing(result) && return nothing
    @unpack fit, line = result
    method.bound && !rangebound(fit.state, ctx) && return nothing
    lo, hi = limits
    j = ceil(Int, (fit.z[6]-lo) / (hi-lo) * method.grid.size[2])
    return (; seed.i, j, fit.z, fit.S, line, id = seed.orbit.id)
end

function rateproposal(work, ctx, A, method, seeds, cells, box, refined, best, nchunks, mapchunks)
    chunks = Iterators.partition(seeds, cld(length(seeds), nchunks))
    results = mapchunks(chunks) do chunk
        buffer = isnothing(work) ? AttributableBuffer(ctx, A) : work
        [fitrate!(buffer, ctx, A, method, seed) for seed in chunk]
    end
    fits = filter(!isnothing, reduce(vcat, results))
    isempty(fits) && return nothing
    seed = argmin(x -> x.S, fits)
    best - seed.S >= 2log(10) || return nothing
    filter!(x -> x.S <= seed.S + method.chi^2, fits)
    length(fits) >= 2 || return nothing
    grid = method.grid
    a, b = grid.scale == :log ? exp10.(refined[1:2]) : refined[1:2]
    any(x -> !(a <= x.z[5] <= b), fits) || return nothing
    bounds = refinedbounds(box, fits, grid)
    isnothing(movridge(seed.line, bounds, grid, method.chi, fits)) && return nothing

    # Integrate the Gaussian approximation in rate over each range bin.
    # This changes only the proposal, not the target density.
    ranges = [Uniform(cells[x.id].left, cells[x.id].right) for x in fits]
    masses = [(maximum(r) - minimum(r)) * x.line.sigma * exp((seed.S - x.S)/2)
              for (x, r) in zip(fits, ranges)]
    cumulative = cumsum(masses)
    isfinite(last(cumulative)) && last(cumulative) > 0 || return nothing
    cumulative ./= last(cumulative)
    dist = RateProposal(ranges, [x.line for x in fits], cumulative)
    return (; dist, fraction = 0.75, chi2 = seed.S, seed = seed.id)
end

function rangingraster(ctx, A, method, work, failures, nchunks, mapchunks)
    grid, domain = method.grid, method.domain
    r = grid.scale == :log ? log10.(domain.ρ) : domain.ρ
    box = (r..., domain.vρ...)
    cells = movcells(nothing, grid, box)
    nodes = MOVNode{typeof(ctx.jd)}[]
    fitcells!(nodes, failures, work, ctx, A, method, OpticalGaussian(), cells, 0,
              grid.size[2], 1, 1, nchunks, mapchunks)
    active = trues(length(cells))
    ridge = nothing
    refined = nothing
    adaptive = grid.adaptive && method.sampler == :importance && method.broad < 1 &&
        method.prior == domain && length(ctx.idxs) >= 3 &&
        all(i -> isnothing(poscov(ctx.od.optical[i])), ctx.idxs)
    seeds = empty(nodes)
    if grid.refine && !isempty(nodes)
        supported = filter(x -> isfinite(rangeprofile(x, ctx, method).score), nodes)
        isempty(supported) && (supported = nodes)
        seed = argmin(x -> x.orbit.chi2, supported)
        candidates = filter(x -> x.orbit.chi2 <= seed.orbit.chi2 + method.chi^2, supported)
        if adaptive && seed.orbit.chi2 > 2log(10) && all(x -> x.i == seed.i, candidates)
            # Keep one starting point per column before replacing coarse cells.
            for x in nodes
                if isempty(seeds) || last(seeds).i != x.i
                    push!(seeds, x)
                elseif x.orbit.chi2 < last(seeds).orbit.chi2
                    seeds[end] = x
                end
            end
        end
        refined = refinedbounds(box, candidates, grid)
        if grid.adaptive && length(ctx.idxs) >= 3
            ridge = rangingridge(work, ctx, A, seed, OpticalGaussian(), method, refined, candidates)
        end
        finegrid = ridgegrid(grid, ridge)
        fine = movcells(nothing, finegrid, refined, ridge)
        # Replace whole coarse cells, retaining the tails outside the zoom.
        # Keep the original IDs so each fit indexes its physical cell.
        a, b, lo, hi = refined
        for (k, c) in enumerate(cells)
            u = grid.scale == :log ? log10(c.range) : c.range
            active[k] = !(a <= u <= b && lo <= c.rate <= hi)
        end
        filter!(x -> active[x.orbit.id], nodes)
        fitcells!(nodes, failures, work, ctx, A, method, OpticalGaussian(), fine, length(cells),
                  finegrid.size[2], 1, 2, nchunks, mapchunks)
        append!(active, trues(length(fine)))
        append!(cells, fine)
    end
    profile = [rangeprofile(x, ctx, method) for x in nodes]
    logs = [p.score + log(x.area) for (x, p) in zip(nodes, profile)]
    peak = maximum(logs; init = -Inf)
    masses = isfinite(peak) ? exp.(logs .- peak) : zeros(length(nodes))
    isfinite(peak) && (masses ./= sum(masses))
    # Even cells with a failed fit at the center can contain valid orbits.
    probs = [active[k] ? c.area : 0.0 for (k, c) in enumerate(cells)]
    probs ./= sum(probs)
    if isfinite(peak)
        weights = masses
        if method.bound && method.sampler == :importance && method.broad < 1
            weights = boundaryproposals!(logs, cells, nodes, profile)
            weights .= exp.(weights .- maximum(weights))
            weights ./= sum(weights)
        end
        probs .*= method.broad
        for (x, w) in zip(nodes, weights)
            probs[x.orbit.id] += (1 - method.broad) * w
        end
    end
    edge = 0.0
    for (x, w) in zip(nodes, masses)
        c = cells[x.orbit.id]
        if c.left ≈ first(domain.ρ) || c.right ≈ last(domain.ρ) ||
           c.bottom ≈ first(domain.vρ) || c.top ≈ last(domain.vρ)
            edge += w
        end
    end
    best = minimum((x.orbit.chi2 for (x, p) in zip(nodes, profile) if p.bound); init = Inf)
    unbound = minimum((x.orbit.chi2 for (x, p) in zip(nodes, profile) if !p.bound); init = Inf)
    proposal = nothing
    if adaptive && isfinite(peak)
        idx = argmax(i -> profile[i].score, eachindex(profile))
        node = nodes[idx]
        # For a proposal, stop within 0.001 sigma. A smaller decrease in
        # chi-square can be lost in the noise of the refitted residuals.
        correction = correctrange(work, ctx, A, node, domain, method.maxiter;
                                  bound = method.bound, gain = 0, tol = 1e-3)
        # Use the marginal error before broadening the proposal. A narrow
        # minimum near a grid point may give little likelihood gain.
        narrow = !isnothing(correction) &&
                 norm(view(correction.R, 1, :)) < 0.1 * correction.fit.z[5]
        improved = !isnothing(correction) && node.orbit.chi2 - correction.fit.S >= 2log(10)
        if improved
            proposal = localrangeproposal(correction, node, work, ctx, A, method, narrow)
        end
        if isnothing(proposal) && !isempty(seeds)
            proposal = rateproposal(work, ctx, A, method, seeds, cells, box, refined,
                                    seed.orbit.chi2, nchunks, mapchunks)
        end
        if isnothing(proposal) && !improved && narrow
            proposal = localrangeproposal(correction, node, work, ctx, A, method, true)
        end
    end
    return (; nodes, masses, cells, probs, refined, ridge, edge, best, unbound, proposal)
end

# Draw uniformly in physical cells, also for a logarithmic grid. Use the
# full proposal density regardless of which component supplied the point.
function rangeproposals(rng, method, raster, n)
    @unpack cells, probs, proposal = raster
    cdf = cumsum(probs)
    cdf[end] = 1
    return map(1:n) do i
        if !isnothing(proposal) && rand(rng) < proposal.fraction
            ρ, vρ = rand(rng, proposal.dist)
            k = findfirst(eachindex(cells)) do j
                c = cells[j]
                probs[j] > 0 && c.left <= ρ < c.right && c.bottom <= vρ < c.top
            end
            # Count draws outside the rectangle instead of truncating and
            # renormalizing just the Gaussian part of the mixture.
            isnothing(k) && return (; i, j = 1, range = ρ, rate = vρ, area = 0.,
                                      cell = 0, density = 0.)
            area = cells[k].area
            density = probs[k] / area
        else
            if method.sampler == :rejection
                a, b = method.domain.ρ
                u, v = method.domain.vρ
                k, density = 0, inv((b-a)*(v-u))
            else
                k = searchsortedlast(cdf, rand(rng)) + 1
                c = cells[k]
                a, b, u, v = c.left, c.right, c.bottom, c.top
                density = probs[k] / c.area
            end
            ρ, vρ = a + (b-a)*rand(rng), u + (v-u)*rand(rng)
            area = (b-a)*(v-u)
        end
        if !isnothing(proposal)
            @unpack dist, fraction = proposal
            density = (1 - fraction) * density + fraction * pdf(dist, [ρ, vρ])
        end
        return (; i, j = 1, range = ρ, rate = vρ, area, cell = k, density)
    end
end

# Rescore the perturbed orbit for nominal selection and reporting only.
# Its likelihood is not a second factor in the range-plane weights.
function scatterorbit!(rng, node, ctx, A, res, buffer)
    F = cholesky(Symmetric(node.covariance); check = false)
    issuccess(F) || return :covariance
    z = collect(node.z)
    z[1:4] .+= F.L * randn(rng, 4)
    all(isfinite, z) && abs(z[2]) < π/2 || return :domain
    fit = attributablefit!(ctx, A, z, res, buffer, attr2bary(A, z))
    fit isa Symbol && return fit
    return ShortArcOrbit(node.orbit.id, fit.state, fit.chi2, fit.loglikelihood)
end

function attributablefit!(ctx, A, z, res, buffer, emission)
    @unpack od, params, idxs = ctx
    jd = dtutc2jdtdb(date(A)) - z[5] / c_au_per_day
    bwd, fwd = propres!(res, od, emission, jd, params; buffer, idxs)
    l = loglikelihood(OpticalGaussian(), res, ctx)
    if !isfinite(l)
        empty!(res)
        append!(res, init_optical_residuals(eltype(emission), od, idxs))
        return :propagation
    end
    state = bwdfwdeph(ctx.jd - JD_J2000, bwd, fwd, false, false)
    all(isfinite, state) || return :propagation
    return (; state, chi2 = sum(cte ∘ chi2, res), loglikelihood = l)
end

function rangesample(rng, ctx, A, method, raster, work, failures, nchunks, mapchunks)
    T = typeof(ctx.jd)
    samples = ShortArcOrbit{T}[]
    logweights = T[]
    origins = NamedTuple{(:range, :rate, :cell, :density), Tuple{T,T,Int,T}}[]
    idxs = ctx.idxs
    res = init_optical_residuals(T, ctx.od, idxs)
    buffer = PropresBuffer(ctx.od, zeros(T, 6), dtutc2jdtdb(date(A)), idxs, ctx.params)
    trials = outside = rejected = 0
    while length(samples) < method.samples && trials < method.maxtrials
        n = min(method.samples - length(samples), method.maxtrials - trials)
        points = rangeproposals(rng, method, raster, n)
        valid = isnothing(raster.proposal) ? points : view(points, findall(p -> p.cell > 0, points))
        outside += n - length(valid)
        fits = empty(raster.nodes)
        fitcells!(fits, failures, work, ctx, A, method, OpticalGaussian(), valid, trials,
                  1, 1, 0, nchunks, mapchunks)
        for x in fits
            point = points[x.i]
            profile = rangeprofile(x, ctx, method)
            if !isfinite(profile.score)
                outside += 1
                continue
            end
            if method.sampler == :rejection
                # With fixed weights the normalization is constant and
                # exp(-χ²/2) ≤ 1 everywhere, not only at the grid nodes.
                if log(rand(rng)) > -x.orbit.chi2 / 2
                    rejected += 1
                    continue
                end
                w = zero(T)
            else
                w = profile.score - log(point.density)
            end
            orbit = method.conditional ? scatterorbit!(rng, x, ctx, A, res, buffer) : x.orbit
            if orbit isa Symbol
                failures[orbit] = get(failures, orbit, 0) + 1
                continue
            end
            push!(samples, orbit)
            push!(logweights, w)
            push!(origins, (; point.range, point.rate, point.cell, point.density))
        end
        trials += n
    end
    weights = isempty(samples) ? nothing : exp.(logweights .- maximum(logweights))
    return (; samples, weights, origins, trials, outside, rejected)
end

"""
    shortarcod(od, method::SystematicRanging; kwargs...)
    shortarcod(od, params, method::SystematicRanging; kwargs...)

Fit an optical short arc by systematic ranging. Pass a seeded `rng` for
reproducibility. The anchor, timing uncertainties, nominal selection and
batching options are the same as for [`ManifoldOfVariations`](@ref).
Inspect `sol.payload.raster` for the nodes and normalized masses fitted with
the proposal dynamics. The returned orbits already include any conditional draws.
"""
shortarcod(od::OpticalODProblem, method::SystematicRanging; kwargs...) =
    shortarcod(od, Parameters(method), method; kwargs...)

function shortarcod(od::OpticalODProblem{D,T}, params::Parameters{T}, method::SystematicRanging;
                    anchor = nothing, timing_sigma = nothing, rng = default_rng(),
                    nominal = NoNominal(), context = nothing,
                    nchunks::Int = 1, mapchunks = map) where {D,T}
    ctx, timing_sigma = rangingcontext(od, params, anchor, timing_sigma, nchunks)
    nominal isa AutomaticNominal && (context = ctx)
    measure = :range_profile
    trk = ctx.anchor
    if isnothing(trk)
        info = (; status = :no_solution, measure, method, failures = Dict(:anchor => 1))
        sol = ShortArcSolution(od.dynamics, ctx.jd, ShortArcOrbit{T}[], info)
        return nominal isa AutomaticNominal ? withnominal(sol, nominal, context) : sol
    end
    if method.sampler == :rejection && any(i -> !isnothing(poscov(od.optical[i])), ctx.idxs)
        throw(ArgumentError("Rejection requires fixed observation weights"))
    end
    A = RangingFrame(ctx)
    ctx, work = rangingbuffer(ctx, A, last(method.domain.ρ), OpticalGaussian(), mapchunks)
    gridfailures, failures = Dict{Symbol,Int}(), Dict{Symbol,Int}()
    # Share the prepared astrometry and light-time offset, but not the
    # propagation buffer when the grid uses a different dynamical model.
    dynamics = method.proposal_dynamics
    if isnothing(dynamics) || dynamics === od.dynamics
        pilot, buffer = ctx, work
    else
        data = ctx.od
        problem = ODProblem(dynamics, data.optical, data.tracklets, nothing, data.weights,
                            data.debias, data.satellite_gap)
        pilot = ShortArcContext(problem, ctx.params, trk, ctx.jd, ctx.idxs)
        buffer = isnothing(work) ? nothing : AttributableBuffer(pilot, A)
    end
    raster = rangingraster(pilot, A, method, buffer, gridfailures, nchunks, mapchunks)
    if method.sampler == :raster
        samples = ShortArcOrbit{T}[x.orbit for (x, w) in zip(raster.nodes, raster.masses) if w > 0]
        weights = isempty(samples) ? nothing : filter(>(0), raster.masses)
        trials, outside, rejected = count(>(0), raster.probs), 0, 0
        origins = nothing
    else
        draws = rangesample(rng, ctx, A, method, raster, work, failures, nchunks, mapchunks)
        @unpack samples, weights, origins, trials, outside, rejected = draws
    end
    accepted = length(samples)
    effective = isnothing(weights) ? nothing : sum(weights)^2 / sum(abs2, weights)
    exhausted = method.sampler != :raster && accepted < method.samples
    status = isempty(samples) ? :no_solution :
        exhausted || !isempty(failures) || !isempty(gridfailures) ? :partial : :success
    info = (; status, measure, method, timing_sigma, mask = ctx.idxs, anchor = trk,
             trials, accepted, outside, rejected, effective, exhausted, failures, gridfailures,
             edge_mass = raster.edge, prefers_unbound = raster.unbound < raster.best,
             local_proposal = !isnothing(raster.proposal) &&
                              raster.proposal.dist isa Union{MvNormal, MixtureModel},
             rate_proposal = !isnothing(raster.proposal) && raster.proposal.dist isa RateProposal,
             bwdoffset = ctx.params.bwdoffset)
    sol = ShortArcSolution(od.dynamics, ctx.jd, samples, info; weights, payload = (; raster, origins))
    return withnominal(sol, nominal, context)
end
