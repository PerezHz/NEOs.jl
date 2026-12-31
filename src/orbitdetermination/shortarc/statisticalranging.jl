const DEFAULT_RANGING_DOMAIN = FlatRangePrior((0.0001, 5.0), (-0.05, 0.05))

"""
    StatisticalRanging(; prior, domain, trials = 1000, nsigma = 5, angles = :gaussian,
                       pilot = 0, pilot_log_fraction = 0.2, broad = 0.1, tol = 1e-5,
                       maxiter = 8)

Sample orbits from the first and last accepted observations. Specify a Cartesian
prior, e.g. [`BoundedCartesianPrior`](@ref), [`AttributablePrior`](@ref) or
[`PopulationPrior`](@ref).
Draw the first topocentric range
[au] and the range difference divided by the receiving time span [au/day]
uniformly on `domain`, by default `FlatRangePrior((0.0001, 5.0), (-0.05, 0.05))`.
By default draw the whitened angular residuals independently from a standard
normal truncated to `-nsigma` and `nsigma`. Use `angles = :uniform` for uniform
draws, or `angles = :guided` to guide the endpoint errors by constant motion
through the intermediate observations of a single ground-based tracklet.
Use the pilot residuals to adjust the mean errors for range and range rate.
Use the independent Gaussian for other arcs or if the pilot indicates
that guiding would increase the scatter of the importance weights.
These limits restrict the sample, not the definition of the prior.

Use the first `pilot` trials to estimate a smaller range and rate box.
Draw the pilot angular residuals uniformly within ±`min(3, nsigma)`.
When the pilot can narrow the proposal and the lower range limit is positive,
draw a fraction `pilot_log_fraction` of the pilot ranges uniformly in log range.
Draw the other ranges and all rates uniformly. Discard the pilot and sample
the remaining trials inside that box, retaining a fraction `broad` over the
full domain. Use the full domain alone if fewer than four pilot orbits
survive or the box has zero area.

Solve for the six state components using the optical model at both epochs.
The tolerance [arcsec] applies to the norm of the two angular errors and the
fractional range error expressed as an angle, at each endpoint. Weight each
solution by the Cartesian posterior divided by the proposal density in state
space. This assumes a single local solution for each draw on the short arc.
"""
struct StatisticalRanging{P} <: AbstractShortArcMethod
    prior::P
    domain::FlatRangePrior{Float64}
    trials::Int
    nsigma::Float64
    angles::Symbol
    pilot::Int
    pilot_log_fraction::Float64
    broad::Float64
    tol::Float64
    maxiter::Int
    function StatisticalRanging(; prior, domain = DEFAULT_RANGING_DOMAIN,
                                trials::Int = 1000, nsigma = 5, angles = :gaussian,
                                pilot::Int = 0, pilot_log_fraction = 0.2, broad = 0.1,
                                tol = 1e-5, maxiter::Int = 8)
        priorcoordinates(prior) isa CartesianCoordinates ||
            throw(ArgumentError("Expected a Cartesian prior"))
        trials > 0 && maxiter > 0 && isfinite(nsigma) && nsigma > 0 &&
            isfinite(tol) && tol > 0 || throw(ArgumentError("Invalid sampling or fit limits"))
        angles in (:uniform, :gaussian, :guided) || throw(ArgumentError("Unknown angular proposal"))
        0 <= pilot < trials && 0 <= pilot_log_fraction <= 1 && 0 < broad <= 1 ||
            throw(ArgumentError("Invalid pilot count or proposal fraction"))
        new{typeof(prior)}(prior, domain, trials, nsigma, angles, pilot, pilot_log_fraction,
                           broad, tol, maxiter)
    end
end

Parameters(::StatisticalRanging; kwargs...) = Parameters(ManifoldOfVariations(); kwargs...)

rangearea(box::FlatRangePrior) = (box.ρ[2] - box.ρ[1]) * (box.vρ[2] - box.vρ[1])

# A log-range pilot needs a positive lower limit and a proposal it can narrow.
function pilotdistribution(m::StatisticalRanging, fraction = m.pilot_log_fraction)
    ρ = m.domain.ρ
    m.pilot >= 4 && m.broad < 1 && first(ρ) > 0 && fraction > 0 || return nothing
    fraction == 1 && return LogUniform(ρ...)
    return MixtureModel([Uniform(ρ...), LogUniform(ρ...)], [1 - fraction, fraction])
end

# The proposal uses the fixed measurement covariances. The likelihood also
# includes the range-dependent contribution from the observer's position.
function endpointproposal(ctx, method)
    @unpack od, params = ctx
    idxs = [first(ctx.idxs), last(ctx.idxs)]
    obs = od.optical[idxs]
    times = dtutc2et.(date.(obs)) ./ daysec
    span = times[2] - times[1]
    span > 0 || throw(ArgumentError("Expected two distinct receiving epochs"))
    L = [cholesky(Symmetric(covariances(od.weights, i))).L for i in idxs]
    # Change from rate to the second range, and from whitened angular
    # deviates to east and north residuals in arcseconds.
    logproposal = -log(rangearea(method.domain)) - log(span) - sum(logdet, L)
    sites = [params.eph_ea(t)[1:3] + obsposvelECI(observatory(x),
             datetime2julian(date(x)))[1:3] / au for (x,t) in zip(obs, times)]
    return (; idxs, times, span, sites, L, logproposal)
end

function angularguide(ctx, proposal)
    @unpack od, idxs = ctx
    length(idxs) > 2 || return nothing
    ref = od.optical[first(idxs)]
    istwoliner(observatory(ref)) && return nothing
    any(t -> issubset(idxs, opticalindices(t)), od.tracklets) || return nothing

    # For whitened endpoint errors z, the intermediate residuals under
    # constant motion are r + A*z. The endpoints contribute z itself.
    function offset(i)
        x = od.optical[i]
        east = rem2pi(ra(x) - ra(ref), RoundNearest) * cos(dec(ref))
        return rad2arcsec.(SVector(east, dec(x) - dec(ref))) - SVector(debias(od)[i])
    end
    a, b = offset(first(idxs)), offset(last(idxs))
    T = typeof(ctx.jd)
    middle = view(idxs, 2:length(idxs)-1)
    factors = [cholesky(Symmetric(covariances(od.weights, i))).L for i in middle]
    A = zeros(T, 2 * length(middle), 4)
    r = zeros(T, size(A, 1))
    for (j, i) in enumerate(middle)
        t = (dtutc2et(date(od.optical[i])) / daysec - first(proposal.times)) / proposal.span
        L = factors[j]
        rows = 2j-1:2j
        A[rows, :] = L \ hcat((1-t) * proposal.L[1], t * proposal.L[2])
        r[rows] = L \ (offset(i) - (1-t)*a - t*b)
    end
    H = Symmetric(I + A' * A)
    F = cholesky(H; check = false)
    issuccess(F) || return nothing
    μ = -(F \ (A' * r))
    Σ = Matrix(inv(F))
    all(isfinite, μ) && isposdef(Symmetric(Σ)) || return nothing
    D = cholesky(Symmetric(2I - Σ))
    return (; A, factors, μ, Σ, H, J = inv(D), c = (logdet(F) - logdet(D))/2)
end

function angularscore(guide, proposal, u, residuals, w, chi2)
    @unpack A, factors, μ, Σ, H, J, c = guide
    # At the sampled ranges, replace the straight-line offsets by those
    # of the fitted orbit. The conditional angular mean changes to m.
    z = endpointcoordinates(proposal, u)
    b = -(A * SVector(z[1], z[2], z[4], z[5]))
    for (j, L) in enumerate(factors)
        r = residuals[j+1]
        b[2j-1:2j] .+= L \ SVector(ra(r), dec(r))
    end
    m = -(Σ * (A' * b))
    # Integrate out the angular errors in the pilot weight. Compare log
    # second moments for N(m, Σ) sampled from N(μ, Σ) and N(0, I).
    logmass = w + (chi2 - dot(b, b) + dot(m, H, m))/2
    δ = m - μ
    return logmass, dot(δ, H, δ) - c - dot(m, J, m), SVector{4}(m)
end

function angularnoise(guide, initial, proposal)
    # Keep support away from the linear fit when the motion is curved.
    T = eltype(guide.μ)
    guided = MvNormal(zeros(T, 4), guide.Σ)
    independent = MvNormal(zeros(T, 4), Matrix{T}(I, 4, 4))
    mixture(μ) = MixtureModel([guided + μ, independent], [0.9, 0.1])
    fixed = mixture(guide.μ)
    (isnothing(initial) || length(initial.scores) < 4) && return fixed

    # Fall back only if the estimated increase exceeds one standard error.
    lw, d = first.(initial.scores), getindex.(initial.scores, 2)
    w = exp.(lw .- maximum(lw))
    w ./= sum(w)
    score = dot(w, d)
    score > norm(w .* (d .- score)) && return nothing

    # Fit ρ*m = ρ*b₀ + b₁ + v*b₂ to avoid dividing by small pilot ranges.
    ρ = [o.u[3] for o in initial.origins]
    v = [(o.u[6] - o.u[3]) / proposal.span for o in initial.origins]
    X = hcat(ρ, ones(T, length(ρ)), v)
    rank(X) == 3 || return fixed
    Y = stack(last, initial.scores)' .* ρ
    B = Matrix((X \ Y)')
    all(isfinite, B) || return fixed
    return function (r, rate)
        r > 0 || return fixed
        μ = B * [one(T), inv(r), rate/r]
        return all(isfinite, μ) ? mixture(μ) : fixed
    end
end

function endpointvalues(proposal, z)
    a = proposal.L[1] * SVector(z[1], z[2])
    b = proposal.L[2] * SVector(z[4], z[5])
    return SVector(a[1], a[2], z[3], b[1], b[2], z[3] + z[6] * proposal.span)
end

function endpointdraw(rng, proposal, method, noise, box, pilotrange)
    @unpack broad = method
    domain = isnothing(box) || rand(rng) < broad ? method.domain : box
    ρ = rand(rng, isnothing(pilotrange) ? Uniform(domain.ρ...) : pilotrange)
    v = rand(rng, Uniform(domain.vρ...))
    noise isa Function && (noise = noise(ρ, v))
    if noise isa MixtureModel
        # Count out-of-bounds draws as zero weight. Do not condition the
        # two components separately or change their mixture probabilities.
        z = SVector{4}(rand(rng, noise))
        maximum(abs, z) <= method.nsigma || return nothing
        logproposal = proposal.logproposal + logpdf(noise, z)
    else
        z = SVector(ntuple(_ -> rand(rng, noise), 4))
        logproposal = proposal.logproposal + sum(x -> logpdf(noise, x), z)
    end
    if !isnothing(pilotrange)
        logproposal += logpdf(pilotrange, ρ) + log(domain.ρ[2] - domain.ρ[1])
    elseif !isnothing(box)
        # Both components contribute inside the pilot box, regardless
        # of which one supplied the draw.
        ratio = broad
        if insupport(box, (ρ, v), nothing)
            ratio += (1 - broad) * rangearea(method.domain) / rangearea(box)
        end
        logproposal += log(ratio)
    end
    u = endpointvalues(proposal, SVector(z[1], z[2], ρ, z[3], z[4], v))
    return (; u, logproposal)
end

# Geometric emission positions give a short-time f and g estimate of
# the initial velocity. Refer the seed to the common receiving midpoint.
function endpointseed(ctx, proposal, u, res)
    @unpack od, params, jd = ctx
    @unpack times, sites, idxs = proposal
    t1, t2 = times[1] - u[3]/c_au_per_day, times[2] - u[6]/c_au_per_day
    t2 > t1 || return nothing
    r = similar(sites)
    for j in 1:2
        x = od.optical[idxs[j]]
        dra, ddec = debias(res[j])
        Δα = arcsec2rad(u[3j-2] + dra) / cos(dec(x))
        δ = dec(x) - arcsec2rad(u[3j-1] + ddec)
        abs(Δα) < π && abs(δ) < π/2 || return nothing
        r[j] = sites[j] + u[3j] * topounit(ra(x) - Δα, δ)
    end
    sun = params.eph_su(t1)
    r1 = r[1] - sun[1:3]
    r2 = r[2] - params.eph_su(t2)[1:3]
    τ, d = t2 - t1, norm(r1)
    v = (r2 - f_Lagrange(τ, d) * r1) / g_Lagrange(τ, d) + sun[4:6]
    a = -μ_S * r1 / d^3
    dt = jd - JD_J2000 - t1
    return vcat(r[1] + dt*v + (dt^2/2)*a, v + dt*a)
end

function endpointbuffer(ctx, proposal)
    @unpack od, params, jd, idxs = ctx
    T = typeof(jd)
    set_od_order(T, 1)
    # Scale position increments by the time span to balance the velocity columns.
    span = proposal.span
    scale = T[span, span, span, 1, 1, 1]
    dq = [scale[i] * TaylorN(T, i, order = 1) for i in 1:6]
    buffer = PropresBuffer(od, dq, jd, proposal.idxs, params)
    res = init_optical_residuals(TaylorN{T}, od, proposal.idxs)
    full = PropresBuffer(od, zeros(T, 6), jd, idxs, params)
    residuals = init_optical_residuals(T, od, idxs)
    return (; scale, dq, buffer, res, full, residuals)
end

function solveendpoints!(work, ctx, proposal, u, method, params)
    @unpack od, jd = ctx
    @unpack scale, dq, buffer, res = work
    idxs = proposal.idxs
    u[3] > 0 && u[6] > 0 || return :outside
    q = endpointseed(ctx, proposal, u, res)
    isnothing(q) && return :domain
    a = rad2arcsec(one(jd))
    rows = [1, 1, a/u[3], 1, 1, a/u[6]]
    for iter in 1:method.maxiter
        all(isfinite, q) || return :domain
        bwd, fwd = propres!(res, od, q .+ dq, jd, params; buffer, idxs)
        if isempty(res) || any(isoutlier, res)
            empty!(res)
            append!(res, init_optical_residuals(eltype(dq), od, idxs))
            return :propagation
        end
        # Use the geometric range at the final emission epoch, not c times
        # the light time, which includes the Shapiro delay.
        y = [ra(res[1]), dec(res[1]), buffer.optical[1].lighttime.ρ / au,
             ra(res[2]), dec(res[2]), buffer.optical[2].lighttime.ρ / au]
        r = rows .* (u .- cte.(y))
        J = rows .* TS.jacobian(y)
        all(isfinite, r) && all(isfinite, J) || return :derivatives
        F = qr(J)
        rank(F.R) == 6 || return :rank
        if max(norm(view(r, 1:3)), norm(view(r, 4:6))) <= method.tol
            # Undo both scalings to obtain det(d endpoints / d state).
            logscale = sum(log, scale)
            logjac = first(logabsdet(F.R)) - sum(log, rows) - logscale
            return (; q, logjac, iter, jet = (; bwd, fwd, logscale))
        end
        q .+= scale .* (F \ r)
    end
    return :nonconverged
end

# Density per unit endpoint volume. Only independent draws require a
# further correction for the density of the proposal.
function endpointfit!(work, ctx, proposal, u, method, target, offset)
    @unpack residuals, full = work
    # Reserve the full range in the buffers, but integrate only
    # the extra light time to the first emission for this draw.
    p = Parameters(ctx.params; bwdoffset = offset + u[3] / c_au_per_day)
    fit = solveendpoints!(work, ctx, proposal, u, method, p)
    fit isa Symbol && return fit
    @unpack q, logjac, iter = fit
    propres!(residuals, ctx.od, q, ctx.jd, p; buffer = full, idxs = ctx.idxs)
    l = loglikelihood(target.likelihood, residuals, ctx)
    if !isfinite(l)
        empty!(residuals)
        append!(residuals, init_optical_residuals(typeof(ctx.jd), ctx.od, ctx.idxs))
        return :propagation
    end
    lp = logdensity(target, q, ctx; loglike = l, jet = fit.jet)
    lp isa Symbol && return lp
    lp == -Inf && return :outside
    isfinite(lp - logjac) || return :weight
    return (; state = SVector{6}(q), chi2 = sum(chi2, residuals), loglikelihood = l,
            logdensity = lp - logjac, logjac, iter)
end

function endpointbatch(rng, proposal, method, ctx, target, offset, trials, noise, box,
                       nchunks, mapchunks; pilotrange = nothing, guide = nothing)
    T = typeof(ctx.jd)
    points = [endpointdraw(rng, proposal, method, noise, box, pilotrange) for _ in 1:trials]
    chunks = Iterators.partition(enumerate(points), cld(trials, nchunks))
    results = mapchunks(chunks) do chunk
        work = endpointbuffer(ctx, proposal)
        map(chunk) do (i, point)
            isnothing(point) && return :outside
            @unpack u, logproposal = point
            fit = endpointfit!(work, ctx, proposal, u, method, target, offset)
            fit isa Symbol && return fit
            w = fit.logdensity - logproposal
            isfinite(w) || return :weight
            orbit = ShortArcOrbit(i, fit.state, fit.chi2, fit.loglikelihood)
            score = isnothing(guide) ? nothing :
                    angularscore(guide, proposal, u, work.residuals, w, fit.chi2)
            return (; orbit, w, fit.logjac, fit.iter, score)
        end
    end
    samples, logweights = ShortArcOrbit{T}[], T[]
    origins = NamedTuple{(:u, :logproposal, :logjac, :iter), Tuple{SVector{6,T},T,T,Int}}[]
    failures = Dict{Symbol,Int}()
    scores = isnothing(guide) ? nothing : Tuple{T,T,SVector{4,T}}[]
    for x in Iterators.flatten(results)
        if x isa Symbol
            failures[x] = get(failures, x, 0) + 1
            continue
        end
        push!(samples, x.orbit)
        push!(logweights, x.w)
        push!(origins, (; points[x.orbit.id]..., x.logjac, x.iter))
        isnothing(scores) || push!(scores, x.score)
    end
    outside = pop!(failures, :outside, 0)
    return (; samples, logweights, origins, failures, outside, scores)
end

"""
    shortarcod(od, [params,] method::StatisticalRanging; max_range, kwargs...)

Start with `method.trials` draws. Use a seeded `rng` for reproducibility. The
timing uncertainties, nominal selection and batching options are the same
as for [`SystematicRanging`](@ref). Attributable and population priors need an anchor.
Inspect `diagnostics(sol)` for the effective sample size, draws outside the
prior or angular limits and numerical failures. `sol.payload.origins` gives the endpoint draws
(east, north, range at each epoch), log proposal densities, log Jacobians and
iteration counts. Pilot counts are reported separately in `diagnostics(sol).pilot`.
`diagnostics(sol).angles` reports the angular proposal used after the pilot.

If at least 2% of the probability lies in or above the upper 5% of the pilot
range interval, extend its upper end by 20% of its width, up to the domain
limit. If the box grows, discard and redraw the non-pilot trials once.
`diagnostics(sol).box_retry` records the discarded batch or `nothing`.

With the default domain and a matching flat `AttributablePrior`, double the
upper range limit up to `max_range` (default 40 au) if at least 1% of the
probability lies at or above 90% of the limit. Repeat the entire fit with
the wider domain and prior. Keep only the last fit, including on failure.
Set `max_range` to the initial upper limit to disable domain extensions. Other domains
are fixed unless a larger limit is requested with a matching flat prior.
Inspect `diagnostics(sol)` for the final `domain`, `retries` and `edge_mass`.
"""
shortarcod(od::OpticalODProblem, method::StatisticalRanging; kwargs...) =
    shortarcod(od, Parameters(method), method; kwargs...)

function rangingtrial(od, params, method::StatisticalRanging, anchor, timing_sigma, rng, nchunks, mapchunks)
    sol, ctx, _, _ = statisticalranging(od, params, method, anchor, timing_sigma, rng,
                                        nchunks, mapchunks; expand_box = true)
    return sol, ctx
end

function statisticalranging(od, params, method, anchor, timing_sigma, rng, nchunks, mapchunks;
                            pilotrange = pilotdistribution(method), expand_box = false,
                            guide = nothing)
    base, timing_sigma = rangingcontext(od, params, anchor, timing_sigma, nchunks)
    method.prior isa AbstractAttributablePrior && isnothing(base.anchor) &&
        throw(ArgumentError("Expected a ranging anchor"))
    target = OrbitPosterior(method.prior)
    offset = params.bwdoffset
    ctx = rangingoffset(base, last(method.domain.ρ), target.likelihood, mapchunks)
    proposal = endpointproposal(ctx, method)
    @unpack trials, angles, nsigma = method
    angles == :guided && (guide = angularguide(ctx, proposal))
    initial = pilot = box = nothing
    if method.pilot > 0
        pilot_nsigma = min(3, nsigma)
        initial = endpointbatch(rng, proposal, method, ctx, target, offset, method.pilot,
                                Uniform(-pilot_nsigma, pilot_nsigma), nothing, nchunks, mapchunks;
                                pilotrange, guide)
        pilot = (; nsigma = pilot_nsigma, accepted = length(initial.samples),
                 initial.outside, initial.failures)
        if pilot.accepted >= 4 && method.broad < 1
            # Pad the supported draws in the proposal coordinates, not
            # the instantaneous range and rate at the anchor.
            function limits(f, bounds)
                lo, hi = extrema(f, initial.origins)
                pad = 0.1 * (hi - lo)
                return max(first(bounds), lo - pad), min(last(bounds), hi + pad)
            end
            ρ = limits(x -> x.u[3], method.domain.ρ)
            v = limits(x -> (x.u[6] - x.u[3]) / proposal.span, method.domain.vρ)
            if ρ[1] < ρ[2] && v[1] < v[2]
                box = FlatRangePrior(ρ, v)
            end
        end
    end
    noise = isnothing(guide) ? nothing : angularnoise(guide, initial, proposal)
    if angles == :uniform
        noise = Uniform(-nsigma, nsigma)
    elseif isnothing(noise)
        angles = :gaussian
        noise = truncated(Normal(), -nsigma, nsigma)
    else
        angles = :guided
    end
    function production(box, box_retry)
        batch = endpointbatch(rng, proposal, method, ctx, target, offset, trials - method.pilot,
                              noise, box, nchunks, mapchunks)
        @unpack samples, logweights, origins, failures, outside = batch
        weights = isempty(samples) ? nothing : exp.(logweights .- maximum(logweights))
        effective = isnothing(weights) ? nothing : sum(weights)^2 / sum(abs2, weights)
        status = isempty(samples) ? :no_solution : isempty(failures) ? :success : :partial
        info = (; status, measure = :cartesian_posterior, method, angles, timing_sigma, mask = ctx.idxs,
                 anchor = ctx.anchor, trials, pilot, box, box_retry, accepted = length(samples),
                 effective, outside, failures, bwdoffset = ctx.params.bwdoffset)
        # Preserve the common density for uniform proposals.
        logproposal = angles == :uniform && isnothing(box) ?
                      proposal.logproposal - 4log(2nsigma) : nothing
        payload = (; origins, logproposal)
        return ShortArcSolution(od.dynamics, ctx.jd, samples, info; weights, payload)
    end
    sol = production(box, nothing)
    if expand_box && !isnothing(box) && !isnothing(sampleweights(sol))
        lo, hi = box.ρ
        upper = min(hi + 0.2 * (hi - lo), last(method.domain.ρ))
        if upper > hi
            mass = edgemass(method, sol, hi - 0.05 * (hi - lo))
            if mass >= 0.02
                d = diagnostics(sol)
                retry = (; box, edge_mass = mass, d.accepted, d.outside, d.failures)
                sol = production(FlatRangePrior((lo, upper), box.vρ), retry)
            end
        end
    end
    return sol, ctx, target, proposal
end
