"""
    MCMCRanging(; prior, chains = 4, draws = 10000, warmup = 1500,
                maxfailures = 100, extend = true, trials = 4096, pilot = trials ÷ 2,
                pilot_log_fraction = 0.0, nsigma = 3, maxiter = 15, kwargs...)

Sample the first and last accepted observations jointly by Markov chain
Monte Carlo. Use [`StatisticalRanging`](@ref) with the given `prior`, `trials`,
`pilot`, `nsigma`, `maxiter` and remaining keywords to initialize the chains.
Keep the endpoint errors within ±`nsigma` throughout sampling.

By default the first pilot is uniform in range. If initialization fails,
retry once with a pilot uniform in log range, provided the first pilot
was not already uniform in log range, the lower range limit is positive
and the pilot can narrow the proposal. Both pilots are discarded.
If the Gaussian initializer has an effective sample size below 1% of
the non-pilot trials, try guided endpoint errors once where available.
Keep the new proposal only if it improves the effective sample size
and provides distinct starts for all chains.

Retain `draws` transitions per chain after `warmup`, including repeated
states. If the completed chains fail the convergence checks, continue
each chain once for another `draws` transitions unless `extend = false`.
Allow at most `maxfailures` numerical failures per chain across warm-up
and both blocks. Rejections outside the support do not count against this limit.
"""
struct MCMCRanging{S <: StatisticalRanging} <: AbstractShortArcMethod
    initial::S
    chains::Int
    draws::Int
    warmup::Int
    maxfailures::Int
    extend::Bool
    function MCMCRanging(; prior, chains::Int = 4, draws::Int = 10000, warmup::Int = 1500,
                         maxfailures::Int = 100, extend::Bool = true, trials::Int = 4096,
                         pilot::Int = trials ÷ 2,
                         pilot_log_fraction = 0.0, nsigma = 3, maxiter::Int = 15, kwargs...)
        checkchains(chains, draws, warmup, maxfailures)
        initial = StatisticalRanging(; prior, trials, pilot, pilot_log_fraction, nsigma,
                                      maxiter, kwargs...)
        return new{typeof(initial)}(initial, chains, draws, warmup, maxfailures, extend)
    end
end

function checkchains(chains, draws, warmup, maxfailures)
    chains >= 2 && draws >= 10 && warmup >= 0 && maxfailures >= 0 ||
        throw(ArgumentError("Invalid number of chains, draws, warm-up or failure limit"))
end

Parameters(m::MCMCRanging; kwargs...) = Parameters(m.initial; kwargs...)

# Invert endpointvalues. The angular errors are in units of the measurement
# uncertainties. Sampling the range difference as a rate improves the scaling.
function endpointcoordinates(proposal, u)
    a = proposal.L[1] \ SVector(u[1], u[2])
    b = proposal.L[2] \ SVector(u[4], u[5])
    return SVector(a[1], a[2], u[3], b[1], b[2], (u[6] - u[3]) / proposal.span)
end

function chainproposal(initial, proposal, chains)
    w = sampleweights(initial)
    isnothing(w) && return nothing
    count(>(0), w) >= max(7, chains) || return nothing
    z = [endpointcoordinates(proposal, x.u) for x in initial.payload.origins]
    return chainproposal(z, w, chains, 3)
end

function chainmoments(z, w, angular)
    μ = sum(w[i] * z[i] for i in eachindex(w))
    Σ = Matrix(sum(w[i] * (z[i] - μ) * (z[i] - μ)' for i in eachindex(w)))
    isnothing(angular) || (Σ[1:4, 1:4] .+= angular)
    return μ, Σ
end

# Scaling a nearly singular covariance can change the Cholesky result.
function chainnormal(μ, Σ)
    try
        return MvNormal(collect(μ), Symmetric(1.25^2 * Σ))
    catch err
        err isa PosDefException || rethrow()
        return nothing
    end
end

function chainproposal(z, w, chains, rangeindex; angular = nothing, original = z)
    μ, Σ = chainmoments(z, w, angular)
    F = cholesky(Symmetric(Σ); check = false)
    issuccess(F) || return nothing
    # Disperse the starts in range and freeze both proposals before warm-up.
    ids = sortperm(z; by = x -> x[rangeindex])
    cdf = cumsum(w[ids])
    starts = [original[ids[searchsortedfirst(cdf, p)]] for p in Base.range(0.03, 0.97; length = chains)]
    allunique(starts) || return nothing
    independent = chainnormal(μ, Σ)
    isnothing(independent) && return nothing
    if original !== z
        _, raw = chainmoments(original, w, angular)
        # If removing the trend halves an angular dispersion, supplement the
        # global draw with local Gaussians on either side of the range midpoint.
        if any(i -> raw[i, i] > 4Σ[i, i], 1:4)
            mid = (first(starts)[rangeindex] + last(starts)[rangeindex]) / 2
            j = findlast(i -> z[i][rangeindex] <= mid, ids)
            components = [independent]
            for group in (ids[1:j], ids[j+1:end])
                mass = sum(view(w, group))
                mass > 0 || break
                component = chainnormal(chainmoments(view(z, group), w[group] / mass, angular)...)
                isnothing(component) && break
                push!(components, component)
            end
            length(components) == 3 && (independent = MixtureModel(components))
        end
    end
    move = gaussianwalk(0.78 * F.L; independent, fraction = 0.25)
    return (; starts, move)
end

function samplechains(scorebuffer, ctx, rng, setup, method, nchunks, mapchunks)
    isnothing(setup) && return nothing, nothing
    @unpack chains, draws, warmup, maxfailures = method
    # Draw seeds in chain order, independently of the scheduling of chunks.
    seeds = rand(rng, UInt64, chains)
    chunks = Iterators.partition(1:chains, cld(chains, nchunks))
    function sample(previous)
        results = mapchunks(chunks) do chunk
            score = scorebuffer()
            map(chunk) do j
                if isnothing(previous)
                    stream = Xoshiro(seeds[j])
                    chain = metropolishastings(stream, score, setup.move, setup.starts[j];
                                               draws, warmup, maxfailures)
                else
                    chain, stream = previous[j]
                    chain = mhsteps!(stream, score, setup.move, last(chain.samples), chain,
                                     draws, 0, maxfailures)
                end
                return chain, stream
            end
        end
        return reduce(vcat, results)
    end
    runs = sample(nothing)
    traces = first.(runs)
    stats = chainstats(ctx, traces)
    if method.extend && !isnothing(stats) && !stats.converged && all(c -> c.status == :success, traces)
        traces = first.(sample(runs))
        stats = chainstats(ctx, traces)
    end
    return traces, stats
end

function chainstats(ctx, chains)
    any(c -> c.status == :failure_limit, chains) && return nothing
    sun = SVector{6}(ctx.params.eph_su(ctx.jd - JD_J2000))
    trace = Array{typeof(ctx.jd)}(undef, length(first(chains).samples), length(chains), 8)
    for (j, chain) in enumerate(chains), (i, x) in enumerate(chain.samples)
        @unpack e, q = orbitshape(x.state - sun)
        trace[i, j, :] .= (x.z..., e, q)
    end
    return mhdiagnostics(trace)
end

"""
    shortarcod(od, [params,] method::MCMCRanging; kwargs...)

Use the same options as [`StatisticalRanging`](@ref). Check the chains
separately before assigning equal mass to the retained draws in chain
order. Inspect `diagnostics(sol).stats` for the six endpoint coordinates,
heliocentric eccentricity and perihelion distance, in that order.
`sol.payload.chains` retains the individual traces even if the convergence
checks fail. No probabilities are assigned in that case.
"""
shortarcod(od::OpticalODProblem, method::MCMCRanging; kwargs...) =
    shortarcod(od, Parameters(method), method; kwargs...)

function rangingtrial(od, params, method::MCMCRanging, anchor, timing_sigma, rng, nchunks, mapchunks)
    initial, ctx, target, proposal = statisticalranging(od, params, method.initial, anchor,
                                                       timing_sigma, rng, nchunks, mapchunks)
    setup = chainproposal(initial, proposal, method.chains)
    first_attempt = nothing
    m = method.initial
    retry = isnothing(setup) && m.pilot_log_fraction < 1 &&
            m.trials - m.pilot >= max(7, method.chains)
    pilotrange = retry ? pilotdistribution(m, 1.0) : pilotdistribution(m)
    if retry && !isnothing(pilotrange)
        first_attempt = diagnostics(initial)
        initial, ctx, target, proposal = statisticalranging(od, params, m, anchor, timing_sigma,
                                                           rng, nchunks, mapchunks; pilotrange)
        setup = chainproposal(initial, proposal, method.chains)
    end
    # A proposal can give distinct starts and still depend on very few orbits.
    d = diagnostics(initial)
    guided_retry = nothing
    weak = m.angles == :gaussian && !isnothing(setup) && d.effective < 0.01 * (m.trials - m.pilot)
    guide = weak ? angularguide(ctx, proposal) : nothing
    if !isnothing(guide)
        candidate, _, _, _ = statisticalranging(od, params, m, anchor, timing_sigma, rng,
                                                 nchunks, mapchunks; pilotrange, guide)
        alt = diagnostics(candidate)
        guided_retry = (; gaussian = d.effective, candidate = alt.effective)
        if alt.angles == :guided && !isnothing(alt.effective) && alt.effective > d.effective
            guided = chainproposal(candidate, proposal, method.chains)
            if !isnothing(guided)
                setup, d = guided, alt
            end
        end
    end
    chains, stats = samplechains(ctx, rng, setup, method, nchunks, mapchunks) do
        work = endpointbuffer(ctx, proposal)
        function score(z)
            insupport(m.domain, (z[3], z[6]), ctx) || return :outside
            maximum(abs, z[SVector(1, 2, 4, 5)]) <= m.nsigma || return :outside
            # The transformation from z to u is linear with constant determinant.
            # The importance density of the initial draws does not enter here.
            u = endpointvalues(proposal, z)
            return endpointfit!(work, ctx, proposal, u, m, target, params.bwdoffset)
        end
    end
    return chainsolution(ctx, method, (; d..., guided_retry), first_attempt, chains, stats), ctx
end

function chainsolution(ctx, method, initial, first_attempt, chains, stats)
    T = typeof(ctx.jd)
    samples = ShortArcOrbit{T}[]
    effective = weights = nothing
    extended = !isnothing(chains) && any(c -> length(c.samples) > method.draws, chains)
    if isnothing(chains)
        status = :initialization_failed
    elseif isnothing(stats)
        status = :failure_limit
    elseif !stats.converged || !all(c -> c.status == :success, chains)
        status = :nonconverged
    else
        status = all(c -> isempty(c.failures), chains) ? :success : :partial
        effective = minimum(stats.bulk)
        for chain in chains, x in chain.samples
            push!(samples, ShortArcOrbit(length(samples) + 1, x.state, x.chi2, x.loglikelihood))
        end
        weights = ones(T, length(samples))
    end
    info = (; status, measure = :mcmc, method, initial, first_attempt,
             timing_sigma = initial.timing_sigma, mask = ctx.idxs, anchor = ctx.anchor,
             stats, extended, effective, bwdoffset = ctx.params.bwdoffset)
    return ShortArcSolution(ctx.od.dynamics, ctx.jd, samples, info; weights, payload = (; chains))
end
