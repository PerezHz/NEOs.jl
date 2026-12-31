"""
    AttributableMCMC(; domain, prior = AttributablePrior(domain), grid, nsigma = 3,
                       chains = 4, draws = 10000, warmup = 1500, maxfailures = 100, extend = true)

Sample direction, east and north angular rates, log range and range rate
jointly at the ranging anchor. Use an [`AttributablePrior`](@ref) or
[`PopulationPrior`](@ref) with the
same default search domain as [`SystematicRanging`](@ref). The default
48 by 48 grid supplies starting points and proposal scales, not sample masses.
Fit the dependence of the angular coordinates on range and range rate on
this grid and propose steps about the fitted trend. For strong trends,
supplement the global Gaussian proposal with two local range components.

Limit the anchor range and rate to `domain`. As in [`MCMCRanging`](@ref),
also limit the first range and range difference per day to `domain` and
the whitened angular residuals at the endpoints to ±`nsigma`.
Use the same chain extension and failure limits as [`MCMCRanging`](@ref).
"""
struct AttributableMCMC{S <: SystematicRanging,P} <: AbstractShortArcMethod
    initial::S
    prior::P
    nsigma::Float64
    chains::Int
    draws::Int
    warmup::Int
    maxfailures::Int
    extend::Bool
    function AttributableMCMC(; domain = DEFAULT_RANGING_DOMAIN,
                                prior = AttributablePrior(domain), grid = MOVGrid(size = (48, 48)),
                                nsigma = 3, chains::Int = 4, draws::Int = 10000,
                                warmup::Int = 1500, maxfailures::Int = 100, extend::Bool = true)
        checkchains(chains, draws, warmup, maxfailures)
        initial = attributableinitial(domain, prior, grid, nsigma)
        return new{typeof(initial),typeof(prior)}(initial, prior, nsigma, chains, draws,
                                                 warmup, maxfailures, extend)
    end
end

Parameters(m::AttributableMCMC; kwargs...) = Parameters(m.initial; kwargs...)

function attributableinitial(domain, prior, grid, nsigma; kwargs...)
    prior isa AbstractAttributablePrior || throw(ArgumentError("Expected an attributable prior"))
    isfinite(nsigma) && nsigma > 0 || throw(ArgumentError("Invalid angular limit"))
    base = anchorprior(prior)
    return SystematicRanging(; grid, domain, prior = base.prior, bound = base.bound,
                             sampler = :raster, kwargs...)
end

# Center right ascension on the anchor to avoid a discontinuity at zero.
function chaincoordinates(A, z)
    return SVector(rem2pi(z[1] - A.anchor.ra, RoundNearest), z[2], z[3] * cos(z[2]),
                   z[4], log(z[5]), z[6])
end

function physicalcoordinates(A, x)
    return SVector(mod2pi(x[1] + A.anchor.ra), x[2], x[3] / cos(x[2]), x[4], exp(x[5]), x[6])
end

# Perspective and observer motion introduce terms in 1/ρ and ρ̇/ρ.
function rangefeatures(x)
    u = exp(-x[5])
    v = x[6] * u
    return SVector(one(u), x[5], x[6], u, v, u^2, u*v, v^2)
end

function angulartrend(z, w)
    length(z) > length(rangefeatures(first(z))) || return nothing
    s = sqrt.(w)
    X = stack(rangefeatures, z)' .* s
    # Column scales vary widely between nearby and distant objects.
    scales = norm.(eachcol(X))
    all(x -> isfinite(x) && x > 0, scales) || return nothing
    F = qr(X ./ scales')
    rank(F.R; rtol = sqrt(eps(eltype(X)))) == size(X, 2) || return nothing
    Y = stack(x -> x[SVector(1, 2, 3, 4)], z)' .* s
    B = SMatrix{4,8}(((F \ Y) ./ scales)')
    all(isfinite, B) || return nothing
    return function (x)
        a = B * rangefeatures(x)
        return SVector(a[1], a[2], a[3], a[4], zero(x[5]), zero(x[6]))
    end
end

function chainproposal(A::RangingFrame, raster, chains; supported = Returns(true))
    ids = findall(>(0), raster.masses)
    filter!(i -> supported(raster.nodes[i]), ids)
    length(ids) >= chains || return nothing
    nodes = view(raster.nodes, ids)
    z = [chaincoordinates(A, n.z) for n in nodes]
    # Integrate the local angular Gaussian for the proposal only. The
    # physical raster uses RA rate rather than east rate, hence cos²(Dec).
    w = [raster.masses[i] * sqrt(det(n.covariance)) * cos(n.z[2])^2
         for (i, n) in zip(ids, nodes)]
    total = sum(w)
    isfinite(total) && total > 0 || return nothing
    w ./= total
    angular = zeros(eltype(w), 4, 4)
    for (n, weight) in zip(nodes, w)
        J = Matrix{eltype(w)}(I, 4, 4)
        J[3, 2] = -n.z[3] * sin(n.z[2])
        J[3, 3] = cos(n.z[2])
        angular .+= weight .* (J * n.covariance * J')
    end
    trend = angulartrend(z, w)
    if !isnothing(trend)
        y = [x - trend(x) for x in z]
        setup = chainproposal(y, w, chains, 5; angular, original = z)
        if !isnothing(setup)
            # A translation at fixed range and range rate has unit Jacobian.
            # Score the original coordinates and keep them in the chain.
            function move(rng, x)
                step = setup.move(rng, x - trend(x))
                return (; step..., z = step.z + trend(step.z))
            end
            return (; setup.starts, move)
        end
    end
    return chainproposal(z, w, chains, 5; angular)
end

function attributablescore(ctx, A, proposal, method)
    @unpack od, idxs, params = ctx
    T = typeof(ctx.jd)
    # Newtonian accelerations preserve phase volume. For other dynamics
    # propagate the fixed-time state derivatives with the residuals.
    dz, res, buffer = if method.prior isa PopulationPrior &&
                         od.dynamics !== newtonian! && od.dynamics !== sunearthmoon!
        work = AttributableBuffer(ctx, A)
        work.dz, work.res, work.buffer
    else
        buf = PropresBuffer(od, zeros(T, 6), dtutc2jdtdb(date(A)), idxs, params)
        nothing, init_optical_residuals(T, od, idxs), buf
    end
    m = method.initial
    function score(x)
        abs(x[1]) <= π && abs(x[2]) < π/2 && all(isfinite, x) || return :outside
        z = physicalcoordinates(A, x)
        ρ, v = z[5], z[6]
        ρ > 0 && insupport(m.domain, (ρ, v), ctx) || return :outside
        lp = logprior(m.prior, (ρ, v), ctx)
        lp == -Inf && return :outside
        emission = attr2bary(A, z)
        q = isnothing(dz) ? emission : emission .+ dz
        fit = attributablefit!(ctx, A, z, res, buffer, q)
        fit isa Symbol && return fit
        state = cte.(SVector{6}(fit.state))
        m.bound && !rangebound(state, ctx) && return :outside
        if method.prior isa PopulationPrior
            lp += populationcorrection(method.prior, ctx, A, z, state, emission)
            isfinite(lp) || return :outside
            if !isnothing(dz)
                lp += first(logabsdet(TS.jacobian(fit.state)))
                isfinite(lp) || return :derivatives
            end
        end
        # Match the endpoint proposal support, without solving for the state
        # from the endpoints or including the endpoint proposal density.
        a, b = first(res), last(res)
        r = norm(cte.(SVector{3}(losvector(first(buffer.optical))))) / au
        s = norm(cte.(SVector{3}(losvector(last(buffer.optical))))) / au
        u = SVector(cte(ra(a)), cte(dec(a)), r, cte(ra(b)), cte(dec(b)), s)
        y = endpointcoordinates(proposal, u)
        insupport(m.domain, (y[3], y[6]), ctx) || return :outside
        maximum(abs, y[SVector(1, 2, 4, 5)]) <= method.nsigma || return :outside
        # Convert solid angle and range to RA, Dec and log range.
        logdensity = fit.loglikelihood + lp + x[5] + log(cos(x[2]))
        return (; state, fit.chi2, fit.loglikelihood, logdensity, first_range = r)
    end
end

"""
    shortarcod(od, [params,] method::AttributableMCMC; kwargs...)

Use the same options and convergence checks as [`MCMCRanging`](@ref).
The first six diagnostics refer to RA relative to the anchor, declination
[rad], east and north rates [rad/day], natural log of range in au and
range rate [au/day]. Each transition evaluates the original observations
without refitting the angular coordinates.
"""
shortarcod(od::OpticalODProblem, method::AttributableMCMC; kwargs...) =
    shortarcod(od, Parameters(method), method; kwargs...)

function rangingtrial(od, params, method::AttributableMCMC, anchor, timing_sigma, rng, nchunks, mapchunks)
    base, timing_sigma = rangingcontext(od, params, anchor, timing_sigma, nchunks)
    trk = base.anchor
    isnothing(trk) && throw(ArgumentError("AttributableMCMC requires a ranging anchor"))
    m = method.initial
    A = RangingFrame(base)
    ctx, work = rangingbuffer(base, A, last(m.domain.ρ), OpticalGaussian(), mapchunks)
    proposal = endpointproposal(ctx, m)
    failures = Dict{Symbol,Int}()
    raster = rangingraster(ctx, A, m, work, failures, nchunks, mapchunks)
    # The starting raster uses the range limits only. Do not start a
    # chain in an empty population bin.
    function supported(node)
        method.prior isa PopulationPrior || return true
        return isfinite(populationcorrection(method.prior, ctx, A, node.z,
                                             node.orbit.state, attr2bary(A, node.z)))
    end
    setup = chainproposal(A, raster, method.chains; supported)
    if !isnothing(setup)
        score = attributablescore(ctx, A, proposal, method)
        all(x -> mhpoint(score, x) isa NamedTuple, setup.starts) || (setup = nothing)
    end
    chains, stats = samplechains(ctx, rng, setup, method, nchunks, mapchunks) do
        attributablescore(ctx, A, proposal, method)
    end
    initial = (; method = m, timing_sigma, failures, accepted = count(>(0), raster.masses))
    return chainsolution(ctx, method, initial, nothing, chains, stats), ctx
end
