"""
    StatisticalRanging(; prior, domain, trials = 1000, nsigma = 3, tol = 1e-5, maxiter = 8)

Sample orbits from the first and last accepted observations. Specify a Cartesian
prior, e.g. [`BoundedCartesianPrior`](@ref) or [`AttributablePrior`](@ref).
Draw the first topocentric range
[au] and the range difference divided by the receiving time span [au/day]
uniformly on `domain`, by default `FlatRangePrior((0.0001, 5.0), (-0.05, 0.05))`.
Draw each whitened angular residual uniformly between `-nsigma` and `nsigma`.
These limits restrict the sample, not the definition of the prior.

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
    tol::Float64
    maxiter::Int
    function StatisticalRanging(; prior, domain = FlatRangePrior((0.0001, 5.0), (-0.05, 0.05)),
                                trials::Int = 1000, nsigma = 3, tol = 1e-5, maxiter::Int = 8)
        priorcoordinates(prior) isa CartesianCoordinates ||
            throw(ArgumentError("Expected a Cartesian prior"))
        trials > 0 && maxiter > 0 && isfinite(nsigma) && nsigma > 0 &&
            isfinite(tol) && tol > 0 || throw(ArgumentError("Invalid sampling or fit limits"))
        new{typeof(prior)}(prior, domain, trials, nsigma, tol, maxiter)
    end
end

Parameters(::StatisticalRanging; kwargs...) = Parameters(ManifoldOfVariations(); kwargs...)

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
    # Change from rate to the second range, and from the four independent
    # uniform deviates to east and north residuals in arcseconds.
    ρ, v = method.domain.ρ, method.domain.vρ
    logproposal = -log(ρ[2] - ρ[1]) - log(v[2] - v[1]) - log(span) -
                  4log(2 * method.nsigma) - sum(logdet, L)
    sites = [params.eph_ea(t)[1:3] + obsposvelECI(observatory(x),
             datetime2julian(date(x)))[1:3] / au for (x,t) in zip(obs, times)]
    return (; idxs, times, span, sites, L, logproposal)
end

function endpointdraw(rng, proposal, method)
    @unpack domain, nsigma = method
    ρ = rand(rng, Uniform(domain.ρ...))
    v = rand(rng, Uniform(domain.vρ...))
    noise = Uniform(-nsigma, nsigma)
    a = proposal.L[1] * SVector(rand(rng, noise), rand(rng, noise))
    b = proposal.L[2] * SVector(rand(rng, noise), rand(rng, noise))
    return SVector(a[1], a[2], ρ, b[1], b[2], ρ + v * proposal.span)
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

"""
    shortarcod(od, [params,] method::StatisticalRanging; kwargs...)

Attempt `method.trials` draws. Use a seeded `rng` for reproducibility. The
timing uncertainties, nominal selection and batching options are the same
as for [`SystematicRanging`](@ref). Only [`AttributablePrior`](@ref) needs an anchor.
Inspect `diagnostics(sol)` for the effective sample size, draws outside the
prior and numerical failures. `sol.payload.origins` gives the endpoint draws
(east, north, range at each epoch), log Jacobians and iteration counts.
"""
shortarcod(od::OpticalODProblem, method::StatisticalRanging; kwargs...) =
    shortarcod(od, Parameters(method), method; kwargs...)

function shortarcod(od::OpticalODProblem{D,T}, params::Parameters{T}, method::StatisticalRanging;
                    anchor = nothing, timing_sigma = nothing, rng = default_rng(), nominal = NoNominal(),
                    context = nothing, nchunks::Int = 1, mapchunks = map) where {D,T}
    base, timing_sigma = rangingcontext(od, params, anchor, timing_sigma, nchunks)
    method.prior isa AttributablePrior && isnothing(base.anchor) &&
        throw(ArgumentError("AttributablePrior requires a ranging anchor"))
    target = OrbitPosterior(method.prior)
    offset = params.bwdoffset
    ctx = rangingoffset(base, last(method.domain.ρ), target.likelihood, mapchunks)
    proposal = endpointproposal(ctx, method)
    @unpack trials = method
    points = [endpointdraw(rng, proposal, method) for _ in 1:trials]
    chunks = Iterators.partition(enumerate(points), cld(trials, nchunks))
    results = mapchunks(chunks) do chunk
        work = endpointbuffer(ctx, proposal)
        @unpack idxs, jd = ctx
        @unpack residuals, full = work
        map(chunk) do (i, u)
            # Reserve the full range in the buffers, but integrate only
            # the extra light time to the first emission for this draw.
            p = Parameters(ctx.params; bwdoffset = offset + u[3] / c_au_per_day)
            fit = solveendpoints!(work, ctx, proposal, u, method, p)
            fit isa Symbol && return fit
            @unpack q, logjac, iter = fit
            propres!(residuals, ctx.od, q, jd, p; buffer = full, idxs)
            l = loglikelihood(target.likelihood, residuals, ctx)
            if !isfinite(l)
                empty!(residuals)
                append!(residuals, init_optical_residuals(T, ctx.od, idxs))
                return :propagation
            end
            lp = logdensity(target, q, ctx; loglike = l, jet = fit.jet)
            lp == -Inf && return :outside
            w = lp - proposal.logproposal - logjac
            isfinite(w) || return :weight
            orbit = ShortArcOrbit(i, q, sum(chi2, residuals), l)
            return (; orbit, w, logjac, iter)
        end
    end
    samples, logweights = ShortArcOrbit{T}[], T[]
    origins = NamedTuple{(:u, :logjac, :iter), Tuple{SVector{6,T},T,Int}}[]
    failures = Dict{Symbol,Int}()
    for x in Iterators.flatten(results)
        if x isa Symbol
            failures[x] = get(failures, x, 0) + 1
            continue
        end
        push!(samples, x.orbit)
        push!(logweights, x.w)
        push!(origins, (; u = points[x.orbit.id], x.logjac, x.iter))
    end
    outside = pop!(failures, :outside, 0)
    weights = isempty(samples) ? nothing : exp.(logweights .- maximum(logweights))
    effective = isnothing(weights) ? nothing : sum(weights)^2 / sum(abs2, weights)
    status = isempty(samples) ? :no_solution : isempty(failures) ? :success : :partial
    info = (; status, measure = :cartesian_posterior, method, timing_sigma, mask = ctx.idxs,
             anchor = ctx.anchor, trials, accepted = length(samples), effective, outside, failures,
             bwdoffset = ctx.params.bwdoffset)
    payload = (; origins, proposal.logproposal)
    sol = ShortArcSolution(od.dynamics, ctx.jd, samples, info; weights, payload)
    return withnominal(sol, nominal, nominal isa AutomaticNominal ? ctx : context)
end
