# Only a flat prior on the search domain can be widened along with it.
ranginglimits(m::StatisticalRanging) =
    (m.domain, m.prior isa AttributablePrior && m.prior.prior === m.domain)
ranginglimits(m::MCMCRanging) = ranginglimits(m.initial)
ranginglimits(m::AttributableMCMC) = (m.initial.domain, m.initial.prior === m.initial.domain)

function endpointoptions(m, domain)
    @unpack trials, nsigma, angles, pilot, pilot_log_fraction, broad, tol, maxiter = m
    prior = AttributablePrior(domain; bound = m.prior.bound)
    return (; prior, domain, trials, nsigma, angles, pilot, pilot_log_fraction, broad, tol, maxiter)
end

withdomain(m::StatisticalRanging, domain) = StatisticalRanging(; endpointoptions(m, domain)...)

function withdomain(m::MCMCRanging, domain)
    @unpack chains, draws, warmup, maxfailures, extend = m
    return MCMCRanging(; endpointoptions(m.initial, domain)..., chains, draws, warmup, maxfailures, extend)
end

function withdomain(m::AttributableMCMC, domain)
    @unpack nsigma, chains, draws, warmup, maxfailures, extend = m
    prior = AttributablePrior(domain; bound = m.initial.bound)
    return AttributableMCMC(; domain, prior, grid = m.initial.grid, nsigma, chains, draws,
                            warmup, maxfailures, extend)
end

# Use the first topocentric range in all three parameterizations. Repeated
# states in converged chains have the same mass as accepted transitions.
function edgemass(::StatisticalRanging, sol, cutoff)
    w = sampleweights(sol)
    return sum(i -> sol.payload.origins[i].u[3] >= cutoff ? w[i] : zero(eltype(w)), eachindex(w))
end

firstrange(::MCMCRanging, x) = x.z[3]
firstrange(::AttributableMCMC, x) = x.first_range

function edgemass(m::Union{MCMCRanging, AttributableMCMC}, sol, cutoff)
    n = sum(count(x -> firstrange(m, x) >= cutoff, c.samples) for c in sol.payload.chains)
    return n / length(orbits(sol))
end

function shortarcod(od::OpticalODProblem{D,T}, params::Parameters{T},
                    method::Union{StatisticalRanging, MCMCRanging, AttributableMCMC};
                    anchor = nothing, timing_sigma = nothing, rng = default_rng(), nominal = NoNominal(),
                    context = nothing, nchunks::Int = 1, mapchunks = map, max_range = nothing) where {D,T}
    domain, matched = ranginglimits(method)
    upper = last(domain.ρ)
    limit = isnothing(max_range) ?
        (matched && domain === DEFAULT_RANGING_DOMAIN ? 40.0 : upper) : Float64(max_range)
    isfinite(limit) && limit >= upper || throw(ArgumentError("Invalid maximum range"))
    matched || limit == upper || throw(ArgumentError("Extending the domain requires a matching flat prior"))
    retries = 0
    while true
        sol, ctx = rangingtrial(od, params, method, anchor, timing_sigma, rng, nchunks, mapchunks)
        edge_mass = isnothing(sampleweights(sol)) ? nothing : edgemass(method, sol, 0.9upper)
        if isnothing(edge_mass) || edge_mass < 0.01 || upper >= limit
            info = (; diagnostics(sol)..., domain, retries, edge_mass)
            sol = ShortArcSolution(sol.dynamics, sol.jd, sol.samples, sol.masses, info, sol.payload, nothing)
            return withnominal(sol, nominal, nominal isa AutomaticNominal ? ctx : context)
        end
        upper = min(2upper, limit)
        domain = FlatRangePrior((first(domain.ρ), upper), domain.vρ)
        method = withdomain(method, domain)
        retries += 1
    end
end
