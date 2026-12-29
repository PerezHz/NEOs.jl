"""
    gaussianwalk(L; independent = nothing, fraction = 0)

Propose a Gaussian step with fixed covariance `L * L'`. With probability
`fraction`, draw instead from the fixed distribution `independent`.
Choose the kernel before proposing and use its own Hastings ratio.
"""
function gaussianwalk(L; independent = nothing, fraction = 0)
    0 <= fraction <= 1 && (iszero(fraction) || !isnothing(independent)) ||
        throw(ArgumentError("Invalid independent proposal or fraction"))
    return function (rng, z)
        if fraction > 0 && rand(rng) < fraction
            y = oftype(z, rand(rng, independent))
            return (; z = y, kernel = :independent, logforward = logpdf(independent, y),
                    logreverse = logpdf(independent, z))
        end
        # The forward and reverse densities of the random walk cancel.
        y = z + L * randn(rng, eltype(z), length(z))
        return (; z = oftype(z, y), kernel = :walk, logforward = 0., logreverse = 0.)
    end
end

function mhpoint(target, z)
    value = target(z)
    value isa Symbol && return value
    value isa Real && (value = (; logdensity = value))
    value.logdensity == -Inf && return :outside
    isfinite(value.logdensity) || return :nonfinite
    return (; value..., z)
end

"""
    metropolishastings(rng, target, propose, start; draws, warmup = 0, maxfailures = 0)

Run one chain and retain `draws` transitions after `warmup`. Give each chain
its own random number generator, starting point and work buffers.

`target(z)` returns a log density in the sampled coordinates, or a named
tuple containing `logdensity` and any quantities to retain with `z`. Return
`-Inf` or `:outside` for zero density and another symbol for a failed
evaluation. `propose(rng, z)` returns `z` (the proposed coordinates), `kernel`,
`logforward` and `logreverse`. A zero reverse density rejects the move without
evaluating the target. Neither function may mutate the current point or
reuse storage returned in a previous step.

Keep the current point after every rejection. Count failures during warm-up
as well, stopping when their number exceeds `maxfailures`. The kernel labels
and acceptance flags refer only to retained draws. A completed chain does
not by itself establish convergence.
"""
function metropolishastings(rng::AbstractRNG, target, propose, start; draws::Int,
                            warmup::Int = 0, maxfailures::Int = 0)
    draws > 0 && warmup >= 0 && maxfailures >= 0 ||
        throw(ArgumentError("Invalid chain length, warm-up or failure limit"))
    current = mhpoint(target, start)
    current isa Symbol && throw(ArgumentError("Invalid initial point: $current"))
    chain = (; samples = typeof(current)[], accepted = falses(0), kernels = Symbol[],
             outside = 0, failures = Dict{Symbol,Int}(), status = :stuck)
    return mhsteps!(rng, target, propose, current, chain, draws, warmup, maxfailures)
end

# Append transitions without rescoring the last state or resetting the failure budget.
function mhsteps!(rng, target, propose, current, chain, draws, warmup, maxfailures)
    @unpack samples, accepted, kernels, outside, failures, status = chain
    offset = length(samples)
    nfailed = sum(values(failures))
    resize!(samples, offset + draws)
    resize!(kernels, offset + draws)
    resize!(accepted, offset + draws)
    for i in offset+1-warmup:offset+draws
        i > offset && (accepted[i] = false)
        step = propose(rng, current.z)
        @unpack logforward, logreverse = step
        candidate = if !isfinite(logforward) || isnan(logreverse) || logreverse == Inf
            :proposal
        elseif logreverse == -Inf
            nothing
        else
            mhpoint(target, step.z)
        end
        if candidate isa NamedTuple
            ratio = (candidate.logdensity - current.logdensity) + (logreverse - logforward)
            if isnan(ratio)
                candidate = :nonfinite
            elseif log(rand(rng)) < ratio
                if i > offset
                    accepted[i] = true
                    candidate.z != current.z && (status = :success)
                end
                current = candidate
            end
        end
        if candidate === :outside
            outside += 1
        elseif candidate isa Symbol
            failures[candidate] = get(failures, candidate, 0) + 1
            nfailed += 1
        end
        if i > offset
            samples[i] = current
            kernels[i] = step.kernel
        end
        if nfailed > maxfailures
            status = :failure_limit
            n = max(i, offset)
            resize!(samples, n)
            resize!(kernels, n)
            resize!(accepted, n)
            break
        end
    end
    return (; status, samples, kernels, accepted, outside, failures)
end

"""
    mhdiagnostics(samples)

Check the retained draws of each continuous variable before pooling chains.
The dimensions of `samples` are draw, chain and variable. Report the rank
normalized split R-hat, bulk and tail effective sample sizes and Monte Carlo
standard error of the mean. These checks cannot detect an unvisited mode.
"""
function mhdiagnostics(samples::AbstractArray{<:Real,3})
    size(samples, 1) >= 10 && size(samples, 2) >= 2 && size(samples, 3) > 0 ||
        throw(ArgumentError("Expected at least ten draws, two chains and one variable"))
    bulk, rhat = MCMCDiagnosticTools.ess_rhat(samples)
    tail = MCMCDiagnosticTools.ess(samples; kind = :tail)
    mcse = MCMCDiagnosticTools.mcse(samples)
    converged = all(x -> isfinite(x) && x <= 1.01, rhat) &&
                all(x -> isfinite(x) && x >= 400, bulk) &&
                all(x -> isfinite(x) && x >= 400, tail) && all(isfinite, mcse)
    return (; converged, rhat, bulk, tail, mcse)
end
