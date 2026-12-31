struct RangeCoordinates end
struct CartesianCoordinates end

# Existing custom systematic-ranging priors take (range, range rate).
priorcoordinates(prior) = RangeCoordinates()
priorcoordinates(::BoundedCartesianPrior) = CartesianCoordinates()

function rangeprior(prior)
    priorcoordinates(prior) isa RangeCoordinates ||
        throw(ArgumentError("Expected a range and range-rate prior"))
    # Treat a zero power as flat also when checking the search limits.
    return prior isa PowerLawRangePrior && iszero(prior.exponent) ? prior.domain : prior
end

abstract type AbstractAttributablePrior end

"""
    AttributablePrior(prior; bound = true)

Extend a range and range-rate prior to six dimensions with uniform density
per unit solid angle and per unit east and north angular rate. Use the same
anchor and geometric emission time as [`SystematicRanging`](@ref). By
default exclude heliocentrically unbound states at the common epoch.
"""
struct AttributablePrior{P} <: AbstractAttributablePrior
    prior::P
    bound::Bool
    function AttributablePrior(prior; bound::Bool = true)
        prior = rangeprior(prior)
        new{typeof(prior)}(prior, bound)
    end
end

priorcoordinates(::AbstractAttributablePrior) = CartesianCoordinates()
anchorprior(p::AttributablePrior) = p

# Statistical ranging already propagated the state derivatives in the
# endpoint solve. Other Cartesian priors need only the state.
trylogprior(p, state, ctx, jet) = logprior(p, state, ctx)

function logprior(p::AbstractAttributablePrior, state, ctx::ShortArcContext)
    lp = trylogprior(p, state, ctx, nothing)
    return lp isa Symbol ? -Inf : lp
end

function trylogprior(p::AbstractAttributablePrior, state, ctx::ShortArcContext, jet)
    @unpack anchor, params, jd = ctx
    isnothing(anchor) && throw(ArgumentError("Expected a ranging anchor"))
    base = anchorprior(p)
    base.bound && !rangebound(state, ctx) && return -Inf
    if isnothing(jet)
        T = typeof(jd)
        if p isa PopulationPrior
            q = collect(state)
        else
            set_od_order(T, 1)
            q = [state[i] + TaylorN(T, i, order = 1) for i in 1:6]
        end
        bwd, fwd, _ = propres(ctx.od, q, jd, lighttimeparams(ctx, state); idxs = ctx.idxs)
        logscale = zero(T)
    else
        @unpack bwd, fwd, logscale = jet
    end
    observer, sun = observerstates(date(anchor), observatory(anchor), params)
    site = observer + sun
    tr = dtutc2jdtdb(date(anchor)) - JD_J2000
    t = tr
    for _ in 1:8
        lasttime(bwd) <= t <= lasttime(fwd) || return :propagation
        x = bwdfwdeph(t, bwd, fwd, false, false)
        y = cte.(x) - site
        ρ = euclid3D(y)
        isfinite(ρ) && ρ > 0 || return :domain
        te = tr - ρ / c_au_per_day
        if abs(te - t) <= 2eps(tr)
            n = y[1:3] / ρ
            rate = dot(n, y[4:6])
            lp = logprior(base.prior, (ρ, rate), ctx)
            lp == -Inf && return -Inf
            isfinite(lp) || return :weight
            # The population density is already per unit Cartesian volume
            # at the common epoch. The anchor only sets the domain and V.
            if p isa PopulationPrior
                return lp + logpopulation(p, state, ctx, cte.(x), ρ, observer)
            end
            # The fixed-time state transition omits the dependence of the
            # emission epoch on range. The observer stays at reception.
            radial = dot(n, cte.(x[4:6]))
            radial > -c_au_per_day || return :domain
            lj = first(logabsdet(TS.jacobian(x))) - logscale
            isfinite(lj) || return :derivatives
            return lp + lj - log1p(radial / c_au_per_day) - 4log(ρ)
        end
        t = te
    end
    return :nonconverged
end

"""
    OrbitPosterior([likelihood,] prior)

Unnormalized density per unit Cartesian phase volume at the common epoch.
The default likelihood is `OpticalGaussian()`. A Cartesian prior implements
`priorcoordinates(prior) = CartesianCoordinates()` and `logprior(prior, state, ctx)`.
A range-plane prior alone does not specify a six-dimensional density.
"""
struct OrbitPosterior{L,P}
    likelihood::L
    prior::P
    function OrbitPosterior(likelihood::L, prior::P) where {L,P}
        priorcoordinates(prior) isa CartesianCoordinates ||
            throw(ArgumentError("Expected a Cartesian prior"))
        new{L,P}(likelihood, prior)
    end
end

OrbitPosterior(prior) = OrbitPosterior(OpticalGaussian(), prior)

"""
    logdensity(target, state, ctx; loglike = nothing)
    logdensity(target, A, z, ctx)

Evaluate the log posterior in Cartesian or physical attributable coordinates.
In Cartesian coordinates a previously computed log likelihood for the same
state, model and observations can be supplied to avoid propagating again.
Proposal densities and quadrature weights are not part of the target.
"""
function logdensity(target::OrbitPosterior, state::AbstractVector, ctx::ShortArcContext;
                    loglike = nothing, jet = nothing)
    length(state) == 6 || throw(DimensionMismatch("Expected a six-dimensional state"))
    all(isfinite, state) || return -Inf
    lp = trylogprior(target.prior, state, ctx, jet)
    # Keep rejection reasons for the endpoint sampler only.
    lp isa Symbol && return isnothing(jet) ? -Inf : lp
    isfinite(lp) || return -Inf
    l = isnothing(loglike) ? loglikelihood(target.likelihood, state, ctx) : loglike
    return isfinite(l) ? l + lp : -Inf
end

function logdensity(target::OrbitPosterior, A::AdmissibleRegion, z::AbstractVector,
                    ctx::ShortArcContext)
    state, lj = stateandlogjac(A, z, ctx)
    isfinite(lj) || return -Inf
    return logdensity(target, state, ctx) + lj
end
