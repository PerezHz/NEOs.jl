struct RangeCoordinates end
struct CartesianCoordinates end

# Existing custom systematic-ranging priors take (range, range rate).
priorcoordinates(prior) = RangeCoordinates()
priorcoordinates(::BoundedCartesianPrior) = CartesianCoordinates()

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
                    loglike = nothing)
    length(state) == 6 || throw(DimensionMismatch("Expected a six-dimensional state"))
    all(isfinite, state) || return -Inf
    lp = logprior(target.prior, state, ctx)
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
