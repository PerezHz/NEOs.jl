"""Method for short-arc orbit determination with [`shortarcod`](@ref)."""
abstract type AbstractShortArcMethod end

"""Set of orbits compatible with a short arc of observations."""
abstract type AbstractShortArcSolution end

"""
    shortarcod(od, params, method; kwargs...)

Determine a set of orbits from an optical OD problem. Extend this function for
each subtype of [`AbstractShortArcMethod`](@ref). Unlike a preliminary orbit,
the result need not have a nominal state or a covariance matrix.
"""
function shortarcod end

"""
    ShortArcOrbit(id, state, chi2, loglikelihood)

One barycentric equatorial state [au, au/day] at the epoch of its solution.
The identifier refers to the sample, not to the position in the output vector.
"""
struct ShortArcOrbit{T <: Real}
    id::Int
    state::SVector{6, T}
    chi2::T
    loglikelihood::T
end

ShortArcOrbit(id::Int, state::AbstractVector{T}, s::T, l::T) where {T <: Real} =
    ShortArcOrbit(id, SVector{6, T}(state), s, l)

"""
    ShortArcSolution(dynamics, jd, samples, info; weights, payload, nominal)

Store the samples of a short-arc solution at a common epoch `jd` [JD TDB].
Give `info` a `status` and a `measure`. Pass nonnegative masses for a weighted
sample and omit them for a confidence set. Store method-specific results in
`payload` and any nominal selection separately from the samples.
"""
struct ShortArcSolution{D, T, W, I, P, N} <: AbstractShortArcSolution
    dynamics::D
    jd::T
    samples::Vector{ShortArcOrbit{T}}
    masses::W
    info::I
    payload::P
    nominal::N
end

function ShortArcSolution(dynamics, jd::T, samples::Vector{ShortArcOrbit{T}}, info;
                          weights = nothing, payload = nothing, nominal = nothing) where {T}
    isfinite(jd) || throw(ArgumentError("Expected a finite epoch"))
    allunique(x.id for x in samples) || throw(ArgumentError("Repeated sample ID"))
    all(x -> all(isfinite, x.state) && isfinite(x.chi2) && x.chi2 >= 0 &&
        isfinite(x.loglikelihood), samples) || throw(ArgumentError("Invalid orbit sample"))
    ok = info.status in (:success, :partial)
    ok && isempty(samples) && throw(ArgumentError("Expected at least one orbit"))
    masses = nothing
    if !isnothing(weights)
        ok && info.measure != :confidence_set ||
            throw(ArgumentError("This solution cannot carry probability masses"))
        length(weights) == length(samples) || throw(DimensionMismatch("Wrong number of weights"))
        w = collect(T, weights)
        all(isfinite, w) && minimum(w) >= 0 && maximum(w) > 0 ||
            throw(ArgumentError("Expected finite nonnegative weights with positive sum"))
        w ./= maximum(w)
        masses = w ./ sum(w)
    elseif ok && info.measure != :confidence_set
        throw(ArgumentError("Expected sample weights"))
    end
    return ShortArcSolution(dynamics, jd, samples, masses, info, payload, nominal)
end

"""Return the orbit samples in their original order."""
orbits(sol::ShortArcSolution) = sol.samples

"""Return normalized sample masses, or `nothing` if probabilities are unavailable."""
sampleweights(sol::ShortArcSolution) = sol.masses

"""Return the status, measure and settings of a short-arc calculation."""
diagnostics(sol::ShortArcSolution) = sol.info

"""Return the selected nominal orbit, or `nothing` if none was selected."""
nominalorbit(sol::ShortArcSolution) = isnothing(sol.nominal) ? nothing : nominalorbit(sol.nominal)

epoch(sol::ShortArcSolution) = sol.jd
