"""Rule for selecting an orbit without changing the sample or its weights."""
abstract type AbstractNominalSelector end

"""Leave the nominal orbit unspecified."""
struct NoNominal <: AbstractNominalSelector end

"""Select the member with the smallest astrometric chi-square."""
struct MinimumChiSquare <: AbstractNominalSelector end

"""Select the member closest to the weighted sky median at one station and epoch."""
struct NearestSkyMedian <: AbstractNominalSelector end

"""Minimize the weighted mean of `loss(candidate, member, context)` over the sample."""
struct MinimumExpectedLoss{L} <: AbstractNominalSelector
    loss::L
end

"""Result of a nominal-orbit selection at a common epoch [JD TDB]."""
struct NominalSelection{O, R, S, T, M}
    status::Symbol
    orbit::O
    origin::Symbol
    rule::R
    score::S
    epoch::T
    modes::M
end

NominalSelection(status, orbit, origin, rule, score, epoch) =
    NominalSelection(status, orbit, origin, rule, score, epoch, ())

nominalorbit(choice::NominalSelection) = choice.orbit

"""Select member `i` of `sol` without changing sample order."""
memberselection(sol, i; rule, score = nothing) =
    NominalSelection(:success, orbits(sol)[i], :member, rule, score, epoch(sol))

"""Select a derived orbit at the common epoch of `sol`."""
derivedselection(sol, orbit::ShortArcOrbit; rule, score = nothing) =
    NominalSelection(:success, orbit, :derived, rule, score, epoch(sol))

"""Record why no nominal orbit was selected."""
emptyselection(sol, status; rule) =
    NominalSelection(status, nothing, :none, rule, nothing, epoch(sol))

"""
    selectnominal(sol, rule, context = nothing)

Choose an orbit from a short-arc solution. Ties are resolved by sample ID.
Weighted selectors consider only members with positive mass.
For `NearestSkyMedian()`, pass the output of [`predictsky`](@ref) for one
epoch as the context. The score is the angular separation in radians.
"""
selectnominal(sol::AbstractShortArcSolution, rule::AbstractNominalSelector) =
    selectnominal(sol, rule, nothing)

selectnominal(sol::AbstractShortArcSolution, rule::NoNominal, ctx) =
    emptyselection(sol, :not_requested; rule)

function bestmember(score, sol, rule, idxs = eachindex(orbits(sol)))
    samples = view(orbits(sol), idxs)
    isempty(samples) && return emptyselection(sol, :no_members; rule)
    scores = map(score, samples)
    all(isfinite, scores) || return emptyselection(sol, :invalid_score; rule)
    i = argmin(i -> (scores[i], samples[i].id), eachindex(samples))
    return memberselection(sol, idxs[i]; rule, score = scores[i])
end

selectnominal(sol::AbstractShortArcSolution, rule::MinimumChiSquare, ctx) =
    bestmember(x -> x.chi2, sol, rule)

function selectnominal(sol::AbstractShortArcSolution, rule::MinimumExpectedLoss, ctx)
    w = sampleweights(sol)
    isnothing(w) && return emptyselection(sol, :no_weights; rule)
    idxs = findall(>(0), w)
    samples = orbits(sol)
    return bestmember(sol, rule, idxs) do x
        sum(w[i] * rule.loss(x, samples[i], ctx) for i in idxs)
    end
end

# First order statistic whose cumulative mass is at least one half.
function weightedmedian(x, w)
    p = sortperm(x)
    return x[p[searchsortedfirst(cumsum(w[p]), sum(w)/2)]]
end

function skyunit(ra, dec)
    s, c = sind(ra), cosd(ra)
    return SVector(c*cosd(dec), s*cosd(dec), sind(dec))
end

skyangle(a, b) = atan(norm(cross(a, b)), dot(a, b))

"""
    SelectionContext(params, observer, time)

Request a sky prediction at a single UTC epoch when selecting a nominal
orbit during the solve. Pass an existing prediction instead to reuse it.
"""
struct SelectionContext{P, O}
    params::P
    observer::O
    time::DateTime
end

function selectnominal(sol::AbstractShortArcSolution, rule::NearestSkyMedian, ctx::SelectionContext)
    isnothing(sampleweights(sol)) && return emptyselection(sol, :no_weights; rule)
    sky = predictsky(sol, ctx.observer, [ctx.time], ctx.params)
    return selectnominal(sol, rule, sky)
end

function selectnominal(sol::AbstractShortArcSolution, rule::NearestSkyMedian, sky)
    w = sampleweights(sol)
    isnothing(w) && return emptyselection(sol, :no_weights; rule)
    isnothing(sky) && return emptyselection(sol, :no_context; rule)
    sky.solution === sol && length(sky.times) == 1 && sky.ids == [x.id for x in orbits(sol)] ||
        throw(ArgumentError("Expected predictions for this solution and one receiving epoch"))
    idxs = findall(>(0), w)
    w = view(w, idxs)
    points = view(vec(sky.data), idxs)
    ids = view(sky.ids, idxs)
    any(ismissing, points) && return emptyselection(sol, :incomplete_sky; rule)
    dirs = [skyunit(x.ra, x.dec) for x in points]
    meanvec = sum(w .* dirs)
    if any(v -> dot(v, meanvec) <= 0, dirs) || hypot(meanvec[1], meanvec[2]) < sqrt(eps(eltype(w)))
        # For a broad cloud or a degenerate RA, use the spherical medoid.
        scores = [sum(w .* skyangle.(Ref(v), dirs)) for v in dirs]
        i = argmin(j -> (scores[j], ids[j]), eachindex(scores))
        center = dirs[i]
    else
        ref = atand(meanvec[2], meanvec[1])
        ra = ref + weightedmedian([mod(x.ra-ref+180, 360)-180 for x in points], w)
        dec = weightedmedian([x.dec for x in points], w)
        center = skyunit(ra, dec)
    end
    scores = skyangle.(Ref(center), dirs)
    i = argmin(j -> (scores[j], ids[j]), eachindex(scores))
    return memberselection(sol, idxs[i]; rule, score = scores[i])
end
