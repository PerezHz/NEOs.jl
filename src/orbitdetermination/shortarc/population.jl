"""
    OrbitalPopulation(q, e, i, H, counts)

Tabulate a population in perihelion distance [au], eccentricity, ecliptic
inclination [deg] and absolute magnitude. Pass the bin edges on each axis
and the nonnegative number (or relative mass) in each cell, in that order.
Assume uniform density within each cell and uniform orbital angles and
mean anomaly. Only the bound part of the table is used.

See also [`PopulationPrior`](@ref).
"""
struct OrbitalPopulation
    q::Vector{Float64}
    e::Vector{Float64}
    i::Vector{Float64}
    H::Vector{Float64}
    density::Array{Float64,4}
    function OrbitalPopulation(q, e, i, H, counts::AbstractArray{<:Real,4})
        edges = map(x -> collect(Float64, x), (q, e, i, H))
        all(x -> length(x) >= 2 && all(isfinite, x) && all(>(0), diff(x)), edges) ||
            throw(ArgumentError("Expected finite increasing bin edges"))
        q, e, i, H = edges
        first(q) >= 0 && first(e) >= 0 && 0 <= first(i) < last(i) <= 180 ||
            throw(ArgumentError("Invalid orbital element limits"))
        size(counts) == map(x -> length(x) - 1, edges) ||
            throw(DimensionMismatch("Expected one count per population bin"))
        # Leave H integrated until a magnitude is supplied.
        density = counts ./ diff(q) ./ reshape(diff(e), 1, :) ./
                  reshape(deg2rad.(diff(i)), 1, 1, :)
        all(x -> isfinite(x) && x >= 0, density) && any(>(0), density) ||
            throw(ArgumentError("Invalid population counts"))
        return new(q, e, i, H, density)
    end
end

"""
    PopulationPrior(model; domain, V = nothing, sigma = 0.5, overflow = true)

Use an [`OrbitalPopulation`](@ref) for bound orbits within the anchor range
and rate limits of [`AttributablePrior`](@ref). By default use the standard
ranging domain. Supply an apparent V magnitude at the anchor to condition
on photometry with Gaussian uncertainty `sigma` [mag]. Otherwise marginalize
over the tabulated H bins. With `overflow = true`, extend the density of
the last H bin to fainter magnitudes only when conditioning on V.

Use with [`StatisticalRanging`](@ref), [`ProfileRanging`](@ref),
[`MCMCRanging`](@ref) or [`AttributableMCMC`](@ref).
"""
struct PopulationPrior{P} <: AbstractAttributablePrior
    base::AttributablePrior{P}
    model::OrbitalPopulation
    V::Union{Nothing,Float64}
    sigma::Float64
    overflow::Bool
    function PopulationPrior(model::OrbitalPopulation; domain::FlatRangePrior = DEFAULT_RANGING_DOMAIN,
                             V = nothing, sigma = 0.5, overflow::Bool = true)
        isnothing(V) || isfinite(Float64(V)) || throw(ArgumentError("Expected a finite V magnitude"))
        0 < Float64(sigma) < Inf || throw(ArgumentError("Invalid magnitude uncertainty"))
        return new{typeof(domain)}(AttributablePrior(domain), model, V, sigma, overflow)
    end
end

anchorprior(p::PopulationPrior) = p.base

function logpopulationdensity(p, q, e, i, H)
    m = p.model
    a, b, c = searchsortedlast(m.q, q), searchsortedlast(m.e, e), searchsortedlast(m.i, i)
    1 <= a < length(m.q) && 1 <= b < length(m.e) && 1 <= c < length(m.i) || return -Inf
    weights = view(m.density, a, b, c, :)
    isnothing(H) && return log(sum(weights))
    isfinite(H) || return -Inf
    # Integrate the photometric likelihood over each bin, including the
    # tails when the inferred absolute magnitude is outside the table.
    dist = Normal(H, p.sigma)
    total = -Inf
    for k in eachindex(weights)
        iszero(weights[k]) && continue
        lo, hi = m.H[k], m.H[k+1]
        upper = p.overflow && k == lastindex(weights) ? Inf : hi
        term = log(weights[k]) - log(hi - lo) + logdiffcdf(dist, upper, lo)
        isfinite(term) || continue
        total = max(total, term) + log1p(exp(-abs(total - term)))
    end
    return total
end

function logpopulation(p, state, ctx, emission, ρ, observer)
    sun = SVector{6}(ctx.params.eph_su(ctx.jd - JD_J2000))
    x = SMatrix{6,6}(eq2ecl(ϵ0_deg)) * (SVector{6}(state) - sun)
    iszero(cross(x[SVector(1, 2, 3)], x[SVector(4, 5, 6)])) && return -Inf
    (; q, e, i, a) = sampleelements(x)
    0 < e < 1 && 0 < i < 180 || return -Inf
    H = if !isnothing(p.V)
        te = dtutc2days(date(ctx.anchor)) - ρ / c_au_per_day
        r = euclid3D(emission - ctx.params.eph_su(te))
        # Near conjunction or opposition the separate emission and
        # reception times can put the phase cosine just outside [-1, 1].
        d = euclid3D(observer)
        if abs(r^2 + ρ^2 - d^2) <= 2r * ρ
            absolutemagnitude(p.V, r, ρ, d; slope = ctx.params.slope)
        elseif r + ρ < d
            return -Inf
        else
            p.V - 5log10(r * ρ)
        end
    end
    # In Delaunay variables the Cartesian volume per dq de di and
    # angular elements is proportional to sqrt(a) e sin(i) / (1 - e).
    return logpopulationdensity(p, q, e, i, H) + log1p(-e) -
           log(a) / 2 - log(e) - log(sind(i))
end

# Convert the phase density to solid angle, angular rates, range and range
# rate. Include the dependence of emission time on range as in trylogprior.
function populationcorrection(p, ctx, A, z, state, emission)
    ρ = z[5]
    radial = z[6] + dot(topounit(z[1], z[2]), (A.observer + A.sun)[4:6])
    radial > -c_au_per_day || return -Inf
    return logpopulation(p, state, ctx, emission, ρ, A.observer) +
           4log(ρ) + log1p(radial / c_au_per_day)
end
