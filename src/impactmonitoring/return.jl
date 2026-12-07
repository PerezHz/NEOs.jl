"""
    Hole{T <: Real}

A segment of the line of variations, within or at the ends of a [`Return`](@ref),
not covered by the convergence domain of any of its close approaches.

# Fields

- `domain::NTuple{2, T}`: uncovered segment of the line of variations.
- `kind::Symbol`: either `:gap`, `:mismatch`, `:head` or `:tail`.
- `ipbound::T`: upper bound of the impact probability of a virtual impactor
    within the hole.
- `dmin::T`: predicted minimum distance to the planet [planet radii].
- `tip::Bool`: whether the stretching vanishes within the hole.
- `status::Symbol`: either `:negligible`, `:linked`, `:broken` or `:unresolved`.
- `nprobes::Int`: number of probes.
"""
@auto_hash_equals struct Hole{T <: Real}
    domain::NTuple{2, T}
    kind::Symbol
    ipbound::T
    dmin::T
    tip::Bool
    status::Symbol
    nprobes::Int
end

"""
    Return{T, U <: Number} <: AbstractLineOfVariations{T}

A set of virtual asteroids with contiguous LOV indices that have a close
approach within the same time window (shower).

# Fields

- `domain::NTuple{2, T}`: segment of the line of variations.
- `CAs::Vector{CloseApproach{T, U}}`: vector of close approaches, sorted by LOV index.
- `holes::Vector{Hole{T}}`: segments of `domain` not covered by `CAs` (empty
    until the return is refined).
"""
@auto_hash_equals struct Return{T, U <: Number} <: AbstractLineOfVariations{T}
    domain::NTuple{2, T}
    CAs::Vector{CloseApproach{T, U}}
    holes::Vector{Hole{T}}
end

# Outer constructors
Return(domain::NTuple{2, T}, CAs::Vector{CloseApproach{T, U}}) where {T, U} =
    Return{T, U}(domain, CAs, Hole{T}[])

# Abbreviations
const ReturnT1{T} = Union{Return{T, Taylor1{T}}, Return{T, Taylor1S{N, T}}} where {N}

numtypes(::Return{T, U}) where {T, U} = T, U

# Print method for Return
function show(io::IO, x::Return)
    T, U = numtypes(x)
    t = date(x)
    N = length(x.CAs)
    domain = x.domain
    print(io, "Return{$T, $U} at ", t, " with ", N, " VAs covering ", domain)
end

# AbstractLineOfVariations interface
closeapproaches(x::Return) = x.CAs
holes(x::Return) = x.holes
sigma(x::Return) = (lbound(x) + ubound(x)) / 2
nominaltime(x::Return) = mean(nominaltime, x.CAs)

TaylorSeries.order(x::Return{T, U}) where {T, U <: TaylorLOV} =
    TaylorSeries.order(x[1])

getindex(x::Return, i::Int) = x.CAs[i]
getindex(x::Return, idxs::AbstractVector{Int}) = x.CAs[idxs]
firstindex(x::Return) = firstindex(x.CAs)
lastindex(x::Return) = lastindex(x.CAs)

isconvergent(x::Return, ctol::Real) = all(Base.Fix2(isconvergent, ctol), x.CAs)

function convergence_domain(x::Return, ctol::Real)
    ds = convergence_domain.(x.CAs, ctol)
    return (minimum(first, ds), maximum(last, ds))
end

function exponential_weights(x::CloseApproach, σ::Real, ctol::Real)
    dσ = deltasigma(x, σ) / convergence_radius(x, ctol)
    w = 1 / 1000^(abs(dσ) - 1)
    return w
end

for f in (:(targetplane), :(timeofca), :(semimajoraxis), :(distance),
    :(radialvelocity), :(concavity))
    @eval begin
        function $f(x::ReturnT1, σ::Real, ctol::Real)
            d = convergence_domain(x, ctol)
            @assert d[1] ≤ σ ≤ d[2] "`σ` is outside the convergence domain of `x`"
            ws = @. exponential_weights(x.CAs, σ, ctol)
            fs = @. $f(x.CAs, σ)
            return mean(fs, weights(ws))
        end
    end
end

nominaltime(x::ReturnT1, ctol::Real) = timeofca(x, sigma(x), ctol)
nominalstate(x::ReturnT1, ctol::Real) = targetplane(x, sigma(x), ctol)

issamereturn(x::CloseApproach, y::CloseApproach, Δt::Real) = (x.tp == y.tp) &&
    ubound(x) == lbound(y) && difft(x, y) < Δt

# Distance between the target plane coordinates of `x` and `y` at their shared boundary;
# without polynomials, every candidate ties and the earliest one is chosen
function boundarymismatch(x::CloseApproachT1, y::CloseApproachT1)
    σ = ubound(x)
    return hypot(x.x(deltasigma(x, σ)) - y.x(deltasigma(y, σ)),
                 x.y(deltasigma(x, σ)) - y.y(deltasigma(y, σ)))
end

boundarymismatch(::CloseApproach, ::CloseApproach) = false

# Index of the candidate in `idxs` that best continues `x`, towards higher (`fwd = true`)
# or lower LOV indices; ties are broken by the earliest time of close approach
function bestmatch(CAs::AbstractVector{<:CloseApproach}, alive::BitVector,
                   idxs::AbstractVector{Int}, x::CloseApproach, Δt::Real, fwd::Bool)
    j, m = 0, Inf
    for i in idxs
        alive[i] || continue
        y = CAs[i]
        (fwd ? issamereturn(x, y, Δt) : issamereturn(y, x, Δt)) || continue
        d = fwd ? boundarymismatch(x, y) : boundarymismatch(y, x)
        d < m && ((j, m) = (i, d))
    end
    return j
end

"""
    showersnreturns(CAs [, Δt])

Aggregate a vector of close approaches into a vector of returns
given a time window `Δt` [days] (default: `45.0`).

When a virtual asteroid has several close approaches that can continue a return,
the one whose target plane coordinates best match at the shared boundary is chosen.
"""
function showersnreturns(x::AbstractVector{CloseApproach{T, U}},
                         Δt::Real = 45.0) where {T <: Real, U <: Number}
    CAs = sort!(deepcopy(x), by = nominaltime)
    # Close approaches indexed by their lower (upper) bound
    bylb, byub = Dict{T, Vector{Int}}(), Dict{T, Vector{Int}}()
    for (i, CA) in enumerate(CAs)
        push!(get!(Vector{Int}, bylb, lbound(CA)), i)
        push!(get!(Vector{Int}, byub, ubound(CA)), i)
    end
    alive = trues(length(CAs))
    none = Int[]
    RTs = Vector{Return{T, U}}(undef, 0)
    for i in eachindex(CAs)
        alive[i] || continue
        alive[i] = false
        idxs = [i]
        # Extend towards lower LOV indices
        while true
            c = CAs[first(idxs)]
            j = bestmatch(CAs, alive, get(byub, lbound(c), none), c, Δt, false)
            iszero(j) && break
            alive[j] = false
            pushfirst!(idxs, j)
        end
        # Extend towards higher LOV indices
        while true
            c = CAs[last(idxs)]
            j = bestmatch(CAs, alive, get(bylb, ubound(c), none), c, Δt, true)
            iszero(j) && break
            alive[j] = false
            push!(idxs, j)
        end
        RT = CAs[idxs]
        domain = (lbound(first(RT)), ubound(last(RT)))
        push!(RTs, Return(domain, RT))
    end
    sort!(RTs, by = nominaltime)

    return RTs
end

function showersnreturns(x::Vector{Vector{CloseApproach{T, U}}},
                         Δt::Real = 45.0) where {T <: Real, U <: Number}
    CAs = reduce(vcat, x)
    sort!(CAs, by = nominaltime)
    RTs = showersnreturns(CAs, Δt)
    return RTs
end
