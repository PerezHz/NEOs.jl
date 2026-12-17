"""
    Hole{T <: Real}

A segment of the line of variations, within or at the ends of a [`Return`](@ref),
not covered by the convergence domain of any of its close approaches.

# Fields

- `domain::NTuple{2, T}`: uncovered segment of the line of variations.
- `kind::Symbol`: either `:gap`, `:mismatch`, `:head` or `:tail`.
- `ipbound::T`: upper bound of the impact probability of a virtual impactor
    within the hole, i.e. the minimum between the probability of `domain` and
    `2 b p / S`, where `b` is the impact cross section, `p` the maximum LOV density
    in `domain` and `S` the minimum stretching at the boundaries of the hole.
- `dmin::T`: minimum distance to the planet [planet radii] predicted by a
    second-order extrapolation of the target plane trace into the hole.
- `σmin::T`: LOV index of `dmin`.
- `tip::Bool`: whether the stretching, extrapolated into the hole, vanishes.
- `status::Symbol`: either `:pending` (before refinement), `:negligible`, `:linked`,
    `:broken` or `:unresolved`; see [`refinereturns`](@ref).
- `nprobes::Int`: number of probes.
"""
@auto_hash_equals struct Hole{T <: Real}
    domain::NTuple{2, T}
    kind::Symbol
    ipbound::T
    dmin::T
    σmin::T
    tip::Bool
    status::Symbol
    nprobes::Int
end

lbound(x::Hole) = x.domain[1]
ubound(x::Hole) = x.domain[2]
width(x::Hole) = width(x.domain)

# Copy of `x` with another status and number of probes
Hole(x::Hole{T}, status::Symbol, nprobes::Int) where {T <: Real} = Hole{T}(x.domain,
    x.kind, x.ipbound, x.dmin, x.σmin, x.tip, status, nprobes)

"""
    Segment{T <: Real}

A segment of the line of variations covered by a chain of linked close
approaches of a [`Return`](@ref).

# Fields

- `domain::NTuple{2, T}`: covered segment of the line of variations.
- `idxs::UnitRange{Int}`: indices of the linked close approaches in the return.
- `cuts::Vector{T}`: LOV indices where each close approach takes over from the
    previous one.
- `hws::Vector{T}`: half-widths of the blending windows centered at `cuts`.
"""
@auto_hash_equals struct Segment{T <: Real}
    domain::NTuple{2, T}
    idxs::UnitRange{Int}
    cuts::Vector{T}
    hws::Vector{T}
end

lbound(x::Segment) = x.domain[1]
ubound(x::Segment) = x.domain[2]
width(x::Segment) = width(x.domain)
in(σ::Real, x::Segment) = lbound(x) ≤ σ ≤ ubound(x)

# Print method for Segment
show(io::IO, x::Segment) = print(io, "Segment with ", length(x.idxs),
    " VAs covering ", x.domain)

"""
    Return{T, U <: Number} <: AbstractLineOfVariations{T}

A set of virtual asteroids with contiguous LOV indices that have a close
approach within the same time window (shower).

# Fields

- `domain::NTuple{2, T}`: segment of the line of variations.
- `CAs::Vector{CloseApproach{T, U}}`: vector of close approaches, sorted by LOV index.
- `ctol::T`: convergence tolerance [planet radii].
- `ltol::T`: link tolerance [planet radii], see [`linkstatus`](@ref).
- `segments::Vector{Segment{T}}`: segments of `domain` covered by chains of linked
    close approaches.
- `holes::Vector{Hole{T}}`: segments of the line of variations not covered by
    `segments`, between the boundaries of `domain` extended by the half-width of
    the first (last) virtual asteroid.
"""
@auto_hash_equals struct Return{T, U <: Number} <: AbstractLineOfVariations{T}
    domain::NTuple{2, T}
    CAs::Vector{CloseApproach{T, U}}
    ctol::T
    ltol::T
    segments::Vector{Segment{T}}
    holes::Vector{Hole{T}}
end

# Outer constructors
function Return(CAs::Vector{CloseApproach{T, U}}, ctol::Real,
                ltol::Real) where {T <: Real, U <: Number}
    domain = (minimum(lbound, CAs), maximum(ubound, CAs))
    Ss = _segments(CAs, T(ctol), T(ltol))
    Hs = _holes(CAs, Ss, T(ctol))
    return Return{T, U}(domain, CAs, T(ctol), T(ltol), Ss, Hs)
end

# Abbreviations
const ReturnT1{T} = Return{T, Taylor1S{N, T}} where {N}
const Shower{T, U} = AbstractVector{Return{T, U}}
const ShowerT1{T} = Shower{T, Taylor1S{N, T}} where {N}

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
segments(x::Return) = x.segments
holes(x::Return) = x.holes
sigma(x::Return) = (lbound(x) + ubound(x)) / 2
nominaltime(x::Return) = mean(nominaltime, x.CAs)

TaylorSeries.order(x::Return{T, U}) where {T, U <: TaylorLOV} =
    TaylorSeries.order(x[1])

getindex(x::Return, i::Int) = x.CAs[i]
getindex(x::Return, idxs::AbstractVector{Int}) = x.CAs[idxs]
firstindex(x::Return) = firstindex(x.CAs)
lastindex(x::Return) = lastindex(x.CAs)

isconvergent(x::Return) = any(S -> lbound(S) ≤ lbound(x) && ubound(x) ≤ ubound(S),
    segments(x))

# Each cut is the midpoint of the overlap of two consecutive convergence domains,
# restricted to the interval between their LOV indices; each blending window spans
# half of that overlap or a eighth of the interval, whichever is smaller
function Segment(CAs::AbstractVector{CloseApproach{T, U}}, idxs::UnitRange{Int},
                 domain::NTuple{2, T}, ctol::T) where {T <: Real, U <: Number}
    N = length(idxs)
    cuts, hws = Vector{T}(undef, N - 1), Vector{T}(undef, N - 1)
    for (n, i) in enumerate(first(idxs):last(idxs)-1)
        x, y = CAs[i], CAs[i+1]
        dx, dy = convergence_domain(x, ctol), convergence_domain(y, ctol)
        a, b = intersection(intersection(dx, dy), (sigma(x), sigma(y)))
        cuts[n] = (a + b) / 2
        hws[n] = min((b - a) / 2, (sigma(y) - sigma(x)) / 4) / 2
    end
    return Segment{T}(domain, idxs, cuts, hws)
end

# Divide a vector of close approaches, sorted by LOV index, into the segments of the
# line of variations covered by chains of linked close approaches; gaps and the
# overlaps of mismatched close approaches are left uncovered, and segments with an
# empty domain are omitted
function _segments(CAs::AbstractVector{<:CloseApproachT1}, ctol::T,
                   ltol::T) where {T <: Real}
    Ss = Vector{Segment{T}}(undef, 0)
    i, lo = firstindex(CAs), convergence_domain(CAs[1], ctol)[1]
    for j in eachindex(CAs)
        if j == lastindex(CAs)
            hi, next = convergence_domain(CAs[j], ctol)[2], zero(T)
        else
            linkstatus(CAs[j], CAs[j+1], ctol, ltol) == :linked && continue
            dj, dk = convergence_domain(CAs[j], ctol), convergence_domain(CAs[j+1], ctol)
            hi, next = min(dj[2], dk[1]), max(dj[2], dk[1])
        end
        lo < hi && push!(Ss, Segment(CAs, i:j, (lo, hi), ctol))
        i, lo = j + 1, next
    end
    return Ss
end

# Without polynomials, no segment of the line of variations is covered
_segments(::AbstractVector{<:CloseApproach}, ::T, ::T) where {T <: Real} = Segment{T}[]

# Geometry of a hole of width `w` as seen from the close approach `c` at the boundary
# `σe`, with the hole towards `dir` (±1): stretching, impact cross section, whether the
# stretching vanishes within the hole, and the minimum distance predicted by a
# second-order extrapolation of the target plane trace, with its LOV index
function _holeside(c::CloseApproachT1, σe::T, dir::Int, w::T) where {T <: Real}
    D = tpderivatives(c, σe)
    (ξ, dξ, d2ξ), (ζ, dζ, d2ζ), b = D.x, D.y, D.z[1]
    S = hypot(dξ, dζ)
    tip = iszero(S) || S + dir * w * (dξ * d2ξ + dζ * d2ζ) / S ≤ 0
    dmin, σmin = T(Inf), σe
    for λ in Base.range(zero(T), w, length = 101)
        μ = dir * λ
        d = hypot(ξ + μ * dξ + μ^2 * d2ξ / 2, ζ + μ * dζ + μ^2 * d2ζ / 2) - b
        d < dmin && ((dmin, σmin) = (d, σe + μ))
    end
    return S, b, tip, dmin, σmin
end

# Hole over `domain`, seen from each `(c, dir)` in `sides`; within the overlap of two
# mismatched close approaches, both polynomials are also evaluated
function _hole(kind::Symbol, domain::NTuple{2, T}, sides) where {T <: Real}
    a, b = domain
    w = b - a
    P = impact_probability(a, b)
    isempty(sides) &&
        return Hole{T}(domain, kind, P, T(-Inf), (a + b) / 2, false, :pending, 0)
    Smin, bmax, tip, dmin, σmin = T(Inf), zero(T), false, T(Inf), (a + b) / 2
    for (c, dir) in sides
        S, bc, t, d, σd = _holeside(c, dir > 0 ? a : b, dir, w)
        Smin, bmax, tip = min(Smin, S), max(bmax, bc), tip || t
        d < dmin && ((dmin, σmin) = (d, σd))
    end
    if kind == :mismatch
        for σ in Base.range(a, b, length = 101), (c, _) in sides
            d = edgedistance(c, σ)
            d < dmin && ((dmin, σmin) = (d, σ))
        end
    end
    p = lovdensity(clamp(zero(T), a, b))
    ipbound = min(P, 2 * bmax * p / Smin)
    return Hole{T}(domain, kind, ipbound, dmin, σmin, tip, :pending, 0)
end

# Holes of a vector of close approaches, sorted by LOV index, given its segments: the
# complement of the segments between the boundaries of the domain of the close
# approaches, extended by the half-width of the first (last) virtual asteroid
function _holes(CAs::AbstractVector{<:CloseApproachT1}, Ss::Vector{Segment{T}},
                ctol::T) where {T <: Real}
    Hs = Vector{Hole{T}}(undef, 0)
    lo = minimum(lbound, CAs) - domain_radius(first(CAs))
    hi = maximum(ubound, CAs) + domain_radius(last(CAs))
    σ = lo
    for (n, S) in enumerate(Ss)
        if lbound(S) > σ
            if isone(n)
                push!(Hs, _hole(:head, (σ, lbound(S)), ((CAs[first(S.idxs)], -1),)))
            else
                j, k = last(Ss[n-1].idxs), first(S.idxs)
                overlaps = convergence_domain(CAs[j], ctol)[2] ≥
                    convergence_domain(CAs[k], ctol)[1]
                kind = (k == j + 1 && overlaps) ? :mismatch : :gap
                push!(Hs, _hole(kind, (σ, lbound(S)), ((CAs[j], 1), (CAs[k], -1))))
            end
        end
        σ = max(σ, ubound(S))
    end
    if σ < hi
        if isempty(Ss)
            push!(Hs, _hole(:gap, (σ, hi), ()))
        else
            push!(Hs, _hole(:tail, (σ, hi), ((CAs[last(Ss[end].idxs)], 1),)))
        end
    end
    return Hs
end

# Without polynomials, the holes are unknown
_holes(::AbstractVector{<:CloseApproach}, ::Vector{Segment{T}}, ::T) where {T <: Real} =
    Hole{T}[]

"""
    coverage(x::Return)

Return the fraction of the probability of the domain of `x` covered by its segments.
"""
function coverage(x::Return)
    C = sum(segments(x); init = zero(lbound(x))) do S
        max(zero(lbound(x)), impact_probability(intersection(x.domain, S.domain)...))
    end
    return C / impact_probability(lbound(x), ubound(x))
end

iscandidate(x::Hole, ipmin::Real, dprobe::Real) =
    (x.ipbound ≥ ipmin || x.tip) && x.dmin < dprobe

"""
    unresolvedprobability(RTs; status = (:negligible, :unresolved))

Return the sum of the impact probability bounds of the holes of the returns `RTs`
whose status is in `status`.
"""
unresolvedprobability(RTs::Shower{T};
                      status = (:negligible, :unresolved)) where {T <: Real} =
    sum(H.ipbound for RT in RTs for H in holes(RT) if H.status in status;
        init = zero(T))

# Segment of `x` that covers `σ` (binary search)
function _segment(x::Return, σ::Real)
    Ss = segments(x)
    k, lo, hi = 0, 1, length(Ss)
    while lo ≤ hi
        m = (lo + hi) >>> 1
        if lbound(Ss[m]) ≤ σ
            k, lo = m, m + 1
        else
            hi = m - 1
        end
    end
    (k > 0 && σ ≤ ubound(Ss[k])) ||
        throw(ArgumentError("`σ` is not covered by any segment of `x`"))
    return Ss[k]
end

# Index `k` of the close approach of `x` that owns `σ` within the segment `S` and,
# within a blending window (`blend == true`), the weight `φ` of `x.CAs[k+1]` and its
# first two derivatives (quintic smoothstep)
function _owner(x::Return{T}, S::Segment{T}, σ::Real) where {T <: Real}
    @assert σ in S "`σ` is outside the domain of `S`"
    i = searchsortedlast(S.cuts, σ) + 1
    for n in (i - 1, i)
        (1 ≤ n ≤ length(S.cuts) && S.hws[n] > 0) || continue
        w = 2 * S.hws[n]
        s = (σ - S.cuts[n]) / w + one(T) / 2
        if 0 < s < 1
            φ = s^3 * (10 - 15s + 6s^2)
            dφ = 30 * s^2 * (1 - s)^2 / w
            d2φ = 60 * s * (1 - s) * (1 - 2s) / w^2
            return first(S.idxs) + n - 1, true, φ, dφ, d2φ
        end
    end
    return first(S.idxs) + i - 1, false, zero(T), zero(T), zero(T)
end

# Evaluate a function `f(::CloseApproach, σ)` on the segment `S` of `x`
function _blend(f::Function, x::Return, S::Segment, σ::Real)
    k, blend, φ, _, _ = _owner(x, S, σ)
    blend || return f(x.CAs[k], σ)
    return (1 - φ) * f(x.CAs[k], σ) + φ * f(x.CAs[k+1], σ)
end

# Value and first two derivatives of `(1 - φ) * f + φ * g`, given those of `f`, `g`
# and the blending weight `φ`
function _blendderivatives((f0, f1, f2), (g0, g1, g2), φ, dφ, d2φ)
    return (1 - φ) * f0 + φ * g0,
           (1 - φ) * f1 + φ * g1 + dφ * (g0 - f0),
           (1 - φ) * f2 + φ * g2 + 2dφ * (g1 - f1) + d2φ * (g0 - f0)
end

# The derivatives include those of the blending weight, so that they are the exact
# derivatives of `centerdistance` and `edgedistance`
for f in (:(centerderivatives), :(edgederivatives))
    @eval function $f(x::ReturnT1, S::Segment, σ::Real)
        k, blend, φ, dφ, d2φ = _owner(x, S, σ)
        blend || return $f(x.CAs[k], σ)
        return _blendderivatives($f(x.CAs[k], σ), $f(x.CAs[k+1], σ), φ, dφ, d2φ)
    end
end

# As `tpderivatives(::CloseApproachT1, σ)`, including the derivatives of the blending
# weight
function tpderivatives(x::ReturnT1, S::Segment, σ::Real)
    k, blend, φ, dφ, d2φ = _owner(x, S, σ)
    blend || return tpderivatives(x.CAs[k], σ)
    F, G = tpderivatives(x.CAs[k], σ), tpderivatives(x.CAs[k+1], σ)
    return map((f, g) -> _blendderivatives(f, g, φ, dφ, d2φ), F, G)
end

radialvelocity(x::ReturnT1, S::Segment, σ::Real) = edgederivatives(x, S, σ)[2]
concavity(x::ReturnT1, S::Segment, σ::Real) = edgederivatives(x, S, σ)[3]

for f in (:(targetplane), :(timeofca), :(semimajoraxis), :(centerdistance),
          :(edgedistance))
    @eval $f(x::ReturnT1, S::Segment, σ::Real) = _blend($f, x, S, σ)
end

# Evaluation on a return, through the segment that covers `σ`
for f in (:(targetplane), :(timeofca), :(semimajoraxis), :(centerdistance),
          :(edgedistance), :(tpderivatives), :(centerderivatives), :(edgederivatives),
          :(radialvelocity), :(concavity))
    @eval $f(x::ReturnT1, σ::Real) = $f(x, _segment(x, σ), σ)
end

issamereturn(x::CloseApproach, y::CloseApproach, Δt::Real) = (x.tp == y.tp) &&
    ubound(x) == lbound(y) && difft(x, y) < Δt

# Distance between the target plane coordinates of `x` and `y` at their shared boundary,
# each evaluated at the point of its convergence domain closest to the boundary; without
# polynomials, every candidate ties and the earliest one is chosen
function boundarymismatch(x::CloseApproachT1, y::CloseApproachT1, ctol::Real)
    σx = clamp(ubound(x), convergence_domain(x, ctol)...)
    σy = clamp(ubound(x), convergence_domain(y, ctol)...)
    P, Q = targetplane(x, σx), targetplane(y, σy)
    return hypot(P[1] - Q[1], P[2] - Q[2])
end

boundarymismatch(::CloseApproach, ::CloseApproach, ::Real) = false

# Index of the candidate in `idxs` that best continues `x`, towards higher (`fwd = true`)
# or lower LOV indices; ties are broken by the earliest time of close approach
function bestmatch(CAs::AbstractVector{<:CloseApproach}, alive::BitVector,
                   idxs::AbstractVector{Int}, x::CloseApproach, Δt::Real,
                   ctol::Real, fwd::Bool)
    j, m = 0, Inf
    for i in idxs
        alive[i] || continue
        y = CAs[i]
        (fwd ? issamereturn(x, y, Δt) : issamereturn(y, x, Δt)) || continue
        d = fwd ? boundarymismatch(x, y, ctol) : boundarymismatch(y, x, ctol)
        d < m && ((j, m) = (i, d))
    end
    return j
end

"""
    showersnreturns(CAs [, Δt]; ctol = 1.0, ltol = 10.0)

Aggregate a vector of close approaches into a vector of returns given a time
window `Δt` [days] (default: `45.0`), a convergence tolerance `ctol` and a link
tolerance `ltol` [planet radii]; see [`linkstatus`](@ref).

When a virtual asteroid has several close approaches that can continue a return,
the one whose target plane coordinates best match at the shared boundary is chosen.
"""
function showersnreturns(x::AbstractVector{CloseApproach{T, U}}, Δt::Real = 45.0;
                         ctol::Real = 1.0, ltol::Real = 10.0) where {T <: Real, U <: Number}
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
            j = bestmatch(CAs, alive, get(byub, lbound(c), none), c, Δt, ctol, false)
            iszero(j) && break
            alive[j] = false
            pushfirst!(idxs, j)
        end
        # Extend towards higher LOV indices
        while true
            c = CAs[last(idxs)]
            j = bestmatch(CAs, alive, get(bylb, ubound(c), none), c, Δt, ctol, true)
            iszero(j) && break
            alive[j] = false
            push!(idxs, j)
        end
        push!(RTs, Return(CAs[idxs], ctol, ltol))
    end
    sort!(RTs, by = nominaltime)

    return RTs
end

function showersnreturns(x::Vector{Vector{CloseApproach{T, U}}}, Δt::Real = 45.0;
                         ctol::Real = 1.0, ltol::Real = 10.0) where {T <: Real, U <: Number}
    CAs = reduce(vcat, x)
    sort!(CAs, by = nominaltime)
    RTs = showersnreturns(CAs, Δt; ctol, ltol)
    return RTs
end
