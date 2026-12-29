"""
    AbstractImpactMonitoring

Supertye for the impact monitoring interface.
"""
abstract type AbstractImpactMonitoring end

"""
    AbstractImpactTarget{T <: Real} <: AbstractImpactMonitoring

Supertye for the impact targets interface.
"""
abstract type AbstractImpactTarget{T <: Real} <: AbstractImpactMonitoring end

"""
    AbstractTargetPlane{U <: Number} <: AbstractImpactMonitoring

Supertype for the target planes interface.

For every target plane `x`, `targetplane(x)` returns a 3-element vector
containing two coordinates on the target plane and the planet's impact
cross section.
"""
abstract type AbstractTargetPlane{U <: Number} <: AbstractImpactMonitoring end

numtype(::AbstractTargetPlane{U}) where {U} = U

# Print method for AbstractTargetPlane
show(io::IO, x::AbstractTargetPlane) = print(io, typeof(x), " with coordinates ",
    cte(targetplane(x)))

"""
    AbstractIMProblem{D, T <: Real} <: AbstractImpactMonitoring

Supertye for the impact monitoring problems interface.
"""
abstract type AbstractIMProblem{D, T <: Real} <: AbstractImpactMonitoring end

"""
    AbstractLineOfVariations{T <: Real} <: AbstractImpactMonitoring

Supertype for the line of variations (LOV) interface.

Every instance `x` of `AbstractLineOfVariations` has a:
- `nominaltime(x)`: nominal time [days since J2000 TDB].
- `sigma(x)`: LOV index.
- `domain::NTuple{2, T}` field.
"""
abstract type AbstractLineOfVariations{T <: Real} <: AbstractImpactMonitoring end

date(x::AbstractLineOfVariations) = days2dtutc(nominaltime(x))

lbound(x::AbstractLineOfVariations) = x.domain[1]
ubound(x::AbstractLineOfVariations) = x.domain[2]

in(σ::Real, x::AbstractLineOfVariations) = lbound(x) ≤ σ ≤ ubound(x)

width(x::NTuple{2, <:Real}) = x[2] - x[1]
width(x::AbstractLineOfVariations) = ubound(x) - lbound(x)
midpoint(x::NTuple{2, <:Real}) = (x[1] + x[2]) / 2

lovdensity(x::Real) = exp(-x^2/2) / sqrt(2π)

# Largest number of years `n` such that `t0 + n * yr ≤ tf`
function _nyears(t0::T, tf::T) where {T <: Real}
    n = (tf - t0) / yr
    while t0 + n * yr > tf
        n = prevfloat(n)
    end
    return n
end

"""
    AbstractVirtualImpactor{T <: Real} <: AbstractImpactMonitoring

Supertype for the virtual impactors interface.

Every instance `x` of `AbstractVirtualImpactor` has a:
- `date(x)`: nominal date [UTC].
- `sigma(x)`: sigma parameter, whose interpretation depends
    on the type of virtual impactor.
- `impact_probability(x)`: impact probability.
- `status(x)`: status (default: `:verified`, e.g. for the virtual
    impactors of a risk list).
"""
abstract type AbstractVirtualImpactor{T <: Real} <: AbstractImpactMonitoring end

overlap(a::NTuple{2, T}, b::NTuple{2, T}) where {T <: Real} =
    (a[1] ≤ b[2]) && (b[1] ≤ a[2])

# Intersection of two domains; it is empty if its first endpoint exceeds the second
intersection(a::NTuple{2, Real}, b::NTuple{2, Real}) =
    promote(max(a[1], b[1]), min(a[2], b[2]))

status(::AbstractVirtualImpactor) = :verified

isverified(x::AbstractVirtualImpactor) = status(x) == :verified
isnegligible(x::AbstractVirtualImpactor) = status(x) == :negligible
isspurious(x::AbstractVirtualImpactor) = status(x) == :spurious
isunresolved(x::AbstractVirtualImpactor) = status(x) == :unresolved

# Print methods for AbstractVirtualImpactor
function show(io::IO, ::MIME"text/plain", x::AbstractVirtualImpactor)
    t = repeat(' ', 4)
    d = Dates.format(round(date(x), Minute), "yyyy-mm-dd HH:MM")
    σ = @sprintf("%+.4f", sigma(x))
    ip = @sprintf("%.2E", impact_probability(x))
    print(io,
        typeof(x), "\n",
        t, rpad("Status:", 21), status(x), "\n",
        t, rpad("Date:", 21), d, "\n",
        t, rpad("Sigma:", 21), σ, "\n",
        t, rpad("Impact probability:", 21), ip,
    )
    return nothing
end

function show(io::IO, x::AbstractVirtualImpactor)
    d = Dates.format(round(date(x), Minute), "yyyy-mm-dd HH:MM")
    σ = @sprintf("%+.4f", sigma(x))
    ip = @sprintf("%.2E", impact_probability(x))
    print(io, "VI t: ", d, " σ: ", σ, " ip: ", ip, " status: ", status(x))
end
