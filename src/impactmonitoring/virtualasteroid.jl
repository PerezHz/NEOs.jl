"""
    VirtualAsteroid{T, U <: Number} <: AbstractLineOfVariations{T}

A segment of the line of variations (LOV).

# Fields

- `epoch::T`: reference epoch [days since J2000 TDB].
- `σ::T`: LOV index.
- `domain::NTuple{2, T}`: segment of the line of variations.
- `q0::Vector{U}`: barycentric initial condition [au, au/day]; either the fitted
    parameters of the orbit (as returned by the line of variations) or the full state
    vector propagated by the dynamical model.
"""
struct VirtualAsteroid{T, U <: Number} <: AbstractLineOfVariations{T}
    epoch::T
    σ::T
    domain::NTuple{2, T}
    q0::Vector{U}
end

numtypes(::VirtualAsteroid{T, U}) where {T, U} = T, U

# Outer constructors
VirtualAsteroid(epoch::T, σ::T, domain::NTuple{2, T}, q0::Vector{U}) where {T, U} =
    VirtualAsteroid{T, U}(epoch, σ, domain, q0)

function VirtualAsteroid(lov::LineOfVariations, σ::Real,
                         domain::NTuple{2, <:Real}, vaorder::Int)
    @assert 0 ≤ vaorder ≤ TaylorSeries.order(lov)
    return VirtualAsteroid(lov, σ, domain, Val(vaorder + 1))
end

# The initial condition is a vector of Taylor1S{N, T} polynomials of degree N - 1
VirtualAsteroid(lov::LineOfVariations, σ::Real, domain::NTuple{2, <:Real}, ::Val{N}) where
    {N} = VirtualAsteroid(epoch(lov), σ, domain, lov(σ, domain, Val(N)))

# Print method for VirtualAsteroid
function show(io::IO, x::VirtualAsteroid)
    T, U = numtypes(x)
    t = date(x)
    domain = x.domain
    print(io, "VA{$T, $U} at ", t, " over ", domain)
end

# AbstractLineOfVariations interface
epoch(x::VirtualAsteroid) = x.epoch
nominaltime(x::VirtualAsteroid) = x.epoch
sigma(x::VirtualAsteroid) = x.σ
initialcondition(x::VirtualAsteroid) = x.q0

TaylorSeries.order(x::VirtualAsteroid{T, U}) where {T, U <: TaylorLOV} =
    TaylorSeries.order(first(x.q0))

"""
    virtualasteroids(lov, method [, vaorder]; kwargs...)

Divide the line of variations `lov` into a vector of `Taylor1S` virtual
asteroids using a given sampling `method` and truncating the polynomials
to degree `vaorder` (default: `TaylorSeries.order(lov)`). Each of the following
available methods have their own keyword arguments:
- `:uniform`: domains of equal length. Keyword arguments:
    - `N::Int`: number of domains.
- `:normal`: domains of equal probability according to a normal density
    function. Keyword arguments:
    - `N::Int`: number of domains.
- `:DelVigna19`: optimal method for LOV sampling proposed by Del Vigna
    et al (2019). Keyword arguments:
    - `R_TP::Real`: target plane radius [au].
    - `R_P::Real`: planet radius [au].
    - `IP::Real`: generic completeness limit.
    - `Δσmax`: maximum interval length.
"""
virtualasteroids(lov::LineOfVariations, method::Symbol,
    vaorder::Int = TaylorSeries.order(lov); kwargs...) =
    virtualasteroids(Val(method), lov, vaorder; kwargs...)

function virtualasteroids(::Val{:uniform}, lov::LineOfVariations, vaorder::Int; N::Int)
    endpoints = LinRange(lbound(lov), ubound(lov), N+1)
    domains = [(endpoints[i], endpoints[i+1]) for i in 1:N]
    σs = midpoint.(domains)
    if isodd(N)
        σs[(N ÷ 2) + 1] = sigma(lov)
    end
    return VirtualAsteroid.(Ref(lov), σs, domains, Ref(vaorder))
end

function virtualasteroids(::Val{:normal}, lov::LineOfVariations, vaorder::Int; N::Int)
    _, T = numtypes(lov)
    d = Normal{T}(zero(T), one(T))
    xs = LinRange(cdf(d, lbound(lov)), cdf(d, ubound(lov)), N+1)
    endpoints = quantile.(d, xs)
    endpoints[1], endpoints[end] = lbound(lov), ubound(lov)
    domains = [(endpoints[i], endpoints[i+1]) for i in 1:N]
    σs = midpoint.(domains)
    if isodd(N)
        σs[(N ÷ 2) + 1] = sigma(lov)
    end
    return VirtualAsteroid.(Ref(lov), σs, domains, Ref(vaorder))
end

function virtualasteroids(::Val{:DelVigna19}, lov::LineOfVariations, vaorder::Int;
                          R_TP::Real, R_P::Real, IP::Real, Δσmax::Real)
    _, T = numtypes(lov)
    σmax = ubound(lov)
    C = R_TP * IP / (2 * R_P)
    endpoints = [min(C / lovdensity(zero(T)), Δσmax) / 2]
    while endpoints[end] < σmax
        σ = endpoints[end]
        Δσ = min(C / lovdensity(σ), Δσmax)
        if Δσ ≥ Δσmax
            N = ceil(Int, (σmax - σ) / Δσmax)
            splice!(endpoints, length(endpoints), LinRange(σ, σmax, N+1))
            break
        end
        σ += Δσ
        if σ < σmax
            push!(endpoints, σ)
        else
            push!(endpoints, σmax)
            break
        end
    end
    endpoints = vcat(reverse(-endpoints), endpoints)
    N = length(endpoints) - 1
    domains = [(endpoints[i], endpoints[i+1]) for i in 1:N]
    σs = midpoint.(domains)
    if isodd(N)
        σs[(N ÷ 2) + 1] = sigma(lov)
    end
    return VirtualAsteroid.(Ref(lov), σs, domains, Ref(vaorder))
end
