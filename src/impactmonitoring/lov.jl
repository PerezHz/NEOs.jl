"""
    LineOfVariations{D, T} <: AbstractLineOfVariations{T}

A parametrization of the line of variations (LOV).

# Fields

- `dynamics::D`: dynamical model.
- `epoch::T`: reference epoch [days since J2000 TDB].
- `coord::Symbol`: integration coordinates.
- `sun::Vector{T}`: Sun's barycentric cartesian state vector at `epoch` [au, au/day].
- `domain::NTuple{2, T}`: integrated domain.
- `bwd/fwd::DensePropagation2{T, T}`: backward (forward) integration.
"""
@auto_hash_equals struct LineOfVariations{D, T} <: AbstractLineOfVariations{T}
    dynamics::D
    epoch::T
    coord::Symbol
    sun::Vector{T}
    domain::NTuple{2, T}
    bwd::DensePropagation2{T, T}
    fwd::DensePropagation2{T, T}
end

# Print method for LineOfVariations
function show(io::IO, x::LineOfVariations)
    S = titlecase(string(x.coord))
    D, T = numtypes(x)
    t = date(x)
    domain = x.domain
    print(io, S, " LOV{", D.instance, ", ", T, "} at ", t, " over ", domain)
end

# AbstractLineOfVariations interface
numtypes(::LineOfVariations{D, T}) where {D, T} = D, T

dynamicalmodel(x::LineOfVariations) = x.dynamics

epoch(x::LineOfVariations) = x.epoch
nominaltime(x::LineOfVariations) = x.epoch
firsttime(x::LineOfVariations) = min(lasttime(x.bwd), lasttime(x.fwd))
lasttime(x::LineOfVariations) = max(lasttime(x.bwd), lasttime(x.fwd))

sigma(::LineOfVariations{D, T}) where {D, T} = zero(T)

TaylorSeries.order(x::LineOfVariations) = TaylorSeries.order(first(x.bwd.p))

function (x::LineOfVariations)(σ::Number)
    mjd0 = epoch(x) + MJD2000
    y = σ >= 0 ? x.fwd(σ) : x.bwd(σ)
    return lovtransform(mjd0, y, x.sun, Val(x.coord), Val(:cartesian))
end

# Expansion of the LOV around `σ` over `domain`, as `Taylor1S{N, T}` polynomials of
# degree `N - 1` (default: `TaylorSeries.order(x)`) in the LOV index offset, normalized
# so that the offset is ±1 at the farthest endpoint of `domain`
(x::LineOfVariations)(σ::Number, domain::NTuple{2, <:Number}) =
    x(σ, domain, Val(TaylorSeries.order(x) + 1))

function (x::LineOfVariations{D, T})(σ::Number, domain::NTuple{2, <:Number},
                                     ::Val{N}) where {D, T, N}
    dσ = Taylor1S(T, Val(N))
    return x(σ + max(domain[2] - σ, σ - domain[1]) * dσ)
end

# Coordinate transformations: only the first six components (cartesian state vector or
# osculating elements) are transformed; any additional fitted parameter (e.g. a
# nongravitational coefficient) is passed through unchanged
function lovtransform(t::Real, x::AbstractVector, sun::AbstractVector, from::Val, to::Val)
    length(x) == 6 && return _lovtransform(t, x, sun, from, to)
    return vcat(_lovtransform(t, view(x, 1:6), sun, from, to), view(x, 7:length(x)))
end

_lovtransform(::Real, x::AbstractVector, ::AbstractVector, ::Val{:cartesian},
    ::Val{:cartesian}) = collect(x)

_lovtransform(::Real, x::AbstractVector, sun::AbstractVector, ::Val{:cartesian},
    ::Val{:equinoctial}) = collect(cartesian2equinoctial(equatorial2ecliptic(x - sun)))

_lovtransform(::Real, x::AbstractVector, sun::AbstractVector, ::Val{:equinoctial},
    ::Val{:cartesian}) = collect(ecliptic2equatorial(equinoctial2cartesian(x)) + sun)

_lovtransform(::Real, x::AbstractVector, sun::AbstractVector, ::Val{:cartesian},
    ::Val{:attributable}) = collect(cartesian2attributable(equatorial2ecliptic(x - sun)))

_lovtransform(::Real, x::AbstractVector, sun::AbstractVector, ::Val{:attributable},
    ::Val{:cartesian}) = collect(ecliptic2equatorial(attributable2cartesian(x)) + sun)

_lovtransform(t::Real, x::AbstractVector, sun::AbstractVector, ::Val{:cartesian},
    ::Val{:keplerian}) = collect(cartesian2keplerian(equatorial2ecliptic(x - sun), t))

_lovtransform(t::Real, x::AbstractVector, sun::AbstractVector, ::Val{:keplerian},
    ::Val{:cartesian}) = collect(ecliptic2equatorial(keplerian2cartesian(x, t)) + sun)

# Return the jet transport expansion of the covariance matrix of an orbit in the
# required coordinates; its order is `TaylorSeries.order(buffer) - 2`
function covariance(
        IM::AbstractIMProblem{D, T}, coord00::Vector{T}, coord::Symbol,
        buffer::LineOfVariationsBuffer{T}, params::Parameters{T}
    ) where {D, T <: Real}
    # Unpack
    @unpack t0, sun, L, res, propres = buffer
    # Refence epoch [MJDTDB, JDTDB]
    mjd0 = t0 + MJD2000
    jd0 = t0 + PE.J2000
    # Order with respect to LOV index
    order = TaylorSeries.order(buffer)
    # Jet transpot initial condition (fitted parameters)
    car00 = lovtransform(mjd0, coord00, sun, Val(coord), Val(:cartesian))
    car = car00 + L * TaylorSeries.variables(T, order)
    # TaylorN propagation and residuals (full state vector)
    propres!(res, IM, initialcondition(IM, car, params), jd0, params; buffer = propres)
    # Covariance matrix in residuals space
    Q = nms(res)
    C_res = notout(res) * TS.hessianmatrix(Q)
    Γ_res = inv(Symmetric(C_res))
    # Covariance matrix in coordinate space
    coord = lovtransform(mjd0, car, sun, Val(:cartesian), Val(coord))
    Γ_coord = Symmetric(project(coord, Γ_res))
    return Γ_coord
end

# This function assumes that order ≤ TaylorSeries.order(x)
reduceorder(x::Taylor1, order::Int) = Taylor1(x[0:order], order)

# Return the Taylor expansion of the vector field associated to the
# weak direction of Γ; see https://doi.org/10.1137/23M1551961
function weakfield(Γ::AbstractMatrix{Taylor1{T}}, order::Int) where {T <: Real}
    # 0th-order eigenvalues
    Γ0 = Symmetric(constant_term.(Γ))
    E0 = eigen(Γ0)
    λ = Taylor1(E0.values[end], order)
    v = Taylor1.(E0.vectors[:, end], order)
    # Coefficients matrix
    E = [0 E0.vectors[:, end]'; E0.vectors[:, end] E0.values[end]*I-Γ0]
    # Main loop
    for k in 1:order
        y, z = zeros(T, length(v)), zero(T)
        for l in 0:k-1
            y .+= getcoeff.(Γ, k-l) * getcoeff.(v, l)
            if l >= 1
                y .-= getcoeff.(v, k-l) * λ[l]
                if l < k - 1
                    z += l * getcoeff.(v, k-l)' * getcoeff.(v, l)
                end
            end
        end
        Ek = E \ [-z/(2k); y]
        λ[k] = Ek[1]
        for i in eachindex(v)
            v[i][k] = Ek[i+1]
        end
    end
    F = sqrt(λ) * v
    return F
end

"""
    lov!

Definition of the line of variations as a differential equation.

!!! reference
    See equation (10.2) in section 10.1:
    - https://doi.org/10.1017/CBO9781139175371
"""
function lov! end

# Methods of `TaylorIntegration._allocate_jetcoeffs!` and `TaylorIntegration.jetcoeffs!`
# generated by @taylorize for lov!
function TaylorIntegration._allocate_jetcoeffs!(
        ::Val{lov!}, t::Taylor1{_T}, q::AbstractArray{Taylor1{_S}, _N},
        dq::AbstractArray{Taylor1{_S}, _N}, params
    ) where {_T <: Real, _S <: Number, _N}
    return TaylorIntegration.RetAlloc{Taylor1{_S}}(
        Taylor1{_S}[], [Array{Taylor1{_S}, 1}(undef, 0)],
        [Array{Taylor1{_S}, 2}(undef, 0, 0)],
        [Array{Taylor1{_S}, 3}(undef, 0, 0, 0)],
        [Array{Taylor1{_S}, 4}(undef, 0, 0, 0, 0)]
    )
end

function TaylorIntegration.jetcoeffs!(
        ::Val{lov!}, t::Taylor1{_T}, q::AbstractArray{Taylor1{_S}, _N},
        dq::AbstractArray{Taylor1{_S}, _N}, params,
        __ralloc::TaylorIntegration.RetAlloc{Taylor1{_S}}
    ) where {_T <: Real, _S <: Number, _N}
    order = TaylorSeries.order(t)
    local IM, coord, buffer, _params_ = params
    @unpack t0, sun, Linv = buffer
    local mjd0 = t0 + MJD2000
    local ΓTN_coord = covariance(IM, cte(q), coord, buffer, _params_)
    for ord = 0:order - 1
        ordnext = ord + 1
        carT1 = lovtransform(mjd0, reduceorder.(q, ord), sun, Val(coord), Val(:cartesian))
        dx = Linv * (carT1 .- cte.(carT1))
        ΓT1_coord = ΓTN_coord(dx)
        F = weakfield(ΓT1_coord, ord)
        for i in eachindex(F)
            TaylorSeries.identity!(dq[i], F[i], ord)
            TaylorIntegration.solcoeff!(q[i], dq[i], ordnext)
        end
    end
    return nothing
end

"""
    lineofvariations(IM, params; kwargs...)

Return a parametrization of the line of variations associated to
an impact monitoring problem `IM`. For a list of parameters, see
the `Propagation` section of [`Parameters`](@ref).

# Keyword arguments

- `coord::Symbol`: coordinates for the LOV; accepted values are: `:cartesian`
    (default), `:equinoctial`, `:keplerian` and `:attributable`.
- `σmax::Real`: maximum (absolute) value of the LOV index (default: `5.0`).
- `lovorder::Int`: order of Taylor expansions wrt LOV index (default: `4`).
- `lovtol::Real`: absolute tolerance used to integrate the LOV (default: `1E-8`).
- `lovsteps::Int`: maximum number of steps for the integration (default: `100`).
- `lovscaling::Symbol`: jet transport scaling method, see [`lovscalings`](@ref)
    (default: `:covariance`). Ignored if `buffer` is provided.
- `buffer::Union{Nothing, LineOfVariationsBuffer}`: pre-allocated memory
    (default: `nothing`).

!!! note
    The LOV lives in the space of the parameters fitted in `IM.orbit`, i.e. `lov(σ)`
    has the same length as `IM.orbit()` (e.g. `7` for an orbit with the Yarkovsky
    effect). Any nongravitational coefficient that was not fitted is taken from
    `params.marsden_coeffs`, so `params` must be consistent with the one used to
    compute `IM.orbit`.
"""
function lineofvariations(
        IM::AbstractIMProblem{D, T}, params::Parameters{T}; coord::Symbol = :cartesian,
        σmax::Real = 5.0, lovorder::Int = 4, lovtol::Real = 1E-8, lovsteps::Int = 100,
        lovscaling::Symbol = :covariance,
        buffer::Union{Nothing, LineOfVariationsBuffer{T}} = nothing
    ) where {D, T <: Real}
    # Line of variations buffer
    if isnothing(buffer)
        buffer = LineOfVariationsBuffer(IM, lovorder, params; lovscaling)
    end
    # Unpack
    @unpack orbit = IM
    @unpack t0, sun = buffer
    # Refence epoch [days since J2000 / MJDTDB]
    mjd0 = t0 + MJD2000
    # Initial condition
    q00 = orbit()
    coord00 = lovtransform(mjd0, q00, sun, Val(:cartesian), Val(coord))
    # TaylorIntegration cache
    lovparams = (IM, coord, buffer, params)
    cache = init_cache(Val(true), zero(T), coord00, lovsteps, lovorder, lov!,
                       lovparams; parse_eqs = true)
    # Taylor expansion of the line of variations
    _bwd_ = taylorinteg!(Val(true), lov!, coord00, zero(T), -σmax, lovtol,
                        cache, lovparams; maxsteps = lovsteps)
    bwd = TaylorSolution(collect(_bwd_.t), collect(_bwd_.p))
    _fwd_ = taylorinteg!(Val(true), lov!, coord00, zero(T), σmax, lovtol,
                        cache, lovparams; maxsteps = lovsteps)
    fwd = TaylorSolution(collect(_fwd_.t), collect(_fwd_.p))
    # The positive sigma direction is given by the semimajor axis
    q0T1 = lovtransform(mjd0, fwd.p[1, :], sun, Val(coord), Val(:cartesian))
    a = semimajoraxis(q0T1[1] - sun[1], q0T1[2] - sun[2], q0T1[3] - sun[3],
                      q0T1[4] - sun[4], q0T1[5] - sun[5], q0T1[6] - sun[6], μ_S, 0.0)
    if differentiate(1, a) < 0
        bwd, fwd = flipsign(fwd), flipsign(bwd)
    end
    # Assemble the LOV
    domain = (lasttime(bwd), lasttime(fwd))
    lov = LineOfVariations{D, T}(dynamicalmodel(IM), t0, coord, sun, domain, bwd, fwd)
    if (-σmax < lbound(lov)) || (ubound(lov) < σmax)
        @warn "Line of variations does not cover the desired interval"
    end

    return lov
end
