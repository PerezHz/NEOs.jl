"""
    LineOfVariationsBuffer{T <: Real, P <: Val} <: AbstractBuffer

Pre-allocated memory for [`lineofvariations`](@ref).

# Fields

- `t0::T`: reference epoch [TDB days since J2000].
- `sun::Vector{T}`: Sun barycentric cartesian state vector at `t0` [au, au/day].
- `L/Linv::Matrix{T}`: jet transport scaling matrix and its inverse, i.e. the fitted
    parameters are expanded as `x = x₀ + L * dx` (see [`lovscalings`](@ref)).
- `res::Vector{OpticalResidual{T, TaylorN{T}}}`: vector of residuals.
- `propres::PropresBuffer{T, TaylorN{T}, T, P}`: buffer for [`propres`](@ref).
"""
struct LineOfVariationsBuffer{T <: Real, P <: Val} <: AbstractBuffer
    t0::T
    sun::Vector{T}
    L::Matrix{T}
    Linv::Matrix{T}
    res::Vector{OpticalResidual{T, TaylorN{T}}}
    propres::PropresBuffer{T, TaylorN{T}, T, P}
end

# Jet transport order, i.e. `lovorder + 1`
TaylorSeries.order(x::LineOfVariationsBuffer) =
    TaylorSeries.order(x.propres.prop.cache.x[1][0])

"""
    lovscalings(orbit, params; lovscaling = :covariance)

Return the jet transport scaling matrix `L` and its inverse `Linv` used to expand the
fitted parameters of `orbit` as `x = x₀ + L * dx` in [`lineofvariations`](@ref). The
scaling cancels out in the covariance matrices of the LOV; it only controls the size of
the jet transport coefficients and, hence, the conditioning of the normal matrix and the
step size control of the propagation. Each value of `lovscaling` selects one of the
following methods:
- `:covariance` (default): `L = V Λ^{1/2}`, where `Γ = V Λ Vᵀ` is the covariance matrix
    of `orbit`. The unit ball in `dx` is the `1σ` confidence ellipsoid and the normal
    matrix with respect to `dx` is the identity at the nominal solution. If `Γ` is not
    positive definite, fall back to `:sigmas`.
- `:sigmas`: `L = diag(σ)`, where `σ` are the uncertainties of `orbit`. Parameters with
    no valid uncertainty fall back to `1E-8` (cartesian components) or the corresponding
    entry of `params.marsden_scalings` (nongravitational coefficients).
"""
function lovscalings(
        orbit::AbstractOrbit{D, T, T}, params::Parameters{T};
        lovscaling::Symbol = :covariance
    ) where {D, T <: Real}
    @assert lovscaling in (:covariance, :sigmas) "`lovscaling` must be either \
        `:covariance` or `:sigmas`"
    Npar = numvars(orbit)
    # Square root of the covariance matrix
    if lovscaling == :covariance
        Γ = covariance(orbit)
        if size(Γ) == (Npar, Npar) && all(isfinite, Γ)
            E = eigen(Symmetric(Γ))
            if all(>(0), E.values)
                sqrtλ = sqrt.(E.values)
                L = E.vectors * Diagonal(sqrtλ)
                Linv = Diagonal(inv.(sqrtλ)) * transpose(E.vectors)
                return Matrix{T}(L), Matrix{T}(Linv)
            end
        end
        @warn "The covariance matrix of the orbit is not positive definite; \
            falling back to `lovscaling = :sigmas`"
    end
    # Uncertainties of the fitted parameters
    @unpack marsden_scalings = params
    σs = sigmas(orbit)
    s = Vector{T}(undef, Npar)
    for (k, i) in enumerate(variables(orbit))
        if k ≤ length(σs) && isfinite(σs[k]) && σs[k] > 0
            s[k] = σs[k]
        else
            s[k] = i ≤ 6 ? T(1E-8) : T(marsden_scalings[i-6])
            iszero(s[k]) && throw(ArgumentError("The uncertainty of the fitted parameter \
                $i is not available; set a non-zero `marsden_scalings` in `params`"))
        end
    end
    return Matrix{T}(Diagonal(s)), Matrix{T}(Diagonal(inv.(s)))
end

"""
    LineOfVariationsBuffer(IM, lovorder, params; kwargs...)

Return a `LineOfVariationsBuffer` object with pre-allocated
memory for [`lineofvariations`](@ref).

# Arguments

- `IM::IMProblem`: impact monitoring problem.
- `lovorder::Int`: order of Taylor expansions with respect to LOV index.
- `params::Parameters`: see the `Propagation` section of [`Parameters`](@ref).

# Keyword arguments

- `lovscaling::Symbol`: jet transport scaling method, see [`lovscalings`](@ref)
    (default: `:covariance`).

!!! warning
    This function changes the (global) `TaylorSeries` variables to one variable per
    fitted parameter of `IM.orbit`.
"""
function LineOfVariationsBuffer(
        IM::AbstractIMProblem{D, T}, lovorder::Int,
        params::Parameters{T}; lovscaling::Symbol = :covariance
    ) where {D, T <: Real}
    # Unpack
    @unpack orbit = IM
    @unpack eph_su = params
    # Set jet transport variables (one per fitted parameter); the order is `lovorder + 1`
    # so that the covariance matrix along the LOV is exact up to order `lovorder - 1`
    jetorder = lovorder + 1
    set_od_order(T, jetorder, numvars(IM))
    # Refence epoch [julian date TDB]
    t0 = epoch(orbit)
    jd0 = t0 + PE.J2000
    # Sun's state vector at jd0
    sun = eph_su(t0)
    # Jet transport scaling matrix
    L, Linv = lovscalings(orbit, params; lovscaling)
    # Initial condition (full state vector)
    q0TN = initialcondition(IM, orbit() + L * TaylorSeries.variables(T, jetorder))
    # Vector of residuals
    res = init_optical_residuals(TaylorN{T}, IM)
    # Propagation and residuals buffer
    propres = PropresBuffer(IM, q0TN, jd0, params)

    P = typeof(propres.prop.cache.parse_eqs)
    return LineOfVariationsBuffer{T, P}(t0, sun, L, Linv, res, propres)
end

"""
    RootFindingEvent{U <: Number}

An evaluation of an event function, e.g. [`closeapproach!`](@ref).

# Fields

- `flag::Bool`: a boolean flag indicating whether the event is
    considered or not.
- `func::Taylor1{U}`: current value of the event function.
"""
mutable struct RootFindingEvent{U <: Number}
    flag::Bool
    func::Taylor1{U}
end

# RootFindingEvent interface
first(x::RootFindingEvent) = x.flag
last(x::RootFindingEvent) = x.func
scalarzero(x::RootFindingEvent) = zero(constant_term(x))
constant_term(x::RootFindingEvent) = constant_term(last(x))
surfacecrossing(old::RootFindingEvent, new::RootFindingEvent, eventorder::Int) =
    surfacecrossing((first(old), last(old)), (first(new), last(new)), eventorder)

function identity!(x::RootFindingEvent, y::RootFindingEvent)
    x.flag = y.flag
    for k in eachindex(x.func)
        TS.identity!(x.func, y.func, k)
    end
    return nothing
end

"""
    RootFindingBuffer{T <: Real, U <: Number} <: AbstractBuffer

Pre-allocated memory for the root-finding in [`closeapproaches`](@ref).

# Fields

- `jd0::T`: reference epoch [JDTDB].
- `rv::RetAlloc{Taylor1{U}}`: [`closeapproach!`](@ref) buffer.
- `teph::EphemerisEvaluationBuffer{T}`: target ephemeris evaluation buffer.
- `g_dg_val::Vector{U}`, `g_dg::Vector{Taylor1{U}}` and `g_constant::Vector{Taylor1{T}}`:
    [`findroot`](@ref) buffer.
- `f_tupl/g_tupl/f_tupl_old/g_tupl_old::RootFindingEvent{U}`: pre-allocated events.
"""
mutable struct RootFindingBuffer{T <: Real, U <: Number} <: AbstractBuffer
    jd0::T
    rv::RetAlloc{Taylor1{U}}
    teph::EphemerisEvaluationBuffer{T}
    g_dg_val::Vector{U}
    g_dg::Vector{Taylor1{U}}
    g_constant::Vector{Taylor1{T}}
    f_tupl::RootFindingEvent{U}
    g_tupl::RootFindingEvent{U}
    f_tupl_old::RootFindingEvent{U}
    g_tupl_old::RootFindingEvent{U}
end

"""
    CloseApproachesBuffer{T <: Real, U <: Number, P <: Val} <: AbstractBuffer

Pre-allocated memory for [`closeapproaches`](@ref).

# Fields

- `tlim::NTuple{2, T}`: initial and final times of the propagation [days since J2000 TDB].
- `prop::PropagationBuffer{T, U, T, P}`: propagation buffer.
- `root::RootFindingBuffer{T, U}`: root-finding buffer.
"""
struct CloseApproachesBuffer{T <: Real, U <: Number, P <: Val} <: AbstractBuffer
    tlim::NTuple{2, T}
    prop::PropagationBuffer{T, U, T, P}
    root::RootFindingBuffer{T, U}
end

# Initial and final times [days since J2000 TDB] supported by a close approaches buffer
timespan(x::CloseApproachesBuffer) = x.tlim

"""
    CloseApproachesBuffer(IM, q0, nyears, params)

Return an `ImpactMonitoringBuffer` object with pre-allocated
memory for [`closeapproaches`](@ref).

# Arguments

- `IM::IMProblem`: impact monitoring problem.
- `q0::Vector{<:Number}`: initial condition, either the fitted parameters (length
    `numvars(IM)`) or the full state vector (length `dof(IM)`); its element type `U`
    sets the arithmetic of the propagation and must be the number type of the virtual
    asteroids propagated with the buffer, e.g. `Taylor1S{N, T}` or `TaylorN{T}`.
- `nyears::Real`: number of years.
- `params::Parameters`: see the `Propagation` section of [`Parameters`](@ref).
"""
function CloseApproachesBuffer(
        IM::AbstractIMProblem{D, T}, q0::Vector{U},
        nyears::T, params::Parameters{T}
    ) where {D, T <: Real, U <: Number}
    # Unpack
    @unpack orbit, target = IM
    @unpack order, maxsteps = params
    # Full state vector
    q0 = initialcondition(IM, q0)
    # Propagation buffer
    jd0 = epoch(orbit) + PE.J2000
    tlim = (epoch(orbit), epoch(orbit) + nyears * yr)
    prop = PropagationBuffer(dynamicalmodel(IM), q0, jd0, tlim, orbitparams(orbit, params))
    # Root finding buffer
    @unpack t, x = prop.cache
    y, z = zero(x[1]), zero(q0[1])
    rv = RetAlloc{Taylor1{U}}(
        [zero(y) for _ in 1:12],
        [[zero(y) for _ in 1:6]],
        [Array{Taylor1{U}, 2}(undef, 0, 0)],
        [Array{Taylor1{U}, 3}(undef, 0, 0, 0)],
        [Array{Taylor1{U}, 4}(undef, 0, 0, 0, 0)]
    )
    teph = EphemerisEvaluationBuffer(target.eph, tlim, order)
    g_dg_val = [zero(z), zero(z)]
    g_dg = [zero(y), zero(y)]
    g_constant = [zero(t), zero(t)]
    f_tupl = RootFindingEvent{U}(false, zero(y))
    g_tupl = RootFindingEvent{U}(false, zero(y))
    f_tupl_old = RootFindingEvent{U}(false, zero(y))
    g_tupl_old = RootFindingEvent{U}(false, zero(y))
    root = RootFindingBuffer{T, U}(jd0, rv, teph,  g_dg_val, g_dg, g_constant,
        f_tupl, g_tupl, f_tupl_old, g_tupl_old)
    # Close approaches buffer
    return CloseApproachesBuffer{T, U, typeof(prop.cache.parse_eqs)}(tlim, prop, root)
end

"""
    VirtualImpactorsBuffer{T <: Real, P <: Val, Q <: Val} <: AbstractBuffer

Pre-allocated memory for [`verifyvirtualimpactor`](@ref).

# Fields

- `res::Vector{OpticalResidual{T, TaylorN{T}}}`: vector of residuals.
- `propres::PropresBuffer{T, TaylorN{T}, T, P}`: buffer for [`propres`](@ref).
- `CAs::CloseApproachesBuffer{T, TaylorN{T}, Q}`: buffer for [`closeapproaches`](@ref).
"""
struct VirtualImpactorsBuffer{T <: Real, P <: Val, Q <: Val} <: AbstractBuffer
    res::Vector{OpticalResidual{T, TaylorN{T}}}
    propres::PropresBuffer{T, TaylorN{T}, T, P}
    CAs::CloseApproachesBuffer{T, TaylorN{T}, Q}
end

"""
    VirtualImpactorsBuffer(IM, params)

Return a `VirtualImpactorsBuffer` object with pre-allocated
memory for [`verifyvirtualimpactor`](@ref).

# Arguments

- `IM::IMProblem`: impact monitoring problem.
- `params::Parameters`: see the `Propagation` section of [`Parameters`](@ref).

!!! warning
    This function may change the (global) `TaylorSeries` variables.
"""
function VirtualImpactorsBuffer(
        IM::AbstractIMProblem{D, T}, params::Parameters{T}
    ) where {D, T <: Real}
    # Unpack
    @unpack orbit = IM
    # Set jet transport variables (one per fitted parameter)
    set_od_order(T, 2, numvars(IM))
    # Vector of residuals
    res = init_optical_residuals(TaylorN{T}, IM; iobs = true)
    # Propagation and residuals buffer
    jd0 = epoch(orbit) + PE.J2000
    dq = 1E-8 * sigmas(orbit) .* TaylorSeries.variables(T, 2)
    q0 = initialcondition(IM, orbit() + dq)
    propres = PropresBuffer(IM, q0, jd0, params)
    # Close approaches buffer
    nyears = ( datetime2julian(MAXDTTDB) - jd0 ) / yr
    CAs = CloseApproachesBuffer(IM, q0, nyears, params)
    # Virtual impactors buffer
    P, Q = typeof(propres.prop.cache.parse_eqs), typeof(CAs.prop.cache.parse_eqs)
    return VirtualImpactorsBuffer{T, P, Q}(res, propres, CAs)
end