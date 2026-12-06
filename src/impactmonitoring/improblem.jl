"""
    IMProblem{D, T, O <: AbstractOrbit{D, T, T}} <: AbstractIMProblem{D, T}

An impact monitoring problem.

# Fields

- `orbit::O`: reference orbit.
- `target::ImpactTarget{T}`: target celestial body.
"""
struct IMProblem{D, T, O <: AbstractOrbit{D, T, T}} <: AbstractIMProblem{D, T}
    orbit::O
    target::ImpactTarget{T}
end

# Outer constructor
IMProblem(orbit::AbstractOrbit{D, T, T}, target::ImpactTarget{T}) where {D, T <: Real} =
    IMProblem{D, T, typeof(orbit)}(orbit, target)

# Print method for IMProblem
function show(io::IO, x::IMProblem)
    t = repeat(' ', 4)
    print(io,
        "Impact monitoring problem\n",
        t, rpad("Orbit:", 10), string(x.orbit), "\n",
        t, rpad("Target:", 10), string(x.target), "\n",
    )
end

# AbstractIMProblem interface
dynamicalmodel(x::IMProblem) = x.orbit.dynamics
dof(x::IMProblem) = dof(Val(dynamicalmodel(x)))
variables(x::IMProblem) = variables(x.orbit)
numvars(x::IMProblem) = numvars(x.orbit)
epoch(x::IMProblem) = epoch(x.orbit)

# Expand a vector `q` of fitted parameters (length `numvars(IM)`, e.g. `orbit()`, a point
# of the line of variations or the initial condition of a virtual asteroid) into the full
# state vector propagated by `dynamicalmodel(IM)` (length `dof(IM)`). The entries that
# are not fitted are taken from `params.marsden_coeffs`, so `params` must be consistent
# with the one used to compute `IM.orbit`. Full-length vectors are returned unchanged.
initialcondition(IM::AbstractIMProblem, q::AbstractVector, params::Parameters) =
    initialcondition(q, variables(IM), dof(IM), params)

noptical(x::IMProblem) = length(x.orbit.optical)
covariances(x::IMProblem) = covariances(x.orbit)
opticalindices(x::IMProblem) = eachindex(x.orbit.optical)

gm(x::IMProblem) = gm(x.target)
mass(x::IMProblem, params::Parameters) = mass(x.orbit, params)
escapevelocity(x::IMProblem) = escapevelocity(x.target)

function minmaxdates(x::IMProblem)
    t0, tf = minmaxdates(x.orbit.optical)
    if hasradar(x.orbit)
        _t0_, _tf_ = minmaxdates(x.orbit.radar)
        t0, tf = min(t0, _t0_), max(tf, _tf_)
    end
    return t0, tf
end

# Initialize vector of optical residuals
function init_optical_residuals(
        ::Type{U}, IM::AbstractIMProblem{D, T};
        iobs::Bool = false
    ) where {D, T <: Real, U <: Number}
    @unpack orbit = IM
    @unpack ores = orbit
    res = Vector{OpticalResidual{T, U}}(undef, length(ores) + iobs)
    for (i, r) in enumerate(ores)
        res[i] = OpticalResidual{T, U}(zero(U), zero(U), weight(r), dra(r), ddec(r),
                                       isoutlier(r))
    end
    res[end] = iobs ? zero(OpticalResidual{T, U}) : res[end]
    return res
end

function PropresBuffer(
        IM::AbstractIMProblem{D, T}, q0::Vector{U},
        jd0::V, params::Parameters
    ) where {D, T <: Real, U <: Number, V <: Number}
    t0, tf = dtutc2days.(minmaxdates(IM))
    tref = cte(cte(jd0)) - JD_J2000
    tlim = (min(t0 - params.bwdoffset, tref), max(tf + params.fwdoffset, tref))
    prop = PropagationBuffer(dynamicalmodel(IM), q0, jd0, tlim, params)
    optical = [OpticalBuffer(q0[1], x) for x in IM.orbit.optical]
    radar = RadarBuffer{T, U}[]
    return PropresBuffer{T, U, V, typeof(prop.cache.parse_eqs)}(prop, optical, radar)
end

function propres!(
        res::Vector{OpticalResidual{T, U}}, IM::AbstractIMProblem{D, T},
        q0::Vector{U}, jd0::V, params::Parameters{T};
        buffer::Union{Nothing, PropresBuffer{T, U, V}} = nothing
    )  where {D, T <: Real, U <: Number, V <: Number}
    # Unpack
    @unpack optical = IM.orbit
    @unpack coeffstol, eph_su, eph_ea, opticaliter = params
    # Times of first/last observation, epoch and years in backward/forward propagation
    t0, tf, _jd0_, nyears_bwd, nyears_fwd = _proprestimes(optical, jd0, params)
    # Buffer
    if isnothing(buffer)
        buffer = PropresBuffer(IM, q0, jd0, params)
    end
    # Backward (forward) integration
    bwd = _propagate(dynamicalmodel(IM), q0, jd0, nyears_bwd, buffer.prop, params)
    fwd = _propagate(dynamicalmodel(IM), q0, jd0, nyears_fwd, buffer.prop, params)
    if !issuccessfulprop(bwd, t0 - JD_J2000; tol = coeffstol) ||
       !issuccessfulprop(fwd, tf - JD_J2000; tol = coeffstol)
        empty!(res)
        return bwd, fwd
    end
    # O-C residuals
    Nres = length(res)
    subres = Nres == noptical(IM) ? view(res, 1:Nres) : view(res, 1:Nres-1)
    try
        residuals!(subres, optical, buffer.optical, covariances(IM);
                   niter = opticaliter, xvs = eph_su, xve = eph_ea, xva = (bwd, fwd))
        return bwd, fwd
    catch
        empty!(res)
        return bwd, fwd
    end
end
