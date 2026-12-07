"""
    HergetOrbit{D, T, U,
              O <: AbstractOpticalVector{T}
              } <: AbstractPreliminaryOrbit{D, T, U}

A preliminary orbit computed by the Herget method.

# Fields

- `dynamics::D`: dynamical model.
- `variables::Vector{Int}`: vector of variables.
- `optical::O`: vector of optical astrometry.
- `tracklets::TrackletVector{T}`: vector of optical tracklets.
- `bwd/fwd::DensePropagation2{T, U}`: backward (forward) integration.
- `ores::Vector{OpticalResidual{T, U}}`: vector of optical residuals.
- `covariance::Matrix{T}`: covariance matrix.
- `ρs::Matrix{T}`: history of topocentric ranges.
- `Qs::Vector{T}`: history of the target function.
"""
@auto_hash_equals struct HergetOrbit{D, T, U,
                                   O <: AbstractOpticalVector{T}
                                   } <: AbstractPreliminaryOrbit{D, T, U}
    dynamics::D
    variables::Vector{Int}
    optical::O
    tracklets::TrackletVector{T}
    bwd::DensePropagation2{T, U}
    fwd::DensePropagation2{T, U}
    ores::Vector{OpticalResidual{T, U}}
    covariance::Matrix{T}
    ρs::Matrix{T}
    Qs::Vector{T}
    # Inner constructor
    function HergetOrbit{D, T, U, O}(
            dynamics::D, variables::Vector{Int}, optical::O, tracklets::TrackletVector{T},
            bwd::DensePropagation2{T, U}, fwd::DensePropagation2{T, U},
            ores::Vector{OpticalResidual{T, U}}, covariance::Matrix{T},
            ρs::Matrix{T}, Qs::Vector{T}
        ) where {D, T <: Real, U <: Number, O <: AbstractOpticalVector{T}}
        @assert firsttime(bwd) == firsttime(fwd) "Backward and forward integration initial \
            times must match"
        @assert length(optical) == length(ores) "Number of observations must \
            match number of residuals"
        # @assert size(ρs, 1) == 6
        # @assert size(ρs, 2) == length(Qs)
        _bwd_ = TaylorSolution(bwd.t, collect(view(bwd.p, :, variables)))
        _fwd_ = TaylorSolution(fwd.t, collect(view(fwd.p, :, variables)))
        return new{D, T, U, O}(dynamics, variables, optical, tracklets, _bwd_, _fwd_,
                               ores, covariance, ρs, Qs)
    end
end

# Outer constructor
function HergetOrbit(
        dynamics::D, variables::Vector{Int}, optical::O, tracklets::TrackletVector{T},
        bwd::DensePropagation2{T, U}, fwd::DensePropagation2{T, U},
        ores::Vector{OpticalResidual{T, U}}, covariance::Matrix{T},
        ρs::Matrix{T}, Qs::Vector{T}
    ) where {D, T <: Real, U <: Number, O <: AbstractOpticalVector{T}}
    return HergetOrbit{D, T, U, O}(dynamics, variables, optical, tracklets, bwd, fwd,
                                 ores, covariance, ρs, Qs)
end

# Print method for HergetOrbit
show(io::IO, x::HergetOrbit) = print(io, "Herget preliminary orbit ",
    "with ", nobs(x), " residuals")

# Definition of zero HergetOrbit
function zero(::Type{HergetOrbit{D, T, U, O}}) where {D, T, U, O}
    dynamics = D.instance
    variables = Vector{Int}(undef, 0)
    optical = O()
    tracklets = TrackletVector{T}()
    bwd = zero(DensePropagation2{T, U})
    fwd = zero(DensePropagation2{T, U})
    ores = Vector{OpticalResidual{T, U}}(undef, 0)
    covariance = Matrix{T}(undef, 0, 0)
    ρs = Matrix{T}(undef, 0, 0)
    Qs = Vector{T}(undef, 0)

    return HergetOrbit(dynamics, variables, optical, tracklets, bwd, fwd,
                     ores, covariance, ρs, Qs)
end

iszero(x::HergetOrbit) = x == zero(typeof(x))

# Evaluate integrations and residuals in deltas
function evaldeltas(orbit::HergetOrbit{D, T, TaylorN{T}, O},
                    δs::Vector{T} = zeros(T, get_numvars())) where {D, T, O}
    # Evaluate integrations
    new_bwd_p = evaluate.(orbit.bwd.p, Ref(δs))
    new_bwd = TaylorSolution(orbit.bwd.t, new_bwd_p)
    new_fwd_p = evaluate.(orbit.fwd.p, Ref(δs))
    new_fwd = TaylorSolution(orbit.fwd.t, new_fwd_p)
    # Evaluate residuals
    new_ores = orbit.ores(δs)

    return HergetOrbit(
        orbit.dynamics, orbit.variables, orbit.optical, orbit.tracklets, new_bwd,
        new_fwd, new_ores, orbit.covariance, orbit.ρs, orbit.Qs
    )
end

function hergetmethod(od::OpticalODProblem{D, T, O}, params::Parameters; ρ1::Real = 0.5,
                      ρn::Real = 0.5, maxiter::Int = 25, Qtol::Real = 1E-3, α::Real = 1.0) where {D,
                      T <: Real, O <: AbstractOpticalVector{T}}
    @assert noptical(od) ≥ 2 "Herget method requires two or more observations"
    # Unpack
    variables = collect(1:6)
    @unpack dynamics, optical, tracklets = od
    @unpack eph_su, eph_ea = params
    # Pre-allocate memory
    ρs = Matrix{T}(undef, 2, maxiter+1)
    Qs = fill(T(Inf), maxiter+1)
    orbits = [zero(HergetOrbit{D, T, T, O}) for _ in 1:maxiter]
    # Set jet transport variables
    variables!("dx", order = 2, numvars = 2)
    # First and last observations
    obs1, obsn = first(optical), last(optical)
    date1, α1, δ1, stn1 = date(obs1), ra(obs1), dec(obs1), observatory(obs1)
    daten, αn, δn, stnn = date(obsn), ra(obsn), dec(obsn), observatory(obsn)
    # Heliocentric state vector of the Earth at t1 and tn [au, au/day]
    t1, tn = dtutc2days(date1), dtutc2days(daten)
    G1 = eph_ea(t1) - eph_su(t1)
    Gn = eph_ea(tn) - eph_su(tn)
    # Geocentric state vector of the observer at t1 and tn [au, au/day]
    et1, etn = dtutc2et(date1), dtutc2et(daten)
    g1 = kmsec2auday(obsposvelECI(stn1, et1))
    gn = kmsec2auday(obsposvelECI(stnn, etn))
    # Topocentric (line-of-sight) unit vectors
    ρ_vec1 = topounit(α1, δ1)
    ρ_vecn = topounit(αn, δn)
    # Heliocentric position of the asteroid at t1 and tn
    dq = [TaylorN(i, order = 2) for i in 1:2]
    q1, qn = Vector{TaylorN{T}}(undef, 6), Vector{TaylorN{T}}(undef, 6)
    @. q1[1:3] = G1[1:3] + g1[1:3] + (ρ1 + dq[1]) * ρ_vec1
    @. qn[1:3] = Gn[1:3] + gn[1:3] + (ρn + dq[2]) * ρ_vecn
    # Geocentric position of the asteroid at t1 and tn
    e1 = q1[1:3] - G1[1:3]
    en = qn[1:3] - Gn[1:3]
    # Heliocentric velocity of the asteroid at t1 and tn
    dt = tn - t1
    a1 = -μ_S * q1[1:3] / euclid3D(q1)^3 - μ_E * e1 / euclid3D(e1)^3
    an = -μ_S * qn[1:3] / euclid3D(qn)^3 - μ_E * en / euclid3D(en)^3
    @. q1[4:6] = (qn[1:3] - q1[1:3]) / dt - (2a1 + an) * dt / 6
    # Initialize buffer and set of residuals
    jd1 = t1 + PE.J2000
    idxs = indices(tracklets)
    buffer = PropresBuffer(od, q1, jd1, idxs, params)
    res = init_optical_residuals(TaylorN{T}, od, idxs)
    # Origin
    x0, dρ = zeros(T, 2), zeros(T, 2)
    # Recursive corrections
    nobs = 2 * notout(res)
    ρs[:, 1] .= ρ1, ρn
    q = Vector{TaylorN{T}}(undef, 6)
    for t in 1:25
        # Barycentric initial condition
        if t == 1
            q = q1 + eph_su(t1)
        else
            for i in eachindex(q)
                q[i] = q[i](dρ + dq)
            end
        end
        # Propagation and residuals
        bwd, fwd = propres!(res, od, q, jd1, params; buffer, idxs)
        isempty(res) && break
        # Current Q
        Q = nms(res)
        # Covariance matrix
        C = (nobs/2) * TS.hessian(Q)
        Γ = project(q, x0, inv(C))
        # Update orbit
        Qs[t] = Q(x0)
        orbits[t] = evaldeltas(HergetOrbit(
            dynamics, variables, optical, tracklets, bwd, fwd,
            res, Γ, ρs[:, 1:t], Qs[1:t]
        ), x0)
        # Convergence conditions
        if t > 1
            abs(Qs[t] - Qs[t-1]) / Qs[t] < Qtol && break
        end
        # Step
        dρ .= -α * TS.hessian(Q) \ TS.gradient(Q)(x0)
        ρ1, ρn = ρ1 + dρ[1], ρn + dρ[2]
        (ρ1 < 0 || ρn < 0) && break
        # Update topocentric ranges
        ρs[:, t+1] .= ρ1, ρn
    end
    # Find orbit with smallest Q
    _, t = findmin(nms, orbits)

    return orbits[t]
end