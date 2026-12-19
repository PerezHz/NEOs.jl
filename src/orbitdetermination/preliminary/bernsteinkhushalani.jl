"""
    BKFrame(obs, params)

Inertial frame of Bernstein and Khushalani (2000), at the reception time of
`obs`. The origin is fixed at the initial observer position. The axes point
towards ecliptic east, ecliptic north and the observed direction, respectively.
`t0` is in TDB days since J2000 and `origin` is in au.
"""
struct BKFrame{T <: Real}
    t0::T
    origin::Vector{T}
    rotation::Matrix{T}
end

# Barycentric position at reception, including the observatory displacement.
function bkobserver(obs::AbstractOpticalAstrometry, params::Parameters)
    earth = params.eph_ea(dtutc2days(obs))
    return earth[1:3] + kmsec2auday(obsposvelECI(obs))[1:3]
end

function BKFrame(obs::AbstractOpticalAstrometry{T}, params::Parameters{T}) where {T}
    z = topounit(obs)
    pole = Rx(deg2rad(T(ϵ0_deg)))[3, :]
    east = cross(pole, z)
    # At an ecliptic pole the choice of east is arbitrary.
    if norm(east) < sqrt(eps(T))
        east = cross(T[1, 0, 0], z)
    end
    x = normalize(east)
    return BKFrame(dtutc2days(obs), bkobserver(obs, params),
                   permutedims(hcat(x, cross(z, x), z)))
end

"""
    bary2bk(frame, q)

Convert the barycentric equatorial state `q` [au, au/day] at the frame epoch
to [x/z, y/z, 1/z, vx/z, vy/z, vz/z] in the Bernstein-Khushalani frame.
The last three entries are scaled velocities, not time derivatives.
"""
function bary2bk(frame::BKFrame, q::AbstractVector)
    r = frame.rotation * (q[1:3] - frame.origin)
    v = frame.rotation * q[4:6]
    return [r[1], r[2], one(r[3]), v...] ./ r[3]
end

"""
    bk2bary(frame, abg)

Inverse of [`bary2bk`](@ref). Only the position is translated: the frame
does not move with the observer.
"""
function bk2bary(frame::BKFrame, abg::AbstractVector)
    α, β, γ, vα, vβ, vγ = abg
    r = frame.rotation' * [α, β, one(γ)]
    v = frame.rotation' * [vα, vβ, vγ]
    return vcat(frame.origin + r ./ γ, v ./ γ)
end

# Reception times in TDB for both a new fit and refinement of a previous orbit.
function bktimes(od::OpticalODProblem, params::Parameters)
    isempty(od.optical) && return nothing
    # The conversion to TDB already evaluates the ephemeris, starting at TT.
    # Both the first approximation and the converted dates must be covered.
    dates = minmaxdates(od)
    tt0, ttf = dtutc2tt.(dates)
    MINDAYSTDB * daysec + max(0, ttmtdb(MINDAYSTDB)) <= tt0 || return nothing
    ttf <= MAXDAYSTDB * daysec + min(0, ttmtdb(MAXDAYSTDB)) || return nothing
    tmin, tmax = dtutc2days.(dates)
    firsttime(params.eph_ea) <= tmin && tmax <= lasttime(params.eph_ea) || return nothing
    return tmin, tmax
end

"""
    bklinear(od, params)

Fit the linear approximation of Bernstein and Khushalani (2000), Eq. (16),
to the non-outlying observations in `od`. Return the frame, initial parameters
and whether the distance had to be estimated from the apparent motion.
Return `nothing` if there is no usable starting point.

!!! reference
    See https://doi.org/10.1086/316868
"""
function bklinear(od::OpticalODProblem{D, T}, params::Parameters{T}) where {D, T}
    idxs = findall(!, outliers(od))
    length(idxs) >= 2 || return nothing
    obs = optical(od)
    all(i -> hascoord(observatory(obs[i])), idxs) || return nothing
    isnothing(bktimes(od, params)) && return nothing
    frame = BKFrame(obs[first(idxs)], params)
    @unpack t0, origin, rotation = frame
    # Two equations per observation for α, β, vα, vβ and γ.
    A = zeros(T, 2 * length(idxs), 5)
    b = zeros(T, 2 * length(idxs))
    for (j, i) in enumerate(idxs)
        o = obs[i]
        dt = dtutc2days(o) - t0
        p = rotation * (bkobserver(o, params) - origin)
        u, uα, uδ = topounitpdv(measure(o)...)
        r = rotation * u
        r[3] > sqrt(eps(T)) || return nothing
        θ = r[1:2] / r[3]
        # Project the errors in (RA cos Dec, Dec) onto the tangent plane.
        J = (rotation[1:2, :] - θ * rotation[3, :]') *
            hcat(normalize(uα), uδ) / r[3]
        chol = cholesky(Symmetric(J * covariances(od)[i] * J'); check = false)
        issuccess(chol) || return nothing
        rows = 2j-1:2j
        A[rows, :] = chol.L \ (rad2arcsec(one(T)) .* T[1 0 dt 0 -p[1]; 0 1 0 dt -p[2]])
        b[rows] = chol.L \ (rad2arcsec.(θ) - J * collect(debias(od)[i]))
    end

    F = qr(A, ColumnNorm())
    n = rank(F.R)
    n >= 4 || return nothing
    slope = n < 5
    if !slope
        x = F \ b
        γ = x[5]
        # The last column after removing position and motion measures parallax.
        σγ = norm(F.R' \ T.(F.p .== 5))
        slope = γ <= σγ
    end
    if slope
        # With no measured curvature, use the reflex motion to start the fit
        # near a prograde circular orbit (Sect. 2.3.1).
        G = qr(A[:, 1:4], ColumnNorm())
        rank(G.R) == 4 || return nothing
        θdot = (G \ b)[3:4]
        reflex = (G \ A[:, 5])[3:4]
        # Require a measured reflex component, not just a positive one.
        iszero(reflex) && return nothing
        w = T[0, 0, reflex...] / dot(reflex, reflex)
        γ = dot(θdot, w[3:4])
        σγ = norm(G.R' \ w[G.p])
        σγ < γ < 1 || return nothing
        γ *= 1 + sqrt(γ)
        x = G \ (b - γ * A[:, 5])
    end
    abg = T[x[1], x[2], γ, x[3], x[4], 0]
    return (; frame, abg, slope)
end

"""
    BKOrbit

Preliminary orbit of Bernstein and Khushalani (2000). In addition to the
Cartesian state and covariance, keep the fitted parameters `abg` in `frame`
and their covariance `Γ`. The `regime` is `:full`, `:acceleration` (assumed
radial velocity) or `:slope` (also constrained transverse energy).
"""
struct BKOrbit{D, T, O <: AbstractOpticalVector{T}} <: AbstractPreliminaryOrbit{D, T, T}
    dynamics::D
    variables::Vector{Int}
    marsden::MarsdenModel{T}
    optical::O
    tracklets::TrackletVector{T}
    bwd::DensePropagation2{T, T}
    fwd::DensePropagation2{T, T}
    ores::Vector{OpticalResidual{T, T}}
    covariance::Matrix{T}
    frame::BKFrame{T}
    abg::Vector{T}
    Γ::Matrix{T}
    regime::Symbol
end

show(io::IO, x::BKOrbit) = print(io, "Bernstein-Khushalani preliminary orbit with ",
    nobs(x), " observations (", x.regime, ")")
iszero(::BKOrbit) = false

# Allow for the distance and light travel time in both BK and JTLS.
function bkparams(od::OpticalODProblem, params::Parameters, γ::Real)
    times = bktimes(od, params)
    isnothing(times) && return nothing
    tmin, tmax = times
    offset = max(params.bwdoffset, 2 / (γ * c_au_per_day))
    MINDAYSTDB <= tmin - offset && tmax + params.fwdoffset <= MAXDAYSTDB || return nothing
    return Parameters(params; bwdoffset = offset, coeffstol = max(params.coeffstol, 2 / γ))
end

"""
    bkmethod(od, params; maxiter = 15)

Fit a preliminary orbit to distant optical observations using the method of
Bernstein and Khushalani (2000). Start with [`bklinear`](@ref) and compute
the residuals and their derivatives by jet transport. Return a [`BKOrbit`](@ref)
or `nothing` if the fit fails. Only gravitational models are supported.

If the data do not determine the radial velocity, set it to zero and
estimate its variance assuming a bound orbit. If the transverse motion
is also poorly determined, include the energy constraint of Eq. (21).
The corresponding uncertainties depend on these assumptions. Only a rank
deficiency or the fitted uncertainties justify a more constrained fit.
If a fit does not converge within `maxiter` iterations, return `nothing`.

!!! warning
    This function may change the (global) `TaylorSeries` variables.

!!! reference
    See https://doi.org/10.1086/316868, sections 2.4 and 2.5.
"""
function bkmethod(od::OpticalODProblem{D, T}, params::Parameters{T},
                  seed = bklinear(od, params); maxiter::Int = 15) where {D, T}
    dof(od) == 6 || return nothing
    isnothing(seed) && return nothing
    @unpack frame, abg = seed
    all(isfinite, abg) && abg[3] > 0 || return nothing
    p = bkparams(od, params, abg[3])
    isnothing(p) && return nothing
    set_od_order(T, 1)
    variables = collect(1:6)
    # Scale the first-order terms to stay below the distance of the object.
    scale = abg[3] / max(one(T), numberofdays(od.optical))
    dx = [scale * TaylorN(T, i, order = 1) for i in variables]
    jd0 = frame.t0 + JD_J2000
    buffer = PropresBuffer(od, bk2bary(frame, abg .+ dx), jd0, p)
    pair = count(!, outliers(od)) == 2
    for regime in (:full, :acceleration, :slope)
        n = regime == :full ? 6 : 5
        pair && regime != :slope && continue
        # Start each constrained fit at the original estimate.
        res = init_optical_residuals(TaylorN{T}, od)
        x = copy(abg)
        regime == :full || (x[6] = zero(T))
        previous = copy(x)
        best = T(Inf)
        for iter in 1:maxiter
            x[3] > 0 && all(isfinite, x) || return nothing
            a = x .+ dx
            q = bk2bary(frame, a)
            propres!(res, od, q, jd0, p; buffer)
            isempty(res) && return nothing
            V = normalized_residuals(res)
            if regime == :slope
                # Eq. (21) adds one term to chi-square, not to its mean.
                fb = (a[4]^2 + a[5]^2) / (μ_S * a[3]^3) - 1
                push!(V, fb / sqrt(T(3)))
            end
            # Halve a correction that increased the sum of squares before
            # testing convergence or deciding which velocities to constrain.
            v = cte.(V)
            cost = sum(abs2, v)
            isfinite(cost) || return nothing
            if cost > best
                iter == maxiter && return nothing
                @. x = (previous + x) / 2
                continue
            end
            # Solve directly with the whitened design matrix. Forming the
            # normal matrix squares the condition number on short arcs.
            J = TS.jacobian(V)[:, 1:n]
            all(isfinite, J) || return nothing
            size(J, 1) >= n || break
            F = qr(J)
            rank(F.R) == n || break
            Δ = F \ v
            all(isfinite, Δ) || return nothing
            # Stop when the correction changes the predicted observations
            # by less than 0.0001 times their uncertainties in quadrature.
            if norm(J * Δ) > 1E-4
                iter == maxiter && return nothing
                best = cost
                copyto!(previous, x)
                x[1:n] .-= scale .* Δ
                continue
            end
            R = inv(UpperTriangular(F.R))
            Γ = zeros(T, 6, 6)
            Γ[1:n, 1:n] = scale^2 .* (R * R')
            # Use 2GM/r from the energy in Eq. (14), not GM/r as printed
            # in Eq. (19). A uniform range of radial velocities gives /3.
            r = norm(cte.(q[1:3]))
            bind = (2μ_S * x[3]^2 / r - x[4]^2 - x[5]^2) / 3
            if regime == :full
                Γ[6, 6] < bind || break
            else
                # Sect. 2.5.2 gives no numerical cutoff. Use one third of
                # the squared circular speed as the transverse variance limit.
                if regime == :acceleration && max(Γ[4, 4], Γ[5, 5]) > μ_S * x[3]^3 / 3
                    break
                end
                bind > 0 || return nothing
                Γ[6, 6] = bind
            end
            # Convert the covariance in physical BK units to Cartesian units.
            C = project(q, zeros(T, 6), Γ) ./ scale^2
            isposdefcov(C) || return nothing
            bwd, fwd, ores = propres(od, cte.(q), jd0, p)
            isempty(ores) && return nothing
            return BKOrbit(od.dynamics, variables, MarsdenModel(p, variables),
                od.optical, od.tracklets, bwd, fwd, ores, C, frame, x, Γ, regime)
        end
    end
    return nothing
end
