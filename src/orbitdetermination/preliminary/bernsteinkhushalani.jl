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
    # The conversion to TDB already evaluates the ephemeris, starting at TT.
    # Both the first approximation and the converted dates must be covered.
    dates = minmaxdates(od)
    tt0, ttf = dtutc2tt.(dates)
    MINDAYSTDB * daysec + max(0, ttmtdb(MINDAYSTDB)) <= tt0 || return nothing
    ttf <= MAXDAYSTDB * daysec + min(0, ttmtdb(MAXDAYSTDB)) || return nothing
    tmin, tmax = dtutc2days.(dates)
    firsttime(params.eph_ea) <= tmin && tmax <= lasttime(params.eph_ea) || return nothing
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
