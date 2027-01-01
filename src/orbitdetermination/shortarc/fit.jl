# Systematic ranging needs the anchor geometry even when the admissible
# region is empty. Do not apply the MOV magnitude and semimajor axis limits.
struct RangingFrame{T}
    anchor::OpticalTracklet{T}
    observer::Vector{T}
    sun::Vector{T}
    bwdoffset::T
end

function RangingFrame(ctx::ShortArcContext)
    @unpack anchor, params = ctx
    states = observerstates(date(anchor), observatory(anchor), params)
    return RangingFrame(anchor, states..., params.bwdoffset)
end

date(A::RangingFrame) = date(A.anchor)
attr2bary(A::RangingFrame, z::AbstractVector) = attr2bary(A.observer, A.sun, z)

# Work space shared by the nodes of a range and range-rate grid.
struct AttributableBuffer{T, B}
    dz::Vector{TaylorN{T}}
    res::Vector{OpticalResidual{T, TaylorN{T}}}
    buffer::B
end

function AttributableBuffer(ctx, A::Union{AdmissibleRegion{T}, RangingFrame{T}}) where {T}
    @unpack od, params, idxs = ctx
    set_od_order(T, 1)
    dz = [TaylorN(T, i, order = 1) for i in 1:6]
    t = dtutc2jdtdb(date(A))
    buffer = PropresBuffer(od, dz, t, idxs, params)
    res = init_optical_residuals(TaylorN{T}, od, idxs)
    return AttributableBuffer(dz, res, buffer)
end

"""
    fitattributable!(work, ctx, A, ρ, vρ; initial, maxiter, likelihood, angular_atol)

Fit four angular coordinates at fixed range and range rate [au, au/day].
Return the state at the common epoch, the conditional covariance and the
Gauss-Newton derivatives with respect to physical range and range rate.
The corrections minimize chi-square with weights frozen at each iteration.
`angular_atol` sets a lower limit on the step tolerance in units of the
angular fit uncertainty.
"""
function fitattributable!(work, ctx, A::Union{AdmissibleRegion{T}, RangingFrame{T}}, ρ, vρ;
                          initial = nothing, maxiter = 10,
                          likelihood = OpticalGaussian(), angular_atol = 0) where {T}
    @unpack od, params, idxs = ctx
    @unpack dz, res, buffer = work
    maxiter > 0 || throw(ArgumentError("Expected at least one iteration"))
    ρ > 0 && isfinite(ρ) && isfinite(vρ) || return :domain
    if A isa RangingFrame
        # Reserve the full interval in the buffer, but only integrate the
        # extra light time required at this range.
        params = Parameters(params; bwdoffset = A.bwdoffset + ρ / c_au_per_day)
    end
    if isnothing(initial)
        trk = A isa RangingFrame ? A.anchor : A
        initial = (trk.ra, trk.dec, trk.vra, trk.vdec)
    end
    length(initial) == 4 || throw(DimensionMismatch("Expected four angles and rates"))
    z = T[initial..., ρ, vρ]
    previous = copy(z)
    best = T(Inf)
    scale = min(one(T), ρ) * T(1e-5)
    for iter in 1:maxiter
        all(isfinite, z) && abs(z[2]) < π/2 || return :domain
        jet = z .+ scale .* dz
        q = attr2bary(A, jet)
        t = dtutc2jdtdb(date(A)) - jet[5] / c_au_per_day
        emissionstate!(q, t, od.dynamics, buffer.prop)
        bwd, fwd = propres!(res, od, q, cte(t), params; buffer, idxs)
        if isempty(res) || any(isoutlier, res)
            reason = isempty(res) ? :propagation : :mask
            empty!(res)
            append!(res, init_optical_residuals(TaylorN{T}, od, idxs))
            return reason
        end
        V = normalized_residuals(res)
        v = cte.(V)
        S = sum(abs2, v)
        isfinite(S) || return :residual
        # Ignore differences at the roundoff level of recomputed positions.
        if S > best + sqrt(eps(T)) * max(one(T), best)
            @. z = (z + previous) / 2
            continue
        end
        # As in bkmethod, factor the whitened design matrix, not the normal
        # matrix. Only the angular block must have full column rank.
        B = TS.jacobian(V) ./ scale
        all(isfinite, B) || return :derivatives
        F = qr(view(B, :, 1:4))
        rank(F.R) == 4 || return :rank
        step = F \ v
        if norm(F.R * step) <= max(angular_atol, 1e-6 * max(one(T), norm(v)))
            l = loglikelihood(likelihood, res, ctx)
            isfinite(l) || return :likelihood
            state = cte.(bwdfwdeph(ctx.jd - JD_J2000, bwd, fwd, false, false))
            all(isfinite, state) || return :propagation
            R = inv(UpperTriangular(F.R))
            D = -(F \ view(B, :, 5:6))
            z[1] = mod2pi(z[1])
            return (; z = SVector{6,T}(z), state = SVector{6,T}(state), S, l,
                    covariance = SMatrix{4,4,T,16}(R * R'),
                    sensitivity = SMatrix{4,2,T,8}(D), iter, residuals = v, jacobian = B)
        end
        best = S
        previous .= z
        z[1:4] .-= step
    end
    return :nonconverged
end
