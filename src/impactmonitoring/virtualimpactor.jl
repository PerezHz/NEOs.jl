"""
    VirtualImpactor{T} <: AbstractVirtualImpactor{T}

A segment of the line of variations that impacts the Earth.

# Fields

- `t::T`: time of impact [days since J2000 TDB].
- `σ::T`: LOV index.
- `σimp::T`: off-LOV index.
- `ip::T`: impact probability; for an off-LOV `:candidate` or a `:negligible` virtual
    impactor, the bound or estimate used to select or discard it.
- `a::T`: planetocentric semimajor axis [au].
- `domain::NTuple{2, T}`: segment of the line of variations.
- `covariance::Matrix{T}`: target plane covariance matrix.
- `q0::Vector{T}`: fitted parameters of an impacting orbit (empty if none was found).
- `status::Symbol`: either `:candidate` (not processed yet), `:verified`, `:negligible`,
    `:spurious` or `:unresolved`; see [`virtualimpactors`](@ref).
"""
@auto_hash_equals struct VirtualImpactor{T} <: AbstractVirtualImpactor{T}
    t::T
    σ::T
    σimp::T
    ip::T
    a::T
    domain::NTuple{2, T}
    covariance::Matrix{T}
    q0::Vector{T}
    status::Symbol
end

# Outer constructors
VirtualImpactor(
    t::T, σ::T, σimp::T, ip::T, a::T, domain::NTuple{2, T},
    Γ_tp::Matrix{T} = Matrix{T}(undef, 0, 0), q0::Vector{T} = T[],
    status::Symbol = :candidate
) where {T <: Real} = VirtualImpactor{T}(t, σ, σimp, ip, a, domain, Γ_tp, q0, status)

# Copy of `x` with another status (and impact probability)
VirtualImpactor(x::VirtualImpactor{T}, status::Symbol, ip::Real = x.ip) where {T <: Real} =
    VirtualImpactor{T}(x.t, x.σ, x.σimp, T(ip), x.a, x.domain, x.covariance, x.q0, status)

function VirtualImpactor(
        RT::ReturnT1{T}, S::Segment{T}, σ::T,
        σimp::T, domain::NTuple{2, T}
    ) where {T <: Real}
    t = timeofca(RT, S, σ)
    ip = impact_probability(domain[1], domain[2])
    a = semimajoraxis(RT, S, σ)
    return VirtualImpactor(t, σ, σimp, ip, a, domain)
end

VirtualImpactor(RT::ReturnT1{T}, σ::T, σimp::T, domain::NTuple{2, T}) where {T <: Real} =
    VirtualImpactor(RT, _segment(RT, σ), σ, σimp, domain)

# Abbreviations

# AbstractVirtualImpactor interface
sigma(x::VirtualImpactor) = x.σ
sigmaimp(x::VirtualImpactor) = x.σimp
nominaltime(x::VirtualImpactor) = x.t
semimajoraxis(x::VirtualImpactor) = x.a
covariance(x::VirtualImpactor) = x.covariance
impact_probability(x::VirtualImpactor) = x.ip
initialcondition(x::VirtualImpactor) = x.q0

date(x::VirtualImpactor) = days2dtutc(nominaltime(x))

lbound(x::VirtualImpactor) = x.domain[1]
ubound(x::VirtualImpactor) = x.domain[2]
width(x::VirtualImpactor) = width(x.domain)

isoutlov(x::VirtualImpactor) = iszero(width(x))
ishyperbolic(x::VirtualImpactor) = semimajoraxis(x) < 0

status(x::VirtualImpactor) = x.status

semiwidth(x::VirtualImpactor{T}) where {T <: Real} =
    isempty(covariance(x)) ? T(NaN) : sqrt(first(eigvals(covariance(x))))

stretching(x::VirtualImpactor{T}) where {T <: Real} =
    isempty(covariance(x)) ? T(NaN) : sqrt(last(eigvals(covariance(x))))

"""
    unverifiedprobability(VIs; status = (:negligible, :unresolved))

Return the sum of the impact probabilities of the virtual impactors `VIs` whose
status is in `status`.
"""
unverifiedprobability(VIs::AbstractVector{VirtualImpactor{T}};
                      status = (:negligible, :unresolved)) where {T <: Real} =
    sum(impact_probability(VI) for VI in VIs if VI.status in status; init = zero(T))

# Impactor table: columns are separated by two spaces and the last one fits the longest
# status (`negligible` and `unresolved`)
const IMPACTOR_TABLE_HEADERS = ("Date (UTC)", "Sigma", "Sigimp", "Semi-width [RE]",
                                "Stretching [RE]", "IP", "Status")
const IMPACTOR_TABLE_WIDTHS = (18, 9, 9, 17, 17, 10, 10)

# Row of the impactor table; the last column is not padded
_tablerow(x::NTuple{7, String}) =
    string(join(rpad.(x[1:6], IMPACTOR_TABLE_WIDTHS[1:6])), x[7])

function summary(VIs::AbstractVector{VirtualImpactor{T}}) where {T <: Real}
    s1 = string(
        "Impactor table{$T}\n",
        repeat('-', sum(IMPACTOR_TABLE_WIDTHS)), "\n",
        _tablerow(IMPACTOR_TABLE_HEADERS), "\n",
    )
    s2 = Vector{String}(undef, length(VIs))
    for (i, VI) in enumerate(VIs)
        row = (
            Dates.format(date(VI), "yyyy-mm-dd HH:MM"),
            @sprintf("%+.4f", sigma(VI)),
            @sprintf("%+.4f", sigmaimp(VI)),
            @sprintf("%.3f", semiwidth(VI)),
            @sprintf("%.2E", stretching(VI)),
            @sprintf("%.2E", VI.ip),
            string(VI.status),
        )
        s2[i] = _tablerow(row)
    end
    return string(s1, join(s2, '\n'))
end

impactor_table(x::AbstractVector{VirtualImpactor{T}}) where {T} = println(summary(x))

# Impact probability computation
impact_probability(a::Real, b::Real) = erf(a/sqrt(2), b/sqrt(2)) / 2

"""
    offlovbound(RT, [S,] σ)

Upper bound of the impact probability of an off-LOV virtual impactor near the local
minimum of the center distance, outside the impact cross section, at LOV index `σ` of
the return `RT` (segment `S`). In the linear strip approximation, the bound is
`√(π / 2e) M b² / (Λ d)`, where `b` is the impact cross section, `Λ` the stretching,
`d` the edge distance and `M` the maximum of the LOV density over `|s - σ| ≤ b / Λ`;
`1 / (√(2πe) d)` bounds the lateral density of the strip over the impact cross
section, whatever its semi-width.
"""
function offlovbound(x::ReturnT1{T}, S::Segment{T}, σ::Real) where {T <: Real}
    D = tpderivatives(x, S, σ)
    (ξ, dξ, _), (ζ, dζ, _), b = D.x, D.y, D.z[1]
    d = hypot(ξ, ζ) - b
    Λ = hypot(dξ, dζ)
    M = maxlovdensity(σ, b / Λ)
    return sqrt(π / (2ℯ)) * M * b^2 / (Λ * d)
end

# Maximum of the LOV density over `[σ - h, σ + h]`
maxlovdensity(σ::Real, h::Real) = lovdensity(max(zero(σ), abs(σ) - h))

offlovbound(x::ReturnT1, σ::Real) = offlovbound(x, _segment(x, σ), σ)

function impact_probability(params::NTuple{6, T}) where {T <: Real}
    w = params[5]
    C = 1 / (2w*sqrt(2π))
    rmin, rmax = milani2005bounds(params)
    if rmin < rmax
        return C * quadgk(Base.Fix2(milani2005integrand, params), rmin, rmax)[1]
    else
        return zero(T)
    end
end

function milani2005bounds(params::NTuple{6, T}) where {T <: Real}
    _X_, _Z_, w = params[1], params[3], params[5]
    rmin = max(-_Z_, _X_ - 8w)
    rmax = min(+_Z_, _X_ + 8w)
    return rmin, rmax
end

function milani2005integrand(u::T, params::NTuple{6, T}) where {T <: Real}
    _X_, _Y_, _Z_, σ, w, Λ = params
    A = (u - _X_) / w
    B = sqrt(_Z_^2 - u^2)
    C = σ*Λ - _Y_
    Zmax = (B + C) / (sqrt(2)*Λ)
    Zmin = (-B + C) / (sqrt(2)*Λ)
    return exp(-0.5*A^2) * erf(Zmin, Zmax)
end

# Virtual impactors search

# Correction factor of the linearized impact probability of an off-LOV virtual impactor
# (Milani et al. (2005), sec. 7.1), where `Δχ2` is the increase of the target function
# with respect to the nominal orbit
koff(Δχ2::Real, σ::Real, σimp::Real) = exp(-(Δχ2 - σ^2 - σimp^2) / 2)

# Re-initialize the residuals of a `VirtualImpactorsBuffer`, e.g. after a failed
# propagation (`propres!` empties them)
function _resetresiduals!(res::Vector{OpticalResidual{T, U}},
                          IM::AbstractIMProblem) where {T <: Real, U <: Number}
    length(res) == noptical(IM) + 1 && return res
    empty!(res)
    return append!(res, init_optical_residuals(U, IM; iobs = true))
end

# Unverified copy of `VI` with a given status and the time of close approach, off-LOV
# index, impact probability, semimajor axis and target plane covariance matrix of the
# first iteration of `verifyvirtualimpactor`
function _unverified(VI::VirtualImpactor{T}, status::Symbol, t::T, σimp::T, ip::T, a::T,
                     Γ::Matrix{T}) where {T <: Real}
    if status != :negligible
        @warn string(
            "The following virtual impactor could not be verified\n",
            "Date (UTC)          Sigma      IP        Status\n",
            rpad(Dates.format(days2dtutc(VI.t), "yyyy-mm-dd HH:MM"), 20),
            rpad(@sprintf("%+.4f", VI.σ), 11), rpad(@sprintf("%.2E", ip), 10),
            status, isoutlov(VI) ? " *" : ""
        )
    end
    return VirtualImpactor{T}(t, VI.σ, σimp, ip, a, VI.domain, Γ, T[], status)
end

"""
    verifyvirtualimpactor(IM, lov, VI, params; kwargs...)

Look for an explicit impact condition of a virtual impactor `VI`, with respect to the
impact monitoring problem `IM` with line of variations `lov`, via jet transport least
squares with an impact pseudo-observation. Return a copy of `VI` with one of the
following status:
- `:verified`: an impacting orbit was found; the copy includes it, the target plane
    covariance matrix and the updated impact probability.
- `:negligible`: the 2D linearized impact probability at the LOV index of `VI`, times
    the correction factor of Milani et al. (2005) at the current orbit, is below `ipmin`;
    or the impact region lies outside the confidence region, i.e. the increase of the
    target function with respect to the nominal orbit (plus the squared off-LOV index,
    at the first iteration) exceeds `σmax^2`.
- `:spurious`: the encounter was lost, the target plane point moved away from the
    requested direction more than `maxreversals` times (fold), or the iterations
    stagnated without impact, i.e. the least squares step is below `params.lsMtol`
    in the Mahalanobis metric.
- `:unresolved`: a propagation or least squares fit failed, or the maximum number of
    iterations (`params.jtlsiter`) was reached.

The steps are limited by a trust region in the Mahalanobis metric of the observations,
updated with the ratio between the actual and predicted progress on the target plane;
a step that does not progress is halved without propagating the previous orbit again.

# Keyword arguments

- `ipmin::Real`: minimum impact probability (default: `1E-6`).
- `σmax::Real`: maximum confidence level (default: the maximum absolute LOV index of
    `lov`).
- `Δt::Real`: time window [days] to pair the close approaches of the iterations with
    that of `VI` (default: `45.0`).
- `maxreversals::Int`: maximum number of steps away from the requested direction
    (default: `5`).
- `ε::Real`: numerical offset in Earth radii (default: `0.01`).
- `α::Real`: impact pseudo-observation scale factor (default: `100`).
- `buffer::Union{Nothing, VirtualImpactorsBuffer}`: pre-allocated memory
    (default: `nothing`).
"""
function verifyvirtualimpactor(
        IM::AbstractIMProblem{D, T}, lov::LineOfVariations{D, T},
        VI::VirtualImpactor{T}, params::Parameters; ipmin::Real = 1E-6,
        σmax::Real = max(-lbound(lov), ubound(lov)), Δt::Real = 45.0,
        maxreversals::Int = 5, ε::Real = 0.01, α::Real = 100,
        buffer::Union{Nothing, VirtualImpactorsBuffer{T}} = nothing
    ) where {D, T <: Real}
    # Unpack
    @unpack orbit = IM
    @unpack t, σ, σimp, ip, a, domain = VI
    @unpack lsiter, jtlsiter, lsQtol, lsMtol = params
    # Set jet transport variables
    Npar = numvars(orbit)
    set_od_order(T, 2, Npar)
    # Virtual impactors buffer
    if isnothing(buffer)
        buffer = VirtualImpactorsBuffer(IM, params)
    end
    CAsbuffer = buffer.CAs
    @unpack res, propres = buffer
    _resetresiduals!(res, IM)
    subres = view(res, 1:length(res)-1)
    # Reference epoch [Julian days TDB]
    jd0 = epoch(lov) + PE.J2000
    # Jet transport initial condition (full state vector)
    ds = 1E-8 * sigmas(orbit)
    q0 = initialcondition(IM, lov(σ) + ds .* TaylorSeries.variables(T, 2))
    q00 = constant_term.(q0)
    # Fitted parameters of the current orbit
    xfit = lov(σ)
    # Least squares method
    x0 = zeros(T, Npar)
    lsmethod = Newton(res, x0)
    lscache = LeastSquaresCache(x0, 1:Npar, lsiter)
    # Normalized mean square of the residuals of the nominal orbit
    Q0 = nms(orbit)
    # Pre-allocate variables and arrays
    _X_, _Z_, w, σ_b, εx, εy = zero(T), zero(T), zero(T), zero(T), zero(T), zero(T)
    # Target plane covariance matrix of the first iteration
    Γ1 = Matrix{T}(undef, 0, 0)
    # Trust region: radius, previous expansion point, step and its Mahalanobis length,
    # predicted target plane point, and number of steps away from the requested direction
    R, nreversals = zero(T), 0
    q00prev, xfitprev, Δxprev, nprev = copy(q00), copy(xfit), zeros(T, Npar), zero(T)
    Xprev, Yprev = zero(TaylorN{T}), zero(TaylorN{T})
    Pprev, Ppred = zeros(T, 2), zeros(T, 2)
    tref = t
    # Jet Transport Least Squares (with impact pseudo-observation)
    for i in 1:jtlsiter
        # Initial conditions
        TS.constant_term!.(q0, q00)
        # Propagation & residuals
        propres!(res, IM, q0, jd0, params; buffer = propres)
        if isempty(res)
            _resetresiduals!(res, IM)
            return _unverified(VI, :unresolved, t, σimp, ip, a, Γ1)
        end
        # Covariance matrix at reference epoch
        Q = nms(subres)
        C = notout(subres) * TS.hessian(Q)
        Γ = inv(C)
        # Increase of the target function with respect to the nominal orbit
        Δχ2 = notoutobs(subres) * (cte(Q) - Q0)
        # Close approach paired with that of the previous iteration
        VA = VirtualAsteroid(epoch(lov), σ, domain, q0)
        nyears = _nyears(epoch(lov), min(tref + Δt, last(timespan(CAsbuffer))))
        CAs = closeapproaches(IM, VA, nyears, params; buffer = CAsbuffer)
        isempty(CAs) && return _unverified(VI, :spurious, t, σimp, ip, a, Γ1)
        δt, k = findmin(c -> abs(nominaltime(c) - tref), CAs)
        δt > Δt && return _unverified(VI, :spurious, t, σimp, ip, a, Γ1)
        CA = CAs[k]
        # Target plane coordinates
        tref, aref, X, Y, Z = cte(CA.t), cte(CA.a), CA.x, CA.y, CA.z
        P = [cte(X), cte(Y)]
        # Target plane covariance matrix at close approach
        Γ_tp = Symmetric(project([X, Y], x0, Γ))
        # Eigenpairs of the target plane covariance matrix
        E_tp = eigen(Γ_tp)
        any(<(0), E_tp.values) && return _unverified(VI, :unresolved, t, σimp, ip, a, Γ1)
        if i == 1
            t, a, Γ1 = tref, aref, Matrix{T}(Γ_tp)
            # Semi-width and stretching
            w, Λ = sqrt.(E_tp.values)
            # Angle between the semimajor axis of the TP covariance ellipse and the Y-axis
            α_Λ = atan(-E_tp.vectors[1, 2], E_tp.vectors[2, 2])
            # Rotate TP coordinates by an angle of -α_Λ
            _X_ =  cte(X) * cos(α_Λ) + cte(Y) * sin(α_Λ)
            _Y_ = -cte(X) * sin(α_Λ) + cte(Y) * cos(α_Λ)
            _Z_ = cte(Z)
            # 2D linearized impact probability (Milani et al. (2005), p. 379)
            iparams = (_X_, _Y_, _Z_, σ, w, Λ)
            ip2D = min(one(T), impact_probability(iparams))
            # The LOV orbit at σ of an on-LOV virtual impactor impacts: 1D LOV density
            # impact probability (Fenucci et al. (2024), eq. 22), unless the semi-width
            # is not small compared to the impact cross section (Milani et al. (2002))
            if width(domain) > 0 && hypot(P...) ≤ _Z_
                ip = w ≤ _Z_ / 10 ? impact_probability(lbound(VI), ubound(VI)) : ip2D
                return VirtualImpactor{T}(t, σ, σimp, ip, a, domain, Γ_tp, copy(xfit),
                                          :verified)
            end
            # Otherwise, the virtual impactor is negligible if its impact probability
            # is below `ipmin` or it lies outside the confidence region
            ip = ip2D
            σimp = max(zero(T), abs(_X_) - _Z_) / w
            if iszero(ip) || ip < ipmin || Δχ2 + σimp^2 > σmax^2
                return _unverified(VI, :negligible, t, σimp, ip, a, Γ1)
            end
            # Weight for the impact pseudo-observation
            σ_b = _Z_ / α
            # Point on the impact boundary of minimum distance from the LOV minimum
            εx = cte(X) * (cte(Z) - ε) / hypot(P...)
            εy = cte(Y) * (cte(Z) - ε) / hypot(P...)
            # Initial trust region radius
            R = max(one(T), σimp)
        end
        # Check impact condition
        if hypot(P...) ≤ _Z_
            # Multiply linearized probability by correction factor
            ipv = abs(_X_) > _Z_ ? min(one(T), koff(Δχ2, σ, σimp) * ip) : ip
            return VirtualImpactor{T}(tref, σ, σimp, ipv, aref, domain, Γ_tp, copy(xfit),
                                      :verified)
        end
        # Progress of the previous step on the target plane
        if i > 1
            E = [εx, εy]
            # Steps away from the requested direction (fold)
            if dot(P - Pprev, E - Pprev) < 0
                nreversals += 1
                if nreversals > maxreversals
                    return _unverified(VI, :spurious, t, σimp, ip, a, Γ1)
                end
            end
            dprev = norm(E - Pprev)
            pred, act = dprev - norm(E - Ppred), dprev - norm(E - P)
            if act ≤ 0
                # No progress: halve the previous step from the previous expansion point
                Δxprev ./= 2
                R = nprev = nprev / 2
                R < sqrt(eps(T)) && return _unverified(VI, :spurious, t, σimp, ip, a, Γ1)
                Ppred = [Xprev(Δxprev), Yprev(Δxprev)]
                TS.constant_term!.(q0, q00prev)
                TS.evaluate!(q0, Δxprev, q00)
                xfit .= xfitprev .+ ds .* Δxprev
                continue
            end
            ρ = pred > 0 ? act / pred : one(T)
            if ρ < 1/4
                R /= 2
            elseif ρ > 3/4
                R *= 2
            end
        end
        # Outside the confidence region, or negligible impact probability
        Δχ2 > σmax^2 && return _unverified(VI, :negligible, t, σimp, ip, a, Γ1)
        if koff(Δχ2, σ, σimp) * ip < ipmin
            return _unverified(VI, :negligible, t, σimp, ip, a, Γ1)
        end
        # Impact pseudo-observation
        w_b = 1 / σ_b^2
        res[end] = OpticalResidual{T, TaylorN{T}}(εx - X, εy - Y,
            SMatrix{2, 2, T, 4}(w_b, zero(T), zero(T), w_b), zero(T), zero(T), false)
        # Least squares fit
        update!(lsmethod, res, x0, lscache.idxs)
        fit = leastsquares!(lsmethod, lscache; Qtol = lsQtol, Mtol = lsMtol)
        !issuccess(fit) && return _unverified(VI, :unresolved, t, σimp, ip, a, Γ1)
        # Step limited by the trust region; if the full step is negligible, the
        # iterations stagnated without impact
        Δx = copy(fit.x)
        nΔx = mahalanobis(Δx, C)
        nΔx < lsMtol && return _unverified(VI, :spurious, t, σimp, ip, a, Γ1)
        nΔx > R && (Δx .*= R / nΔx)
        # Save the current expansion point, step and predicted target plane point
        q00prev .= q00
        xfitprev .= xfit
        Δxprev, nprev = Δx, min(nΔx, R)
        Xprev, Yprev = deepcopy(X), deepcopy(Y)
        Pprev, Ppred = P, [X(Δx), Y(Δx)]
        # Update initial condition
        TS.evaluate!(q0, Δx, q00)
        xfit .+= ds .* Δx
    end
    return _unverified(VI, :unresolved, t, σimp, ip, a, Γ1)
end

# Merge the on-LOV virtual impactors whose domains overlap, sorted by domain; `RTs[i]`
# and `Ss[i]` are the return and segment where `VIs[i]` was found. Off-LOV virtual
# impactors are near misses of the LOV, so they are kept as they are
function mergevirtualimpactors(
        VIs::Vector{VirtualImpactor{T}}, RTs::ShowerT1{T},
        Ss::Vector{Segment{T}}
    ) where {T <: Real}
    newVIs, newRTs, newSs = similar(VIs, 0), similar(RTs, 0), similar(Ss, 0)
    for (VI, RT, S) in zip(VIs, RTs, Ss)
        isoutlov(VI) && continue
        # The intersection of both domains is empty
        if isempty(newVIs) || !overlap(newVIs[end].domain, VI.domain)
            push!(newVIs, VI)
            push!(newRTs, RT)
            push!(newSs, S)
            continue
        end
        VIa, RTa, Sa = newVIs[end], newRTs[end], newSs[end]
        domain = (min(lbound(VIa), lbound(VI)), max(ubound(VIa), ubound(VI)))
        σ = midpoint(domain)
        # Evaluate at the midpoint, in the earliest segment that covers it; otherwise,
        # at the point of the first segment closest to the midpoint (never in a hole)
        ina, inb = σ in Sa, σ in S
        if ina && inb
            flag = nominaltime(VIa) ≤ nominaltime(VI)
        else
            flag = !inb
        end
        RTn, Sn = flag ? (RTa, Sa) : (RT, S)
        σ = clamp(σ, lbound(Sn), ubound(Sn))
        newVIs[end] = VirtualImpactor(RTn, Sn, σ, zero(T), domain)
        newRTs[end], newSs[end] = RTn, Sn
    end
    for (VI, RT, S) in zip(VIs, RTs, Ss)
        isoutlov(VI) || continue
        push!(newVIs, VI)
        push!(newRTs, RT)
        push!(newSs, S)
    end
    perm = sortperm(newVIs, by = Base.Fix2(getfield, :domain))
    return newVIs[perm], newRTs[perm], newSs[perm]
end

# Roots of `f` over `domain`, a subset of the domain of the segment `S`; the search is
# done in each piece between the edges of the blending windows of `S`, and roots
# shared by contiguous pieces are counted once. `find_zeros` may evaluate `f` outside
# `S`, where it throws; returning `NaN` instead avoids the cost of the exceptions
function _segmentroots(f::Function, S::Segment{T}, domain::NTuple{2, <:Real},
                       no_pts::Int) where {T <: Real}
    a, b = domain
    # Pieces
    bps = [a, b]
    for (c, h) in zip(S.cuts, S.hws), p in (c - h, c + h)
        a < p < b && push!(bps, p)
    end
    unique!(sort!(bps))
    # Roots in each piece
    g(σ) = σ in S ? f(σ) : T(NaN)
    _rs_ = T[]
    for (p, q) in zip(bps[1:end-1], bps[2:end])
        append!(_rs_, find_zeros(g, (p, q); no_pts))
    end
    # Roots shared by contiguous pieces
    rs = T[]
    for r in sort!(_rs_)
        (isempty(rs) || r - rs[end] > 8 * eps(T) * max(one(T), abs(r))) && push!(rs, r)
    end
    return rs
end

function virtualimpactors(RT::ReturnT1{T}, S::Segment{T}; σmax::Real = 5.0,
                          no_pts::Int = 20, dmax::Real = 200.0, ipmin::Real = 1E-6,
                          trange::NTuple{2, <:Real} = (MINDAYSTDB, MAXDAYSTDB)
                          ) where {T <: Real}
    # Allocate memory
    VIs = Vector{VirtualImpactor{T}}(undef, 0)
    # Search domain
    a, b = intersection(S.domain, (-σmax, σmax))
    b - a < (1 + no_pts) * eps(T) && return VIs
    # Local minima of the center distance outside the impact cross section: off-LOV
    # candidates if their edge distance is less than `dmax` and their impact
    # probability bound is at least `ipmin`; otherwise, negligible
    rs = _segmentroots(σ -> radialvelocity(RT, S, σ), S, (a, b), no_pts)
    for σ in rs
        d = edgedistance(RT, S, σ)
        (0 < d && 0 < concavity(RT, S, σ)) || continue
        VI = VirtualImpactor(RT, S, σ, zero(T), (σ, σ))
        trange[1] ≤ nominaltime(VI) ≤ trange[2] || continue
        P = offlovbound(RT, S, σ)
        status = (d < dmax && P ≥ ipmin) ? :candidate : :negligible
        push!(VIs, VirtualImpactor(VI, status, P))
    end
    # On-LOV virtual impactors between the critical points of the edge distance, which
    # is monotonic in between
    es = _segmentroots(σ -> edgederivatives(RT, S, σ)[2], S, (a, b), no_pts)
    for domain in zip(Iterators.flatten((a, es)), Iterators.flatten((es, b)))
        da, db = edgedistance(RT, S, domain[1]), edgedistance(RT, S, domain[2])
        # The edge distance is always positive in domain
        (da > 0 && db > 0) && continue
        # The edge distance changes sign in domain, so there is a root
        if da * db < 0
            σ = find_zero(σ -> edgedistance(RT, S, σ), domain, Bisection())
            domain = (da < 0 && db > 0) ? (domain[1], σ) : (σ, domain[2])
        end
        σ = midpoint(domain)
        VI = VirtualImpactor(RT, S, σ, zero(T), domain)
        if trange[1] ≤ nominaltime(VI) ≤ trange[2] && edgedistance(RT, S, σ) < dmax
            push!(VIs, VI)
        end
    end
    isempty(VIs) && return VIs
    # Sort by domain and merge
    sort!(VIs, by = Base.Fix2(getfield, :domain))
    N = length(VIs)
    return first(mergevirtualimpactors(VIs, fill(RT, N), fill(S, N)))
end

function virtualimpactors(RT::ReturnT1{T}; σmax::Real = 5.0, no_pts::Int = 20,
                          dmax::Real = 200.0, ipmin::Real = 1E-6,
                          trange::NTuple{2, <:Real} = (MINDAYSTDB, MAXDAYSTDB)
                          ) where {T <: Real}
    VIs = Vector{VirtualImpactor{T}}(undef, 0)
    # Segments are disjoint and sorted, so the result is sorted by domain
    for S in segments(RT)
        append!(VIs, virtualimpactors(RT, S; σmax, no_pts, dmax, ipmin, trange))
    end
    return VIs
end

function virtualimpactors(RTs::ShowerT1{T}; σmax::Real = 5.0, no_pts::Int = 20,
                          dmax::Real = 200.0, ipmin::Real = 1E-6,
                          trange::NTuple{2, <:Real} = (MINDAYSTDB, MAXDAYSTDB)
                          ) where {T <: Real}
    # Search for virtual impactors in each segment of each return
    VIs = Vector{VirtualImpactor{T}}(undef, 0)
    _RTs_ = similar(RTs, 0)
    Ss = Vector{Segment{T}}(undef, 0)
    for RT in RTs, S in segments(RT)
        _VIs_ = virtualimpactors(RT, S; σmax, no_pts, dmax, ipmin, trange)
        N = length(_VIs_)
        append!(VIs, _VIs_)
        append!(_RTs_, fill(RT, N))
        append!(Ss, fill(S, N))
    end
    isempty(VIs) && return VIs
    # Sort by domain and merge
    perm = sortperm(VIs, by = Base.Fix2(getfield, :domain))
    newVIs, _, _ = mergevirtualimpactors(VIs[perm], _RTs_[perm], Ss[perm])
    # Sort by time of impact
    sort!(newVIs, by = nominaltime)

    return newVIs
end

"""
    virtualimpactors(IM, lov, RTs, params; kwargs...)

Return the virtual impactors, under the impact monitoring problem `IM` with line of
variations `lov`, found in a vector of returns `RTs`. For a list of parameters, see
the `Propagation` section of [`Parameters`](@ref).

The candidates are the segments of the line of variations inside the impact cross
section (on-LOV) and the local minima of the center distance outside it (off-LOV)
whose edge distance is less than `dmax` and whose impact probability bound, see
[`offlovbound`](@ref), is at least `ipmin`; the other local minima are `:negligible`.
Then, each candidate is verified with [`verifyvirtualimpactor`](@ref).

# Keyword arguments

- `no_pts::Int`: number of points used to find the critical points of the center
    and edge distances in each piece of each segment (default: `20`).
- `dmax::Real`: maximum edge distance of an off-LOV candidate [planet radii]
    (default: `200.0`).
- `ipmin::Real`: minimum impact probability bound of an off-LOV candidate
    (default: `1E-6`).
- `keepall::Bool`: whether to return all the virtual impactors, whatever their
    status, or only the verified ones (default: `false`).
- `Δt`, `maxreversals`, `ε`, `α`: see [`verifyvirtualimpactor`](@ref).
- `buffer::Union{Nothing, VirtualImpactorsBuffer{T}}`: pre-allocated
    memory (default: `nothing`).
"""
function virtualimpactors(
        IM::AbstractIMProblem{D, T}, lov::LineOfVariations{D, T},
        RTs::ShowerT1{T}, params::Parameters;
        no_pts::Int = 20, dmax::Real = 200.0, ipmin::Real = 1E-6, keepall::Bool = false,
        Δt::Real = 45.0, maxreversals::Int = 5, ε::Real = 0.01, α::Real = 100,
        buffer::Union{Nothing, VirtualImpactorsBuffer{T}} = nothing
    ) where {D, T <: Real}
    # Virtual impactors buffer
    if isnothing(buffer)
        buffer = VirtualImpactorsBuffer(IM, params)
    end
    # Find all the virtual impactors in RTs, within the time range covered
    # by both the solar system and the target ephemerides
    σmax = ubound(lov)
    trange = intersection((MINDAYSTDB, MAXDAYSTDB), minmaxdays(IM.target))
    VIs = virtualimpactors(RTs; σmax, no_pts, dmax, ipmin, trange)
    # Verify the candidates
    newVIs = Vector{VirtualImpactor{T}}(undef, length(VIs))
    for (i, VI) in enumerate(VIs)
        newVIs[i] = VI.status == :candidate ? verifyvirtualimpactor(IM, lov, VI, params;
            ipmin, σmax, Δt, maxreversals, ε, α, buffer) : VI
    end
    keepall || filter!(isverified, newVIs)
    # Sort by time of impact
    sort!(newVIs, by = nominaltime)

    return newVIs
end
