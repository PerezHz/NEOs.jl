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
minimum of the distance, outside the planet, at LOV index `σ` of the return `RT`
(segment `S`). In the linear strip approximation, the bound is `π b² p / (√(2πe) Λ d)`,
where `b` is the impact cross section, `p` the LOV density, `Λ` the stretching and `d`
the distance to the planet; `1 / (√(2πe) d)` bounds the lateral density of the strip
over the impact cross section, whatever its semi-width.
"""
function offlovbound(x::ReturnT1{T}, S::Segment{T}, σ::Real) where {T <: Real}
    D = tpderivatives(x, S, σ)
    (ξ, dξ, _), (ζ, dζ, _), b = D.x, D.y, D.z[1]
    d = hypot(ξ, ζ) - b
    Λ = hypot(dξ, dζ)
    return π * b^2 * lovdensity(σ) / (sqrt(2π * ℯ) * Λ * d)
end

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

"""
    verifyvirtualimpactor(IM, lov, VI, params; kwargs...)

Check if a virtual impactor `VI` is spurious, with respect to the
impact monitoring problem `IM` with line of variations `lov`, by
looking for an explicit impact condition. If one is found, return
`VI` with status `:verified`, the target plane covariance matrix,
the impacting orbit and the updated impact probability; otherwise,
return `VI` with status `:spurious`.

If the orbit at the LOV index of `VI` does not impact, `VI` is
`:negligible` when its 2D linearized impact probability is below
`ipmin`, or when the increase of the target function at the LOV
index plus the squared off-LOV index exceeds `σmax^2`.

# Keyword arguments

- `ipmin::Real`: minimum impact probability (default: `1E-6`).
- `σmax::Real`: maximum confidence level (default: the maximum
    absolute LOV index of `lov`).
- `ε::Real`: numerical offset in Earth radii (default: `0.01`).
- `α::Real`: impact pseudo-observation scale factor (default: `100`).
- `Qmax::Real`: maximum allowed nrms (default: `100`).
- `Qtol::Real`: target function absolute tolerance (default: `0.001`).
- `buffer::Union{Nothing, VirtualImpactorsBuffer}`: pre-allocated
    memory (default: `nothing`).
"""
function verifyvirtualimpactor(
        IM::AbstractIMProblem{D, T}, lov::LineOfVariations{D, T},
        VI::VirtualImpactor{T}, params::Parameters; ipmin::Real = 1E-6,
        σmax::Real = max(-lbound(lov), ubound(lov)), ε::Real = 0.01,
        α::Real = 100, Qmax::Real = 100, Qtol::Real = 0.001,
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
    subres = view(res, 1:length(res)-1)
    # Reference epoch [Julian days TDB]
    jd0 = epoch(lov) + PE.J2000
    # Jet transport initial condition (full state vector)
    ds = 1E-8 * sigmas(orbit)
    q0 = initialcondition(IM, lov(σ) + ds .* TaylorSeries.variables(T, 2), params)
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
    Qs = Vector{T}(undef, jtlsiter)
    # Jet Transport Least Squares (with impact pseudo-observation)
    for i in 1:jtlsiter
        # Initial conditions
        TS.constant_term!.(q0, q00)
        # Propagation & residuals
        propres!(res, IM, q0, jd0, params; buffer = propres)
        isempty(res) && break
        # Covariance matrix at reference epoch
        Q = nms(subres)
        C = notout(subres) * TS.hessian(Q)
        Γ = inv(C)
        sqrt(cte(Q)) > Qmax && break
        # Virtual asteroid
        VA = VirtualAsteroid(epoch(lov), σ, domain, q0)
        # Number of years until impact
        nyears = (min(t + 2 + PE.J2000, datetime2julian(MAXDTTDB)) - jd0) / yr
        # Close approach
        CAs = closeapproaches(IM, VA, nyears, params; buffer = CAsbuffer)
        isempty(CAs) && break
        CA = CAs[end]
        # Target plane coordinates
        t, a, X, Y, Z = cte(CA.t), cte(CA.a), CA.x, CA.y, CA.z
        # Target plane covariance matrix at close approach
        Γ_tp = Symmetric(project([X, Y], x0, Γ))
        # Eigenpairs of the target plane covariance matrix
        E_tp = eigen(Γ_tp)
        any(<(0), E_tp.values) && break
        # Update the impact probability
        if i == 1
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
            if width(domain) > 0 && hypot(cte(X), cte(Y)) ≤ _Z_
                ip = w ≤ _Z_ / 10 ? impact_probability(lbound(VI), ubound(VI)) : ip2D
                return VirtualImpactor{T}(t, σ, σimp, ip, a, domain, Γ_tp, copy(xfit),
                                          :verified)
            end
            # Otherwise, the virtual impactor is negligible if its impact probability
            # is below `ipmin` or it lies outside the confidence region
            ip = ip2D
            σimp = max(zero(T), abs(_X_) - _Z_) / w
            Δχ2 = notoutobs(subres) * (cte(Q) - Q0)
            if iszero(ip) || ip < ipmin || Δχ2 + σimp^2 > σmax^2
                return VirtualImpactor{T}(t, σ, σimp, ip, a, domain, Γ_tp, T[],
                                          :negligible)
            end
            # Weight for the impact pseudo-observation
            σ_b = _Z_ / α
            # Point on the impact boundary of minimum distance from the LOV minimum
            εx = cte(X) * (cte(Z) - ε) / hypot(cte(X), cte(Y))
            εy = cte(Y) * (cte(Z) - ε) / hypot(cte(X), cte(Y))
        end
        # Check impact condition
        if hypot(cte(X), cte(Y)) ≤ _Z_
            # Multiply linearized probability by correction factor
            if abs(_X_) > _Z_
                σimp = (abs(_X_) - _Z_) / w
                χ2 = notoutobs(subres) * cte(Q)
                koff = exp(-0.5 * (χ2 - σ^2 - σimp^2))
                ip = koff * ip
            end
            return VirtualImpactor{T}(t, σ, σimp, ip, a, domain, Γ_tp, copy(xfit),
                                      :verified)
        end
        # Impact pseudo-observation
        w_b = 1 / σ_b^2
        res[end] = OpticalResidual{T, TaylorN{T}}(εx - X, εy - Y,
            SMatrix{2, 2, T, 4}(w_b, zero(T), zero(T), w_b), zero(T), zero(T), false)
        # Least squares fit
        update!(lsmethod, res, x0, lscache.idxs)
        fit = leastsquares!(lsmethod, lscache; Qtol = lsQtol, Mtol = lsMtol)
        !issuccess(fit) && break
        # Update orbit
        Qs[i] = nrms(res(x0))
        # Convergence condition
        (i > 1 && abs(Qs[i-1] - Qs[i]) < Qtol) && break
        # Update initial condition
        TS.evaluate!(q0, fit.x, q00)
        xfit .+= ds .* fit.x
    end
    @warn string(
        "The following virtual impactor was detected but could not be verified\n",
        "Date (UTC)          Sigma      IP\n",
        rpad(Dates.format(days2dtutc(VI.t), "yyyy-mm-dd HH:MM"), 20),
        rpad(@sprintf("%+.4f", σ), 11),
        @sprintf("%.2E", ip),
        width(domain) > 0 ? "" : " *"
    )
    return VirtualImpactor(VI, :spurious)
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

function virtualimpactors(RT::ReturnT1{T}, S::Segment{T}; σmax::Real = 5.0,
                          no_pts::Int = 20, dmax::Real = 200.0, ipmin::Real = 1E-6,
                          trange::NTuple{2, <:Real} = (MINDAYSTDB, MAXDAYSTDB)
                          ) where {T <: Real}
    # Allocate memory
    VIs = Vector{VirtualImpactor{T}}(undef, 0)
    # Search domain
    a, b = intersection(S.domain, (-σmax, σmax))
    b - a < (1 + no_pts) * eps(T) && return VIs
    # Pieces: the domain is split at the edges of the blending windows
    bps = [a, b]
    for (c, h) in zip(S.cuts, S.hws), p in (c - h, c + h)
        a < p < b && push!(bps, p)
    end
    unique!(sort!(bps))
    # Find the roots of the radial velocity in each piece
    _rs_ = T[]
    for (p, q) in zip(bps[1:end-1], bps[2:end])
        append!(_rs_, find_zeros(σ -> radialvelocity(RT, S, σ), (p, q); no_pts))
    end
    # Roots shared by contiguous pieces are counted once
    rs = T[]
    for r in sort!(_rs_)
        (isempty(rs) || r - rs[end] > 8 * eps(T) * max(one(T), abs(r))) && push!(rs, r)
    end
    # Local minima of the distance outside the planet: off-LOV candidates if they are
    # closer than `dmax` and their impact probability bound is at least `ipmin`;
    # otherwise, negligible
    for σ in rs
        d = distance(RT, S, σ)
        (0 < d && 0 < concavity(RT, S, σ)) || continue
        VI = VirtualImpactor(RT, S, σ, zero(T), (σ, σ))
        trange[1] ≤ nominaltime(VI) ≤ trange[2] || continue
        P = offlovbound(RT, S, σ)
        status = (d < dmax && P ≥ ipmin) ? :candidate : :negligible
        push!(VIs, VirtualImpactor(VI, status, P))
    end
    # Search for virtual impactors between the roots of the radial velocity
    # Since there are no critical points in domain, the radial distance is monotonic
    for domain in zip(Iterators.flatten((a, rs)), Iterators.flatten((rs, b)))
        da, db = distance(RT, S, domain[1]), distance(RT, S, domain[2])
        # The radial distance is always positive in domain
        (da > 0 && db > 0) && continue
        # The radial distance changes sign in domain, so there is a root
        if da * db < 0
            σ = find_zero(σ -> distance(RT, S, σ), domain, Bisection())
            domain = (da < 0 && db > 0) ? (domain[1], σ) : (σ, domain[2])
        end
        σ = midpoint(domain)
        VI = VirtualImpactor(RT, S, σ, zero(T), domain)
        if trange[1] ≤ nominaltime(VI) ≤ trange[2] && distance(RT, S, σ) < dmax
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

The candidates are the segments of the line of variations inside the planet and the
local minima of the distance outside the planet (off-LOV) closer than `dmax` whose
impact probability bound, see [`offlovbound`](@ref), is at least `ipmin`; the other
local minima are `:negligible`. Then, each candidate is verified with
[`verifyvirtualimpactor`](@ref).

# Keyword arguments

- `no_pts::Int`: number of points used to find the roots of `radialvelocity`
    in each piece of each segment (default: `20`).
- `dmax::Real`: maximum distance of an off-LOV candidate [planet radii]
    (default: `200.0`).
- `ipmin::Real`: minimum impact probability bound of an off-LOV candidate
    (default: `1E-6`).
- `keepall::Bool`: whether to return all the virtual impactors, whatever their
    status, or only the verified ones (default: `false`).
- `ε::Real`: numerical offset in Earth radii (default: `0.01`).
- `α::Real`: impact pseudo-observation scale factor (default: `100`).
- `Qmax::Real`: maximum allowed nrms (default: `100`).
- `Qtol::Real`: target function absolute tolerance (default: `0.001`).
- `buffer::Union{Nothing, VirtualImpactorsBuffer{T}}`: pre-allocated
    memory (default: `nothing`).
"""
function virtualimpactors(
        IM::AbstractIMProblem{D, T}, lov::LineOfVariations{D, T},
        RTs::ShowerT1{T}, params::Parameters;
        no_pts::Int = 20, dmax::Real = 200.0, ipmin::Real = 1E-6, keepall::Bool = false,
        ε::Real = 0.01, α::Real = 100, Qmax::Real = 100, Qtol::Real = 0.001,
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
            ipmin, σmax, ε, α, Qmax, Qtol, buffer) : VI
    end
    keepall || filter!(isverified, newVIs)
    # Sort by time of impact
    sort!(newVIs, by = nominaltime)

    return newVIs
end
