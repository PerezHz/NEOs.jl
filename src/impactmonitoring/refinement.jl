# Time window [days since J2000 TDB] of the close approaches `CAs`, extended by `Δt`
_timewindow(CAs::AbstractVector{<:CloseApproach}, Δt::Real) =
    (minimum(nominaltime, CAs) - Δt, maximum(nominaltime, CAs) + Δt)

# Largest number of years `n` such that `t0 + n * yr ≤ tf`
function _nyears(t0::T, tf::T) where {T <: Real}
    n = (tf - t0) / yr
    while t0 + n * yr > tf
        n = prevfloat(n)
    end
    return n
end

# Close approaches at the boundaries of the hole `H` of `x`, each with the direction
# (±1) of the hole as seen from it
function _holesides(x::Return{T, U}, H::Hole{T}) where {T <: Real, U <: Number}
    Ss = segments(x)
    sides = Tuple{CloseApproach{T, U}, Int}[]
    i = findfirst(S -> ubound(S) == lbound(H), Ss)
    isnothing(i) || push!(sides, (x.CAs[last(Ss[i].idxs)], 1))
    j = findfirst(S -> lbound(S) == ubound(H), Ss)
    isnothing(j) || push!(sides, (x.CAs[first(Ss[j].idxs)], -1))
    return sides
end

# Time of close approach at `σ` within the hole `H` of `x`, linearly interpolated
# between the times of its neighbors `sides` at the boundaries of the hole, where
# they converge
function _holetime(x::Return, H::Hole, sides, σ::Real)
    isempty(sides) && return nominaltime(x)
    σs = map(s -> last(s) > 0 ? lbound(H) : ubound(H), sides)
    ts = map((s, σb) -> timeofca(first(s), σb), sides, σs)
    isone(length(sides)) && return ts[1]
    return ts[1] + (ts[2] - ts[1]) * (σ - σs[1]) / (σs[2] - σs[1])
end

# Insert the close approach `y` into `CAs`, keeping them sorted by LOV index
function _insert!(CAs::Vector{<:CloseApproach}, y::CloseApproach)
    insert!(CAs, searchsortedfirst(CAs, y, by = sigma), y)
    return CAs
end

"""
    refinereturns(IM, lov, RTs, params; kwargs...)

Refine the returns `RTs`, under the impact monitoring problem `IM` with line of
variations `lov`, by propagating probes (new virtual asteroids) into the holes that
could hide a virtual impactor, see [`iscandidate`](@ref). Each probe is centered at
the predicted minimum edge distance of its hole; if it has a close approach within the
time window of the return, the close approach is added to the return. The close
approaches of a probe at other times are also added to the earlier returns with a
hole at the probe's LOV index. For a list of parameters, see the `Propagation`
section of [`Parameters`](@ref).

The holes of the refined returns have one of the following status:
- `:negligible`: not a candidate.
- `:linked`: closed by probes.
- `:broken`: a probe has no close approach within the time window, or disagrees
    with a converging neighbor.
- `:unresolved`: the maximum number of probes was reached, or the hole lies
    beyond the search horizon `tmax`.

# Keyword arguments

- `ipmin::Real`: minimum impact probability bound of a candidate hole
    (default: `1E-6`).
- `dprobe::Real`: maximum predicted edge distance of a candidate hole [planet radii]
    (default: `100.0`).
- `maxprobes::Int`: maximum number of probes per hole (default: `3`).
- `maxprobes_total::Int`: maximum total number of probes (default: `typemax(Int)`).
- `Δt::Real`: time window [days] (default: `45.0`).
- `R_TP::Real`: target plane radius [au] (default: `0.2`).
- `tmax::Union{Nothing, Real}`: search horizon [days since J2000 TDB]; the time
    windows are capped at it (default: the final time of `buffer` if given,
    otherwise the end of the latest time window).
- `buffer::Union{Nothing, CloseApproachesBuffer}`: pre-allocated memory
    (default: `nothing`).
"""
function refinereturns(
        IM::AbstractIMProblem{D, T}, lov::LineOfVariations{D, T},
        RTs::Shower{T, Taylor1S{N, T}}, params::Parameters{T};
        ipmin::Real = 1E-6, dprobe::Real = 100.0, maxprobes::Int = 3,
        maxprobes_total::Int = typemax(Int), Δt::Real = 45.0, R_TP::Real = 0.2,
        tmax::Union{Nothing, Real} = nothing,
        buffer::Union{Nothing, CloseApproachesBuffer{T, Taylor1S{N, T}}} = nothing
    ) where {D, T <: Real, N}
    U = Taylor1S{N, T}
    # Working copies of the close approaches of each return, time windows and
    # LOV indices of the probes added to each return
    CAss = [copy(closeapproaches(RT)) for RT in RTs]
    windows = [_timewindow(closeapproaches(RT), Δt) for RT in RTs]
    # Search horizon [days since J2000 TDB]
    tf = !isnothing(tmax) ? T(tmax) : isnothing(buffer) ? maximum(last, windows) :
        last(timespan(buffer))
    isnothing(buffer) || tf ≤ last(timespan(buffer)) ||
        throw(ArgumentError("`tmax` exceeds the final time of `buffer`"))
    capped = [w[2] > tf for w in windows]
    windows = [(w[1], min(w[2], tf)) for w in windows]
    probes = [Set{T}() for _ in RTs]
    outcomes = [Hole{T}[] for _ in RTs]
    done = falses(length(RTs))
    nprobes = 0
    # Returns are processed from the latest to the earliest, so that the
    # probes of a return also provide close approaches to earlier returns
    for k in sortperm(RTs, by = nominaltime, rev = true)
        ctol, ltol = RTs[k].ctol, RTs[k].ltol
        tp = targetplane(first(CAss[k]))
        regions = filter(H -> iscandidate(H, ipmin, dprobe),
                         holes(Return(CAss[k], ctol, ltol)))
        for H0 in regions
            # Candidate holes are only probed within the domain of the LOV
            region = intersection(H0.domain, lov.domain)
            region[1] < region[2] || continue
            n, status = 0, :linked
            while true
                R = Return(CAss[k], ctol, ltol)
                subholes = filter(H -> overlap(H.domain, region) &&
                    iscandidate(H, ipmin, dprobe), holes(R))
                isempty(subholes) && break
                H = subholes[argmin(map(H -> H.dmin, subholes))]
                sides = _holesides(R, H)
                # A probe that disagrees with a converging neighbor is a break
                if H.kind == :mismatch && any(s -> sigma(first(s)) in probes[k], sides)
                    status = :broken
                    break
                end
                if n ≥ maxprobes || nprobes ≥ maxprobes_total
                    status = :unresolved
                    break
                end
                # Probe centered at the predicted minimum edge distance, with a half-width
                # given by the convergence radius of the neighbors
                σp = clamp(H.σmin, intersection(H.domain, region)...)
                w = width(H)
                r = isempty(sides) ? w / 2 : minimum(s -> convergence_radius(first(s),
                    ctol) * domain_radius(first(s)), sides)
                h = min(clamp(r, w / 1000, w / 2), σp - lbound(lov), ubound(lov) - σp)
                if !(h > 0) || any(c -> sigma(c) == σp, CAss[k])
                    status = :unresolved
                    break
                end
                # Holes predicted beyond the search horizon are not probed
                tpred = _holetime(R, H, sides, σp)
                if tpred > tf
                    status = :unresolved
                    break
                end
                VA = VirtualAsteroid(lov, σp, (σp - h, σp + h), N - 1)
                if isnothing(buffer)
                    buffer = CloseApproachesBuffer(IM, initialcondition(VA),
                        (tf - epoch(lov)) / yr, params)
                end
                # The probe is propagated up to the end of the time window,
                # within the time span of the buffer
                nyears = _nyears(epoch(lov), min(windows[k][2], last(timespan(buffer))))
                CAs = closeapproaches(IM, VA, nyears, params; R_TP = T(R_TP), buffer)
                n += 1
                nprobes += 1
                # Close approach of the probe within the time window of the return,
                # closest to the time predicted by the neighbors; a probe without one
                # in a window capped at the horizon is not a break
                idxs = findall(c -> targetplane(c) == tp &&
                    windows[k][1] ≤ nominaltime(c) ≤ windows[k][2], CAs)
                if isempty(idxs)
                    status = capped[k] ? :unresolved : :broken
                    break
                end
                i = idxs[argmin(map(i -> abs(nominaltime(CAs[i]) - tpred), idxs))]
                _insert!(CAss[k], CAs[i])
                push!(probes[k], σp)
                # The other close approaches of the probe are added to the earlier
                # returns with a hole at σp
                for (j, c) in enumerate(CAs)
                    j == i && continue
                    for m in eachindex(RTs)
                        (done[m] || m == k) && continue
                        targetplane(c) == targetplane(first(CAss[m])) || continue
                        windows[m][1] ≤ nominaltime(c) ≤ windows[m][2] || continue
                        Rm = Return(CAss[m], RTs[m].ctol, RTs[m].ltol)
                        any(H -> lbound(H) < σp < ubound(H), holes(Rm)) || continue
                        any(y -> sigma(y) == σp, CAss[m]) && continue
                        _insert!(CAss[m], c)
                        push!(probes[m], σp)
                        break
                    end
                end
            end
            push!(outcomes[k], Hole(H0, status, n))
        end
        done[k] = true
    end
    # Refined returns: the current holes inherit the status of the outcome of the
    # region where they lie, and the regions closed by probes are kept as `:linked`
    newRTs = similar(RTs)
    for k in eachindex(RTs)
        R = Return(CAss[k], RTs[k].ctol, RTs[k].ltol)
        Hs = Vector{Hole{T}}(undef, 0)
        for H in holes(R)
            i = findfirst(O -> O.status in (:broken, :unresolved) &&
                overlap(O.domain, H.domain), outcomes[k])
            if !isnothing(i)
                status, n = outcomes[k][i].status, outcomes[k][i].nprobes
            elseif iscandidate(H, ipmin, dprobe) &&
                    overlap(H.domain, lov.domain)
                status, n = :unresolved, 0
            else
                status, n = :negligible, 0
            end
            push!(Hs, Hole(H, status, n))
        end
        append!(Hs, filter(O -> O.status == :linked, outcomes[k]))
        sort!(Hs, by = H -> H.domain)
        newRTs[k] = Return{T, U}(R.domain, R.CAs, R.ctol, R.ltol, R.segments, Hs)
    end

    return newRTs
end
