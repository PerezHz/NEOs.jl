"""
    predictsky(sol, observer, times, params; conditional_draws = 0, rng = default_rng())

Propagate each member to the UTC receiving epochs `times` at a ground station.
The rows of `data` follow the original sample order and the columns follow
`times`. Positions are in degrees, east and north rates in arcsec/minute and
distances in au. The backward propagation margin is extended if the light
time at prediction exceeds the available coverage. Missing predictions do
not redistribute probability mass.

For a weighted MOV, pass a positive even number of `conditional_draws` to
sample the fitted angles and angular rates at fixed range and range rate.
Use pairs of opposite Gaussian perturbations with the conditional covariance.
Each positive-mass node contributes that many consecutive rows, sharing
its mass equally and repeating its ID. Each row follows the same orbit at
every epoch. Pass a seeded `rng` for reproducible predictions. This does not
change the grid or the nominal orbit. Use the unsampled predictions for
[`selectnominal`](@ref).
"""
function predictsky(sol::ShortArcSolution, observer::ObservatoryMPC,
                    times::AbstractVector{DateTime}, params::Parameters{T};
                    conditional_draws::Int = 0, rng = default_rng()) where {T}
    isempty(times) && throw(ArgumentError("Expected at least one UTC epoch"))
    istwoliner(observer) && throw(ArgumentError("Expected a fixed station"))
    conditional_draws >= 0 && iseven(conditional_draws) ||
        throw(ArgumentError("Expected a nonnegative even number of conditional draws"))
    samples, masses = orbits(sol), sampleweights(sol)
    t0, tf = extrema(dtutc2jdtdb, times)
    lo, hi = min(t0, epoch(sol)), max(tf, epoch(sol))
    ids = [x.id for x in samples]
    if conditional_draws > 0
        diagnostics(sol).measure == :mov_surface && !isnothing(masses) ||
            throw(ArgumentError("Conditional draws require a weighted MOV solution"))
        idxs = findall(>(0), masses)
        ids = repeat(ids[idxs]; inner = conditional_draws)
        masses = repeat(masses[idxs] ./ conditional_draws; inner = conditional_draws)
        A = sol.payload.region
        ref = dtutc2jdtdb(date(A))
        lo = min(lo, ref - last(rangedomain(A)) / c_au_per_day)
        hi = max(hi, ref)
    end
    fields = (:ra, :dec, :east, :north, :topocentric, :heliocentric)
    Point = NamedTuple{fields, NTuple{6,T}}
    data = Matrix{Union{Missing,Point}}(missing, length(ids), length(times))
    buffers = [OpticalBuffer(Taylor1([zero(T),one(T)], 1), observer, t) for t in times]
    # Include emission times for the full range searched during the fit.
    available = max(zero(T), lo - JD_J2000 - MINDAYSTDB)
    offset = max(params.bwdoffset, get(diagnostics(sol), :bwdoffset, params.bwdoffset))
    offset = min(offset, available)
    tlim = (lo - JD_J2000 - offset, hi - JD_J2000 + params.fwdoffset)
    work = isempty(samples) ? nothing :
        PropagationBuffer(sol.dynamics, collect(first(samples).state), epoch(sol), tlim, params)
    function predict!(i, q, jd, offset, work)
        left = min(t0 - jd, zero(T)) - offset
        right = max(tf - jd, zero(T)) + params.fwdoffset
        bwd = _propagate(sol.dynamics, q, jd, left / yr, work, params)
        fwd = _propagate(sol.dynamics, q, jd, right / yr, work, params)
        earliest = Inf
        for (j, t) in enumerate(times)
            day = dtutc2days(t)
            soln = day <= jd - JD_J2000 ? bwd : fwd
            issuccessfulprop(soln, day; tol = params.coeffstol) || continue
            # The distance at prediction may exceed the range searched at
            # fit time. Check the earliest usable reception, allowing for
            # motion during the light-time iterations.
            if day < earliest
                receiver = params.eph_ea(day)[1:3] + buffers[j].observer[1:3] / au
                delay = norm(soln(day)[1:3] - receiver) / c_au_per_day
                if day - 1.01delay < jd - JD_J2000 + left && offset < available
                    # Grow the shared buffer only for insufficient requested
                    # coverage, not when the integration stopped early.
                    offset = min(2max(offset, delay), available)
                    limits = (lo - JD_J2000 - offset, tlim[2])
                    work = PropagationBuffer(sol.dynamics, q, jd, limits, params)
                    left = min(t0 - jd, zero(T)) - offset
                    bwd = _propagate(sol.dynamics, q, jd, left / yr, work, params)
                end
                # Only the initial light time must fit, not its safety margin.
                day - delay < lasttime(bwd) && continue
                earliest = day
            end
            buffer = buffers[j]
            try
                pred = optical_astrometry(observer, t, buffer; xva = (bwd, fwd),
                    niter = params.opticaliter, deflection = params.deflection,
                    xvs = params.eph_su, xve = params.eph_ea)
                east, north = projectedrates(pred)
                leg = buffer.lighttime
                vals = (mod(pred[1]/3600, 360), pred[2]/3600, east*60, north*60,
                        leg.ρ[0]/au, leg.p[0]/au)
                all(isfinite, vals) && (data[i,j] = Point(vals))
            catch err
                # A subsequent light-time iteration can cross the boundary.
                if err isa AssertionError && err.msg == "Evaluation time outside range of interpolation" &&
                   buffer.lighttime.t_b[0] / daysec < lasttime(bwd)
                    continue
                end
                err isa Union{DomainError, BoundsError, ArgumentError} || rethrow()
            end
        end
        return offset, work
    end
    if iszero(conditional_draws)
        for (i, sample) in enumerate(samples)
            offset, work = predict!(i, collect(sample.state), epoch(sol), offset, work)
        end
    else
        noise = Matrix{T}(undef, 4, conditional_draws ÷ 2)
        for (k, idx) in enumerate(idxs)
            node = sol.payload.nodes[idx]
            F = cholesky(Symmetric(node.covariance); check = false)
            randn!(rng, noise)
            issuccess(F) || continue
            # The attributable refers to emission, not the common solution epoch.
            z = collect(node.z)
            jd = ref - z[5] / c_au_per_day
            for (j, u) in enumerate(eachcol(noise))
                dz = F.L * SVector{4,T}(u)
                for s in 1:2
                    for a in 1:4
                        z[a] = node.z[a] + (s == 1 ? dz[a] : -dz[a])
                    end
                    all(isfinite, z) && abs(z[2]) < π/2 || continue
                    row = (k-1)*conditional_draws + 2*(j-1) + s
                    offset, work = predict!(row, attr2bary(A, z), jd, offset, work)
                end
            end
        end
    end
    lost = isnothing(masses) ? nothing :
        [sum(masses[ismissing.(column)]) for column in eachcol(data)]
    return (; solution = sol, observer, times = collect(times), params, data, masses,
             ids, missing_mass = lost)
end
