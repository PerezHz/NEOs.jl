# Twice the specific geocentric energy [au^2/day^2].
earthc3(x) = dot3D(x[4:6], x[4:6]) - 2μ_E / euclid3D(x)

"""
    geocentricscore(sol, [params])

Percentage (0 to 100) of the sample mass with negative geocentric two-body
energy at the solution epoch. This is neither a satellite identification
nor a test of long-term capture.
"""
function geocentricscore(sol::AbstractShortArcSolution, params::Parameters = Parameters())
    w = sampleweights(sol)
    isnothing(w) && throw(ArgumentError("Expected a weighted short-arc solution"))
    earth = SVector{6}(params.eph_ea(epoch(sol) - JD_J2000))
    bound = sum((earthc3(o.state - earth) < 0 ? m : zero(m)) for (o, m) in zip(orbits(sol), w))
    return 100 * clamp(bound / sum(w), 0, 1)
end

struct AtmosphericEntry{T}
    latitude::T
    longitude::T
    speed::T
    azimuth::T
    zenith::T
end

struct EarthEncounter{T}
    time::DateTime
    distance::T
    vinf::Union{Nothing,T}
    entry::Union{Nothing,AtmosphericEntry{T}}
    plane::Union{Nothing,BPlane{T}}
end

"""
    ImpactAssessment

Results of [`impactassessment`](@ref), in input order. `ids` are the original
sample identifiers, `masses` their normalized weights. A missing encounter
means that propagation was unresolved, not a miss. `probability` sums only
the impacting weights; `missing_mass` is not redistributed.

Each encounter gives UTC `time`, geocentric `distance` [km], osculating
`vinf` [km/s] and Öpik `plane` when defined. For entries these are evaluated
at the first crossing, not at an extrapolated underground perigee. Otherwise
they refer to the minimum distance over the requested interval. `entry` is
`nothing` for a flyby; otherwise it gives WGS84 latitude and east longitude,
Earth-fixed speed [km/s], heading clockwise from north and angle from the
downward vertical (`azimuth` and `zenith`, all angles in degrees).
"""
struct ImpactAssessment{T,D}
    ids::Vector{Int}
    masses::Vector{T}
    encounters::Vector{Union{Missing,EarthEncounter{T}}}
    altitude::T
    probability::T
    missing_mass::T
    geocentric_score::T
    info::D
end

impact_probability(a::ImpactAssessment) = a.probability

"""
    unresolvedprobability(a::ImpactAssessment)

Return the total weight of trajectories whose encounters could not be
resolved. This mass is not redistributed among the resolved trajectories.
"""
unresolvedprobability(a::ImpactAssessment) = a.missing_mass

diagnostics(a::ImpactAssessment) = a.info

# Normalize within each class before squaring. Even when a tiny class has
# nonzero mass, the squares of all its original weights may underflow.
function encountersupport(a, idxs, samples, earth, mcmc)
    w = view(a.masses, idxs)
    mass = sum(w)
    effective = if !mcmc
        iszero(mass) ? zero(mass) : inv(sum(x -> abs2(x / mass), w))
    end
    best = distance = nothing
    if !isnothing(samples) && !iszero(mass)
        best = minimum(i -> samples[i].chi2, idxs)
        distances = [au * euclid3D(samples[i].state - earth) for i in idxs]
        distance = weightedmedian(distances, w)
    end
    return (; count = length(idxs), mass, effective, minimum_chi2 = best, median_range = distance)
end

"""
    impactdiagnostics(a::ImpactAssessment)
    impactdiagnostics(a::ImpactAssessment, sol::ShortArcSolution, [params])

Summarize the support for atmospheric entries (`impact`) and resolved
non-entries (`nonimpact`). Each gives the number of positive-weight samples,
their mass and the effective sample size after normalizing within that class
(zero for an empty class). `bounds` gives the impact mass with and without
the unresolved mass, in increasing order. These are not confidence limits.

Pass the original short-arc solution and propagation parameters to also
report each class's minimum sampled chi-square and median geocentric range
[km] at the solution epoch. `nominal_status` gives the selection outcome
and `fit` summarizes a retained least-squares orbit, if available. No
trajectory is propagated or fitted again.

For MCMC, `effective` is the sampler's minimum bulk ESS; conditional ESS
is `nothing` since the draws are correlated. `mcse` estimates the sampling
error of the impact fraction, not model error. It is unavailable for grids,
unresolved mass or a sample containing just one outcome.
"""
function impactdiagnostics(a::ImpactAssessment, sol::Union{Nothing,ShortArcSolution} = nothing,
                           params = isnothing(sol) ? nothing : Parameters())
    samples = earth = nominal_status = fit = nothing
    if !isnothing(sol)
        samples = orbits(sol)
        isequal(diagnostics(sol), diagnostics(a)) && sampleweights(sol) == a.masses &&
            all(i -> samples[i].id == a.ids[i], eachindex(a.ids)) ||
            throw(ArgumentError("Expected the short-arc solution used for impact assessment"))
        earth = SVector{6}(params.eph_ea(epoch(sol) - JD_J2000))
        nominal_status = isnothing(sol.nominal) ? :not_requested : sol.nominal.status
        orbit = nominalorbit(sol)
        if orbit isa LeastSquaresOrbit
            res = orbit.ores
            fit = (; chi2 = chi2(res), dof = 2length(res) - 6, max_sigma = maximum(chi, res))
        end
    end
    info = diagnostics(a)
    mcmc = get(info, :measure, nothing) == :mcmc
    hits, misses = Int[], Int[]
    for (i, e) in pairs(a.encounters)
        (ismissing(e) || iszero(a.masses[i])) && continue
        push!(isnothing(e.entry) ? misses : hits, i)
    end
    impact = encountersupport(a, hits, samples, earth, mcmc)
    nonimpact = encountersupport(a, misses, samples, earth, mcmc)
    effective = mcmc ? get(info, :effective, nothing) : inv(sum(abs2, a.masses))
    p, u = impact_probability(a), unresolvedprobability(a)
    bounds = (min(p, one(p)), min(p + u, one(p)))
    method = get(info, :method, nothing)
    mcse = nothing
    if !isempty(hits) && !isempty(misses) && iszero(u)
        if mcmc && method isa Union{MCMCRanging, AttributableMCMC}
            # chainsolution stores each chain's draws consecutively.
            indicator = zeros(eltype(a.masses), length(a.ids))
            indicator[hits] .= 1
            se = MCMCDiagnosticTools.mcse(reshape(indicator, :, method.chains))
            isfinite(se) && (mcse = se)
        elseif method isa Union{ProfileRanging,StatisticalRanging} ||
               (method isa SystematicRanging && method.sampler != :raster)
            mcse = hypot(nonimpact.mass * norm(view(a.masses, hits)),
                         impact.mass * norm(view(a.masses, misses)))
        end
    end
    return (; effective, impact, nonimpact, unresolved = u, bounds, mcse, nominal_status, fit)
end

function show(io::IO, a::ImpactAssessment)
    n = count(x -> !ismissing(x) && !isnothing(x.entry), a.encounters)
    print(io, n, "/", length(a.ids), " entries at ", a.altitude, " km; ",
          "impact mass = ", impact_probability(a), ", unresolved = ", unresolvedprobability(a),
          ", geocentric score = ", a.geocentric_score)
end

# Transform both position and velocity, including the Earth's rotation.
function entrygeometry(x, t)
    jd = datetime2julian(days2dtutc(t))
    r = x[1:3] * (1000au)
    v = x[4:6] * (1000au / daysec)
    sv = OrbitStateVector(jd, r, v, zero(v))
    fixed = sv_eci_to_ecef(sv, Val(:GCRF), Val(:ITRF), jd, EOP_IAU2000A)
    φ, λ, h = SatelliteToolboxTransformations.ecef_to_geodetic(fixed.r)
    up = SVector(cos(φ)*cos(λ), cos(φ)*sin(λ), sin(φ))
    east = SVector(-sin(λ), cos(λ), zero(λ))
    north = cross(up, east)
    speed = norm(fixed.v)
    vertical = dot(up, fixed.v)
    azimuth = mod(atand(dot(east, fixed.v), dot(north, fixed.v)), 360)
    zenith = acosd(clamp(-vertical / speed, -1, 1))
    entry = AtmosphericEntry(rad2deg(φ), rad2deg(λ), speed / 1000, azimuth, zenith)
    return (; entry, height = h / 1000, vertical)
end

function earthencounter(x, t, params, entry = nothing)
    c3 = earthc3(x)
    speed = c3 > 0 ? sqrt(c3) * au / daysec : nothing
    plane = nothing
    # The incoming asymptote is ill-conditioned when e^2 - 1 rounds to zero.
    h = cross(x[1:3], x[4:6])
    if c3 * dot(h, h) > eps(one(c3)) * μ_E^2
        b = bopik(x, params.eph_ea(t) - params.eph_su(t))
        all(isfinite, targetplane(b)) && (plane = b)
    end
    return EarthEncounter(days2dtutc(t), euclid3D(x) * au, speed, entry, plane)
end

# A grazing pass can enter and leave during one integration step. The
# geodetic height minimum need not coincide with the geocentric minimum.
function entrytime(state, t, step, altitude)
    geometry = u -> entrygeometry(state(u), t + u)
    height = u -> geometry(u).height - altitude
    if height(step) > 0
        vertical = u -> geometry(u).vertical
        vertical(0) < 0 < vertical(step) || return nothing
        step = find_zero(vertical, (zero(step), step), Bisection())
        height(step) > 0 && return nothing
    end
    return find_zero(height, (zero(step), step), Bisection())
end

function earthpassage!(buffer, dynamics, q, jd, days, altitude, params)
    @unpack cache, dparams = buffer
    dparams.jd0 = jd
    start = jd - JD_J2000
    elapsed = zero(days)
    update_cache!(cache, elapsed, q)
    x = SVector{6}(q) - SVector{6}(params.eph_ea(start))
    limit = 6378.137 + altitude  # WGS84 equatorial radius [km] plus height
    if euclid3D(x)*au <= limit
        initial = entrygeometry(x, start)
        initial.height < altitude && return missing
        if initial.height == altitude && initial.vertical < 0
            return earthencounter(x, start, params, initial.entry)
        end
    end
    closest, when = x, start
    for _ in 1:params.maxsteps
        step = min(taylorstep!(cache, dynamics, params.abstol, dparams), days - elapsed)
        elapsed + step > elapsed || return missing
        t = start + elapsed
        state = u -> SVector(ntuple(i -> cache.x[i](u), 6)) - SVector{6}(params.eph_ea(t + u))
        TS.evaluate!(cache.x, step, q)
        y = SVector{6}(q) - SVector{6}(params.eph_ea(t + step))
        all(isfinite, y) || return missing
        radial = z -> dot3D(z[1:3], z[4:6])
        near, dt = euclid3D(x) < euclid3D(y) ? (x, zero(step)) : (y, step)
        if radial(x) < 0 < radial(y)
            dt = find_zero(radial ∘ state, (zero(step), step), Bisection())
            near = state(dt)
        end
        if euclid3D(near)*au <= limit
            u = entrytime(state, t, step, altitude)
            if !isnothing(u)
                z = state(u)
                return earthencounter(z, t + u, params, entrygeometry(z, t + u).entry)
            end
        end
        if euclid3D(near) < euclid3D(closest)
            closest, when = near, t + dt
        end
        elapsed += step
        elapsed >= days && return earthencounter(closest, when, params)
        x = SVector{6}(q) - SVector{6}(params.eph_ea(start + elapsed))
        update_cache!(cache, elapsed, q)
    end
    return missing
end

"""
    impactassessment(sol, [params]; days = 7, altitude = 100)

Propagate a weighted [`ShortArcSolution`](@ref) forward for `days` from its
epoch, stopping each trajectory at the first incoming crossing of `altitude`
[km above WGS84]. Use the solution dynamics and the same propagation
parameters as for [`shortarcod`](@ref). Return an [`ImpactAssessment`](@ref).

With `Parameters(threads = true)` and multiple Julia threads, propagate
independent samples in parallel instead of threading the force calculations
within each orbit. Results and probability sums retain the original order.

The impact fraction is conditional on the sampled distribution and search
domain. Zero sampled impacts do not rule out an impact. A trajectory already
below the entry height at the epoch is unresolved.
"""
function impactassessment(sol::ShortArcSolution, params::Parameters{T} = Parameters();
                          days::Real = 7, altitude::Real = 100) where {T}
    weights = sampleweights(sol)
    isnothing(weights) && throw(ArgumentError("Expected a weighted short-arc solution"))
    isfinite(days) && days > 0 || throw(ArgumentError("Expected positive finite days"))
    isfinite(altitude) && altitude >= 0 || throw(ArgumentError("Invalid entry altitude"))
    jd = epoch(sol)
    t0 = jd - JD_J2000
    MINDAYSTDB <= t0 < t0 + days <= MAXDAYSTDB ||
        throw(ArgumentError("Outside the ephemeris time span"))
    samples = orbits(sol)
    results = Vector{Union{Missing,EarthEncounter{T}}}(missing, length(samples))
    nt = params.threads ? min(Threads.threadpoolsize(), length(samples)) : 1
    p = nt > 1 ? Parameters(params; threads = false) : params
    foreachchunk = nt > 1 ? tforeach : foreach
    # Interleave samples to balance early entries across independent buffers.
    foreachchunk(1:nt) do j
        q = collect(samples[j].state)
        buffer = PropagationBuffer(sol.dynamics, q, jd, (t0, t0 + T(days)), p)
        for i in j:nt:length(samples)
            copyto!(q, samples[i].state)
            results[i] = earthpassage!(buffer, sol.dynamics, q, jd, T(days), T(altitude), p)
        end
    end
    unresolved = sum(weights[ismissing.(results)])
    hits = map(x -> !ismissing(x) && !isnothing(x.entry), results)
    return ImpactAssessment([o.id for o in samples], copy(weights), results, T(altitude),
        sum(weights[hits]), unresolved, geocentricscore(sol, params), diagnostics(sol))
end
