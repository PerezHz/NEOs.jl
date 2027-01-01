module NEOsRecipesBaseExt

using RecipesBase
import NEOs as N
using LinearAlgebra: dot, norm
using TaylorIntegration: TaylorSolution
using NEOs: OpticalResidual, AdmissibleRegion, AbstractOrbit, cte, ra, dec,
      arboundary, body2observer, boundarydomain, numberofcomponents

const axeslabels = (rangerate = ("Geocentric range (au)", "Range rate (au/day)"),
    qe = ("q (au)", "e"), qi = ("q (au)", "i (deg)"), qH = ("q (au)", "H (mag)"),
    ae = ("a (au)", "e"), ai = ("a (au)", "i (deg)"))

function orbitalpoints(states, t, params, projection, V)
    sun = N.SVector{6}(params.eph_su(t))
    earth = N.SVector{6}(params.eph_ea(t))
    R = N.SMatrix{6,6}(N.eq2ecl(N.ϵ0_deg))
    return map(states) do x
        if projection === :rangerate
            r, v = (x - earth)[1:3], (x - earth)[4:6]
            return norm(r), dot(r, v) / norm(r)
        end
        (; a, e, q, i) = N.sampleelements(R * (x - sun))
        if projection === :qH
            V isa Real && isfinite(V) || throw(ArgumentError("Pass the apparent V magnitude"))
            d = norm((x - sun)[1:3])
            Δ = norm((x - earth)[1:3])
            return q, N.absolutemagnitude(V, d, Δ, norm((earth - sun)[1:3]))
        end
        return (projection in (:qe, :qi) ? q : a, projection in (:qe, :ae) ? e : i)
    end
end

# Smooth a padded mass histogram with a separable binomial kernel. Rank cells
# by density, including ties together, on the uniform projection grid.
function massgrid(x, y, w, bins, levels = (0.68, 0.95))
    bins isa Int && bins >= 4 || throw(ArgumentError("Expected at least four bins"))
    # Allow at most 0.1% outside the grid, and at most a tenth of the
    # probability outside the outermost contour, across all four tails.
    total = sum(w)
    tail = total * min(0.001, (1 - maximum(levels))/10) / 4
    limits = map((x, y)) do values
        perm = sortperm(values)
        cumulative = cumsum(w[perm])
        lo = values[perm[searchsortedfirst(cumulative, tail)]]
        hi = values[perm[searchsortedfirst(cumulative, last(cumulative)-tail)]]
        lo < hi ? (lo, hi) : extrema(values)
    end
    any(lim -> first(lim) == last(lim), limits) && return nothing
    axes = map(limits) do (lo, hi)
        step = (hi-lo)/(bins-1)
        range(lo-4step; step, length=bins+8)
    end
    z = zeros(bins+8, bins+8)
    for (a, b, mass) in zip(x, y, w)
        limits[1][1] <= a <= limits[1][2] && limits[2][1] <= b <= limits[2][2] || continue
        i, j = map((a, b), axes) do v, axis
            1 + round(Int, (v-first(axis))/step(axis))
        end
        z[j,i] += mass
    end
    for dim in (1, 2), _ in 1:3
        z = (circshift(z, dim == 1 ? (1,0) : (0,1)) + 2z +
             circshift(z, dim == 1 ? (-1,0) : (0,-1))) / 4
    end
    sorted = sort(vec(z); rev=true)
    masses = [0.; cumsum(sorted) ./ total]
    return axes..., map(v -> iszero(v) ? 1.0 : masses[searchsortedfirst(sorted, v; rev=true)], z)
end

struct ProbabilityContours{G,P}
    grid::G
    probabilities::P
end

@recipe function f(c::ProbabilityContours; contourcolors = nothing, contourstyles = nothing)
    prefix = get(plotattributes, :label, "")
    for (i, p) in enumerate(c.probabilities)
        color = isnothing(contourcolors) ? (p >= 0.99 ? :purple : p >= 0.9 ? :darkorange : :navy) :
                contourcolors isa Symbol ? contourcolors : contourcolors[i]
        style = isnothing(contourstyles) ? (p >= 0.99 ? :dash : :solid) :
                contourstyles isa Symbol ? contourstyles : contourstyles[i]
        percent = round(100p; digits = 8)
        name = string(isinteger(percent) ? Int(percent) : percent, "%")
        linecolor := color
        linestyle := style
        @series begin
            seriestype := :contour
            levels := [p]
            label := ""
            return c.grid
        end
        # Plots omits contour series from legends. Use the same line attributes
        # for a key without adding points to the plotted domain.
        @series begin
            seriestype := :path
            label := isempty(prefix) ? name : string(prefix, " ", name)
            return [NaN], [NaN]
        end
    end
end

# Motion contours use a histogram of rates, not a position density on the sphere.
struct MotionEpoch{O,L}
    observer::O
    time::N.DateTime
    levels::L
    reference_pa::Float64
end

function referencepa(sky, i)
    ref = sky.data[argmax(sky.masses), i]
    ismissing(ref) && throw(ArgumentError("Incomplete sky prediction"))
    return mod(atand(ref.east, ref.north), 360)
end

# Propagate once per station, including coincident observations only once.
function plotpredictions(sol, od, params, obscode, time)
    info = N.diagnostics(sol)
    if isnothing(params)
        params = haskey(info, :method) ? N.Parameters(info.method) : N.Parameters()
    end
    if isnothing(od)
        obscode isa AbstractString && time isa N.DateTime ||
            throw(ArgumentError("Pass an MPC obscode and a UTC DateTime"))
        site = N.search_observatory_code(obscode)
        N.isunknown(site) && throw(ArgumentError("Unknown observatory: $obscode"))
        return [N.predictsky(sol, site, [time], params)], (), nothing
    end
    isnothing(obscode) && isnothing(time) ||
        throw(ArgumentError("Omit the OD problem to predict at a different site or time"))
    ids = haskey(info, :mask) ? info.mask : findall(!, N.outliers(od))
    isempty(ids) && throw(ArgumentError("No fitted observations"))
    obs = view(od.optical, ids)
    sites = N.observatory.(obs)
    dates = N.date.(obs)
    skies = map(unique(sites)) do site
        N.predictsky(sol, site, unique(dates[sites .== Ref(site)]), params)
    end
    xy = [(rad2deg(ra(o)), rad2deg(dec(o))) for o in obs]
    return skies, xy, N.covariances(od)[ids]
end

@recipe function f(sol::N.AbstractShortArcSolution, od::Union{N.OpticalODProblem,Nothing} = nothing;
                   projection = isnothing(od) ? :qe : :sky, params = nothing,
                   obscode = nothing, time = nothing, probabilities = nothing,
                   stars = false, maglimit = 21, window = nothing, rng = N.default_rng())
    if isnothing(od) && haskey(axeslabels, projection)
        params := isnothing(params) ? N.Parameters() : params
        probabilities := something(probabilities, ())
        return sol, projection
    else
        projection in (:sky, :vectors, :motion, :ratepa) ||
            throw(ArgumentError("Unknown sky projection"))
        position = projection in (:sky, :vectors)
        !position && stars !== false && throw(ArgumentError("Stars require a position plot"))
        isnothing(N.sampleweights(sol)) && throw(ArgumentError("Expected a weighted solution"))
        levels = something(probabilities, (0.68, 0.95))
        levels isa Real && (levels = (levels,))
        !isempty(levels) && all(p -> 0 < p < 1, levels) ||
            throw(ArgumentError("Invalid probabilities"))
        skies, xy, covs = plotpredictions(sol, od, params, obscode, time)
        # Keep each angular axis on the same branch across stations and epochs.
        pa = projection === :ratepa ? referencepa(first(skies), 1) : 0.0
        meridian = isempty(xy) ? nothing : first(first(xy))
        plots = [(s, position ? N.skycontours(s, i; levels, rng) :
                     MotionEpoch(s.observer, t, levels, pa)) for s in skies for (i, t) in pairs(s.times)]
        if stars !== false
            field, bounds = skyfield(plots, xy, meridian, window, stars, maglimit)
        end
        size --> (820, 540)
        legend --> :outertopright
        for (j, (s, c)) in enumerate(plots)
            @series begin
                sky := s
                projection := projection
                window := window
                reference_ra := meridian
                # Draw all measurements above the last cloud, with one legend.
                primary --> j == length(plots)
                if j == length(plots) && position
                    observed --> xy
                    observed_covariance --> covs
                    if stars !== false
                        stars := field
                        maglimit := maglimit
                        starwindow := bounds
                    end
                end
                return c
            end
        end
        nothing
    end
end

@recipe function f(sol::N.AbstractShortArcSolution, projection::Symbol; params = N.Parameters(),
                   V = nothing, probabilities = (), bins = 64, boundaries = true,
                   solutions = (), shownominal = true, showmodes = true)
    haskey(axeslabels, projection) || throw(ArgumentError("Unknown orbital projection"))
    t = N.epoch(sol) - N.JD_J2000
    w = N.sampleweights(sol)
    samples = N.orbits(sol)
    idx = isnothing(w) ? eachindex(samples) : findall(>(0), w)
    isempty(idx) && throw(ArgumentError("No orbital samples"))
    points = orbitalpoints((samples[j].state for j in idx), t, params, projection, V)
    x, y = first.(points), last.(points)
    all(isfinite, x) && all(isfinite, y) || throw(ArgumentError("Nonfinite orbital projection"))
    xlabel --> axeslabels[projection][1]
    ylabel --> axeslabels[projection][2]
    grid = nothing
    if !isempty(probabilities)
        isnothing(w) && throw(ArgumentError("Probability contours require sample weights"))
        all(p -> 0 < p < 1, probabilities) || throw(ArgumentError("Invalid probabilities"))
        grid = massgrid(x, y, w[idx], bins, probabilities)
    end
    @series begin
        seriestype := :scatter
        isnothing(grid) ? (label --> "") : (label := "")
        markercolor --> :steelblue
        markeralpha --> 0.45
        markerstrokewidth --> 0
        markersize --> isnothing(w) ? 2 : 3 .* sqrt.(w[idx] ./ maximum(w))
        return x, y
    end
    if !isnothing(grid)
        colorbar --> false
        @series begin
            return ProbabilityContours(grid, probabilities)
        end
    end
    if boundaries && projection in (:qe, :qi, :qH) && minimum(x) < 1.3 < maximum(x)
        @series begin
            seriestype := :vline
            linecolor := :gray
            linestyle := :dash
            label := ""
            return [1.3]
        end
    end
    if boundaries && projection in (:qe, :ae) && minimum(y) < 1 < maximum(y)
        @series begin
            seriestype := :hline
            linecolor := :gray
            linestyle := :dash
            label := ""
            return [1.]
        end
    end
    nominal = N.nominalorbit(sol)
    modes = showmodes && sol isa N.ShortArcSolution && !isnothing(sol.nominal) ?
            (m.orbit for m in sol.nominal.modes if m.orbit !== nominal) : ()
    for o in (solutions..., modes..., shownominal ? nominal : nothing)
        isnothing(o) && continue
        state = o isa N.ShortArcOrbit ? o.state :
                abs(N.epoch(o)-t) < 1e-9 ? o()[1:6] : N.cte.(o(t)[1:6])
        a, b = only(orbitalpoints((state,), t, params, projection, V))
        @series begin
            seriestype := :scatter
            markershape := o === nominal ? :star5 : :diamond
            markercolor := o === nominal ? :black : :white
            markeralpha := 1
            markerstrokecolor := :black
            markerstrokewidth := 1.5
            markersize := 6
            label := ""
            return [a], [b]
        end
    end
end

# Select representative rows for display only. With a cap, marker frequency
# rather than area represents probability mass.
function displayrows(w, limit)
    limit isa Int && limit > 0 || throw(ArgumentError("Expected a positive display limit"))
    idx = findall(>(0), w)
    length(idx) <= limit && return idx, sqrt.(w[idx] ./ maximum(w))
    cumulative = cumsum(w)
    rows = [searchsortedfirst(cumulative, (j-0.5)*last(cumulative)/limit) for j in 1:limit]
    return rows, ones(limit)
end

function rateangle(east, north, reference)
    rate = hypot(east, north)
    iszero(rate) && throw(ArgumentError("Undefined position angle at zero speed"))
    return rate, reference + mod(atand(east, north) - reference + 180, 360) - 180
end

function ellipsepoints(center, covariance, projection, project)
    a, b = center
    Γ = Matrix(covariance)
    size(Γ) == (2, 2) && N.isposdefcov(Γ) ||
        throw(ArgumentError("Expected a positive definite 2 by 2 covariance matrix"))
    θ = range(0, 2; length = 181)
    offsets = N.cholesky(N.Symmetric(Γ)).L * [cospi.(θ)'; sinpi.(θ)']
    if projection in (:sky, :vectors)
        abs(b) <= 90 || throw(ArgumentError("Invalid tangent-plane ellipse"))
        # Rotate each tangent-plane direction back to the equatorial frame.
        s, c = sincosd(b)
        xy = map(eachcol(offsets)) do offset
            east, north = N.arcsec2rad.(offset)
            r = c - north*s
            project(a + atand(east, r), atand(s + north*c, hypot(r, east)))
        end
    elseif projection === :ratepa
        # Unwrap around the plotted measurement, not the origin of PA.
        _, reference = project(a, b)
        xy = map(eachcol(offsets)) do offset
            east, north = a + offset[1], b + offset[2]
            iszero(east) && iszero(north) ? (NaN, NaN) : rateangle(east, north, reference)
        end
    else
        return a .+ offsets[1,:], b .+ offsets[2,:]
    end
    # Break the curve where RA or position angle wraps.
    x, y = first.(xy), last.(xy)
    angles = projection === :ratepa ? y : x
    for i in reverse(findall(>(180), abs.(diff(angles))))
        insert!(x, i+1, NaN)
        insert!(y, i+1, NaN)
    end
    return x, y
end

function skywindow(c, reference_ra, window)
    ref = first(c.kernels).center
    α = something(reference_ra, mod(atand(ref[2], ref[1]), 360))
    isnothing(window) || (α = (window[1]+window[2])/2)
    unwrap = a -> α + mod(a - α + 180, 360) - 180
    if isnothing(window)
        # Inside the outer contour at least one kernel contributes at least
        # the threshold density divided by the number of kernels.
        threshold = c.densities[ceil(Int, maximum(c.levels)*length(c.densities))] /
                    length(c.kernels)
        left, right, lo, hi = Inf, -Inf, Inf, -Inf
        for k in c.kernels
            k.height < threshold && continue
            a = unwrap(atand(k.center[2], k.center[1]))
            d = asind(clamp(k.center[3], -1, 1))
            chord = sqrt(log(k.height / threshold) / minimum(k.invwidth))
            pad = 2asind(min(1., chord/2))
            margin = abs(d)+pad >= 90 ? 180. : asind(sind(pad)/cosd(d))
            left, right = min(left, a-margin), max(right, a+margin)
            lo, hi = min(lo, d-pad), max(hi, d+pad)
        end
        lo, hi = max(-90., lo), min(90., hi)
    else
        left, right, lo, hi = window
        left < right && -90 <= lo < hi <= 90 || throw(ArgumentError("Invalid sky window"))
    end
    return unwrap, (left, right, lo, hi)
end

# Keep a fine contour grid for each epoch, but query and draw one star field.
function skyfield(plots, xy, meridian, window, stars, maglimit)
    _, firstepoch = first(plots)
    unwrap, (left, right, lo, hi) = skywindow(firstepoch, meridian, window)
    if isnothing(window)
        for (_, c) in Iterators.drop(plots, 1)
            _, (a, b, d, e) = skywindow(c, meridian, nothing)
            left, right = min(left, a), max(right, b)
            lo, hi = min(lo, d), max(hi, e)
        end
        for (a, d) in xy
            x = unwrap(a)
            left, right = min(left, x), max(right, x)
            lo, hi = min(lo, d), max(hi, d)
        end
    end
    if stars === true
        a, d = (left+right)/2, (lo+hi)/2
        center = N.skyunit(a, d)
        radius = maximum(rad2deg(N.skyangle(center, N.skyunit(x, y)))
                         for x in (left, right), y in (lo, hi))
        stars = N.gaiastars(a, d, max(radius, 1/60), firstepoch.time; maglimit)
    end
    return stars, (left, right, lo, hi)
end

@recipe function f(c::Union{N.SkyContours,MotionEpoch}; sky = nothing, observed = (), center = nothing,
                   observed_covariance = nothing, reference_ra = nothing, starwindow = nothing,
                   stars = (), maglimit = Inf, starlabels = false, matchradius = 1.,
                   covariance = nothing, resolution = 151, window = nothing,
                   projection = :sky, bins = 64, maxpoints = typemax(Int),
                   maxarrows = 8, minutes = 0.2, headsize = 0.05, modes = ())
    projection in (:sky, :vectors, :motion, :ratepa) ||
        throw(ArgumentError("Unknown sky projection"))
    motion = projection in (:motion, :ratepa)
    motion && !isempty(stars) && throw(ArgumentError("Stars require a position plot"))
    if !isnothing(sky)
        i = only(findall(==(c.time), sky.times))
        sky.observer == c.observer || throw(ArgumentError("Different sky observer"))
        points = view(sky.data, :, i)
        w = sky.masses
        isnothing(w) && throw(ArgumentError("Expected weighted sky predictions"))
        any(j -> w[j] > 0 && ismissing(points[j]), eachindex(w)) &&
            throw(ArgumentError("Incomplete sky prediction"))
        idx, sizes = displayrows(w, maxpoints)
    elseif projection !== :sky
        throw(ArgumentError("Pass the predictsky result as sky"))
    end
    colorbar --> false
    if motion
        isnothing(covariance) || throw(ArgumentError("Position covariance requires sky coordinates"))
        keep = findall(>(0), w)
        pa = c isa MotionEpoch ? c.reference_pa : referencepa(sky, i)
        project = projection === :motion ? tuple : (a, b) -> rateangle(a, b, pa)
        xy = [project(points[j].east, points[j].north) for j in keep]
        grid = massgrid(first.(xy), last.(xy), w[keep], bins, c.levels)
        xlabel --> (projection === :motion ? "East (arcsec/min)" : "Rate (arcsec/min)")
        ylabel --> (projection === :motion ? "North (arcsec/min)" : "PA (deg)")
    else
        resolution isa Int && resolution >= 3 || throw(ArgumentError("Invalid sky resolution"))
        unwrap, (left, right, lo, hi) = skywindow(c, reference_ra, window)
        ra = range(left, right; length=resolution)
        dec = range(lo, hi; length=resolution)
        xlabel --> "RA (deg)"
        ylabel --> "Dec (deg)"
        xflip --> true
        aspect_ratio --> 1 / max(cosd((lo+hi)/2), eps())
        project = (a, b) -> (unwrap(a), b)
        grid = (ra, dec, [c(a, d) for d in dec, a in ra])
        if !isempty(stars)
            isfinite(matchradius) && matchradius >= 0 ||
                throw(ArgumentError("Invalid matching radius"))
            a, b, d, e = something(starwindow, (left, right, lo, hi))
            field = [s for s in stars if s.mag <= maglimit && d <= s.dec <= e &&
                     a <= unwrap(s.ra) <= b]
            dirs = [N.skyunit(a, b) for (a, b) in observed]
            if !isempty(field)
                colors = map(field) do s
                    v = N.skyunit(s.ra, s.dec)
                    any(d -> N.skyangle(v, d) <= deg2rad(matchradius / 3600), dirs) ?
                        :red : :grey
                end
                @series begin
                    seriestype := :scatter
                    label --> "Stars"
                    markerstrokewidth --> 0
                    markersize --> [clamp(2. * 10^((20 - s.mag)/10), 1., 7.) for s in field]
                    markercolor := colors
                    if starlabels
                        series_annotations := [string(round(s.mag; digits = 1)) for s in field]
                    end
                    return unwrap.(getproperty.(field, :ra)), getproperty.(field, :dec)
                end
            end
        end
    end
    if !isnothing(sky)
        @series begin
            seriestype := :scatter
            markercolor --> :steelblue
            markeralpha --> 0.45
            markersize --> 2 .* sizes
            markerstrokewidth --> 0
            isnothing(grid) ? (label --> "") : (label := "")
            displayed = [motion ? project(points[j].east, points[j].north) :
                         project(points[j].ra, points[j].dec) for j in idx]
            return first.(displayed), last.(displayed)
        end
    end
    if !isnothing(grid)
        @series begin
            return ProbabilityContours(grid, c.levels)
        end
    end
    if projection === :vectors
        isfinite(minutes) && minutes > 0 || throw(ArgumentError("Expected positive minutes"))
        isfinite(headsize) && headsize >= 0 || throw(ArgumentError("Invalid arrowhead size"))
        rows, _ = displayrows(w, maxarrows)
        origins = points[unique(rows)]
        any(p -> abs(p.dec) == 90, origins) && throw(ArgumentError("Undefined RA rate at pole"))
        # Draw open heads in the local tangent plane. Backend quiver heads
        # can dwarf short vectors and do not consistently honor size options.
        xs, ys = Float64[], Float64[]
        for p in origins
            speed = hypot(p.east, p.north)
            iszero(speed) && continue
            scale = 3600cosd(p.dec)
            a, d = unwrap(p.ra), p.dec
            u, v = a + minutes*p.east/scale, d + minutes*p.north/3600
            push!(xs, a, u, NaN)
            push!(ys, d, v, NaN)
            iszero(headsize) && continue
            h = min(headsize / speed, 0.08minutes)
            e, n = h*p.east, h*p.north
            push!(xs, u-(e+0.4n)/scale, u, u-(e-0.4n)/scale, NaN)
            push!(ys, v-(n-0.4e)/3600, v, v-(n+0.4e)/3600, NaN)
        end
        @series begin
            seriestype := :path
            linecolor := :black
            linewidth --> 0.4
            linealpha --> 1.0
            label := ""
            return xs, ys
        end
    end
    if !isempty(modes)
        @series begin
            seriestype := :scatter
            markershape := :diamond
            markercolor := :white
            markeralpha := 1
            markersize := 5
            markerstrokecolor := :black
            label := ""
            xy = [project(a,b) for (a,b) in modes]
            return first.(xy), last.(xy)
        end
    end
    if !isempty(observed)
        # A position covariance is not a rate covariance.
        Γ = isnothing(observed_covariance) && !motion ? c.measurement_covariance : observed_covariance
        if !isnothing(Γ)
            matrices = Γ isa AbstractMatrix ? fill(Γ, length(observed)) : Γ
            length(matrices) == length(observed) ||
                throw(ArgumentError("Expected one covariance per observation"))
            for (i, (point, matrix)) in enumerate(zip(observed, matrices))
                @series begin
                    seriestype := :path
                    linecolor := :red
                    label := i == 1 ? "Observed 1σ" : ""
                    return ellipsepoints(point, matrix, projection, project)
                end
            end
        end
        @series begin
            seriestype := :scatter
            markershape := :xcross
            markercolor := :red
            label --> "Observed"
            xy = [project(a,b) for (a,b) in observed]
            return first.(xy), last.(xy)
        end
    end
    if !isnothing(center)
        a, d = project(center...)
        @series begin
            seriestype := :scatter
            markershape := :star5
            markercolor := :black
            label --> "Nominal"
            return [a], [d]
        end
    end
    if !isnothing(covariance)
        isnothing(center) && throw(ArgumentError("Expected a nominal position"))
        @series begin
            seriestype := :path
            label --> "1σ"
            return ellipsepoints(center, covariance, projection, project)
        end
    end
end

@recipe function f(a::N.ImpactAssessment; projection = :corridor, colorby = :time,
                   probabilities = (0.68, 0.95), bins = 64, maxpoints = typemax(Int),
                   observed = (), coastlines = nothing)
    projection in (:corridor, :entrytime, :velocity, :distance, :targetplane) ||
        throw(ArgumentError("Unknown encounter projection"))
    colorby in (:time, :speed, :none) || throw(ArgumentError("Unknown entry color"))
    idx = findall(eachindex(a.masses)) do i
        x = a.encounters[i]
        a.masses[i] > 0 && !ismissing(x) &&
            (projection === :distance || (projection === :targetplane ?
             !isnothing(x.plane) : !isnothing(x.entry)))
    end
    isempty(idx) && throw(ArgumentError("No encounters for this projection"))
    encounters = a.encounters[idx]
    w = a.masses[idx]
    t0 = minimum(x.time for x in encounters)
    seconds = [N.Dates.value(x.time - t0) / 1000 for x in encounters]
    if projection in (:entrytime, :velocity, :distance)
        ylabel --> "Probability mass"
        xlabel --> (projection === :entrytime ? "Seconds since $t0 UTC" :
                    projection === :velocity ? "Entry speed (km/s)" :
                    "Geocentric distance at entry or closest approach (km)")
        @series begin
            seriestype := :histogram
            weights := w
            bins := bins
            label --> ""
            return projection === :entrytime ? seconds : projection === :velocity ?
                   [x.entry.speed for x in encounters] : [x.distance for x in encounters]
        end
    else
        rows, sizes = displayrows(w, maxpoints)
        if projection === :targetplane
            # The gravitationally focused cross section varies with v_infinity.
            x = [e.plane.ξ / e.plane.b for e in encounters]
            y = [e.plane.ζ / e.plane.b for e in encounters]
            xlabel --> "ξ / b"
            ylabel --> "ζ / b"
            aspect_ratio --> :equal
            @series begin
                label := "Earth"
                linecolor --> :grey
                θ = range(0, 2π; length = 181)
                return cos.(θ), sin.(θ)
            end
        else
            lon = [e.entry.longitude for e in encounters]
            ref = atand(dot(w, sind.(lon)), dot(w, cosd.(lon)))
            unwrap = λ -> ref + mod(λ - ref + 180, 360) - 180
            x = unwrap.(lon)
            y = [e.entry.latitude for e in encounters]
            xlabel --> "East longitude (deg)"
            ylabel --> "Latitude (deg)"
            aspect_ratio --> 1 / max(cosd(dot(w, y) / sum(w)), eps())
            if !isnothing(coastlines)
                @series begin
                    label := ""
                    linecolor --> :grey
                    λ = unwrap.(first(coastlines))
                    λ[findall(>(180), abs.(diff(λ))) .+ 1] .= NaN
                    return λ, last(coastlines)
                end
            end
            if colorby !== :none
                colorbar_title --> (colorby === :time ? "s since $t0 UTC" : "km/s")
            end
        end
        @series begin
            seriestype := :scatter
            label := ""
            markerstrokewidth --> 0
            markersize --> 3 .* sizes
            if projection === :corridor && colorby !== :none
                marker_z := (colorby === :time ? seconds[rows] :
                             [encounters[i].entry.speed for i in rows])
            end
            return x[rows], y[rows]
        end
        if !isempty(probabilities)
            all(p -> 0 < p < 1, probabilities) || throw(ArgumentError("Invalid probabilities"))
            # Longitude and sin(latitude) give equal-area cells on a sphere.
            grid = massgrid(x, projection === :corridor ? sind.(y) : y, w, bins, probabilities)
            if !isnothing(grid)
                if projection === :corridor
                    u, v, z = grid
                    keep = findall(t -> abs(t) <= 1, v)
                    grid = (u, asind.(v[keep]), z[keep, :])
                end
                @series begin
                    colorbar_entry := false
                    return ProbabilityContours(grid, probabilities)
                end
            end
        end
        if projection === :corridor && !isempty(observed)
            @series begin
                seriestype := :scatter
                markershape := :star5
                markercolor := :red
                label := "Observed"
                return unwrap.(first.(observed)), last.(observed)
            end
        end
    end
end

@recipe function f(res::AbstractVector{<:OpticalResidual})
    @series begin
        seriestype := :scatter
        α, δ = @. cte(ra(res)), cte(dec(res))
        return α, δ
    end
end

@recipe function f(A::AdmissibleRegion;
                   N = 100, ρscale = :linear,
                   Hs = [], Hcolor = :magenta, Hlinewidth = 1,
                   outer = true, outercolor = :red, outerlinewidth = 2,
                   inner = true, innercolor = :lime, innerlinewidth = 2)
    @assert isa(N, Int) && N > 0 "Number of points must be an integer greater than zero"
    @assert isa(ρscale, Symbol) && ρscale in (:linear, :log) "Possible values for \
        `ρscale` are: `:linear` and `:log`"
    # Outer boundary
    if outer
        @series begin
            label := ""
            color := outercolor
            seriestype := :path
            linewidth := outerlinewidth
            ts = LinRange(0.0, prevfloat(3.0), N)
            ps = arboundary.(Ref(A), ts, Ref(:outer), Ref(ρscale))
            return first.(ps), last.(ps)
        end
        if numberofcomponents(A) > 1
            @series begin
                label := ""
                color := outercolor
                seriestype := :path
                linewidth := outerlinewidth
                ts = LinRange(3.0, 5.0, N)
                ps = arboundary.(Ref(A), ts, Ref(:outer), Ref(ρscale))
                return first.(ps), last.(ps)
            end
        end
    end
    # Inner boundary
    if inner
        @series begin
            label := ""
            z_order := 1
            color := innercolor
            seriestype := :path
            linewidth := innerlinewidth
            ts = LinRange(0, 2, N)
            ps = arboundary.(Ref(A), ts, Ref(:inner), Ref(ρscale))
            return first.(ps), last.(ps)
        end
    end
    # Shooting star limit
    if !isempty(Hs)
        @series begin
            label := ""
            z_order := 1
            color := Hcolor
            seriestype := :vline
            linewidth := Hlinewidth
            ρs = body2observer.(Ref(A), Hs)
            if ρscale === :linear
                return ρs
            else
                return log10.(ρs)
            end
        end
    end
end

@recipe function f(sol::Union{TaylorSolution, AbstractOrbit},
                   t0::Real, tf::Real; N = 100, projection = :xyz)
    @assert isa(N, Int) && N > 0 "Number of points must be an integer greater than zero"
    @assert isa(projection, Symbol) && projection in (:x, :y, :z, :xy, :xz,
        :yz, :xyz) "Possible values for `projection` are: `:x`, `:y`, `:z`, `:xy`, \
        `:xz`, `:yz` and `:xyz`"
    @series begin
        seriestype := :path
        ts = LinRange(t0, tf, N)
        rvs = Matrix{typeof(t0)}(undef, 6, N)
        for i in eachindex(ts)
            rvs[:, i] .= cte.(sol(ts[i])[1:6])
        end
        xs, ys, zs = rvs[1, :], rvs[2, :], rvs[3, :]
        if projection === :x
            return xs
        elseif projection === :y
            return ys
        elseif projection === :z
            return zs
        elseif projection === :xy
            return xs, ys
        elseif projection === :xz
            return xs, zs
        elseif projection === :yz
            return ys, zs
        elseif projection === :xyz
            return xs, ys, zs
        end
    end
end

end
