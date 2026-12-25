"""Retain a chi-square contour, without assigning probabilities to its members."""
struct ConfidenceSet end

"""Weight the manifold by its induced area in physical attributable coordinates."""
struct MOVSurface end

"""
    MOVGrid(; size = (100, 100), scale = :log, refine = true, adaptive = false)

Rectangular grid in range (linear or base-10 logarithmic) and range rate.
Refine each component of the admissible region independently.
Set `adaptive = true` to follow a narrow range and range-rate correlation
in the second pass, using at most `prod(size)` cells per component.
For a poorly sampled rectangular grid with `MOVSurface()` weights, this
also allows one local pass with half as many cells along each axis.
"""
struct MOVGrid
    size::Tuple{Int, Int}
    scale::Symbol
    refine::Bool
    adaptive::Bool
    function MOVGrid(; size = (100, 100), scale = :log, refine = true, adaptive = false)
        size isa Tuple{Int, Int} && minimum(size) >= 2 ||
            throw(ArgumentError("Expected at least two cells per axis"))
        scale in (:linear, :log) || throw(ArgumentError("Expected :linear or :log"))
        adaptive && !refine && throw(ArgumentError("Adaptive sampling requires refinement"))
        return new(size, scale, refine, adaptive)
    end
end

"""
    ManifoldOfVariations(; grid = MOVGrid(), measure = ConfidenceSet(), chi = 5, maxiter = 10)

Fit the attributable on a grid of topocentric ranges and range rates, retaining
nodes with a chi-square within `chi^2` of the minimum. By default no probability
measure is assumed. With `MOVSurface()`, combine the likelihood with the area
of the fitted surface in rad, rad/day, au and au/day. This approximation
assumes fixed weights and at least three observations.

If refinement misses the best coarse fit of a component, retain that fit
for nominal selection. It carries no additional surface mass.
"""
struct ManifoldOfVariations{G, M} <: AbstractShortArcMethod
    grid::G
    measure::M
    chi::Float64
    maxiter::Int
    function ManifoldOfVariations(; grid = MOVGrid(), measure = ConfidenceSet(),
                                  chi = 5, maxiter = 10)
        measure isa Union{ConfidenceSet, MOVSurface} || throw(ArgumentError("Unknown MOV measure"))
        isfinite(chi) && chi > 0 && maxiter > 0 || throw(ArgumentError("Invalid fit limits"))
        return new{typeof(grid), typeof(measure)}(grid, measure, chi, maxiter)
    end
end

"""
    Parameters(::ManifoldOfVariations; kwargs...)

Use short propagation offsets and allow large finite Taylor coefficients
for nearby objects. Pass the same parameters to [`predictsky`](@ref).
"""
Parameters(::ManifoldOfVariations; kwargs...) =
    Parameters(; bwdoffset = 0.007, fwdoffset = 0.007, coeffstol = Inf, kwargs...)

# Rectangles spanning the range-rate extrema of each component.
function movbounds(A, component, grid::MOVGrid)
    a, b = rangedomain(A)[2component-1:2component]
    lo = argoldensearch(A, a, b, :min, :outer, eps(a))[2]
    hi = argoldensearch(A, a, b, :max, :outer, eps(a))[2]
    if component == 1
        lo = min(lo, first(rangeratedomain(A)))
        hi = max(hi, last(rangeratedomain(A)))
    end
    x, y = grid.scale == :log ? (log10(a), log10(b)) : (a, b)
    return x, y, lo, hi
end

struct MOVRidge{T}
    range::T
    rate::T
    slope::T
    sigma::T
end

(line::MOVRidge)(r) = line.rate + line.slope * (r - line.range)

function movcells(A, grid::MOVGrid, bounds, ridge = nothing)
    nx, ny = grid.size
    a, b, lo, hi = bounds
    xs = Base.range(a, b, length = nx + 1)
    ys = collect(Base.range(lo, hi, length = ny + 1))
    ρ(x) = grid.scale == :log ? exp10(x) : x
    cells = NamedTuple{(:i, :j, :range, :rate, :area, :left, :right, :bottom, :top),
                       Tuple{Int, Int, Vararg{typeof(a),7}}}[]
    for i in 1:nx
        r = ρ((xs[i] + xs[i+1]) / 2)
        rates = isnothing(A) ? (lo, hi) : rangerates(A, r)
        length(rates) == 2 || continue
        if !isnothing(ridge)
            # Concentrate cells near the fitted rate without cutting off the
            # tails. Stagger the interior edges by a golden-ratio step so
            # successive columns do not sample the same offsets from the line.
            c = clamp(ridge(r), lo, hi)
            s = 2ridge.sigma
            u0, u1 = atan((lo - c) / s), atan((hi - c) / s)
            shift = mod(i * Base.MathConstants.golden, 1) - 0.5
            for j in 1:ny-1
                ys[j+1] = c + s * tan(u0 + (u1 - u0) * (j + shift) / ny)
            end
        end
        # Clip each column at its physical rate limits. Integrate dρ using
        # physical cell edges, including for a logarithmic range axis.
        left, right = ρ(xs[i]), ρ(xs[i+1])
        for j in 1:ny
            u, v = max(ys[j], first(rates)), min(ys[j+1], last(rates))
            u < v || continue
            push!(cells, (; i, j, range = r, rate = (u + v) / 2, area = (right-left) * (v-u),
                            left, right, bottom = u, top = v))
        end
    end
    return cells
end

# Linearize the fitted residuals, not the residuals at fixed angles.
function rangejacobian(fit)
    B = fit.jacobian
    return @views B[:,5:6] + B[:,1:4] * fit.sensitivity
end

# The minimum in rate at each range is a line in physical (ρ, vρ) coordinates.
function movridge(fit, bounds, grid::MOVGrid, chi, candidates)
    x, y = eachcol(rangejacobian(fit))
    d = dot(y, y)
    isfinite(d) && d > 0 || return nothing
    σ = inv(sqrt(d))
    slope = -dot(y, x) / d
    r, v = fit.z[5], fit.z[6] - dot(y, fit.residuals) / d
    a, b, lo, hi = bounds
    span = grid.scale == :log ? exp10(b) - exp10(a) : b - a
    isfinite(slope) && lo <= v <= hi || return nothing
    min(hi - lo, abs(slope) * span) > 2chi * σ || return nothing
    line = MOVRidge(r, v, slope, σ)
    # One local slope need not describe a curved or disconnected set.
    all(q -> abs(q.z[6] - line(q.z[5])) <= chi * σ, candidates) || return nothing
    return line
end

function refinedbounds(bounds, cells, grid::MOVGrid; half = false)
    a, b, lo, hi = bounds
    nx, ny = grid.size
    dx, dy = (b-a)/nx, (hi-lo)/ny
    i, k = extrema(c -> c.i, cells)
    j, l = extrema(c -> c.j, cells)
    # Include a cell on either side and still improve both spacings.
    if half && (k-i+3 >= nx÷2 || l-j+3 >= ny÷2)
        return nothing
    end
    return max(a, a+(i-2)*dx), min(b, a+(k+1)*dx),
           max(lo, lo+(j-2)*dy), min(hi, lo+(l+1)*dy)
end

# The identity term accounts for the two independent coordinates of the graph.
movlogarea(D, area) = log(area) + logdet(Symmetric(I + D' * D)) / 2

function movweights(nodes)
    logs = [x.orbit.loglikelihood + movlogarea(x.sensitivity, x.area) for x in nodes]
    all(isfinite, logs) || return nothing, nothing
    weights = exp.(logs .- maximum(logs))
    return weights, sum(weights)^2 / sum(abs2, weights)
end

struct MOVNode{T <: Real}
    orbit::ShortArcOrbit{T}
    z::SVector{6,T}
    covariance::SMatrix{4,4,T,16}
    sensitivity::SMatrix{4,2,T,8}
    component::Int
    pass::Int
    i::Int
    j::Int
    area::T
end

function rangingcontext(od, params, anchor, timing_sigma, nchunks)
    nchunks > 0 || throw(ArgumentError("Expected a positive number of chunks"))
    if !isnothing(timing_sigma)
        w, timing_sigma = timingweights(od, timing_sigma)
        od = ODProblem(od.dynamics, od.optical, od.tracklets, nothing, w, od.debias, od.satellite_gap)
    end
    ctx = ShortArcContext(od, params; anchor)
    return ctx, timing_sigma
end

function rangingbuffer(ctx, A, ρmax, likelihood, mapchunks)
    @unpack od, params = ctx
    offset = params.bwdoffset + ρmax / c_au_per_day
    p = Parameters(params; bwdoffset = offset)
    if mapchunks !== map && likelihood isa OpticalGaussian
        # Send the workers only the applied catalogue corrections and the
        # part of the ephemerides needed to fit the observations.
        if od.debias isa Union{Eggl20, Farnocchia15}
            od = ODProblem(od.dynamics, od.optical, od.tracklets, nothing, od.weights,
                           SourceDebiasing(debias(od.debias)), od.satellite_gap)
        end
        t0, tf = dtutc2days.(minmaxdates(view(od.optical, ctx.idxs)))
        tlim = (t0 - p.bwdoffset, tf + p.fwdoffset)
        p = Parameters(p; eph_su = EphemerisEvaluationBuffer(p.eph_su, tlim, p.order).eph,
                          eph_ea = EphemerisEvaluationBuffer(p.eph_ea, tlim, p.order).eph)
    end
    ctx = ShortArcContext(od, p, ctx.anchor, ctx.jd, ctx.idxs)
    work = mapchunks === map ? AttributableBuffer(ctx, A) : nothing
    return ctx, work
end

function rangingridge(work, ctx, A, seed, likelihood, method, box, candidates)
    # Recover just this Jacobian instead of storing one per cell.
    buffer = isnothing(work) ? AttributableBuffer(ctx, A) : work
    z = seed.z
    fit = fitattributable!(buffer, ctx, A, z[5], z[6]; initial = z[1:4],
                           likelihood, maxiter = method.maxiter)
    fit isa Symbol && return nothing
    return movridge(fit, box, method.grid, method.chi, candidates)
end

function ridgegrid(grid, ridge)
    if !isnothing(ridge)
        # Spend more of the same cell budget along the ridge. Both axes
        # still increase in resolution as the input grid is refined.
        ny = min(grid.size[2], max(8, ceil(Int, sqrt(2grid.size[2]))))
        grid = MOVGrid(size = (prod(grid.size) ÷ ny, ny), scale = grid.scale)
    end
    return grid
end

function fitcells!(nodes::Vector{MOVNode{T}}, failures, work, ctx, A, method, likelihood,
                   cells, offset, stride, component, pass, nchunks, mapchunks) where {T}
    isempty(cells) && return
    chunks = Iterators.partition(cells, cld(length(cells), nchunks))
    results = mapchunks(chunks) do chunk
        # Keep one buffer across passes locally, or one per remote batch.
        buffer = isnothing(work) ? AttributableBuffer(ctx, A) : work
        fitted = MOVNode{T}[]
        failed = Dict{Symbol,Int}()
        for cell in chunk
            fit = fitattributable!(buffer, ctx, A, cell.range, cell.rate;
                                   likelihood, maxiter = method.maxiter)
            if fit isa Symbol
                failed[fit] = get(failed, fit, 0) + 1
                continue
            end
            id = offset + (cell.i-1)*stride + cell.j
            orbit = ShortArcOrbit(id, fit.state, fit.S, fit.l)
            push!(fitted, MOVNode(orbit, fit.z, fit.covariance, fit.sensitivity,
                                  component, pass, cell.i, cell.j, cell.area))
        end
        return fitted, failed
    end
    for (fitted, failed) in results
        append!(nodes, fitted)
        mergewith!(+, failures, failed)
    end
end

function movpass!(nodes::Vector{MOVNode{T}}, failures, work, ctx, A, method, likelihood,
                  boxes, pass, nchunks, mapchunks; ridges = nothing, sampling = method.grid) where {T}
    for (component, bounds) in boxes
        ridge = isnothing(ridges) ? nothing : get(ridges, component, nothing)
        grid = ridgegrid(sampling, ridge)
        cells = movcells(A, grid, bounds, ridge)
        offset = ((pass-1)*numberofcomponents(A) + component-1)*prod(method.grid.size)
        fitcells!(nodes, failures, work, ctx, A, method, likelihood, cells, offset,
                  grid.size[2], component, pass, nchunks, mapchunks)
    end
end

"""
    shortarcod(od, method::ManifoldOfVariations; kwargs...)
    shortarcod(od, params, method::ManifoldOfVariations; kwargs...)

Fit all accepted observations at each admissible node. The optional anchor
is a tracklet index. The fit uses the weight matrices of the OD problem,
without automatic rejection or the preliminary orbit penalty. No nominal
orbit is selected by default. If omitted, the parameters are set by
`Parameters(method)`. May change the TaylorSeries variables.

Set `timing_sigma = :reported` to include independent ADES `rmsTime` errors
where available, or pass a standard deviation in seconds for all observations
or a vector in input order. By default no timing variance is added. The
correction uses the observed motion of each accepted tracklet and is skipped
for singletons. `diagnostics(sol).timing_sigma` gives the applied values or
`nothing` when disabled. Do not include timing errors already accounted for
in the positional uncertainties.

To distribute the grid over Julia processes, load NEOs on the workers
and pass `nchunks = nworkers(), mapchunks = pmap`. Batches are combined
in grid order before applying the chi-square threshold and refinement.
"""
shortarcod(od::OpticalODProblem, method::ManifoldOfVariations; kwargs...) =
    shortarcod(od, Parameters(method), method; kwargs...)

function shortarcod(od::OpticalODProblem{D,T}, params::Parameters{T}, method::ManifoldOfVariations;
                    anchor = nothing, likelihood = OpticalGaussian(), timing_sigma = nothing,
                    nominal = NoNominal(), context = nothing,
                    nchunks::Int = 1, mapchunks = map) where {D,T}
    ctx, timing_sigma = rangingcontext(od, params, anchor, timing_sigma, nchunks)
    A = isnothing(ctx.anchor) ? zero(AdmissibleRegion{T}) : AdmissibleRegion(ctx.anchor, params)
    nodes = MOVNode{T}[]
    minima = empty(nodes)
    ridges = Dict{Int,MOVRidge{T}}()
    failures = Dict{Symbol,Int}()
    best = T(Inf)
    coarse = nothing
    if iszero(A)
        failures[isnothing(ctx.anchor) ? :anchor : :region] = 1
    else
        ctx, work = rangingbuffer(ctx, A, last(rangedomain(A)), likelihood, mapchunks)
        boxes = [i => movbounds(A, i, method.grid) for i in 1:numberofcomponents(A)]
        movpass!(nodes, failures, work, ctx, A, method, likelihood, boxes, 1, nchunks, mapchunks)
        if !isempty(nodes)
            coarse = argmin(x -> x.orbit.chi2, nodes)
            best = coarse.orbit.chi2
            filter!(x -> x.orbit.chi2 <= best + method.chi^2, nodes)
            if method.grid.refine
                refined = empty(boxes)
                for (component, bounds) in boxes
                    candidates = filter(x -> x.component == component, nodes)
                    isempty(candidates) && continue
                    seed = argmin(x -> x.orbit.chi2, candidates)
                    push!(minima, seed)
                    box = refinedbounds(bounds, candidates, method.grid)
                    push!(refined, component => box)
                    if method.grid.adaptive && length(ctx.idxs) >= 3
                        line = rangingridge(work, ctx, A, seed, likelihood, method, box, candidates)
                        isnothing(line) || (ridges[component] = line)
                    end
                end
                fine = empty(nodes)
                movpass!(fine, failures, work, ctx, A, method, likelihood, refined, 2, nchunks, mapchunks;
                         ridges)
                best = min(best, minimum(x -> x.orbit.chi2, fine; init = T(Inf)))
                filter!(x -> x.orbit.chi2 <= best + method.chi^2, fine)
                # Do not count coarse cells again where the second pass succeeded.
                covered = Set(x.component for x in fine)
                filter!(minima) do x
                    x.component in covered &&
                        all(y -> y.component != x.component || y.orbit.chi2 > x.orbit.chi2, fine)
                end
                filter!(x -> !(x.component in covered) && x.orbit.chi2 <= best + method.chi^2, nodes)
                append!(nodes, fine)
            end
        end
    end
    weights = nothing
    effective = nothing
    warning = nothing
    localized = false
    if method.measure isa MOVSurface && !isempty(nodes)
        if length(ctx.idxs) < 3
            warning = :too_few_observations
        elseif any(i -> !isnothing(poscov(od.optical[i])), ctx.idxs)
            warning = :variable_weights
        else
            weights, effective = movweights(nodes)
            isnothing(weights) && (warning = :invalid_surface)
        end
    end
    # Only a rectangular second pass has uniform cell indices. Keep separate
    # components and any missed coarse minimum intact.
    if method.grid.adaptive && !isnothing(effective) && effective < 10 &&
       isempty(ridges) && isempty(minima) && length(refined) == 1 && first(nodes).pass == 2
        component, bounds = only(refined)
        box = refinedbounds(bounds, nodes, method.grid; half = true)
        if !isnothing(box)
            sampling = MOVGrid(size = method.grid.size .÷ 2, scale = method.grid.scale)
            trial = empty(nodes)
            movpass!(trial, failures, work, ctx, A, method, likelihood, [component => box],
                     3, nchunks, mapchunks; sampling)
            minimum_chi2 = minimum(x -> x.orbit.chi2, trial; init = T(Inf))
            if minimum_chi2 <= best
                filter!(x -> x.orbit.chi2 <= minimum_chi2 + method.chi^2, trial)
                w, n = movweights(trial)
                if !isnothing(n) && n > effective
                    # Replace the old cells rather than counting their area twice.
                    nodes, weights, effective, best = trial, w, n, minimum_chi2
                    localized = true
                end
            end
        end
    end
    # The refined cells already account for the area of these coarse nodes.
    missed_minimum = !isempty(minima)
    append!(nodes, minima)
    isnothing(weights) || append!(weights, zeros(T, length(minima)))
    samples = ShortArcOrbit{T}[x.orbit for x in nodes]
    measure = isnothing(weights) ? :confidence_set : :mov_surface
    status = isempty(nodes) ? :no_solution :
        isempty(failures) && isnothing(warning) && !missed_minimum ? :success : :partial
    adapted = sort!(collect(keys(ridges)))
    info = (; status, measure, method, likelihood, timing_sigma, mask = ctx.idxs, anchor = ctx.anchor, effective,
             failures, warning, missed_minimum, adapted, localized, minimum_chi2 = best, bwdoffset = ctx.params.bwdoffset)
    payload = (; nodes, coarse, region = A)
    sol = ShortArcSolution(od.dynamics, ctx.jd, samples, info; weights, payload)
    return withnominal(sol, nominal, context)
end

function withnominal(sol, nominal, context)
    nominal isa NoNominal && return sol
    choice = selectnominal(sol, nominal, context)
    return ShortArcSolution(sol.dynamics, sol.jd, sol.samples, sol.masses, sol.info, sol.payload, choice)
end
