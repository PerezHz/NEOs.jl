module TestShortArc

using Test, NEOs, LinearAlgebra, Dates
using Random: Xoshiro

# Outside packages can supply their own sampling methods.
struct FixedSample <: AbstractShortArcMethod end

function NEOs.shortarcod(od, params, ::FixedSample; weights = nothing)
    states = [ShortArcOrbit(i, ones(6), 0.0, -2.0) for i in (8, 3)]
    measure = isnothing(weights) ? :confidence_set : :importance
    return ShortArcSolution(od.dynamics, dtutc2jdtdb(date(first(od.optical))), states,
                            (; status = :success, measure); weights)
end

const obs = read_optical_mpc80(joinpath(@__DIR__, "data", "2024BX1.txt"))[1:4]
const params = Parameters()
const od = ODProblem(newtonian!, obs; debias = ZeroDebiasing)

@testset "Sky probability contours" begin
    # Coincident predictions give a single spherical kernel of known width.
    sky = (; data = fill((ra = 0., dec = 0.), 8, 1), masses = fill(1/8, 8),
             observer = observatory(first(obs)), times = [date(first(obs))])
    c = skycontours(sky; rng = Xoshiro(456))
    @test c.time == only(sky.times)
    @test c.observer == sky.observer
    @test c.levels == [0.68, 0.95]
    @test c.areas ≈ -2π * (0.01/60)^2 .* log1p.(-c.levels) rtol = 0.03
    @test c(0.01/3600, 0) ≈ 1-exp(-0.5) atol = 0.01
    @test c(0, 0) == c(360, 0) == 0
    @test c(0.01/3600, 0) == c(-0.01/3600, 0)
    @test c(180, 0) == 1
    @test_throws ArgumentError c(0, 91)

    # Independent circular measurement errors add in variance, not width.
    Γ = radeccovariance(0.02, 0.02)
    p = skycontours(sky; measurement_covariance = Γ, rng = Xoshiro(456))
    @test p.measurement_covariance == Γ
    @test p.areas ≈ 5 .* c.areas
    @test p(0.01/3600, 0) ≈ 1-exp(-0.1) atol = 0.01
    z = skycontours(sky; measurement_covariance = zeros(2, 2), rng = Xoshiro(456))
    @test z.densities == c.densities
    @test z.areas == c.areas
    @test isnothing(z.measurement_covariance)

    # Check the area and density ranks against a correlated Gaussian across
    # zero RA. At 60 degrees declination a second of arc east spans two in RA.
    high = merge(sky, (; data = fill((ra = 0., dec = 60.), 8, 1)))
    Γ = radeccovariance(0.6, 0.3, 0.5)
    p = skycontours(high; measurement_covariance = Matrix(Γ), rng = Xoshiro(43))
    Σ = Γ + 0.01^2 * I
    @test p.areas ≈ -2π * sqrt(det(Σ))/3600 .* log1p.(-p.levels) rtol = 0.03
    for x in ([0.6, 0.3], [-0.6, 0.3], [0., 0.3])
        rank = p(mod(2x[1]/3600, 360), 60+x[2]/3600)
        @test rank ≈ 1-exp(-dot(x, Σ \ x)/2) atol = 0.01
    end
    @test p(180, -60) == 1
    @test_throws DimensionMismatch skycontours(sky; measurement_covariance = zeros(3, 3))
    for bad in ([1. 0.; 1. 1.], [1. 2.; 2. 1.], [NaN 0.; 0. 1.], [Inf 0.; 0. 1.])
        @test_throws ArgumentError skycontours(sky; measurement_covariance = bad)
    end

    # Two disjoint patches with the same width and unequal masses. The
    # more probable patch alone contains 68%, but not 95%.
    two = merge(sky, (; masses = repeat([0.225, 0.025]; inner = 4)))
    two.data[5:8,1] .= Ref((ra = 170., dec = 90.))
    d = skycontours(two; draws = 8192, rng = Xoshiro(1))
    @test d(0, 0) < 0.68
    @test 0.68 < d(0, 90) == d(195, 90) < 0.95
    @test d(0, 45) > 0.95
    @test c(0, 90) == 1
    pred = skycontours(two; measurement_covariance = Γ, draws = 8192, rng = Xoshiro(1))
    @test pred(0, 0) < 0.68
    @test 0.68 < pred(0, 90) == pred(195, 90) < 0.95
    @test pred(0, 45) > 0.95
    @test_throws ArgumentError skycontours(merge(two, (; masses = nothing)))
    @test_throws ArgumentError skycontours(two; levels = (0., 1.))
    @test_throws ArgumentError skycontours(two; draws = 0)
    @test_throws ArgumentError skycontours(two; maxkernels = 3)
    @test_throws ArgumentError skycontours(merge(two, (; masses = [1.; zeros(7)])))

    # Resampling must preserve the weights and order of the input.
    many = merge(sky, (; data = reshape([(ra = mod(x, 360), dec = 0.)
                 for x in range(-0.001, 0.001; length = 100)], :, 1), masses = fill(0.01, 100)))
    before = copy(many.data), copy(many.masses)
    opts = (; draws = 4096, maxkernels = 16, levels = (0.9,))
    a = skycontours(many; opts..., rng = Xoshiro(1))
    b = skycontours(many; opts..., levels = 0.9, rng = Xoshiro(1))
    @test a.levels == b.levels == [0.9]
    @test a.areas == b.areas
    @test a(0, 0) == b(360, 0) < 0.9
    @test length(a.kernels) == 16
    @test (many.data, many.masses) == before
end

@testset "Short-arc solutions" begin
    sol = shortarcod(od, params, FixedSample())
    @test isnothing(sampleweights(sol))
    @test isnothing(nominalorbit(sol))
    @test diagnostics(sol).status == :success
    @test [x.id for x in orbits(sol)] == [8, 3]
    for w in ([2.0, 1.0], [1e308, 5e307])
        s = shortarcod(od, params, FixedSample(); weights = w)
        @test sampleweights(s) ≈ [2/3, 1/3]
        @test isnothing(NEOs.rangecomponents(s, params))
    end
    for w in ([0, 0], [-1, 1], [NaN, 1])
        @test_throws ArgumentError shortarcod(od, params, FixedSample(); weights = w)
    end
    samples = ShortArcOrbit{Float64}[]
    @test_throws ArgumentError ShortArcSolution(newtonian!, epoch(sol), samples, diagnostics(sol))
    failure = ShortArcSolution(newtonian!, epoch(sol), samples,
                               (status = :no_solution, measure = :importance))
    @test isempty(orbits(failure))
    @test isnothing(sampleweights(failure))
end

@testset "Weighted orbital classes" begin
    sol = shortarcod(od, params, FixedSample())
    @test_throws ArgumentError orbitprobabilities(sol, params)
    jd = epoch(sol)
    sun = params.eph_su(jd - NEOs.JD_J2000)
    # Heliocentric perihelion states, including a very eccentric Apollo,
    # a circular main-belt orbit and an unbound orbit with q < 1.3 au.
    qe = [(0.6, 0.1), (0.8, 0.15), (0.9, 0.98), (1.2, 0.4), (1.5, 0.2),
          (1.8, 0.03), (2.5, 0.0), (3.0, 0.2), (8.0, 0.2), (32.0, 0.2), (0.8, 1.5)]
    samples = map(enumerate(qe)) do (j, (q, e))
        v = sqrt(NEOs.μ_S * (1 + e) / q)
        x = NEOs.ecliptic2equatorial([q, 0., 0., 0., v*cosd(40.), v*sind(40.)])
        ShortArcOrbit(j, x + sun, 0., 0.)
    end
    info = (; status = :success, measure = :importance)
    s = ShortArcSolution(newtonian!, jd, samples, info; weights = 1:11)
    p = orbitprobabilities(s, params)
    @test p.neo ≈ (1 + 2 + 3 + 4 + 11) / 66
    @test [p.atira, p.aten, p.apollo, p.amor, p.mars_crosser, p.inner_belt,
           p.main_belt, p.outer_belt, p.centaur, p.tno, p.unbound] ≈ (1:11) ./ 66
    classes = (inclined = x -> x.i > 39, circular = x -> x.e < 1e-10)
    custom = orbitprobabilities(s, params; classes)
    @test custom.inclined == 1
    @test custom.circular ≈ 7/66
    @test sampleweights(s) ≈ (1:11) ./ 66
end

@testset "Geocentric ranging for satellite observations" begin
    data = read_optical_mpc80(joinpath(@__DIR__, "data", "2020NB1.txt"))[1:8]
    problem = ODProblem(newtonian!, data; debias = ZeroDebiasing)
    # The first C51 pair supplies a velocity. The remaining observations
    # are singletons, including one from F51.
    @test NEOs.ShortArcContext(problem, params).anchor === first(problem.tracklets)
    @test NEOs.ShortArcContext(problem, params; prefer_full_arc = true).anchor === first(problem.tracklets)
    for i in 1:2
        setoutlier!(problem.weights, i, true)
    end
    @test isnothing(NEOs.ShortArcContext(problem, params).anchor)
    setoutlier!(problem.weights, 8, true)
    ctx = NEOs.ShortArcContext(problem, params)
    @test ctx.anchor.indices == ctx.idxs == 3:7
    @test observatory(ctx.anchor).code == "500"
    @test_throws ArgumentError NEOs.ShortArcContext(problem, params; anchor = 2)

    grid = MOVGrid(size = (6, 6), scale = :linear, refine = false)
    for method in (ManifoldOfVariations(; grid), SystematicRanging(; grid, sampler = :raster))
        p = Parameters(method)
        sol = shortarcod(problem, p, method)
        @test !isempty(orbits(sol))
        @test diagnostics(sol).anchor == ctx.anchor
        @test diagnostics(sol).mask == 3:7
        best = argmin(x -> x.chi2, orbits(sol))
        # Rescore from the actual spacecraft, not the geocenter.
        model = NEOs.OpticalGaussian()
        @test NEOs.loglikelihood(model, best.state, ctx) ≈ best.loglikelihood atol = 1e-5
    end
    @test all(o -> observatory(o).code == "C51", problem.optical[3:7])
    @test nobs.(problem.tracklets) == [2, 1, 1, 1, 1, 1, 1]
    @test isnothing(NEOs.ShortArcContext(ODProblem(newtonian!, data[3:3]), params).anchor)

    # With F51 excluded, the 11-second C51 pair alone would truncate the
    # admissible region. MOV should sample beyond that pair's range limit.
    for i in 1:2
        setoutlier!(problem.weights, i, false)
    end
    method = ManifoldOfVariations(; grid)
    mov = shortarcod(problem, method)
    @test observatory(diagnostics(mov).anchor).code == "500"
    @test diagnostics(mov).anchor.indices == diagnostics(mov).mask == 1:7
    forced = shortarcod(problem, method; anchor = 1)
    @test diagnostics(forced).anchor === first(problem.tracklets)
    limit = last(NEOs.rangedomain(forced.payload.region))
    @test any(n -> n.z[5] > limit, mov.payload.nodes)
    sr = shortarcod(problem, SystematicRanging(; grid, sampler = :raster))
    @test diagnostics(sr).anchor === first(problem.tracklets)

    # Keep the pair when it spans the entire accepted arc.
    for i in 3:7
        setoutlier!(problem.weights, i, true)
    end
    @test diagnostics(shortarcod(problem, method)).anchor === first(problem.tracklets)
end

@testset "Satellite velocity across reported tracklets" begin
    # A synthetic object at 1 au observed over 20 seconds. Splitting off
    # the last observation must not change the MOV admissible region.
    psv = """
    # version=2022
    trkSub|mode|stn|sys|ctr|pos1|pos2|pos3|obsTime|ra|dec|trkID
    TEST|CCD|C51|ICRF_KM|399|-1216.0754|6294.4811|2810.8129|2024-01-01T06:09:50Z|189.19505537|-3.96074701|first
    TEST|CCD|C51|ICRF_KM|399|-1216.1483|6324.8602|2741.7380|2024-01-01T06:10:00Z|189.19511361|-3.96061129|first
    TEST|CCD|C51|ICRF_KM|399|-1216.0800|6354.5043|2672.3445|2024-01-01T06:10:10Z|189.19517157|-3.96047545|second
    """
    problem = ODProblem(newtonian!, NEOs.parse_optical_ades(psv); debias = ZeroDebiasing)
    @test nobs.(problem.tracklets) == [2, 1]
    combined = NEOs.parse_optical_ades(replace(psv, "|second" => "|first"))
    grouped = only(reduce_tracklets(combined))
    ctx = NEOs.ShortArcContext(ODProblem(newtonian!, combined; debias = ZeroDebiasing), params)
    guided = StatisticalRanging(; prior = BoundedCartesianPrior(rmin = 0., rmax = 10., vmax = 1.),
                                 angles = :guided)
    proposal = NEOs.endpointproposal(ctx, guided)
    @test isnothing(NEOs.angularguide(ctx, proposal))
    method = ManifoldOfVariations(grid = MOVGrid(size = (6, 6), refine = false))
    sol = shortarcod(problem, method)
    anchor = diagnostics(sol).anchor
    @test anchor.indices == 1:3
    @test observatory(anchor).code == "C51"
    @test obsposvelECI(anchor) ≈ obsposvelECI(grouped)
    domain = NEOs.rangedomain(sol.payload.region)
    @test domain ≈ NEOs.rangedomain(AdmissibleRegion(grouped, Parameters(method)))
    @test first(domain) < 1 < last(domain)
end

struct CustomPrior end
NEOs.priorcoordinates(::CustomPrior) = NEOs.CartesianCoordinates()
NEOs.logprior(::CustomPrior, state, ctx) = -sum(abs2, state)

@testset "Statistical ranging" begin
    domain = FlatRangePrior((0.0008, 0.0012), (-0.003, -0.001))
    prior = BoundedCartesianPrior(rmin = 0.1, rmax = 10., vmax = 1.)
    @test_throws ArgumentError StatisticalRanging(prior = domain)
    @test_throws ArgumentError StatisticalRanging(; prior, trials = 0)
    @test_throws ArgumentError StatisticalRanging(; prior, nsigma = 0)
    @test_throws ArgumentError StatisticalRanging(; prior, tol = Inf)
    @test_throws ArgumentError StatisticalRanging(; prior, angles = :other)
    @test_throws ArgumentError StatisticalRanging(; prior, trials = 4, pilot = 4)
    @test_throws ArgumentError StatisticalRanging(; prior, pilot_log_fraction = -0.1)
    @test_throws ArgumentError StatisticalRanging(; prior, pilot_log_fraction = 1.1)
    @test_throws ArgumentError StatisticalRanging(; prior, broad = 0)
    m = StatisticalRanging(; domain, prior, trials = 8, angles = :uniform)
    @test m.nsigma == 5
    p = Parameters(m; threads = false)
    sol = shortarcod(od, p, m; rng = Xoshiro(32))
    info = diagnostics(sol)
    @test info.status == :success
    @test info.accepted == m.trials == length(orbits(sol))
    @test info.measure == :cartesian_posterior
    @test info.effective ≈ inv(sum(abs2, sampleweights(sol)))
    @test isnothing(nominalorbit(sol))
    single = ODProblem(newtonian!, obs[1:1]; debias = ZeroDebiasing)
    @test_throws ArgumentError shortarcod(single, m)
    limited = StatisticalRanging(; prior, domain, trials = 3, maxiter = 1)
    failed = shortarcod(od, p, limited; rng = Xoshiro(32))
    @test diagnostics(failed).failures == Dict(:nonconverged => 3)

    # Independently reconstruct the endpoint map in physical units and its
    # determinant. The two ranges are not the range and the rate of change.
    ctx = NEOs.ShortArcContext(od, p)
    idxs = [1, 4]
    span = (NEOs.dtutc2et(date(obs[4])) - NEOs.dtutc2et(date(obs[1]))) / NEOs.daysec
    volume = 0.0004 * 0.002 * span * (2 * m.nsigma)^4 *
             prod(sqrt(det(NEOs.covariances(od.weights, i))) for i in idxs)
    @test sol.payload.logproposal ≈ -log(volume)
    buffer = NEOs.PropresBuffer(od, zeros(6), ctx.jd, idxs, p)
    function endpoints(q)
        _, _, r = NEOs.propres(od, collect(q), ctx.jd, p; buffer, idxs)
        ρ = [norm(NEOs.losvector(b)) / NEOs.au for b in buffer.optical]
        return [ra(r[1]), dec(r[1]), ρ[1], ra(r[2]), dec(r[2]), ρ[2]]
    end
    logs = Float64[]
    for (x, origin) in zip(orbits(sol), sol.payload.origins)
        u = origin.u
        @test NEOs.insupport(domain, (u[3], (u[6]-u[3])/span), ctx)
        y = endpoints(x.state)
        @test y[[1,2,4,5]] ≈ u[[1,2,4,5]] atol = 5e-5
        @test y[[3,6]] ≈ u[[3,6]] rtol = 2e-10
        h = 1e-4 * u[3] .* [1, 1, 1, 1/span, 1/span, 1/span]
        J = hcat([(endpoints(x.state+d) - endpoints(x.state-d)) / (2h[i])
                  for (i,d) in enumerate(eachcol(Diagonal(h)))]...)
        lj = first(logabsdet(J))
        @test origin.logjac ≈ lj atol = 1e-5
        l = NEOs.loglikelihood(NEOs.OpticalGaussian(), x.state, ctx)
        @test x.loglikelihood ≈ l atol = 1e-4
        push!(logs, l - lj)
    end
    w = exp.(logs .- maximum(logs))
    @test sampleweights(sol) ≈ w ./ sum(w) rtol = 1e-4

    # Only the discarded pilot gives extra weight to nearby ranges.
    mixed = StatisticalRanging(; domain, prior, trials = 36, pilot = 4, broad = 0.5)
    pilot = NEOs.pilotdistribution(mixed)
    lo, hi = domain.ρ
    for ρ in (lo, sqrt(lo*hi), hi)
        @test NEOs.pdf(pilot, ρ) ≈ 0.8/(hi-lo) + 0.2/(ρ*log(hi/lo))
    end
    zero = FlatRangePrior((0.0, hi), domain.vρ)
    @test isnothing(NEOs.pilotdistribution(StatisticalRanging(; prior, domain = zero, pilot = 4)))
    @test isnothing(NEOs.pilotdistribution(StatisticalRanging(; prior, pilot = 4, broad = 1)))

    # A uniform pilot uses the same ranges as the first draws of the original sample.
    uniform = StatisticalRanging(; domain, prior, trials = 8, pilot = 4, pilot_log_fraction = 0)
    box = diagnostics(shortarcod(od, p, uniform; rng = Xoshiro(32))).box
    @test all(sol.payload.origins[1:uniform.pilot]) do o
        NEOs.insupport(box, (o.u[3], (o.u[6] - o.u[3])/span), ctx)
    end

    # Recover the production density from the physical endpoint draws.
    @test mixed.angles == :gaussian
    adaptive = shortarcod(od, p, mixed; rng = Xoshiro(32), nchunks = 3)
    d = diagnostics(adaptive)
    @test d.pilot.nsigma == 3
    @test d.pilot.accepted == mixed.pilot
    @test d.accepted == mixed.trials - mixed.pilot
    @test !isnothing(d.box)
    @test isnothing(adaptive.payload.logproposal)
    L = [cholesky(Symmetric(NEOs.covariances(od.weights, i))).L for i in idxs]
    norm1 = sqrt(2π) * NEOs.erf(mixed.nsigma/sqrt(2))
    area = (d.box.ρ[2] - d.box.ρ[1]) * (d.box.vρ[2] - d.box.vρ[1])
    empty!(logs)
    for (x, origin) in zip(orbits(adaptive), adaptive.payload.origins)
        u = origin.u
        z = vcat(L[1] \ u[1:2], L[2] \ u[4:5])
        @test maximum(abs, z) <= mixed.nsigma
        density = mixed.broad / (0.0004 * 0.002)
        if NEOs.insupport(d.box, (u[3], (u[6]-u[3])/span), ctx)
            density += (1 - mixed.broad) / area
        end
        density *= exp(-sum(abs2, z)/2) / (norm1^4 * prod(det, L) * span)
        @test origin.logproposal ≈ log(density)
        push!(logs, x.loglikelihood - log(density) - origin.logjac)
    end
    w = exp.(logs .- maximum(logs))
    @test sampleweights(adaptive) ≈ w ./ sum(w)
    serial = shortarcod(od, p, mixed; rng = Xoshiro(32))
    @test serial.payload.origins == adaptive.payload.origins
    @test sampleweights(serial) == sampleweights(adaptive)

    # A crowded upper edge changes only the proposal, even with a fixed
    # domain. Reproduce the replacement batch from the same random stream.
    for seed in (1, 4, 5)
        rng = Xoshiro(seed)
        initial, context, target, proposal =
            NEOs.statisticalranging(od, p, mixed, nothing, nothing, rng, 1, map)
        box = diagnostics(initial).box
        lo, hi = box.ρ
        mass = sum(w for (w, o) in zip(sampleweights(initial), initial.payload.origins)
                   if o.u[3] >= hi - 0.05 * (hi - lo); init = 0.0)
        result = shortarcod(od, p, mixed; rng = Xoshiro(seed), max_range = last(domain.ρ))
        info = diagnostics(result)
        @test info.retries == 0
        @test info.domain == domain
        if hi == last(domain.ρ) || mass < 0.02
            @test isnothing(info.box_retry)
            @test orbits(result) == orbits(initial)
            @test sampleweights(result) == sampleweights(initial)
            continue
        end
        @test info.box_retry.edge_mass ≈ mass
        @test info.box_retry.box == box
        @test info.box.ρ == (lo, min(hi + 0.2 * (hi - lo), last(domain.ρ)))
        @test info.box.vρ == box.vρ
        noise = NEOs.truncated(NEOs.Normal(), -mixed.nsigma, mixed.nsigma)
        batch = NEOs.endpointbatch(rng, proposal, mixed, context, target, p.bwdoffset,
                                   mixed.trials - mixed.pilot, noise, info.box, 1, map)
        @test batch.origins == result.payload.origins
        w = exp.(batch.logweights .- maximum(batch.logweights))
        @test sampleweights(result) ≈ w ./ sum(w)
    end

    # A sparse pilot is discarded even when it cannot narrow the domain.
    sparse = StatisticalRanging(; domain, prior, trials = m.trials, pilot = 2, angles = :uniform)
    fallback = shortarcod(od, p, sparse; rng = Xoshiro(32))
    @test isnothing(diagnostics(fallback).box)
    @test isnothing(diagnostics(fallback).box_retry)
    @test fallback.payload.origins == sol.payload.origins[3:end]

    # Changing only the prior changes the weights, not the draws or the fits.
    other = StatisticalRanging(; domain, prior = CustomPrior(), trials = m.trials, angles = :uniform)
    alt = shortarcod(od, p, other; rng = Xoshiro(32), nchunks = 3)
    @test orbits(alt) == orbits(sol)
    w = sampleweights(sol) .* [exp(-sum(abs2, x.state)) for x in orbits(sol)]
    @test sampleweights(alt) ≈ w ./ sum(w)
    # The range prior is evaluated at the anchor, not at the two draws.
    # Compare the scaled endpoint jets with a separate unscaled propagation.
    plane = FlatRangePrior((0.0001, 5.), (-0.05, 0.05))
    lifted = AttributablePrior(plane; bound = false)
    @test_throws ArgumentError AttributablePrior(prior)
    flat = StatisticalRanging(; domain, prior = lifted, trials = m.trials, angles = :uniform)
    alt = shortarcod(od, p, flat; anchor = 1, rng = Xoshiro(32))
    @test diagnostics(alt).anchor == ctx.anchor
    @test orbits(alt) == orbits(sol)
    w = sampleweights(sol) .* [exp(NEOs.logprior(lifted, x.state, ctx)) for x in orbits(sol)]
    @test sampleweights(alt) ≈ w ./ sum(w)
    @test !isapprox(sampleweights(alt), sampleweights(sol))
    # A missing anchor epoch is a propagation failure, not zero prior density.
    shifted = deepcopy(od)
    t = ctx.anchor
    shifted.tracklets[1] = NEOs.OpticalTracklet(t.observatory, t.timeofday, t.date + Day(30),
        t.ra, t.dec, t.vra, t.vdec, t.mag, t.nobs, t.indices)
    failed = shortarcod(shifted, p, flat; rng = Xoshiro(32))
    @test diagnostics(failed).failures == Dict(:propagation => m.trials)
    @test diagnostics(failed).outside == 0
    shiftedctx = NEOs.ShortArcContext(shifted, p)
    @test NEOs.logdensity(NEOs.OrbitPosterior(lifted), first(orbits(sol)).state,
                          shiftedctx; loglike = 0.) == -Inf
    outside = BoundedCartesianPrior(rmin = 4., rmax = 5., vmax = 1.)
    none = shortarcod(od, StatisticalRanging(; domain, prior = outside, trials = 3);
                      rng = Xoshiro(32))
    @test diagnostics(none).status == :no_solution
    @test diagnostics(none).outside == 3
    @test isnothing(sampleweights(none))
    @test isnothing(diagnostics(none).edge_mass)
    @test diagnostics(none).retries == 0

    # Two accepted singleton observations at different stations suffice.
    data = read_optical_mpc80(joinpath(@__DIR__, "data", "2024BX1.txt"))[1:16]
    problem = ODProblem(newtonian!, data; debias = ZeroDebiasing)
    for i in setdiff(eachindex(data), [2, 15])
        setoutlier!(problem.weights, i, true)
    end
    maskedctx = NEOs.ShortArcContext(problem, p)
    @test isnothing(maskedctx.anchor)
    @test_throws ArgumentError shortarcod(problem, p, flat)
    masked = shortarcod(problem, p, m; rng = Xoshiro(22), nominal = MinimumChiSquare())
    @test diagnostics(masked).mask == [2, 15]
    @test !isempty(orbits(masked))
    @test nominalorbit(masked) == argmin(x -> x.chi2, orbits(masked))
    for x in orbits(masked)
        l = NEOs.loglikelihood(NEOs.OpticalGaussian(), x.state, maskedctx)
        @test x.loglikelihood ≈ l atol = 1e-4
    end
    @test epoch(masked) == (dtutc2jdtdb(date(data[2])) + dtutc2jdtdb(date(data[15]))) / 2
end

@testset "Guided endpoint errors" begin
    # The midpoint crosses RA zero and is displaced by (+1, -2) sigma
    # from the straight line through two equally precise endpoints.
    psv = """
    # version=2022
    trkSub|mode|stn|obsTime|ra|dec|rmsRA|rmsDec|trkID
    TEST|CCD|F52|2024-01-01T06:00:00Z|359.9990|0.0000|0.36|0.36|first
    TEST|CCD|F52|2024-01-01T06:10:00Z|0.0001|-0.0002|0.36|0.36|first
    TEST|CCD|F52|2024-01-01T06:20:00Z|0.0010|0.0000|0.36|0.36|first
    """
    data = NEOs.parse_optical_ades(psv)
    problem = ODProblem(newtonian!, data; weights = SourceWeights, debias = ZeroDebiasing)
    domain = FlatRangePrior((0.9, 1.1), (-0.01, 0.01))
    prior = BoundedCartesianPrior(rmin = 0.1, rmax = 10., vmax = 1.)
    opts = (; domain, prior, trials = 64, maxiter = 15)
    method = StatisticalRanging(; opts..., angles = :guided)
    p = Parameters(method; threads = false)
    ctx = NEOs.ShortArcContext(problem, p)
    proposal = NEOs.endpointproposal(ctx, method)
    sol = shortarcod(problem, p, method; rng = Xoshiro(39))
    @test !isempty(orbits(sol))
    @test diagnostics(sol).angles == :guided
    @test diagnostics(sol).accepted + diagnostics(sol).outside == method.trials
    # The midpoint adds [I/2 I/2] to the whitened design matrix.
    eye = Matrix{Float64}(I, 2, 2)
    guided = NEOs.MvNormal([-1, 2, -1, 2] / 3, I - [eye eye; eye eye] / 6)
    independent = NEOs.MvNormal(zeros(4), Matrix{Float64}(I, 4, 4))
    logs = Float64[]
    for (x, o) in zip(orbits(sol), sol.payload.origins)
        z = NEOs.endpointcoordinates(proposal, o.u)[[1, 2, 4, 5]]
        @test maximum(abs, z) <= 5
        l = proposal.logproposal + log(0.9 * exp(NEOs.logpdf(guided, z)) +
                                       0.1 * exp(NEOs.logpdf(independent, z)))
        @test o.logproposal ≈ l atol = 1e-7
        push!(logs, x.loglikelihood - l - o.logjac)
    end
    w = exp.(logs .- maximum(logs))
    @test sampleweights(sol) ≈ w ./ sum(w) rtol = 1e-7
    tight = StatisticalRanging(; opts..., angles = :guided, nsigma = 1)
    limited = shortarcod(problem, p, tight; rng = Xoshiro(39))
    @test 0 < diagnostics(limited).outside < method.trials
    @test all(o -> maximum(abs, NEOs.endpointcoordinates(proposal, o.u)[[1, 2, 4, 5]]) <= 1,
              limited.payload.origins)

    # Reconstruct the conditional proposal from the pilot, without a range box.
    m = StatisticalRanging(; opts..., angles = :guided, pilot = 16, broad = 1.)
    result, context, target, prop =
        NEOs.statisticalranging(problem, p, m, nothing, nothing, Xoshiro(39), 1, map)
    @test diagnostics(result).angles == :guided
    guide = NEOs.angularguide(context, prop)
    pilot = NEOs.endpointbatch(Xoshiro(39), prop, m, context, target, p.bwdoffset, m.pilot,
                               NEOs.Uniform(-3., 3.), nothing, 1, map; guide)
    points = [NEOs.endpointcoordinates(prop, o.u) for o in pilot.origins]
    X = stack(x -> [x[3], 1., x[6]], points)
    B = (stack(last, pilot.scores) .* X[1:1, :]) / X
    @test norm(B[:, 2:3]) > 0
    empty!(logs)
    for (x, o) in zip(orbits(result), result.payload.origins)
        y = NEOs.endpointcoordinates(prop, o.u)
        z = y[[1, 2, 4, 5]]
        μ = B * [y[3], 1., y[6]] / y[3]
        l = prop.logproposal + log(0.9 * exp(NEOs.logpdf(NEOs.MvNormal(μ, guide.Σ), z)) +
                                   0.1 * exp(NEOs.logpdf(independent, z)))
        @test o.logproposal ≈ l atol = 1e-9
        push!(logs, x.loglikelihood - l - o.logjac)
    end
    w = exp.(logs .- maximum(logs))
    @test sampleweights(result) ≈ w ./ sum(w)

    # A pilot at a single range and rate cannot determine the coefficients.
    singular = (; pilot.scores, origins = fill(first(pilot.origins), length(pilot.scores)))
    fixed = NEOs.angularnoise(guide, singular, prop)
    @test NEOs.logpdf(fixed, zeros(4)) ≈ NEOs.logpdf(NEOs.angularnoise(guide, nothing, prop), zeros(4))

    # A midpoint displaced by -12 sigma guides both endpoint errors to
    # +4 sigma in declination. These draws contribute to the final sample.
    shifted = NEOs.parse_optical_ades(replace(psv, "-0.0002" => "-0.0012"))
    offset = ODProblem(newtonian!, shifted; weights = SourceWeights, debias = ZeroDebiasing)
    wide = StatisticalRanging(; opts..., angles = :guided, pilot = 16)
    tail = shortarcod(offset, p, wide; rng = Xoshiro(39))
    @test diagnostics(tail).pilot.nsigma == 3
    @test diagnostics(tail).angles == :guided
    @test any(zip(tail.payload.origins, sampleweights(tail))) do (o, w)
        z = NEOs.endpointcoordinates(proposal, o.u)
        w > 0 && 3 < z[2] <= 5 && 3 < z[5] <= 5
    end
    narrow = StatisticalRanging(; opts..., angles = :guided, pilot = 16, nsigma = 2)
    @test diagnostics(shortarcod(offset, p, narrow; rng = Xoshiro(39))).pilot.nsigma == 2

    # At small ranges diurnal parallax bends the apparent path. Only
    # the nearby pilot should revert to independent endpoint errors.
    for (ρ, angles) in ((1., :guided), (0.002, :gaussian))
        box = FlatRangePrior((0.9ρ, 1.1ρ), (-1e-5, 1e-5))
        settings = (; opts..., domain = box, pilot = 32)
        m = StatisticalRanging(; settings..., angles = :guided)
        result = shortarcod(problem, p, m; rng = Xoshiro(39), nchunks = 3)
        info = diagnostics(result)
        @test info.pilot.accepted == m.pilot
        @test info.angles == angles
        @test info.accepted > 0
        direct = shortarcod(problem, p, StatisticalRanging(; settings...); rng = Xoshiro(39))
        @test info.box == diagnostics(direct).box
        if angles == :gaussian
            @test result.payload.origins == direct.payload.origins
            @test sampleweights(result) == sampleweights(direct)
        else
            @test result.payload.origins != direct.payload.origins
        end
    end

    # The endpoint errors can give distinct starting orbits even when
    # only a few draws fit a displaced middle observation.
    shifted = replace(psv, "0.0001|-0.0002" => "0.0008|0.0000")
    offset = ODProblem(newtonian!, NEOs.parse_optical_ades(shifted);
                       weights = SourceWeights, debias = ZeroDebiasing)
    mc = MCMCRanging(; opts..., trials = 512, pilot = 32, nsigma = 5,
                     chains = 2, draws = 20, warmup = 3)
    retried = shortarcod(offset, p, mc; rng = Xoshiro(111))
    d = diagnostics(retried).initial
    @test d.guided_retry.gaussian < 0.01 * (mc.initial.trials - mc.initial.pilot)
    @test d.angles == :guided
    @test d.effective == d.guided_retry.candidate > d.guided_retry.gaussian
    @test !isnothing(retried.payload.chains)
    @test isnothing(diagnostics(shortarcod(problem, p, mc; rng = Xoshiro(111))).initial.guided_retry)

    # Neither an excluded middle position nor a separate tracklet guides the draws.
    setoutlier!(problem.weights, 2, true)
    split = replace(psv, "0.0010|0.0000|0.36|0.36|first" => "0.0010|0.0000|0.36|0.36|second")
    other = ODProblem(newtonian!, NEOs.parse_optical_ades(split); debias = ZeroDebiasing)
    for od in (problem, other)
        direct = shortarcod(od, p, StatisticalRanging(; opts...); rng = Xoshiro(39))
        fallback = shortarcod(od, p, method; rng = Xoshiro(39))
        @test diagnostics(fallback).angles == :gaussian
        @test fallback.payload.origins == direct.payload.origins
        @test sampleweights(fallback) == sampleweights(direct)
    end
end

@testset "Ranging domain extension" begin
    # Two endpoints and no bound-orbit constraint leave the range poorly
    # determined. The upper edge retains mass even after several retries.
    pair = ODProblem(newtonian!, obs[[1, 4]]; debias = ZeroDebiasing)
    domain = FlatRangePrior((0.0001, 5.), (-0.05, 0.05))
    prior = AttributablePrior(domain; bound = false)
    m = StatisticalRanging(; prior, trials = 128, maxiter = 15)
    p = Parameters(m; threads = false)
    @test_throws ArgumentError shortarcod(pair, p, m; max_range = 4.)
    @test_throws ArgumentError shortarcod(pair, p, m; max_range = Inf)
    @test_throws ArgumentError shortarcod(pair, p, StatisticalRanging(prior = CustomPrior());
                                         max_range = 10.)
    rng = Xoshiro(89)
    fixed = shortarcod(pair, p, m; rng, max_range = 5.)
    d = diagnostics(fixed)
    @test d.domain == domain
    @test d.retries == 0
    @test d.edge_mass >= 0.01
    @test d.edge_mass ≈ sum(w for (w, o) in zip(sampleweights(fixed), fixed.payload.origins)
                            if o.u[3] >= 4.5)

    # The second fit uses fresh draws from the same stream. Neither the
    # weights nor the nominal selection should include the discarded fit.
    wider = FlatRangePrior((0.0001, 7.), domain.vρ)
    direct = StatisticalRanging(; domain = wider, prior = AttributablePrior(wider; bound = false),
                                 trials = m.trials, maxiter = m.maxiter)
    ref = shortarcod(pair, p, direct; rng)
    @test diagnostics(ref).retries == 0
    sol = shortarcod(pair, p, m; rng = Xoshiro(89), max_range = 7., nominal = MinimumChiSquare())
    @test diagnostics(sol).retries == 1
    @test diagnostics(sol).method == direct
    @test orbits(sol) == orbits(ref)
    @test sampleweights(sol) == sampleweights(ref)
    @test nominalorbit(sol) == argmin(x -> x.chi2, orbits(ref))
    @test any(o -> o.u[3] > 5, sol.payload.origins)

    auto = shortarcod(pair, p, m; rng = Xoshiro(89))
    d = diagnostics(auto)
    @test d.retries == 3
    @test d.domain == d.method.prior.prior == FlatRangePrior((0.0001, 40.), domain.vρ)
    @test d.edge_mass >= 0.01
    @test m.domain == domain

    # Equivalent flat priors must extend over the same range and draw the same orbits.
    power = AttributablePrior(PowerLawRangePrior(domain, 0); bound = false)
    same = StatisticalRanging(; prior = power, trials = m.trials, maxiter = m.maxiter)
    extended = shortarcod(pair, p, same; rng = Xoshiro(89))
    @test diagnostics(extended).domain == d.domain
    @test orbits(extended) == orbits(auto)
    @test sampleweights(extended) == sampleweights(auto)
    @test MCMCRanging(; prior = power) == MCMCRanging(; prior)
    @test AttributableMCMC(; prior = power) == AttributableMCMC(; prior)
    logrange = AttributablePrior(PowerLawRangePrior(domain, -1))
    @test NEOs.ranginglimits(StatisticalRanging(prior = logrange)) == (domain, false)

    # Rebuild the initial proposal on the new domain, preserving the
    # angular limits, chain settings and the bound-orbit flag.
    opts = (; chains = 2, draws = 20, warmup = 3, maxfailures = 2, nsigma = 2.5, extend = false)
    init = (; trials = 64, pilot = 8, broad = 0.3, angles = :uniform, maxiter = 10, tol = 1e-6)
    mc = MCMCRanging(; prior, opts..., init...)
    @test mc.initial.pilot_log_fraction == 0
    sr = StatisticalRanging(; prior, init..., pilot_log_fraction = 0.5)
    @test NEOs.withdomain(sr, wider) ==
          StatisticalRanging(; domain = wider, prior = direct.prior, init..., pilot_log_fraction = 0.5)
    @test NEOs.withdomain(mc, wider) ==
          MCMCRanging(; domain = wider, prior = direct.prior, opts..., init...)
    grid = MOVGrid(size = (8, 8), refine = false)
    attr = AttributableMCMC(; prior, grid, opts...)
    @test NEOs.withdomain(attr, wider) ==
          AttributableMCMC(; domain = wider, prior = direct.prior, grid, opts...)
end

@testset "MCMC ranging" begin
    domain = FlatRangePrior((0.0008, 0.0012), (-0.003, -0.001))
    prior = BoundedCartesianPrior(rmin = 0.1, rmax = 10., vmax = 1.)
    @test_throws ArgumentError MCMCRanging(; prior, chains = 1)
    @test_throws ArgumentError MCMCRanging(; prior, draws = 9)
    @test_throws ArgumentError MCMCRanging(; prior, warmup = -1)
    @test_throws ArgumentError MCMCRanging(; prior, maxfailures = -1)
    @test_throws ArgumentError MCMCRanging(prior = domain)

    # Nearly collinear starts can fail at either covariance factorization.
    z = [[1., 0.7], [-1., -0.7], [0., 1e-10], [0., -1e-10]]
    @test isnothing(NEOs.chainproposal(z, fill(0.25, 4), 2, 1))

    # Six points cannot span the six-dimensional proposal.
    sparse = MCMCRanging(; prior, domain, trials = 6, pilot = 0)
    @test sparse.initial.nsigma == 3
    p = Parameters(sparse; threads = false)
    failed = shortarcod(od, p, sparse; rng = Xoshiro(32))
    @test diagnostics(failed).status == :initialization_failed
    @test isnothing(diagnostics(failed).first_attempt)
    @test !diagnostics(failed).extended
    @test isnothing(failed.payload.chains)
    @test isnothing(sampleweights(failed))

    # Deliberately short chains should be available for inspection only.
    settings = (; prior, domain, trials = 128, pilot = 0, chains = 2, warmup = 3)
    m = MCMCRanging(; settings..., draws = 20)
    sol = shortarcod(od, p, m; rng = Xoshiro(32))
    info = diagnostics(sol)
    @test info.status == :nonconverged
    @test info.extended
    @test isnothing(info.edge_mass)
    @test info.retries == 0
    @test isnothing(info.first_attempt)
    @test !info.stats.converged
    @test length(info.stats.rhat) == 8
    @test info.initial.measure == :cartesian_posterior
    @test isempty(orbits(sol))
    @test isnothing(sampleweights(sol))
    @test isnothing(nominalorbit(sol))
    @test length(sol.payload.chains) == m.chains
    ctx = NEOs.ShortArcContext(od, p)
    proposal = NEOs.endpointproposal(ctx, m.initial)
    for c in sol.payload.chains
        @test length(c.samples) == length(c.accepted) == 2 * m.draws
        @test all(i -> c.accepted[i] || c.samples[i] == c.samples[i-1], 2:length(c.samples))
        # The prior is constant. Keep the endpoint Jacobian, but not the
        # importance correction for the initial statistical ranging draws.
        @test all(x -> x.logdensity ≈ x.loglikelihood - x.logjac, c.samples)
        @test all(x -> NEOs.insupport(domain, (x.z[3], x.z[6]), ctx), c.samples)
        u = NEOs.endpointvalues(proposal, first(c.samples).z)
        @test NEOs.endpointcoordinates(proposal, u) ≈ first(c.samples).z
    end
    # Changing the block and chunk boundaries must not change the trajectory.
    fixed = MCMCRanging(; settings..., draws = 2 * m.draws, extend = false)
    batched = shortarcod(od, p, fixed; rng = Xoshiro(32), nchunks = 2)
    @test !diagnostics(batched).extended
    @test sol.payload.chains == batched.payload.chains
    @test isequal(info.stats, diagnostics(batched).stats)

    # A narrow prior at the near end of a wide search can leave too few
    # accepted draws for a pilot uniform in range.
    near = AttributablePrior(FlatRangePrior((0.0008, 0.0012), (-0.02, 0.02)); bound = false)
    wide = FlatRangePrior((0.0008, 5.), domain.vρ)
    retry = MCMCRanging(prior = near, domain = wide, trials = 512, pilot = 256,
                        chains = 2, draws = 20, warmup = 3)
    retried = shortarcod(od, p, retry; rng = Xoshiro(32))
    d = diagnostics(retried)
    @test d.first_attempt.pilot.accepted < 4
    @test d.initial.pilot.accepted >= 4
    @test !isnothing(d.initial.box)
    @test d.initial.method == retry.initial
    @test d.status == :nonconverged
    @test length(retried.payload.chains) == retry.chains

    # Even with a full pilot, concentrated weights can give several chains
    # the same starting orbit. Retry once, without relaxing the checks.
    opts = (; prior, domain, trials = 48, pilot = 32, chains = 16, draws = 20, warmup = 0)
    crowded = shortarcod(od, p, MCMCRanging(; opts...); rng = Xoshiro(32))
    d = diagnostics(crowded)
    @test d.first_attempt.pilot.accepted == opts.pilot
    @test d.first_attempt.accepted == opts.chains
    @test d.status == :initialization_failed
    @test isnothing(sampleweights(crowded))

    # A pilot cannot narrow a proposal drawn entirely from the full domain.
    full = shortarcod(od, p, MCMCRanging(; opts..., broad = 1.0); rng = Xoshiro(32))
    @test diagnostics(full).status == :initialization_failed
    @test isnothing(diagnostics(full).first_attempt)

    # Do not repeat an already log-uniform pilot.
    logpilot = MCMCRanging(; opts..., pilot_log_fraction = 1)
    @test NEOs.pilotdistribution(logpilot.initial) == NEOs.LogUniform(domain.ρ...)
    failed = shortarcod(od, p, logpilot; rng = Xoshiro(32))
    @test diagnostics(failed).status == :initialization_failed
    @test isnothing(diagnostics(failed).first_attempt)
end

@testset "Attributable proposals" begin
    ctx = NEOs.ShortArcContext(od, params)
    trk = ctx.anchor
    A = NEOs.RangingFrame(trk, NEOs.observerstates(date(trk), observatory(trk), params)...,
                          params.bwdoffset)
    # A known inverse-range signal, with fixed angular errors at every node.
    C = 1e-8 * Matrix{Float64}(I, 4, 4)
    nodes = [(; z = NEOs.SVector(trk.ra, 0., 0.01/ρ, v/ρ, ρ, v), covariance = C)
             for ρ in (0.1, 0.2, 0.3, 0.6, 1., 2.) for v in (-0.01, 0., 0.01)]
    z = [NEOs.chaincoordinates(A, n.z) for n in nodes]
    w = fill(1 / length(z), length(z))
    trend = NEOs.angulartrend(z, w)
    y = [x - trend(x) for x in z]
    @test all(x -> norm(x[1:4]) < 1e-12, y)
    @test all(i -> y[i][5:6] == z[i][5:6], eachindex(z))
    @test isnothing(NEOs.angulartrend(z[1:6], w[1:6]))
    @test isnothing(NEOs.angulartrend(repeat(z[1:3], 4), fill(1/12, 12)))

    setup = NEOs.chainproposal(A, (; nodes, masses = w), 4)
    @test setup.starts == NEOs.chainproposal(z, w, 4, 5; angular = C).starts
    # The midpoint in log range separates the first three ranges from the rest.
    components = map((1:18, 1:9, 10:18)) do idx
        μ, Σ = NEOs.chainmoments(y[idx], fill(1 / length(idx), length(idx)), C)
        NEOs.MvNormal(collect(μ), Symmetric(1.25^2 * Σ))
    end
    mixture = NEOs.MixtureModel(collect(components))
    rng = Xoshiro(42)
    x = first(setup.starts)
    steps = [setup.move(rng, x) for _ in 1:32]
    @test any(s -> s.kernel == :walk, steps)
    @test any(s -> s.kernel == :independent, steps)
    for s in steps
        if s.kernel == :walk
            @test s.logforward == s.logreverse == 0
        else
            @test s.logforward ≈ NEOs.logpdf(mixture, s.z - trend(s.z))
            @test s.logreverse ≈ NEOs.logpdf(mixture, x - trend(x))
        end
    end
end

@testset "Orbital population prior" begin
    q, e, i, H = [0., 1., 3.], [0., 1.], [0., 180.], [20., 24., 25.5]
    counts = reshape([4., 8., 1.5, 0.], 2, 1, 1, 2)
    model = OrbitalPopulation(q, e, i, H, counts)
    @test_throws DimensionMismatch OrbitalPopulation(q, e, i, [20., 30.], counts)
    @test_throws ArgumentError OrbitalPopulation(q, e, i, reverse(H), counts)
    @test_throws ArgumentError OrbitalPopulation(q, e, i, H, -counts)
    @test_throws ArgumentError PopulationPrior(model; sigma = 0)
    @test_throws ArgumentError PopulationPrior(model; V = NaN)
    @test_throws ArgumentError SystematicRanging(prior = PopulationPrior(model))

    # The first q cell has constant density in H. The second is twice
    # as wide in q and has no objects in the faint bin.
    marginal = PopulationPrior(model)
    finite = PopulationPrior(model; V = 18., overflow = false)
    density(p, q, h) = exp(NEOs.logpopulationdensity(p, q, 0.2, 10., h))
    @test density(marginal, 0.5, nothing) ≈ 5.5 / π
    @test density(marginal, 1., nothing) ≈ 4 / π
    @test density(marginal, 4., nothing) == 0
    @test density(finite, 0.5, 25.5) ≈ 0.5 / π
    @test density(finite, 0.5, 30.) < 1e-16
    @test isfinite(NEOs.logpopulationdensity(finite, 0.5, 0.2, 10., 60.))

    domain = FlatRangePrior((0.0008, 0.0012), (-0.003, -0.001))
    prior = PopulationPrior(model; domain, V = 18.)
    @test density(prior, 0.5, 30.) ≈ 1 / π
    @test density(prior, 1.5, 30.) < 1e-16
    @test density(prior, 0.5, 24.) ≈ 1 / π

    # Move the common epoch far enough from the anchor to resolve the
    # change in phase volume under velocity-dependent accelerations.
    m = ProfileRanging(; prior = marginal, nsigma = 10)
    p = Parameters(m; threads = false, fwdoffset = 3.1)
    problem = ODProblem(gravityonly!, obs; debias = ZeroDebiasing)
    ctx = NEOs.ShortArcContext(problem, p)
    ctx = NEOs.ShortArcContext(problem, p, ctx.anchor, ctx.jd + 3, ctx.idxs)
    A = NEOs.AdmissibleRegion(ctx.anchor, p)
    z = [NEOs.attributable(A)[1:4]; 0.001; -0.002]
    frame = NEOs.RangingFrame(ctx)
    score = NEOs.attributablescore(ctx, frame, NEOs.endpointproposal(ctx, m.initial), m)
    fit = score(NEOs.chaincoordinates(frame, z))
    # Compare each chart to the population density at the common epoch,
    # not just to each other. Only the anchor chart needs the forward map.
    lp = NEOs.logpopulation(marginal, fit.state, ctx, NEOs.attr2bary(A, z), z[5],
                            NEOs.topounit(z[1], z[2]))
    @test NEOs.logprior(marginal, fit.state, ctx) ≈ lp atol = 1e-10
    lj = NEOs.logabsdetjac(A, z, ctx) + log(z[5]) - log(cos(z[2]))
    @test fit.logdensity - fit.loglikelihood ≈ lp + lj atol = 1e-10

    # Put H at the last bin edge, first at opposition and then near
    # inferior conjunction. Half of the photometric likelihood lies in
    # the bin. Use the Sun at emission and the observer at reception.
    table = OrbitalPopulation([0., 3.], e, i, [20., 25.5], ones(1, 1, 1, 1))
    base = PopulationPrior(table)
    ctx = NEOs.ShortArcContext(od, params)
    frame = NEOs.RangingFrame(ctx)
    ρ = 0.1
    te = dtutc2jdtdb(date(ctx.anchor)) - ρ / NEOs.c_au_per_day
    ctx = NEOs.ShortArcContext(od, params, ctx.anchor, te, ctx.idxs)
    R = (frame.observer + frame.sun - params.eph_su(te - NEOs.JD_J2000))[1:3]
    for n in (normalize(R), -normalize(R + [0., 0., 0.1]))
        z = [atan(n[2], n[1]), asin(n[3]), 0., 0., ρ, 0.]
        x = NEOs.attr2bary(frame, z)
        r = norm(R + ρ * n)
        V = dot(n, R) > 0 ? 25.5 + 5log10(r * ρ) : apparentmagnitude(25.5, r, ρ, norm(R))
        phot = PopulationPrior(table; V, overflow = false)
        @test NEOs.logprior(phot, x, ctx) - NEOs.logprior(base, x, ctx) ≈ log(0.5 / 5.5)
        @test NEOs.populationcorrection(phot, ctx, frame, z, x, x) -
              NEOs.populationcorrection(base, ctx, frame, z, x, x) ≈ log(0.5 / 5.5)
    end

    # Both importance samplers should recover the same density ratio
    # on identical proposals, including the range and light-time factors.
    for sampler in (StatisticalRanging, ProfileRanging)
        opts = (; domain, trials = 16)
        m = sampler(; opts..., prior)
        p = Parameters(m; threads = false)
        ctx = NEOs.ShortArcContext(od, p)
        flat = sampler(; opts..., prior = AttributablePrior(domain))
        a = shortarcod(od, p, m; rng = Xoshiro(32))
        b = shortarcod(od, p, flat; rng = Xoshiro(32))
        @test !isempty(orbits(a))
        @test orbits(a) == orbits(b)
        lp = [NEOs.logprior(prior, o.state, ctx) - NEOs.logprior(flat.prior, o.state, ctx)
              for o in orbits(a)]
        @test sampleweights(a) ≈ normalize(sampleweights(b) .* exp.(lp .- maximum(lp)), 1) rtol = 1e-6
        @test_throws ArgumentError shortarcod(od, p, m; max_range = 2.)
    end

    # Short chains suffice to check each coordinate change without
    # requiring convergence or using their samples for prediction.
    opts = (; domain, prior, chains = 2, draws = 20, warmup = 3, extend = false)
    grid = MOVGrid(size = (8, 8), refine = false)
    for m in (AttributableMCMC(; opts..., grid), MCMCRanging(; opts..., trials = 80, pilot = 0))
        p = Parameters(m; threads = false)
        ctx = NEOs.ShortArcContext(od, p)
        sol = shortarcod(od, p, m; rng = Xoshiro(32))
        @test length(sol.payload.chains) == 2
        for chain in sol.payload.chains
            x = first(chain.samples)
            lj = if m isa AttributableMCMC
                z = NEOs.physicalcoordinates(ctx, x.z)
                A = NEOs.AdmissibleRegion(ctx.anchor, p)
                NEOs.logabsdetjac(A, z, ctx) + log(z[5]) - log(cos(z[2]))
            else
                -x.logjac
            end
            @test x.logdensity - x.loglikelihood ≈ NEOs.logprior(prior, x.state, ctx) + lj atol = 1e-6
        end
    end
end

@testset "Attributable MCMC" begin
    domain = FlatRangePrior((0.0008, 0.0012), (-0.003, -0.001))
    prior = AttributablePrior(domain; bound = false)
    @test_throws ArgumentError AttributableMCMC(prior = domain)
    @test_throws ArgumentError AttributableMCMC(nsigma = 0)
    @test_throws ArgumentError AttributableMCMC(chains = 1)
    grid = MOVGrid(size = (8, 8), refine = false)
    m = AttributableMCMC(; domain, prior, grid, chains = 2, draws = 20, warmup = 3)
    p = Parameters(m; threads = false)
    sol = shortarcod(od, p, m; rng = Xoshiro(32))
    @test diagnostics(sol).status == :nonconverged
    @test diagnostics(sol).extended
    @test isnothing(diagnostics(sol).edge_mass)
    @test diagnostics(sol).retries == 0
    @test isnothing(sampleweights(sol))
    @test isempty(orbits(sol))
    @test length(diagnostics(sol).stats.rhat) == 8
    @test length(sol.payload.chains) == m.chains
    batched = shortarcod(od, p, m; rng = Xoshiro(32), nchunks = 2)
    @test sol.payload.chains == batched.payload.chains

    ctx = NEOs.ShortArcContext(od, p)
    A = NEOs.AdmissibleRegion(ctx.anchor, p)
    for chain in sol.payload.chains
        @test length(chain.samples) == 2 * m.draws
        x = first(chain.samples)
        @test first(domain.ρ) <= x.first_range <= last(domain.ρ)
        z = NEOs.physicalcoordinates(ctx, x.z)
        @test NEOs.chaincoordinates(ctx, z) ≈ x.z
        wrapped = collect(z)
        wrapped[1] += 2π
        @test NEOs.chaincoordinates(ctx, wrapped) ≈ x.z
        @test NEOs.insupport(domain, (z[5], z[6]), ctx)
        @test NEOs.to_state(A, collect(z), ctx) ≈ x.state
        # Compare with the Cartesian density, including the change from
        # RA rate to east rate and from range to log range.
        lj = NEOs.logabsdetjac(A, z, ctx) + log(z[5]) - log(cos(z[2]))
        @test x.logdensity - x.loglikelihood ≈ NEOs.logprior(prior, x.state, ctx) + lj atol = 1e-7
    end
end

@testset "Short-arc geometry and observation model" begin
    ctx = NEOs.ShortArcContext(od, params)
    @test ctx.anchor == first(od.tracklets)
    @test_throws ArgumentError NEOs.ShortArcContext(od, params; anchor = 2)
    @test ctx.idxs == 1:4
    @test ctx.jd ≈ (dtutc2jdtdb(date(first(obs))) + dtutc2jdtdb(date(last(obs)))) / 2
    A = NEOs.AdmissibleRegion(ctx.anchor, params)
    z = [NEOs.attributable(A)[1:4]; 0.01; -0.002]
    prior = NEOs.FlatRangePrior((0.0, 0.02), (-0.01, 0.01))
    @test NEOs.logprior(prior, z[5:6], ctx) == 0
    @test NEOs.logprior(prior, z, ctx) == -Inf
    @test_throws ArgumentError NEOs.FlatRangePrior((0.1, 0.0), (-0.01, 0.01))
    cart = NEOs.BoundedCartesianPrior(rmin = 0.01, rmax = 10.0, vmax = 1.0)
    model = NEOs.OpticalGaussian()
    target = NEOs.OrbitPosterior(cart)
    @test_throws ArgumentError NEOs.OrbitPosterior(prior)
    @test_throws ArgumentError SystematicRanging(prior = cart)
    @test_throws DimensionMismatch NEOs.logdensity(target, z[1:5], ctx)
    @test NEOs.logdensity(target, fill(NaN, 6), ctx) == -Inf
    @test NEOs.logdensity(target, A, zeros(6), ctx) == -Inf
    @test NEOs.logdensity(target, A, [0., π/2, 0., 0., 1., 0.], ctx) == -Inf
    # Outside the support no likelihood evaluation is needed.
    @test NEOs.logdensity(NEOs.OrbitPosterior(nothing, cart), fill(100., 6), ctx) == -Inf
    @test NEOs.loglikelihood(model, fill(NaN, 6), ctx) == -Inf
    W = NEOs.SMatrix{2, 2}(4.0, 1.0, 1.0, 2.0)
    r = NEOs.OpticalResidual{Float64, Float64}(1., -2., W, 0., 0.)
    res = fill(r, 4)
    @test NEOs.loglikelihood(model, res, ctx) ≈ 4 * (-4 + log(7)/2 - log(2π))
    @test NEOs.loglikelihood(model, res[1:3], ctx) == -Inf
    res[2] = NEOs.setoutlier(r, true)
    @test NEOs.loglikelihood(model, res, ctx) == -Inf
    other = read_optical_mpc80(joinpath(@__DIR__, "data", "2024BX1.txt"))[15:17]
    two = ODProblem(newtonian!, vcat(obs, other); debias = ZeroDebiasing)
    NEOs.setoutlier!(two.weights, 2, true)
    both = NEOs.ShortArcContext(two, params)
    @test both.idxs == [1, 3, 4, 5, 6, 7]
    @test both.anchor.indices == [1, 3, 4]
    @test NEOs.ShortArcContext(two, params; anchor = 2).anchor.indices == [5, 6, 7]
    @test isfinite(NEOs.loglikelihood(model, NEOs.to_state(A, z, both), both))
    @test NEOs.outliers(two) == [false, true, false, false, false, false, false]
    for f in (newtonian!, sunearthmoon!)
        c = NEOs.ShortArcContext(ODProblem(f, obs; debias = ZeroDebiasing), params)
        x = NEOs.to_state(A, z, c)
        @test NEOs.insupport(cart, x, c)
        l = NEOs.loglikelihood(model, x, c)
        @test isfinite(l)
        @test NEOs.logdensity(target, x, c) == l
        @test NEOs.logdensity(target, x, c; loglike = l) == l
        custom = NEOs.OrbitPosterior(CustomPrior())
        @test NEOs.logdensity(custom, x, c) ≈ l - sum(abs2, x)
        wrapped = copy(z)
        wrapped[1] += 2π
        @test NEOs.to_state(A, wrapped, c) ≈ x
        wrapped[2] = π/2
        @test isnothing(NEOs.to_state(A, wrapped, c))
        # Change the initial range, and hence also the epoch of emission.
        dz = Diagonal([1e-5, 1e-5, 1e-5, 1e-5, 1e-5, 1e-5])
        J = hcat([(NEOs.to_state(A, z + d, c) - NEOs.to_state(A, z - d, c)) / 2e-5
                  for d in eachcol(dz)]...)
        @test NEOs.logabsdetjac(A, z, c) ≈ first(logabsdet(J)) atol = 1e-6
        # The inverse map cancels the Cartesian volume and the variable
        # emission epoch, leaving cos(dec) for direction and for RA rate.
        lifted = AttributablePrior(prior; bound = false)
        @test NEOs.logprior(lifted, x, c) + NEOs.logabsdetjac(A, z, c) ≈
              2log(cos(z[2])) atol = 1e-7
        logflat = NEOs.logprior(lifted, x, c)
        box = FlatRangePrior((0.001, 0.02), prior.vρ)
        power = AttributablePrior(PowerLawRangePrior(box, 2); bound = false)
        @test NEOs.logprior(power, x, c) - logflat ≈ 2log(z[5]) atol = 1e-7
        other = AttributablePrior(FlatRangePrior((0.02, 0.03), (-0.01, 0.01)); bound = false)
        @test NEOs.logprior(other, x, c) == -Inf
        @test NEOs.logprior(AttributablePrior(prior), x, c) ==
              (NEOs.rangebound(x, c) ? logflat : -Inf)
        @test NEOs.logdensity(custom, A, z, c) - NEOs.logdensity(custom, x, c) ≈
              first(logabsdet(J)) atol = 1e-5
    end
end

end
