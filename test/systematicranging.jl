module TestSystematicRanging

using Test, NEOs, Dates, LinearAlgebra
using Random: Xoshiro
using Statistics: mean, cov

const bx1 = read_optical_mpc80(joinpath(@__DIR__, "data", "2024BX1.txt"))[1:8]
const obs = bx1[1:4]
const grid = MOVGrid(size = (4, 4), refine = false)
const domain = FlatRangePrior((0.0008, 0.0012), (-0.003, -0.001))
const pair = ODProblem(newtonian!, obs[1:2]; debias = ZeroDebiasing)
const od = ODProblem(newtonian!, obs; debias = ZeroDebiasing)

@testset "Range-plane density" begin
    @test_throws ArgumentError PowerLawRangePrior(domain, NaN)
    @test_throws ArgumentError PowerLawRangePrior(FlatRangePrior((0., 1.), domain.vρ), -1)
    @test SystematicRanging(; domain, prior = PowerLawRangePrior(domain, 0),
                            sampler = :rejection).prior == domain
    prior = PowerLawRangePrior(domain, -1)
    @test NEOs.logprior(prior, (0.001, -0.002), nothing) ≈ -log(0.001)
    @test NEOs.logprior(prior, (0.001, 0.), nothing) == -Inf
    @test_throws ArgumentError SystematicRanging(samples = 0)
    @test_throws ArgumentError SystematicRanging(broad = 0)
    @test_throws ArgumentError SystematicRanging(sampler = :unknown)
    @test_throws ArgumentError SystematicRanging(proposal_dynamics = nongravs!)
    for sampler in (:raster, :rejection)
        @test_throws ArgumentError SystematicRanging(; sampler, proposal_dynamics = sunearthmoon!)
    end
    @test_throws ArgumentError SystematicRanging(sampler = :rejection, prior = domain)
    @test_throws ArgumentError SystematicRanging(domain = FlatRangePrior((0.,1.), (-1.,1.)))
    for scale in (:linear, :log)
        g = MOVGrid(size = (6, 5), scale = scale)
        method = SystematicRanging(grid = g, domain = domain, bound = false, sampler = :raster)
        sol = shortarcod(pair, method)
        r = sol.payload.raster
        # Two observations can be fitted exactly. With a flat prior the
        # probability of each cell is proportional to its physical area.
        @test length(orbits(sol)) == prod(g.size)
        area = (domain.ρ[2]-domain.ρ[1]) * (domain.vρ[2]-domain.vρ[1])
        @test sum(x.area for x in r.nodes) ≈ area
        @test sampleweights(sol) ≈ [x.area / area for x in r.nodes] rtol = 1e-6
        inner = scale == :linear ? 4/6 : (1.5^(5/6) - 1.5^(1/6)) / 0.5
        @test r.edge ≈ 1 - inner * 3/5 atol = 1e-7
        @test sum(r.probs) ≈ 1
        @test count(>(0), r.probs) == length(r.nodes)
        tilted = SystematicRanging(; grid = g, domain, prior, bound = false, sampler = :raster)
        weighted = shortarcod(pair, tilted)
        masses = [x.area / x.z[5] for x in weighted.payload.raster.nodes]
        @test sampleweights(weighted) ≈ masses ./ sum(masses) rtol = 1e-6
    end
    # Profile weights omit both the MOV area factor and any conditional
    # covariance determinant. Refinement must not count coarse cells twice.
    method = SystematicRanging(grid = MOVGrid(size = (8, 8), adaptive = true),
                               domain = domain, bound = false, sampler = :raster)
    sol = shortarcod(od, method)
    r = sol.payload.raster
    @test !diagnostics(sol).local_proposal
    @test !isempty(orbits(sol))
    @test sum(c.area for (i,c) in enumerate(r.cells) if r.probs[i] > 0) ≈ 8e-7
    logw = [x.orbit.loglikelihood + log(x.area) for x in r.nodes]
    w = exp.(logw .- maximum(logw))
    @test r.masses ≈ w ./ sum(w)
    @test all(x -> r.probs[x.orbit.id] > 0, r.nodes)
    for (x, mass) in zip(r.nodes, r.masses)
        @test r.probs[x.orbit.id] ≈ (1 - method.broad)*mass + method.broad*x.area/8e-7
    end
    single = ODProblem(newtonian!, obs[1:1]; debias = ZeroDebiasing)
    @test diagnostics(shortarcod(single, method)).status == :no_solution
end

@testset "Sampling across the escape boundary" begin
    # With two observations the likelihood is constant. An unbound center
    # next to a bound fit should receive half its proposal density, but no
    # raster mass. Cells farther away retain only the uniform component.
    box = FlatRangePrior(domain.ρ, (-0.04, 0.04))
    g = MOVGrid(size = (4, 8), scale = :linear, refine = false)
    m = SystematicRanging(grid = g, domain = box, conditional = false, samples = 128)
    sol = shortarcod(pair, m; rng = Xoshiro(42))
    r = sol.payload.raster
    ctx = NEOs.ShortArcContext(pair, Parameters(m))
    bound = [NEOs.rangebound(x.orbit.state, ctx) for x in r.nodes]
    @test length(r.nodes) == prod(g.size)
    @test r.masses ≈ bound ./ count(bound) rtol = 1e-6
    weights = Float64.(bound)
    supported = r.nodes[bound]
    for (i, x) in enumerate(r.nodes)
        bound[i] && continue
        if any(y -> abs(x.i - y.i) <= 1 && abs(x.j - y.j) <= 1, supported)
            weights[i] = 0.5
        end
    end
    @test all(in(weights), (0.0, 0.5, 1.0))
    expected = (1 - m.broad) .* weights ./ sum(weights) .+ m.broad / length(weights)
    @test r.probs ≈ expected rtol = 1e-6
    @test diagnostics(sol).accepted == m.samples
    @test all(x -> NEOs.rangebound(x.state, ctx), orbits(sol))
    @test any(p -> weights[p.cell] == 0.5, sol.payload.origins)
    w = [inv(p.density) for p in sol.payload.origins]
    @test sampleweights(sol) ≈ w ./ sum(w) rtol = 1e-6

    # A fine cell touches two coarse cells, one at a corner. Cap the
    # density, not the mass, and use the area of each proposed cell.
    g = MOVGrid(size = (2, 2), scale = :linear)
    cells = vcat(NEOs.movcells(nothing, g, (0., 4., -1., 1.)),
                 NEOs.movcells(nothing, g, (0., 2., -1., 0.)))
    nodes = [(; pass, orbit = (; id)) for (pass, id) in ((1, 3), (1, 4), (2, 8))]
    profile = [(; bound = false, score = -Inf, logdensity = log(10.)),
               (; bound = false, score = -Inf, logdensity = log(1.)),
               (; bound = true, score = log(4.), logdensity = log(4.))]
    logs = [-Inf, -Inf, log(2.)]
    NEOs.boundaryproposals!(logs, cells, nodes, profile)
    @test exp.(logs) ≈ [4., 1., 2.]
end

@testset "Automatic nominal orbit" begin
    @test_throws ArgumentError AutomaticNominal(max_range_fraction = 0)
    @test_throws ArgumentError AutomaticNominal(max_range_fraction = Inf)
    m = SystematicRanging(domain = FlatRangePrior((0.0003, 0.0015), (-0.02, 0.02)),
        sampler = :raster, grid = MOVGrid(size = (6, 6), adaptive = true))
    p = Parameters(m; threads = false)
    rule = AutomaticNominal()
    for (problem, reason) in ((pair, :degrees_of_freedom), (od, :one_tracklet))
        s = shortarcod(problem, p, m; nominal = rule)
        @test !isempty(orbits(s))
        @test isnothing(nominalorbit(s))
        @test s.nominal.status == reason
    end
    single = ODProblem(newtonian!, obs[1:1]; debias = ZeroDebiasing)
    @test shortarcod(single, p, m; nominal = rule).nominal.status == :no_members
    mov = ManifoldOfVariations(; grid)
    @test shortarcod(od, p, mov; nominal = rule).nominal.status == :one_tracklet

    # Add independent parallax from G34 without using later observations.
    data = read_optical_mpc80(joinpath(@__DIR__, "data", "2024BX1.txt"))[1:22]
    problem = ODProblem(newtonian!, data; debias = ZeroDebiasing)
    sol = shortarcod(problem, p, m; nominal = rule)
    h = nominalorbit(sol)
    @test sol.nominal.status == :success
    @test h isa LeastSquaresOrbit
    @test only(sol.nominal.modes).orbit === h
    a = impactassessment(sol, p; days = 0.001)
    d = impactdiagnostics(a, sol, p)
    @test d.nominal_status == :success
    @test d.fit.chi2 ≈ only(sol.nominal.modes).chi2
    @test d.fit.dof == 2length(data) - 6
    @test d.fit.max_sigma ≈ maximum(NEOs.chi, h.ores)
    @test isnothing(d.mcse)
    @test epoch(h) + NEOs.JD_J2000 ≈ epoch(sol) atol = 1e-9 rtol = 0
    @test all(!NEOs.isoutlier, h.ores)
    @test isposdef(Symmetric(NEOs.covariance(h)))
    x = h()[1:3] - p.eph_ea(epoch(h))[1:3]
    @test sol.nominal.score ≈ sqrt(dot(x, NEOs.covariance(h)[1:3, 1:3], x)) / dot(x, x)
    @test 0 < sol.nominal.score < 0.01
    strict = AutomaticNominal(max_range_fraction = 1e-5)
    other = shortarcod(problem, p, m; nominal = strict)
    @test other.nominal.status == :uncertain_range
    @test only(other.nominal.modes).fraction == sol.nominal.score
    @test isnothing(nominalorbit(other))
    @test orbits(other) == orbits(sol)
    @test sampleweights(other) == sampleweights(sol)

    # A masked observation years earlier must not extend the propagation
    # interval of the six-parameter correction.
    old = first(read_optical_mpc80(joinpath(@__DIR__, "data", "2005TM173.txt")))
    masked = ODProblem(newtonian!, vcat(old, data); debias = ZeroDebiasing)
    setoutlier!(masked.weights, 1, true)
    same = shortarcod(masked, p, m; nominal = rule)
    @test diagnostics(same).mask == 2:23
    @test orbits(same) == orbits(sol)
    @test sampleweights(same) == sampleweights(sol)
    @test same.nominal.status == :success
    fit = nominalorbit(same)
    @test fit() ≈ h()
    @test NEOs.covariance(fit) ≈ NEOs.covariance(h)
    @test fit.optical == data
    @test length(fit.ores) == length(data)
    @test covariances(fit) == covariances(h)
    @test NEOs.opticalindices.(fit.tracklets) == NEOs.opticalindices.(h.tracklets)
end

@testset "Competing nominal orbits" begin
    # MPC ADES positions for 2010 BK37. A coarse grid can miss both
    # near-Earth minima even though each passes the range uncertainty cut.
    data = read_optical_ades(joinpath(@__DIR__, "data", "2010BK37.psv"))
    problem = ODProblem(newtonian!, data; weights = SourceWeights)
    method = SystematicRanging(grid = MOVGrid(size = (12, 12), refine = false),
                               sampler = :raster)
    params = Parameters(method; threads = false, order = 12, abstol = 1e-15, maxsteps = 100)
    sol = shortarcod(problem, params, method; nominal = AutomaticNominal())
    @test sol.nominal.status == :multiple_modes
    @test isnothing(nominalorbit(sol))
    modes = sol.nominal.modes
    @test length(modes) == 3
    @test [m.chi2 for m in modes] ≈ [10.670, 12.191, 13.887] atol = 0.01
    earth = params.eph_ea(epoch(sol) - NEOs.JD_J2000)
    @test all(x -> norm(x.state[1:3] - earth[1:3]) > 0.25, orbits(sol))
    @test isnothing(NEOs.rangecomponents(sol, params))
    ranges = [norm(m.orbit()[1:3] - earth[1:3]) for m in modes]
    @test ranges ≈ [0.14759, 2.21302, 0.03683] atol = 0.001
    @test all(m -> m.fraction < 0.1 && isposdef(Symmetric(NEOs.covariance(m.orbit))), modes)
    @test all(m -> m.orbit.optical == data && all(!NEOs.isoutlier, m.orbit.ores), modes)
end

@testset "Profile ranging" begin
    @test_throws ArgumentError ProfileRanging(trials = 0)
    @test_throws ArgumentError ProfileRanging(nsigma = 0)
    @test_throws ArgumentError ProfileRanging(prior = domain)
    @test_throws ArgumentError ProfileRanging(domain = FlatRangePrior((0., 1.), domain.vρ))

    # A mean speed one standard deviation above escape still has bound support.
    model = (; vel = [1., 0., 0.], dv = [1., 0., 0.], escape = 1.,
             gradient = zeros(4), angular = [0.25 0 0 0; 0 0 0 0; 0 0 0 0])
    @test NEOs.boundprobability(model, 0.) == 0.5
    @test NEOs.boundprobability(model, 0.25) ≈ 0.15865525393
    @test NEOs.boundprobability(model, -0.25) ≈ 0.84134474607
    @test NEOs.boundprobability(model, -1.) == 1

    psv = read(joinpath(@__DIR__, "data", "2010BK37.psv"), String)
    data = NEOs.parse_optical_ades(psv)
    problem = ODProblem(newtonian!, data; weights = SourceWeights)
    m = ProfileRanging(trials = 512)
    p = Parameters(m; threads = false, order = 12, abstol = 1e-15, maxsteps = 100)
    # The first eight positions of 2024 BX1 require fitting the angular
    # coordinates below 0.003 au even with the default 5 au upper limit.
    close = ODProblem(newtonian!, bx1; debias = ZeroDebiasing)
    near = shortarcod(close, p, m; rng = Xoshiro(42), max_range = 5)
    @test diagnostics(near).effective > 10
    @test minimum(o -> o.chi2, orbits(near)) < 10

    # Without the escape constraint the rate integral is Gaussian. Put
    # its peak between grid points and reuse the buffer across widths.
    A = NEOs.RangingFrame(NEOs.ShortArcContext(close, p))
    prior = AttributablePrior(m.initial.domain; bound = false)
    unbound = ProfileRanging(; prior).initial
    work = NEOs.profilebuffer(A, unbound)
    for sigma in (1e-4, 1e-5)
        a = (; z = NEOs.SVector(0., 0., 0., 0., 0.0005), sigma, offset = 0.)
        mass = NEOs.rateintegral!(work, A, a, 1., unbound, 1.)
        @test mass ≈ sqrt(2π) * sigma rtol = 1e-4
        y = (1 + unbound.broad) / 2
        v, density = NEOs.profilerate!(work, A, a, 1., unbound, 1.05, y)
        @test v ≈ a.z[5] atol = 0.01sigma
        @test density > 0.3 / sigma
    end

    sol = shortarcod(problem, p, m; rng = Xoshiro(342), max_range = 5)
    info = diagnostics(sol)
    w = sampleweights(sol)
    @test info.accepted == length(w) == length(sol.payload.origins)
    @test info.accepted + info.outside + sum(values(info.failures)) == m.trials
    @test info.effective ≈ 1 / sum(abs2, w)
    ctx = NEOs.ShortArcContext(problem, p)
    @test all(x -> NEOs.rangebound(x.state, ctx), orbits(sol))
    ranges = [o.range for o in sol.payload.origins]
    @test 0 < sum(w[ranges .< 0.07]) < 0.01
    @test 0 < sum(w[0.07 .<= ranges .< 0.72]) < 0.1
    @test sum(w[ranges .>= 0.72]) > 0.9

    # Neither batching nor a different target prior changes the proposal.
    # With a log-uniform prior the weight ratio must be proportional to 1/ρ.
    prior = AttributablePrior(PowerLawRangePrior(info.domain, -1))
    logm = ProfileRanging(; prior, trials = m.trials)
    batches(f, chunks) = fetch.([Threads.@spawn f(chunk) for chunk in chunks])
    other = shortarcod(problem, p, logm; rng = Xoshiro(342), nchunks = 4, mapchunks = batches)
    @test orbits(other) == orbits(sol)
    @test other.payload.origins == sol.payload.origins
    @test sampleweights(other) ≈ normalize(w ./ ranges, 1)

    # Shift the arc to leave room for one 5 au light-time offset, not two.
    shift = NEOs.MINDTTDB + Minute(70) - date(first(data))
    times = (string(date(o)) => string(date(o) + shift) for o in data)
    early = NEOs.parse_optical_ades(replace(psv, times...))
    problem = ODProblem(newtonian!, early; weights = SourceWeights)
    auto = shortarcod(problem, p, m; rng = Xoshiro(342), max_range = 5,
                      nominal = AutomaticNominal())
    @test auto.nominal.status == :success
    @test !isnothing(nominalorbit(auto))
end

@testset "Profile outlier retry" begin
    data = NEOs.parse_optical_ades(read(joinpath(@__DIR__, "data", "2025CF.psv"), String))
    problem = ODProblem(newtonian!, data; weights = SourceWeights, debias = ZeroDebiasing)
    m = ProfileRanging(trials = 512)
    p = Parameters(m; threads = false)
    rng = Xoshiro(582)
    raw = shortarcod(problem, p, m; rng, max_range = 5)
    @test isempty(orbits(raw))
    @test isnothing(diagnostics(raw).outlier)
    @test diagnostics(raw).mask == 1:10

    # Only the second G96 position restores an acceptable fit to this arc.
    sol = shortarcod(problem, p, m; rng = Xoshiro(582), max_range = 5,
                     retry_outlier = true, nominal = MinimumChiSquare())
    info = diagnostics(sol)
    @test info.outlier == 2
    @test info.mask == [1; 3:10]
    @test info.effective > 100
    @test !any(outliers(problem))
    @test nominalorbit(sol).chi2 < 26
    @test NEOs.opticalindices(info.anchor) == [1, 3]

    # The retry continues the original RNG stream and uses a fresh mask.
    setoutlier!(problem.weights, 2, true)
    manual = shortarcod(problem, p, m; rng, max_range = 5)
    @test orbits(sol) == orbits(manual)
    @test sampleweights(sol) == sampleweights(manual)

    # At six observations either of the first two omissions works.
    early = ODProblem(newtonian!, data[1:6]; weights = SourceWeights, debias = ZeroDebiasing)
    ambiguous = shortarcod(early, p, m; rng = Xoshiro(582), max_range = 5, retry_outlier = true)
    @test isnothing(diagnostics(ambiguous).outlier)
    @test diagnostics(ambiguous).mask == 1:6
    other = StatisticalRanging(prior = m.prior)
    @test_throws ArgumentError shortarcod(early, other; retry_outlier = true)
end

@testset "Disconnected raster samples" begin
    data = read_optical_mpc80(joinpath(@__DIR__, "data", "2025NE671.txt"))[7:10]
    problem = ODProblem(newtonian!, data; debias = ZeroDebiasing)
    method = SystematicRanging(sampler = :raster, grid = MOVGrid(size = (24, 12), scale = :log),
                               domain = FlatRangePrior((0.001, 100.0), (-0.01, 0.01)))
    p = Parameters(method; threads = false)
    sol = shortarcod(problem, p, method)
    r = sol.payload.raster
    components = NEOs.rangecomponents(sol, p)
    # Zero-mass nodes are omitted from the sample, not from the raster.
    @test length(orbits(sol)) < length(r.nodes)
    near = [x.z[5] < components.split for x in r.nodes]
    @test min(components.near, components.far) > 0
    @test components.near ≈ sum(r.masses[near])
    @test components.far ≈ sum(r.masses[.!near])

    # Give each sampler the same two-component ensemble, without the raster.
    # The geocentric split differs slightly but separates the same samples.
    for bound in (true, false)
        prior = AttributablePrior(method.domain; bound)
        for sampler in (StatisticalRanging, ProfileRanging, MCMCRanging, AttributableMCMC)
            m = sampler(; domain = method.domain, prior)
            measure = m isa Union{StatisticalRanging, ProfileRanging} ? :cartesian_posterior : :mcmc
            s = ShortArcSolution(sol.dynamics, epoch(sol), orbits(sol),
                                 (; status = :success, measure, method = m);
                                 weights = sampleweights(sol))
            parts = NEOs.rangecomponents(s, p)
            if bound
                @test parts.near ≈ components.near
                @test parts.far ≈ components.far
                @test min(parts.near, parts.far) >= 0.05
            else
                @test isnothing(parts)
            end
        end
    end

    # Reusing the original parameters must still cover the light time of
    # the distant component at the first observation.
    ctx = NEOs.ShortArcContext(problem, p)
    distant = argmax(x -> norm(x.state[1:3]), orbits(sol))
    @test NEOs.loglikelihood(NEOs.OpticalGaussian(), distant.state, ctx) ≈
          distant.loglikelihood atol = 1e-5
    sky = predictsky(sol, observatory(first(data)), [date(first(data))], p)
    @test only(sky.missing_mass) == 0
    @test maximum(x -> x.topocentric, sky.data) > 40

    # On the widened domain, refit even the distant draws with the
    # original dynamics and the full light-time allowance.
    mixed = SystematicRanging(; method.grid, method.domain, proposal_dynamics = sunearthmoon!,
                              samples = 32, conditional = false)
    draws = shortarcod(problem, p, mixed; rng = Xoshiro(42), nchunks = 3,
                       mapchunks = (f, xs) -> map(f, xs))
    @test length(orbits(draws)) == mixed.samples
    far = argmax(x -> norm(x.state[1:3]), orbits(draws))
    @test norm(far.state[1:3]) > 40
    @test NEOs.loglikelihood(NEOs.OpticalGaussian(), far.state, ctx) ≈
          far.loglikelihood atol = 1e-5
end

@testset "Distant component crossing the range limit" begin
    # A slow tracklet near opposition. The second interval starts around
    # 107 au and is still admissible at the heliopause.
    psv = """
    # version=2022
    trkSub|mode|stn|obsTime|ra|dec|mag|band
    SLOW1|CCD|F51|2024-01-20T08:45:00Z|120.000093419|19.999982242|23.0|G
    SLOW1|CCD|F51|2024-01-20T08:55:00Z|120.000031140|19.999994081|23.0|G
    SLOW1|CCD|F51|2024-01-20T09:05:00Z|119.999968860|20.000005919|23.0|G
    SLOW1|CCD|F51|2024-01-20T09:15:00Z|119.999906581|20.000017758|23.0|G
    """
    problem = ODProblem(newtonian!, NEOs.parse_optical_ades(psv); debias = ZeroDebiasing)
    mov = ManifoldOfVariations(; grid)
    p = Parameters(mov; threads = false)
    sol = shortarcod(problem, p, mov)
    A = sol.payload.region
    @test length(NEOs.rangedomain(A)) == 4
    @test last(NEOs.rangedomain(A)) == NEOs.HELIOPAUSE_RADIUS
    @test unique(x.component for x in sol.payload.nodes) == [1, 2]
    @test all(x -> (x.z[5], x.z[6]) in A, sol.payload.nodes)

    method = SystematicRanging(sampler = :raster, grid = MOVGrid(size = (80, 4), refine = false),
                               domain = FlatRangePrior((0.01, 110.0), (-0.002, 0.002)))
    components = NEOs.rangecomponents(shortarcod(problem, p, method), p)
    @test min(components.near, components.far) > 0.05
    @test components.near + components.far ≈ 1
end

@testset "Narrow range minimum" begin
    # The first eight positions of 2024 BX1 constrain a minimum between
    # the cells of a coarse grid. The finer grid already samples it,
    # but the fitted range remains well determined.
    problem = ODProblem(newtonian!, bx1; debias = ZeroDebiasing)
    box = FlatRangePrior((0.0001, 0.003), (-0.02, 0.02))
    opts = (; domain = box, samples = 32, conditional = false)
    coarse = MOVGrid(size = (4, 4), adaptive = true)
    fine = MOVGrid(size = (8, 8), adaptive = true)
    a = shortarcod(problem, SystematicRanging(; opts..., grid = coarse); rng = Xoshiro(42))
    b = shortarcod(problem, SystematicRanging(; opts..., grid = fine); rng = Xoshiro(42))
    @test diagnostics(a).local_proposal
    @test !diagnostics(a).rate_proposal
    @test diagnostics(b).local_proposal
    @test !diagnostics(b).rate_proposal
    @test diagnostics(a).accepted == opts.samples
    r = a.payload.raster
    @test r.best - r.proposal.chi2 > 2log(10)
    @test r.proposal.chi2 < b.payload.raster.best < 1
    dist = b.payload.raster.proposal.dist
    @test sqrt(cov(dist)[1,1]) / 1.5 < 0.1 * mean(dist)[1]
    @test minimum(x -> x.chi2, orbits(a)) < r.best
    # Check the density independently for points from both components.
    μ, C = mean(r.proposal.dist), cov(r.proposal.dist)
    for x in a.payload.origins
        c = r.cells[x.cell]
        @test r.probs[x.cell] > 0
        @test c.left <= x.range <= c.right && c.bottom <= x.rate <= c.top
        d = [x.range, x.rate] - μ
        g = exp(-dot(d, C \ d)/2) / (2π * sqrt(det(C)))
        @test x.density ≈ 0.25 * r.probs[x.cell] / c.area + 0.75 * g
    end
    logw = [x.loglikelihood - log(p.density)
            for (x,p) in zip(orbits(a), a.payload.origins)]
    w = exp.(logw .- maximum(logw))
    @test sampleweights(a) ≈ w ./ sum(w)

    # The lower range limit cuts through the Gaussian. Do not redraw
    # outside points or renumber the surviving proposals.
    clipped = FlatRangePrior((0.00065, 0.003), box.vρ)
    method = SystematicRanging(; grid = coarse, domain = clipped, conditional = false,
                               samples = 24, maxtrials = 24)
    sol = shortarcod(problem, method; rng = Xoshiro(42))
    info = diagnostics(sol)
    @test info.local_proposal && info.exhausted
    @test info.trials == method.maxtrials
    @test 0 < info.outside < info.trials
    points = NEOs.rangeproposals(Xoshiro(42), method, sol.payload.raster, info.trials)
    @test count(p -> p.cell == 0, points) > 0
    @test !isempty(orbits(sol))
    @test all(points[x.id].range == p.range && points[x.id].density == p.density
              for (x,p) in zip(orbits(sol), sol.payload.origins))
end

@testset "Two narrow range minima" begin
    # Reject a singular covariance before ranking the minima or building
    # the mixture. Only the sampling covariance should be broadened.
    fit = (; z = zeros(6), S = 1.0)
    @test isnothing(NEOs.localrangemode((; fit, R = [1.0 0.0; 0.0 0.0])))
    R = [1.0 0.5; 0.0 2.0]
    mode = NEOs.localrangemode((; fit, R))
    @test mode.C ≈ R * R'
    @test cov(mode.dist) ≈ 1.5^2 * mode.C

    # The best raster node for A11Mu7V leads to the more distant
    # solution. The nearer minimum lies outside the refined interval.
    psv = """
    # version=2022
    trkSub|mode|stn|obsTime|ra|dec|rmsRA|rmsDec|rmsCorr
    A11Mu7V|CCD|T05|2026-12-31T10:16:35.900Z|103.38335|47.33215|1.015|0.318|0.137
    A11Mu7V|CCD|T05|2026-12-31T10:19:12.070Z|103.47981|47.33864|1.016|0.322|0.121
    A11Mu7V|CCD|T05|2026-12-31T10:23:45.690Z|103.64562|47.34904|1.039|0.331|0.088
    A11Mu7V|CCD|T05|2026-12-31T10:49:47.830Z|104.59957|47.38095|1.540|0.482|-0.081
    """
    problem = ODProblem(newtonian!, NEOs.parse_optical_ades(psv);
                        weights = SourceWeights, debias = ZeroDebiasing)
    m = SystematicRanging(grid = MOVGrid(size = (24, 24), adaptive = true), samples = 256)
    p = Parameters(m; threads = false, order = 12, abstol = 1e-15, maxsteps = 100)
    sol = shortarcod(problem, p, m; rng = Xoshiro(42))
    r, points = sol.payload.raster, sol.payload.origins
    @test diagnostics(sol).local_proposal
    @test !diagnostics(sol).rate_proposal
    @test length(points) == m.samples
    dist = r.proposal.dist
    components = dist isa NEOs.MixtureModel ? dist.components : (dist,)
    @test length(components) == 2
    @test sort([mean(d)[1] for d in components]) ≈ [0.000262, 0.000518] rtol = 0.01
    near = [x.range < 0.00038 for x in points]
    @test 0.04 < sum(sampleweights(sol)[near]) < 0.20
    for group in (near, .!near)
        @test minimum(x -> x.chi2, orbits(sol)[group]) < 15
    end
    # Both the raster and all local components contribute to every draw.
    @test all(points) do x
        localdensity = mean(NEOs.pdf(d, [x.range, x.rate]) for d in components)
        x.density ≈ 0.25 * r.probs[x.cell] / r.cells[x.cell].area + 0.75 * localdensity
    end

    # A tiny shift of the profile grid used to make the angular fit stall
    # at one or both endpoints of the bracket around the nearer solution.
    ctx = NEOs.ShortArcContext(problem, p)
    A = NEOs.RangingFrame(ctx)
    lo, hi = m.domain.ρ .* (1 + 6e-9)
    ctx, work = NEOs.rangingbuffer(ctx, A, hi, NEOs.OpticalGaussian(), map)
    brackets = Tuple{Float64, Float64}[]
    NEOs.foreachprofileminimum(work, ctx, A, lo, hi, m.domain.vρ, m.maxiter;
                               angular_atol = 1e-3) do a, b
        push!(brackets, minmax(a.z[5], b.z[5]))
    end
    @test any((l < 0.000262 < h) for (l, h) in brackets)
end

@testset "Small range correction" begin
    # The best grid point for CEKNVQ2 leads to a step of about 0.0005
    # sigma. Another line search can fail to decrease chi-square.
    data = read_optical_mpc80(joinpath(@__DIR__, "data", "CEKNVQ2.txt"))
    problem = ODProblem(newtonian!, data; debias = ZeroDebiasing)
    # Center a small grid on the range and rate of the original seed.
    ρ, vρ = 0.02173943, 0.00338542
    box = FlatRangePrior((ρ-0.006, ρ+0.006), (vρ-0.0015, vρ+0.0015))
    g = MOVGrid(size = (3, 3), scale = :linear, adaptive = true)
    m = SystematicRanging(grid = g, domain = box, samples = 32, conditional = false)
    p = Parameters(m; threads = false, order = 12, abstol = 1e-15, maxsteps = 100)
    sol = shortarcod(problem, p, m; rng = Xoshiro(42))
    @test diagnostics(sol).local_proposal
    @test sol.payload.raster.proposal.chi2 ≈ 11.21 atol = 0.01
    @test diagnostics(sol).effective > m.samples / 3
end

@testset "Narrow minimum near a grid point" begin
    # The fitted range of P22mJxw is precise even when the grid resolves
    # one of the two coordinates and the likelihood gain is small.
    data = read_optical_mpc80(joinpath(@__DIR__, "data", "P22mJxw.txt"))
    problem = ODProblem(newtonian!, data; debias = ZeroDebiasing)
    g = MOVGrid(size = (5, 6), scale = :linear, adaptive = true)
    for (dr, dv) in ((0.025, 0.0024), (0.025, 0.0003), (0.0025, 0.0024))
        box = FlatRangePrior((0.111-dr, 0.111+dr), (0.00006-dv, 0.00006+dv))
        m = SystematicRanging(grid = g, domain = box, samples = 64, conditional = false)
        p = Parameters(m; threads = false, order = 12, abstol = 1e-15, maxsteps = 100)
        sol = shortarcod(problem, p, m; rng = Xoshiro(42))
        @test diagnostics(sol).local_proposal
        @test !diagnostics(sol).rate_proposal
        @test diagnostics(sol).accepted == m.samples
        r = sol.payload.raster
        @test 0 < r.best - r.proposal.chi2 < 2log(10)
        @test diagnostics(sol).effective > m.samples / 3
    end

    # Scale the same errors to either side of the 10% limit. The
    # proposal is broadened by 1.5 only after testing the fitted error.
    box = FlatRangePrior((0.086, 0.136), (-0.00234, 0.00246))
    m = SystematicRanging(grid = g, domain = box, samples = 16, conditional = false)
    for (scale, tight) in ((25, true), (35, false))
        weights = CustomWeights(scale^2 .* covariances(problem))
        scaled = ODProblem(newtonian!, data; weights, debias = ZeroDebiasing)
        sol = shortarcod(scaled, m; rng = Xoshiro(42))
        @test diagnostics(sol).local_proposal == tight
        @test !diagnostics(sol).rate_proposal
    end
end

@testset "Unresolved range-rate correlation" begin
    # The 17 K88 positions of Sar2897 admit a long, narrow range of solutions.
    # Only one coarse column survives, but a dense rate profile puts about
    # a quarter of the probability below the refined range interval.
    data = read_optical_mpc80(joinpath(@__DIR__, "data", "Sar2897.txt"))
    problem = ODProblem(newtonian!, data; debias = ZeroDebiasing)
    method = SystematicRanging(grid = MOVGrid(size = (24, 24), adaptive = true),
                               samples = 256, conditional = false)
    params = Parameters(method; threads = false, order = 12, abstol = 1e-15, maxsteps = 100)
    sol = shortarcod(problem, params, method; rng = Xoshiro(42), nominal = AutomaticNominal())
    r, points = sol.payload.raster, sol.payload.origins
    @test sol.nominal.status == :one_tracklet
    @test diagnostics(sol).accepted == method.samples
    @test diagnostics(sol).effective > method.samples / 2
    @test diagnostics(sol).rate_proposal
    @test !diagnostics(sol).local_proposal
    lower = exp10(r.refined[1])
    @test sum(w for (p,w) in zip(points, sampleweights(sol)) if p.range < lower) ≈ 0.25 atol = 0.1

    # Both components must use the same mixture density, including the
    # physical width of each logarithmic range bin.
    d = r.proposal.dist
    masses = diff([0.; d.cdf])
    @test sum(masses) ≈ 1
    for p in points
        c = r.cells[p.cell]
        density = 0.25 * r.probs[p.cell] / c.area
        for (mass, interval, line) in zip(masses, d.ranges, d.lines)
            a, b = extrema(interval)
            a <= p.range < b || continue
            σ = 1.5 * line.sigma
            z = (p.rate - line(p.range)) / σ
            density += 0.75 * mass * exp(-z^2 / 2) / ((b-a) * σ * sqrt(2π))
        end
        @test p.density ≈ density
    end
    logw = [x.loglikelihood - log(p.density) for (x,p) in zip(orbits(sol), points)]
    w = exp.(logw .- maximum(logw))
    @test sampleweights(sol) ≈ w ./ sum(w)
end

@testset "Continuous ranging" begin
    opts = (; grid, domain, samples = 64, bound = false)
    sr = SystematicRanging(; opts...)
    a = shortarcod(pair, sr; rng = Xoshiro(42), nominal = MinimumChiSquare())
    b = shortarcod(pair, sr; rng = Xoshiro(42), nchunks = 3, mapchunks = (f, xs) -> map(f, xs))
    @test orbits(a) == orbits(b)
    @test sampleweights(a) == sampleweights(b)
    @test nominalorbit(a).chi2 == minimum(x -> x.chi2, orbits(a))
    ctx = NEOs.ShortArcContext(pair, Parameters(sr))
    model = NEOs.OpticalGaussian()
    for x in orbits(a)[1:4]
        @test x.loglikelihood ≈ NEOs.loglikelihood(model, x.state, ctx) atol = 1e-4
    end
    @test diagnostics(a).effective ≈ opts.samples rtol = 1e-6
    @test sum(x.chi2 for x in orbits(a)) / opts.samples ≈ 4 atol = 1.5
    @test maximum(sampleweights(a)) ≈ 1 / opts.samples rtol = 1e-6
    @test allunique(x.range for x in a.payload.origins)
    sky = predictsky(a, observatory(first(obs)), [date(last(obs))], Parameters(sr))
    regions = skycontours(sky; draws = 1024, rng = Xoshiro(42))
    @test 0 < regions.areas[1] < regions.areas[2]
    for x in a.payload.origins
        c = a.payload.raster.cells[x.cell]
        @test c.left <= x.range <= c.right && c.bottom <= x.rate <= c.top
        @test x.density ≈ a.payload.raster.probs[x.cell] / c.area
    end
    exact = SystematicRanging(; opts..., sampler = :rejection, conditional = false)
    c = shortarcod(pair, exact; rng = Xoshiro(42))
    @test diagnostics(c).accepted == diagnostics(c).trials == opts.samples
    @test all(x -> x.chi2 < 1e-8, orbits(c))
    @test sampleweights(c) == fill(1/opts.samples, opts.samples)
    for sol in (a, c)
        @test sum(w*x.range for (x,w) in zip(sol.payload.origins, sampleweights(sol))) ≈
            0.001 atol = 6e-5
    end
    bad = SystematicRanging(; grid, domain = FlatRangePrior(domain.ρ, (0.08,0.09)),
                            samples = 4, maxtrials = 5)
    miss = shortarcod(pair, bad; rng = Xoshiro(42))
    @test diagnostics(miss).status == :no_solution
    @test diagnostics(miss).exhausted && diagnostics(miss).trials == 5
    @test diagnostics(miss).prefers_unbound
    @test isempty(orbits(miss)) && isnothing(sampleweights(miss))
end

@testset "Proposal dynamics" begin
    # Uniform proposals on a fixed grid give both models the same draws.
    opts = (; grid, domain, samples = 8, bound = false, broad = 1.)
    sr = SystematicRanging(; opts...)
    mixed = SystematicRanging(; opts..., proposal_dynamics = sunearthmoon!)
    reduced = ODProblem(sunearthmoon!, obs; debias = ZeroDebiasing)
    full = shortarcod(od, sr; timing_sigma = 2, rng = Xoshiro(123))
    pilot = shortarcod(reduced, sr; timing_sigma = 2, rng = Xoshiro(123))
    sol = shortarcod(od, mixed; timing_sigma = 2, rng = Xoshiro(123))
    @test sol.payload.raster.nodes == pilot.payload.raster.nodes
    @test sol.payload.raster.nodes != full.payload.raster.nodes
    @test sol.dynamics === od.dynamics === newtonian!
    @test length(orbits(sol)) == sr.samples
    @test orbits(sol) == orbits(full)
    @test sampleweights(sol) == sampleweights(full)
end

@testset "Refitted proposals" begin
    sr = SystematicRanging(; grid, domain, bound = false, conditional = false,
                           samples = 16, broad = 0.5)
    sol = shortarcod(od, sr; timing_sigma = 2, rng = Xoshiro(123))
    @test diagnostics(sol).timing_sigma == fill(2., length(obs))
    @test diagnostics(sol).accepted == sr.samples
    logw = [x.loglikelihood - log(p.density)
            for (x, p) in zip(orbits(sol), sol.payload.origins)]
    w = exp.(logw .- maximum(logw))
    @test sampleweights(sol) ≈ w ./ sum(w)
    @test all(x -> x.id <= diagnostics(sol).trials, orbits(sol))
    @test_throws ArgumentError predictsky(sol, observatory(obs[end]),
        [date(obs[end]) + Minute(5)], Parameters(sr); conditional_draws = 2)
end

end
