module TestMOV

using Test, NEOs, Dates, LinearAlgebra
using Random: Xoshiro

const params = Parameters(ManifoldOfVariations())
const obs = read_optical_mpc80(joinpath(@__DIR__, "data", "2024BX1.txt"))[1:4]
const od = ODProblem(newtonian!, obs; debias = ZeroDebiasing)

@testset "MOV propagation parameters" begin
    @test params.coeffstol == Inf
    @test params.bwdoffset == params.fwdoffset == 0.007
    @test Parameters().coeffstol == 10.0
    @test Parameters().bwdoffset == Parameters().fwdoffset == 0.5
    method = ManifoldOfVariations()
    p = Parameters(method; coeffstol = 10.0, bwdoffset = 0.01)
    @test (p.coeffstol, p.bwdoffset, p.fwdoffset) == (10.0, 0.01, 0.007)
end

@testset "Conditional angular fit" begin
    for n in (2, 4)
        prob = ODProblem(newtonian!, obs[1:n]; debias = ZeroDebiasing)
        ctx = NEOs.ShortArcContext(prob, params)
        A = NEOs.AdmissibleRegion(ctx.anchor, params)
        work = NEOs.AttributableBuffer(ctx, A)
        fit(r, v; kwargs...) = NEOs.fitattributable!(work, ctx, A, r, v; kwargs...)
        x = fit(0.001, -0.002)
        @test isposdef(Symmetric(x.covariance))
        @test x.z[5] == 0.001 && x.z[6] == -0.002
        @test x.state ≈ NEOs.to_state(A, x.z, ctx)
        @test x.l ≈ NEOs.loglikelihood(NEOs.OpticalGaussian(), x.state, ctx) atol = 1e-5
        @test fit(0.001, -0.002; initial = x.z[1:4]).S ≈ x.S atol = 1e-6
        work.res[1] = NEOs.setoutlier(work.res[1], true)
        @test fit(0.001, -0.002) == :mask
        @test fit(0.001, -0.002).S ≈ x.S
        if n == 2
            @test x.S < 1e-10
        else
            h = 1e-5
            J = hcat((fit(0.001+h, -0.002).z - fit(0.001-h, -0.002).z)[1:4],
                     (fit(0.001, -0.002+h).z - fit(0.001, -0.002-h).z)[1:4]) / (2h)
            @test x.sensitivity ≈ J rtol = 0.01
        end
    end
end

@testset "Optional timing uncertainties" begin
    psv = """
    # version=2022
    trkSub|mode|stn|obsTime|ra|dec|rmsTime|uncTime|precTime
    TEST|CCD|691|2024-01-01T06:00:00Z|12.00|60.00|0.5||10
    TEST|CCD|691|2024-01-01T06:01:00Z|12.02|59.99||5|10
    TEST|CCD|691|2024-01-01T06:02:00Z|12.06|59.98|2||10
    TEST|CCD|704|2024-01-01T06:03:00Z|12.08|59.97|1||10
    """
    prob = ODProblem(newtonian!, NEOs.parse_optical_ades(psv); debias = ZeroDebiasing)
    setoutlier!(prob.weights, 3, true)
    before = copy(covariances(prob))
    w, σ = NEOs.timingweights(prob, :reported)
    @test σ == [0.5, 0, 0, 0]
    @test outliers(w) == outliers(prob) == [false, false, true, false]
    # Use only the first two positions, with east and north rates in arcsec/s.
    v = [1.2 * cosd(59.995), -0.6]
    @test covariances(w)[1] - before[1] ≈ 0.5^2 * (v * v') rtol = 1e-6
    @test covariances(w)[2:end] == before[2:end]
    @test covariances(prob) == before
    @test last(NEOs.timingweights(prob, 1.0)) == [1, 1, 0, 0]

    method = ManifoldOfVariations(grid = MOVGrid(size = (4,4)), measure = MOVSurface())
    sol = shortarcod(od, method)
    @test isnothing(diagnostics(sol).timing_sigma)
    for timing_sigma in (:reported, 0, zeros(4))
        other = shortarcod(od, method; timing_sigma)
        @test orbits(other) == orbits(sol)
        @test sampleweights(other) == sampleweights(sol)
        @test iszero(diagnostics(other).timing_sigma)
    end
    σ = [0.0, 2.0, 0.0, 0.0]
    timed = shortarcod(od, method; timing_sigma = σ)
    @test diagnostics(timed).timing_sigma == σ
    @test diagnostics(timed).timing_sigma !== σ
    @test sampleweights(timed) != sampleweights(sol)
    @test_throws DimensionMismatch shortarcod(od, method; timing_sigma = [1.0])
    for x in (-1, Inf, [0, 1, NaN, 0], :unknown)
        @test_throws ArgumentError shortarcod(od, method; timing_sigma = x)
    end
end

@testset "Manifold of variations" begin
    @test_throws ArgumentError MOVGrid(size = (1, 4))
    @test_throws ArgumentError MOVGrid(adaptive = true, refine = false)
    @test_throws ArgumentError ManifoldOfVariations(chi = -1)
    @test NEOs.movlogarea(zeros(4,2), 2.0) ≈ log(2)
    @test NEOs.movlogarea(Matrix{Float64}(I, 4, 2), 2.0) ≈ log(4)

    grid = MOVGrid(size = (6, 6))
    mov = ManifoldOfVariations(; grid, measure = MOVSurface())
    single = ODProblem(newtonian!, obs[1:1]; debias = ZeroDebiasing)
    failed = shortarcod(single, params, mov)
    @test diagnostics(failed).status == :no_solution
    @test isempty(orbits(failed)) && isnothing(sampleweights(failed))
    pair = ODProblem(newtonian!, obs[1:2]; debias = ZeroDebiasing)
    ridge = shortarcod(pair, params, mov)
    @test !isempty(orbits(ridge))
    @test isnothing(sampleweights(ridge))
    @test isnothing(NEOs.rangecomponents(ridge, params))
    @test diagnostics(ridge).warning == :too_few_observations

    tw = read_optical_mpc80(joinpath(@__DIR__, "data", "895907.txt"))[1:3]
    prob = ODProblem(newtonian!, tw; debias = ZeroDebiasing)
    sol = shortarcod(prob, params, mov; nominal = MinimumChiSquare())
    A = sol.payload.region
    @test sort(unique(x.component for x in sol.payload.nodes)) == [1, 2]
    @test all(x -> x.pass == 2 && (x.z[5], x.z[6]) in A, sol.payload.nodes)
    components = NEOs.rangecomponents(sol, params)
    near = [x.component == 1 for x in sol.payload.nodes]
    @test components.near ≈ sum(sampleweights(sol)[near])
    @test components.far ≈ sum(sampleweights(sol)[.!near])
    @test allunique(x.id for x in orbits(sol))
    @test sum(sampleweights(sol)) ≈ 1
    @test nominalorbit(sol).chi2 == minimum(x -> x.chi2, orbits(sol))
    @test !diagnostics(sol).missed_minimum
    @test nominalorbit(sol).chi2 == diagnostics(sol).minimum_chi2
    @test all(x -> x.chi2 <= diagnostics(sol).minimum_chi2 + mov.chi^2, orbits(sol))
    @test_throws ArgumentError shortarcod(prob, params, mov; nchunks = 0)
    # Split both components into independent batches before the common refinement.
    split = shortarcod(prob, params, mov; nchunks = 3, mapchunks = (f, xs) -> map(f, xs))
    @test orbits(split) == orbits(sol)
    @test sampleweights(split) == sampleweights(sol)
    @test diagnostics(split).failures == diagnostics(sol).failures
    for j in 1:2
        areas = map((:log, :linear)) do scale
            g = MOVGrid(size = (64, 64), scale = scale)
            cells = NEOs.movcells(A, g, NEOs.movbounds(A, j, g))
            sum(x -> x.area, cells)
        end
        @test areas[1] ≈ areas[2] rtol = 0.003
    end
end

@testset "Adaptive MOV refinement" begin
    # The first four residuals vanish after the angular correction. The
    # remaining residual in rate is 2 + 1000 (vρ - 0.01 + 2 (ρ - 1)).
    B = zeros(6, 6)
    B[1:4,1:4] .= Matrix{Float64}(I, 4, 4)
    B[1:4,5:6] .= 1e4
    B[5,5:6] .= (2000, 1000)
    B[6,5] = 1
    fit = (; jacobian = B, residuals = [0,0,0,0,2,0], sensitivity = -B[1:4,5:6],
           z = [0,0,0,0,1,0.01])
    grid = MOVGrid(size = (24, 32), scale = :linear, adaptive = true)
    bounds = (0.96, 1.04, -0.1, 0.1)
    ridge = NEOs.movridge(fit, bounds, grid, 5, [fit])
    @test ridge.slope ≈ -2
    @test ridge.rate ≈ 0.008
    @test ridge.sigma ≈ 0.001
    @test ridge(1.01) ≈ -0.012
    other = (; z = [0,0,0,0,1,0.06])
    @test isnothing(NEOs.movridge(fit, bounds, grid, 5, [fit, other]))
    @test isnothing(NEOs.movridge(fit, bounds, grid, 200, [fit]))
    B[5,6] = 0
    @test isnothing(NEOs.movridge(fit, bounds, grid, 5, [fit]))

    A = NEOs.AdmissibleRegion(first(od.tracklets), params)
    for scale in (:log, :linear)
        g = MOVGrid(size = (24, 32), scale = scale, adaptive = true)
        box = NEOs.movbounds(A, 1, g)
        regular = NEOs.movcells(A, g, box)
        line = NEOs.MOVRidge(0.0, 0.0, 0.04, 0.0001)
        adaptive = NEOs.movcells(A, g, box, line)
        @test !isempty(adaptive) && adaptive != regular
        @test minimum(c -> abs(c.rate - line(c.range)), adaptive) < line.sigma
        @test all(c -> c.area > 0 && (c.range, c.rate) in A, adaptive)
        for i in 1:g.size[1]
            @test sum(c.area for c in regular if c.i == i; init = 0.0) ≈
                  sum(c.area for c in adaptive if c.i == i; init = 0.0)
        end
    end
    pair = ODProblem(newtonian!, obs[1:2]; debias = ZeroDebiasing)
    plain = shortarcod(pair, ManifoldOfVariations(grid = MOVGrid(size = (4,4))))
    other = shortarcod(pair, ManifoldOfVariations(grid = MOVGrid(size = (4,4), adaptive = true)))
    @test isempty(diagnostics(other).adapted)
    @test !diagnostics(other).localized
    @test orbits(other) == orbits(plain)

    g = MOVGrid(size = (8, 12), adaptive = true)
    m = ManifoldOfVariations(grid = g, measure = MOVSurface())
    p = Parameters(m; threads = false)
    # The first four positions of 2024 BX1 admit a much broader family
    # than the linearization at the best coarse node suggests.
    broad = shortarcod(od, p, m)
    fixed = shortarcod(od, p, ManifoldOfVariations(grid = MOVGrid(size = g.size),
                                                 measure = MOVSurface()))
    @test isempty(diagnostics(broad).adapted)
    @test !diagnostics(broad).localized
    @test orbits(broad) == orbits(fixed)
    @test sampleweights(broad) == sampleweights(fixed)

    more = read_optical_mpc80(joinpath(@__DIR__, "data", "2024BX1.txt"))[1:10]
    prob = ODProblem(newtonian!, more; debias = ZeroDebiasing)
    sol = shortarcod(prob, p, m)
    @test diagnostics(sol).adapted == [1]
    @test !diagnostics(sol).localized
    @test allunique(x.id for x in orbits(sol))
    @test sum(sampleweights(sol)) ≈ 1
    @test all(x -> x.chi2 <= diagnostics(sol).minimum_chi2 + m.chi^2, orbits(sol))
    # The second pass uses 12 columns and 8 rates, but retains the original
    # block of 96 orbit IDs. Only cells inside the chi-square cut remain.
    fine = filter(x -> x.pass == 2, sol.payload.nodes)
    @test !isempty(fine)
    @test all(x -> 1 <= x.i <= 12 && 1 <= x.j <= 8, fine)
    @test all(x -> x.orbit.id == prod(g.size) + (x.i-1)*8 + x.j, fine)
    split = shortarcod(prob, p, m; nchunks = 3, mapchunks = (f, xs) -> map(f, xs))
    @test orbits(split) == orbits(sol)
    @test sampleweights(split) == sampleweights(sol)
end

@testset "Local MOV refinement" begin
    # The padded box must improve the spacing along both axes, even on
    # odd grids. A single unresolved axis is not sufficient.
    g = MOVGrid(size = (9, 13), adaptive = true)
    bounds = (0.0, 9.0, 0.0, 13.0)
    cells = [(i = 4, j = 5), (i = 4, j = 7)]
    @test NEOs.refinedbounds(bounds, cells, g; half = true) == (2.0, 5.0, 3.0, 8.0)
    for edge in ((i = 5, j = 7), (i = 4, j = 8))
        @test isnothing(NEOs.refinedbounds(bounds, [cells; edge], g; half = true))
    end

    # The first 14 positions of 2024 BX1 leave a poorly sampled minimum
    # on the rectangular second grid.
    more = read_optical_mpc80(joinpath(@__DIR__, "data", "2024BX1.txt"))[1:14]
    prob = ODProblem(newtonian!, more; debias = ZeroDebiasing)
    grid = MOVGrid(size = (16, 16), adaptive = true)
    m = ManifoldOfVariations(; grid, measure = MOVSurface())
    p = Parameters(m; threads = false)
    fixed = shortarcod(prob, p, ManifoldOfVariations(grid = MOVGrid(size = grid.size),
                                                    measure = MOVSurface()))
    @test !diagnostics(fixed).localized
    @test diagnostics(fixed).effective < 10
    sol = shortarcod(prob, p, m; nominal = MinimumChiSquare())
    info = diagnostics(sol)
    @test info.localized && isempty(info.adapted)
    @test info.effective > diagnostics(fixed).effective
    @test nominalorbit(sol).chi2 == info.minimum_chi2 <= diagnostics(fixed).minimum_chi2
    nodes = sol.payload.nodes
    expected_pass = info.recentered ? 4 : 3
    @test all(x -> x.pass == expected_pass && 1 <= x.i <= 8 && 1 <= x.j <= 8, nodes)
    @test allunique(x.id for x in orbits(sol))
    @test all(x -> x.chi2 <= info.minimum_chi2 + m.chi^2, orbits(sol))
    logs = [x.orbit.loglikelihood + NEOs.movlogarea(x.sensitivity, x.area) for x in nodes]
    @test sampleweights(sol) ≈ exp.(logs) ./ sum(exp, logs)
    @test info.effective ≈ inv(sum(abs2, sampleweights(sol)))
    split = shortarcod(prob, p, m; nchunks = 3, mapchunks = (f, xs) -> map(f, xs))
    @test orbits(split) == orbits(sol)
    @test sampleweights(split) == sampleweights(sol)
end

@testset "Minimum between MOV columns" begin
    data = read_optical_mpc80(joinpath(@__DIR__, "data", "2024BX1.txt"))[1:14]
    problem = ODProblem(newtonian!, data; debias = ZeroDebiasing)
    m = ManifoldOfVariations(grid = MOVGrid(size = (12, 12), adaptive = true),
                              measure = MOVSurface())
    p = Parameters(m; threads = false)
    sol = shortarcod(problem, p, m)
    info = diagnostics(sol)
    # Start off the minimum so the correction is needed even when the
    # adaptive grid already resolves it on this platform.
    ctx = NEOs.ShortArcContext(problem, p)
    A = sol.payload.region
    work = NEOs.AttributableBuffer(ctx, A)
    fit = NEOs.fitattributable!(work, ctx, A, 0.0006, -0.006)
    seed = (orbit = (chi2 = fit.S,), z = fit.z)
    correction = NEOs.correctrange(work, ctx, A, seed, A, m.maxiter)
    @test correction.fit.S < 1
    nodes = sol.payload.nodes
    surface = NEOs.recentergrid!(empty(nodes), Dict{Symbol,Int}(), work, ctx, A, m,
                                 correction, 1.0, 1, map)
    @test !isnothing(surface)
    trial, _, effective, best = surface
    @test effective > 1 && best <= correction.fit.S + 1
    @test all(x -> x.pass == 4 && x.area > 0, trial)

    @test info.minimum_chi2 <= correction.fit.S + 1
    @test all(x -> (x.pass == 4) == info.recentered && x.area > 0, nodes)
    @test all(x -> x.chi2 <= info.minimum_chi2 + m.chi^2, orbits(sol))
    @test info.effective ≈ inv(sum(abs2, sampleweights(sol)))
    @test allunique(x.id for x in orbits(sol))

    # Concentrating both axes must not remove the tails or change the area.
    grid = MOVGrid(size = (12, 12), scale = :linear)
    ridge = NEOs.MOVRidge(0.01, 0.0, 0.3, 1e-5)
    cells = NEOs.movcells(nothing, grid, (0., 2., -1., 1.), ridge; range_sigma = 1e-6)
    @test sum(x.area for x in cells) ≈ 4
end

@testset "Refinement retains coarse minima" begin
    # A very small grid puts the best nearby fit between refined nodes.
    grid = MOVGrid(size = (3, 3))
    method = ManifoldOfVariations(; grid, chi = 1, measure = MOVSurface())
    sol = shortarcod(od, method; nominal = MinimumChiSquare())
    info = diagnostics(sol)
    @test info.missed_minimum && info.status == :partial
    @test nominalorbit(sol) == sol.payload.coarse.orbit
    @test nominalorbit(sol).chi2 == info.minimum_chi2
    @test sampleweights(sol) == [1.0, 0.0]
    @test info.effective == 1
    confidence = shortarcod(od, params, ManifoldOfVariations(; grid, chi = 1))
    @test orbits(confidence) == orbits(sol)
    @test isnothing(sampleweights(confidence))
    strict = shortarcod(od, Parameters(method; coeffstol = 10.0), method)
    @test diagnostics(strict).failures[:propagation] > 0
    @test diagnostics(strict).minimum_chi2 > info.minimum_chi2

    # The extra orbit must not influence weighted decisions, even if it
    # lacks a prediction or its loss is undefined.
    sky = predictsky(sol, observatory(first(obs)), [date(first(obs))], params)
    draws = predictsky(sol, sky.observer, sky.times, params; conditional_draws = 2)
    @test draws.ids == fill(first(orbits(sol)).id, 2)
    @test draws.masses == [0.5, 0.5]
    @test_throws ArgumentError selectnominal(sol, NearestSkyMedian(), draws)
    sky.data[2] = missing
    @test nominalorbit(selectnominal(sol, NearestSkyMedian(), sky)) == first(orbits(sol))
    loss = MinimumExpectedLoss((x, y, ctx) -> y == nominalorbit(sol) ? NaN : x.chi2)
    @test nominalorbit(selectnominal(sol, loss)) == first(orbits(sol))

    tw = read_optical_mpc80(joinpath(@__DIR__, "data", "895907.txt"))[1:3]
    prob = ODProblem(newtonian!, tw; debias = ZeroDebiasing)
    method = ManifoldOfVariations(grid = MOVGrid(size = (4, 4)), chi = 0.5, measure = MOVSurface())
    two = shortarcod(prob, method)
    nodes = two.payload.nodes
    @test Set(x.component for x in nodes) == Set((1, 2))
    @test diagnostics(two).missed_minimum
    @test allunique(x.id for x in orbits(two))
    fine = findall(x -> x.pass == 2, nodes)
    @test all(iszero, sampleweights(two)[setdiff(eachindex(nodes), fine)])
    logs = [x.orbit.loglikelihood + NEOs.movlogarea(x.sensitivity, x.area) for x in nodes[fine]]
    @test sampleweights(two)[fine] ≈ exp.(logs) ./ sum(exp, logs)
end

@testset "Conditional MOV predictions" begin
    grid = MOVGrid(size = (4,4), refine = false)
    method = ManifoldOfVariations(; grid, measure = MOVSurface())
    sol = shortarcod(od, method; nominal = MinimumChiSquare())
    station = observatory(first(obs))
    times = [date(first(obs)), date(last(obs))]
    before = copy(orbits(sol)), copy(sampleweights(sol)), nominalorbit(sol)
    n = 4
    sky = predictsky(sol, station, times, params; conditional_draws = n, rng = Xoshiro(5))
    @test size(sky.data) == (length(orbits(sol))*n, 2)
    @test sky.ids == repeat([x.id for x in orbits(sol)]; inner = n)
    @test vec(sum(reshape(sky.masses, n, :); dims = 1)) ≈ sampleweights(sol)
    @test sky.missing_mass == [0, 0]
    @test sky.data[1,1] != sky.data[2,1]
    one = predictsky(sol, station, times[1:1], params; conditional_draws = n, rng = Xoshiro(5))
    @test one.data[:,1] == sky.data[:,1]
    @test_throws ArgumentError skycontours(sky)
    regions = skycontours(sky, 2; draws = 1024, rng = Xoshiro(9))
    @test regions.time == times[2]
    @test 0 < regions.areas[1] < regions.areas[2]
    Γ = radeccovariance(0.6, 0.3, -0.5)
    pred = skycontours(sky, 2; measurement_covariance = Γ, draws = 1024, rng = Xoshiro(9))
    @test pred.time == regions.time
    @test all(pred.areas .> regions.areas)
    @test (orbits(sol), sampleweights(sol), nominalorbit(sol)) == before

    # A singular conditional covariance must not redistribute the node's mass.
    broken = deepcopy(sol)
    x = first(broken.payload.nodes)
    broken.payload.nodes[1] = NEOs.MOVNode(x.orbit, x.z, zero(x.covariance),
        x.sensitivity, x.component, x.pass, x.i, x.j, x.area)
    partial = predictsky(broken, station, times, params; conditional_draws = n, rng = Xoshiro(5))
    @test all(ismissing, partial.data[1:n,:])
    @test partial.missing_mass ≈ fill(first(sampleweights(sol)), length(times))
    @test partial.data[n+1:end,:] == sky.data[n+1:end,:]
    @test_throws ArgumentError skycontours(partial, 1)

    # Independently transport the first pair to the common solution epoch.
    node = first(sol.payload.nodes)
    noise = randn(Xoshiro(5), 4, n ÷ 2)
    dz = cholesky(Symmetric(Matrix(node.covariance))).L * noise[:,1]
    ctx = NEOs.ShortArcContext(od, params)
    for (i, sign) in enumerate((1, -1))
        z = collect(node.z)
        z[1:4] .+= sign .* dz
        state = NEOs.to_state(sol.payload.region, z, ctx)
        sample = ShortArcOrbit(1, state, 0.0, 0.0)
        ref = ShortArcSolution(sol.dynamics, epoch(sol), [sample],
                               (; status = :success, measure = :confidence_set))
        expected = predictsky(ref, station, times, params)
        for j in eachindex(times)
            @test sky.data[i,j].ra ≈ expected.data[1,j].ra atol = 1e-7
            @test sky.data[i,j].dec ≈ expected.data[1,j].dec atol = 1e-7
        end
    end
    unweighted = shortarcod(od, ManifoldOfVariations(; grid))
    @test_throws ArgumentError predictsky(unweighted, station, times, params; conditional_draws = 2)
    for n in (-2, 3)
        @test_throws ArgumentError predictsky(sol, station, times, params; conditional_draws = n)
    end
end

@testset "Light-time coverage for sky predictions" begin
    station = observatory(first(obs))
    t = date(first(obs))
    jd = dtutc2jdtdb(t)
    earth = params.eph_ea(jd - NEOs.JD_J2000)
    samples = [ShortArcOrbit(i, earth + [ρ, 0, 0, 0, 0, 0], 0.0, 0.0)
               for (i, ρ) in enumerate((0.5, 2.0, 2.5))]
    sol = ShortArcSolution(newtonian!, jd, samples, (; status = :success, measure = :importance);
                           weights = [0.1, 0.3, 0.6])
    # The distant members need more light time than the initial margin.
    # Request the earliest reception last and keep the input column order.
    times = [t + Day(1), t - Day(1)]
    ref = predictsky(sol, station, times, Parameters(params; bwdoffset = 0.1))
    @test ref.data[2,2].topocentric / NEOs.c_au_per_day > params.bwdoffset
    sky = predictsky(sol, station, times, params)
    @test sky.missing_mass == [0, 0]
    @test sky.masses == sampleweights(sol)
    @test sky.data == ref.data
end

@testset "Emission at the start of the planetary ephemeris" begin
    station = search_observatory_code("500")
    t = NEOs.MINDTTDB + Second(935)
    jd = dtutc2jdtdb(t)
    day = jd - NEOs.JD_J2000
    available = day - NEOs.MINDAYSTDB
    earth = params.eph_ea(day)
    # Only the safety margin extends past the boundary for the first member.
    # The second crosses it during correction, the third on the initial estimate.
    delays = (available - 1/86400, available - 0.05/86400, available + 1/86400)
    samples = ShortArcOrbit{Float64}[]
    for (i, delay) in enumerate(delays)
        state = collect(earth)
        state[1] += delay * NEOs.c_au_per_day
        state[4] = -0.02
        push!(samples, ShortArcOrbit(i, state, 0.0, 0.0))
    end
    sol = ShortArcSolution(newtonian!, jd, samples, (; status = :success, measure = :importance);
                           weights = [0.5, 0.25, 0.25])
    @test delays[1] < available < 1.01delays[1]
    sky = predictsky(sol, station, [t], params)
    @test !ismissing(sky.data[1,1])
    @test all(ismissing, sky.data[2:3,1])
    @test sky.missing_mass == [0.5]
    padded = predictsky(sol, station, [t], Parameters(params; bwdoffset = 0.1))
    @test isequal(padded.data, sky.data)
end

struct LastMember <: AbstractNominalSelector end
NEOs.selectnominal(s::AbstractShortArcSolution, r::LastMember, ctx) =
    NEOs.memberselection(s, length(orbits(s)); rule = r)

@testset "Predictions and nominal selections" begin
    grid = MOVGrid(size = (4,4), refine = false)
    unweighted = shortarcod(od, params, ManifoldOfVariations(; grid))
    @test isnothing(sampleweights(unweighted))
    @test selectnominal(unweighted, NearestSkyMedian()).status == :no_weights
    sol = shortarcod(od, params, ManifoldOfVariations(; grid, measure = MOVSurface()))
    station = observatory(first(obs))
    times = [date(first(obs)), date(last(obs))]
    before = copy(orbits(sol)), copy(sampleweights(sol))
    sky = predictsky(sol, station, times, params)
    remote = predictsky(sol, search_observatory_code("F51"), times, params)
    @test remote.data[1,1].topocentric != sky.data[1,1].topocentric
    @test sky.missing_mass == [0, 0]
    @test size(sky.data) == (length(orbits(sol)), 2)
    @test all(x -> x.topocentric > 0 && x.heliocentric > 0, sky.data)
    @test_throws ArgumentError selectnominal(sol, NearestSkyMedian(), sky)
    one = predictsky(sol, station, times[1:1], params)
    @test selectnominal(sol, NearestSkyMedian(), one).status == :success
    ctx = SelectionContext(params, station, first(times))
    @test nominalorbit(selectnominal(sol, NearestSkyMedian(), one)) ==
        nominalorbit(selectnominal(sol, NearestSkyMedian(), ctx))
    @test_throws ArgumentError selectnominal(sol, NearestSkyMedian(), merge(one, (; solution = unweighted)))
    one.data[1] = missing
    @test selectnominal(sol, NearestSkyMedian(), one).status == :incomplete_sky
    @test selectnominal(sol, NoNominal()).status == :not_requested
    @test nominalorbit(selectnominal(sol, LastMember())) == last(orbits(sol))
    loss = MinimumExpectedLoss((x, y, ctx) -> x.chi2)
    @test nominalorbit(selectnominal(sol, loss)) == nominalorbit(selectnominal(sol, MinimumChiSquare()))
    @test (orbits(sol), sampleweights(sol)) == before
    @test NEOs.skyangle(NEOs.skyunit(0, 90), NEOs.skyunit(180, 90)) ≈ 0 atol = 1e-15
    @test NEOs.skyangle(NEOs.skyunit(359, 0), NEOs.skyunit(1, 0)) ≈ deg2rad(2)
end

end
