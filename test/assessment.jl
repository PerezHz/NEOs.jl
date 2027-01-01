module TestImpactAssessment

using Test, Dates, NEOs

const params = Parameters(threads = false, order = 18, abstol = 1e-19)
function ensemble(jd, states, weights)
    earth = params.eph_ea(jd - NEOs.JD_J2000)
    samples = [ShortArcOrbit(i, earth + NEOs.kmsec2auday(x), 0., 0.)
               for (i, x) in pairs(states)]
    measure = isnothing(weights) ? :confidence_set : :importance
    return ShortArcSolution(newtonian!, jd, samples, (; status = :success, measure); weights)
end

@testset "Atmospheric entry and close flybys" begin
    # JPL Horizons: geometric ICRF vectors relative to 500@399, JD TDB, km and km/s.
    # Use pre-encounter states, not orbital elements propagated through the encounter.
    cases = (
        ("2026 RW1", 2461289.75, [212341.4975249171, 10578.88841544092, -30191.76261859015,
            -5.032270005735614, -0.3365548688047362, 0.6864676367682385]),
        ("2008 TC3", 2454746.5, [79160.32358276844, -5733.82651303336, 14910.08955067582,
            -6.879438914647419, 1.399524194060355, -0.9572770242206055]),
        ("2020 QG", 2459077.583333333, [-66140.5027910322, -28727.6318512857, 6646.038176432252,
            7.503131869304813, 4.047351976507475, -2.201160682134844]),
        ("2023 BU", 2459971.416666667, [-21477.18925459683, 38586.32782895863, 20618.39675077796,
            2.762709343668106, -2.278608314215500, -3.073230506920992])
    )
    for (name, jd, state) in cases
        sol = ensemble(jd, [state], [1.])
        a = impactassessment(sol, params; days = 1)
        @test iszero(unresolvedprobability(a))
        x = only(a.encounters)
        @test x.vinf > 0
        @test !isnothing(x.plane)
        if name in ("2026 RW1", "2008 TC3")
            @test impact_probability(a) == 1
            @test 6456 < x.distance < 6479
            @test 0 <= x.entry.zenith <= 90
            @test 0 <= x.entry.azimuth < 360
            @test 11 < x.entry.speed < 15
            if name == "2008 TC3"
                @test DateTime(2008,10,7,2,44) < x.time < DateTime(2008,10,7,2,47)
                @test 19 < x.entry.latitude < 24
                @test 27 < x.entry.longitude < 34
            else
                @test Date(x.time) == Date(2026,9,6)
                @test -25 < x.entry.latitude < -8
                @test 100 < x.entry.longitude < 125
            end
            lower = impactassessment(sol, params; days = 1, altitude = 50)
            @test only(lower.encounters).time > x.time
        else
            @test impact_probability(a) == 0
            @test isnothing(x.entry)
            @test 8800 < x.distance < 10200
        end
    end
end

@testset "Weighted encounters" begin
    jd = 2460000.
    incoming = [30000., 0, 0, -12, 0.5, 0]
    satellite = [8000., 0, 0, 0, 7.06, 0]
    inside = [6400., 0, 0, -12, 0, 0]
    states = [incoming, satellite, inside]
    sol = ensemble(jd, states, [3., 1., 1.])
    a = impactassessment(sol, params; days = 0.1)
    @test a.ids == [1, 2, 3]
    @test a.geocentric_score ≈ geocentricscore(sol, params) ≈ 20
    @test isnothing(a.encounters[2].vinf)
    @test ismissing(a.encounters[3])
    @test impact_probability(a) ≈ 0.6
    @test unresolvedprobability(a) ≈ 0.2
    @test diagnostics(a) == diagnostics(sol)
    @test !isempty(sprint(show, a))
    @test impactassessment(sol, params; days = 0.001).probability == 0
    short = impactassessment(sol, Parameters(maxsteps = 1, threads = false); days = 5)
    @test ismissing(short.encounters[2])
    @test unresolvedprobability(short) ≈ sum(short.masses[ismissing.(short.encounters)])

    # Mix entries, flybys and unresolved states across uneven batches.
    mixed = ensemble(jd, states[[3, 2, 1, 2, 3, 1, 1]], [1., 4., 0., 3., 2., 6., 5.])
    serial = impactassessment(mixed, params; days = 0.1, altitude = 80)
    threaded = Parameters(params; threads = true)
    parallel = impactassessment(mixed, threaded; days = 0.1, altitude = 80)
    @test parallel.ids == serial.ids
    @test parallel.masses == serial.masses
    @test isequal(parallel.encounters, serial.encounters)
    @test impact_probability(parallel) == impact_probability(serial)
    @test unresolvedprobability(parallel) == unresolvedprobability(serial)
    @test parallel.geocentric_score == serial.geocentric_score
    @test diagnostics(parallel) == diagnostics(serial)
    @test threaded.threads

    @test_throws ArgumentError impactassessment(sol; days = 0)
    @test_throws ArgumentError impactassessment(sol; altitude = -1)
    unweighted = ensemble(jd, states, nothing)
    @test_throws ArgumentError impactassessment(unweighted)
    @test_throws ArgumentError geocentricscore(unweighted)

    # Both ends above the atmosphere, but two crossings within the step.
    state(t) = NEOs.kmsec2auday([6460., 1e6*(t - 0.001), 0., 0., 1e6/86400, 0.])
    t = NEOs.entrytime(state, jd - NEOs.JD_J2000, 0.002, 100.)
    @test 0 < t < 0.001
end

end
