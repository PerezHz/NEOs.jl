using Test

include("samplemov.jl")

@testset "NEOCP orbit output" begin
    file = joinpath(@__DIR__, "..", "..", "test", "data", "2024BX1.txt")
    obs = read_optical_mpc80(file)[1:5]
    od = ODProblem(newtonian!, obs[1:4])
    grid = MOVGrid(size = (4, 4))
    method = ManifoldOfVariations(; grid, measure = MOVSurface())
    params = Parameters(method)
    direct = shortarcod(od, params, method)
    anchor = diagnostics(direct).anchor
    sky = predictsky(direct, observatory(anchor), [date(anchor) + Day(1)], params)
    best = nominalorbit(selectnominal(direct, MinimumChiSquare()))
    median = nominalorbit(selectnominal(direct, NearestSkyMedian(), sky))
    @test best.id != median.id

    for (minimum, usemedian, labels, expected) in (
            (false, false, ["NEOCPV0001"], [best]),
            (true, false, ["NEOCPMinim"], [best]),
            (false, true, ["NEOCPMedia"], [median]),
            (true, true, ["NEOCPMinim", "NEOCPMedia"], [best, median]))
        sol, choices = samplemov(od, method, params; minimum, median = usemedian)
        @test orbits(sol) == orbits(direct)
        @test sampleweights(sol) == sampleweights(direct)
        @test diagnostics(sol).failures == diagnostics(direct).failures
        text = neocp_orbits_format("BX1", od.optical, sol, choices, params)
        lines = split(text, '\n')
        @test first(lines) == NEOCP_ORBITS_HEADER
        @test length(lines) == 1 + length(orbits(direct))
        for (i, orbit) in enumerate(expected)
            fields = split(lines[i+1])
            @test last(fields) == labels[i]
            t = epoch(sol) - JD_J2000
            state = equatorial2ecliptic(orbit.state - params.eph_su(t))
            @test parse(Float64, fields[4]) ≈ cartesian2keplerian(state, t + MJD2000)[6] atol = 5e-6
            @test parse(Float64, fields[end-1]) ≈ sqrt(orbit.chi2 / 8) atol = 0.005
        end
        @test orbits(sol) == orbits(direct)
        @test sampleweights(sol) == sampleweights(direct)
    end

    sol, choices = samplemov(od, method, params; penalty = true, distributed = false)
    @test last(only(choices)).origin == :derived
    @test orbits(sol) == orbits(direct)
    @test endswith(split(neocp_orbits_format("BX1", od.optical, sol, choices, params),
                        '\n')[2], "NEOCPPenal")

    flagged = ODProblem(newtonian!, obs)
    setoutlier!(flagged.weights, 5, true)
    held, decisions = samplemov(flagged, method, params; penalty = true, distributed = false)
    refit = nominalorbit(last(only(decisions)))
    @test diagnostics(held).mask == collect(1:4)
    @test isfinite(refit.loglikelihood)
    _, _, res = propres(flagged, collect(refit.state), epoch(held), params; idxs = collect(1:4))
    @test refit.chi2 ≈ chi2(res)

    mktempdir() do dir
        # The selected measurements have a different trkSub from the last one.
        path = joinpath(dir, "BX1.psv")
        open(path, "w") do io
            println(io, "# version=2022")
            println(io, "trkSub|mode|stn|obsTime|ra|dec|mag|band|rmsRA|rmsDec|trkID")
            for (i, o) in enumerate(obs)
                trksub = i < 5 ? "OTHER" : "BX1"
                println(io, join((trksub, "CCD", "K88", string(date(o), 'Z'), rad2deg(ra(o)),
                                  rad2deg(dec(o)), mag(o), "G", 0.5, 0.5, i < 5 ? "keep" : "omit"), '|'))
            end
        end
        out = joinpath(dir, "BX1.neos")
        args = parse_commandline(["-i", path, "--trkids", "keep", "--weights", "source",
                                  "--Nx", "4", "--Ny", "4", "--refine", "--minimum",
                                  "--median", "-o", out])
        result = samplemov(args; write_output = false)
        @test !isfile(out)
        @test result[2:end] == ("", "", "")
        @test main(args) == result
        @test read(out, String) == first(result)
        input = read_optical_ades(path)[1:4]
        source = ODProblem(newtonian!, input; weights = SourceWeights)
        same = shortarcod(source, params, method)
        selected = selectnominal(same, MinimumChiSquare())
        # Two labels for the same member must not remove a different variant.
        labels = ["NEOCPMinim" => selected, "NEOCPMedia" => selected]
        @test first(result) == neocp_orbits_format("BX1", input, same, labels, params)
        # A live lookup keeps the requested designation, not either trkSub.
        live = merge(args, Dict("input" => "TEST123"))
        fetched = samplemov(live; write_output = false, allow_files = false,
                            fetch = (id, source) -> read_optical_ades(path))
        @test first(fetched) == neocp_orbits_format("TEST123", input, same, labels, params)
        adaptive = parse_commandline(["-i", path, "--trkids", "keep", "--weights", "source",
                                      "--Nx", "4", "--Ny", "4", "--adaptive", "--minimum", "--median"])
        adaptive_grid = MOVGrid(size = (4, 4), adaptive = true)
        direct, picks = samplemov(source, ManifoldOfVariations(grid = adaptive_grid,
                                  measure = MOVSurface()); minimum = true, median = true)
        @test first(samplemov(adaptive; write_output = false)) ==
              neocp_orbits_format("BX1", input, direct, picks, params)
        @test_throws ArgumentError samplemov(merge(args, Dict("trkids" => ["absent"])))
        @test_throws ArgumentError samplemov(merge(args, Dict("weights" => "other")))
    end
end
