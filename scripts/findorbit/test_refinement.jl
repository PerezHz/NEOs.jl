# Run with julia --project=scripts/findorbit scripts/findorbit/test_refinement.jl.
# Use real orbit and observation types, with prescribed numerical fit results,
# to check acceptance and rejection order without depending on an orbit solver.
module FindOrbitRefinementTests

using Test

const calls = Any[]
const results = Any[]

function linkage(od, orbit, params; kwargs...)
    push!(calls, (; method=:linkage, params, orbit, kwargs=(;kwargs...)))
    return popfirst!(results)
end

function jtls(od, orbit, params; kwargs...)
    push!(calls, (; method=:jtls, params, orbit, kwargs=(;kwargs...)))
    return popfirst!(results)
end

function gaussiod(od, params)
    push!(calls, (; method=:gaussiod, params, od))
    return popfirst!(results)
end

function propres(od, q0, jd0, params)
    return nothing, nothing, [testresidual(100.0) for _ in od.optical]
end

include("findorbit.jl")

const observations = read_optical_mpc80(joinpath(@__DIR__, "../../test/data/433.txt"))[1:8]
const params = Parameters(outrej=true, χ2_rec=8.21, χ2_rej=9.21, fudge=100.0, max_per=33.3)
const overrides = Dict{String,Float64}()

testresidual(rms, outlier=false) =
    NEOs.OpticalResidual{Float64,Float64}(rms, rms, weightmatrix(radeccovariance(1.0,1.0)), 0.0, 0.0, outlier)

function testorbit(n, rms; dynamics=gravityonly!, covariance=Matrix{Float64}(I,6,6),
                   excluded=[1], optical=observations[1:n])
    q0 = [2.0,0.0,0.0,0.0,0.01,0.0]
    polynomials = reshape([NEOs.Taylor1([q]) for q in q0], 1, 6)
    propagation = NEOs.TaylorSolution([0.0,1.0], polynomials)
    fit = NEOs.LeastSquaresFit(true, zeros(6), covariance, NEOs.Newton{Float64})
    return LeastSquaresOrbit(dynamics, collect(1:6), optical, reduce_tracklets(optical),
        nothing, CustomWeights(UniformWeights(optical)), propagation, propagation,
        [testresidual(rms,i in excluded) for i in 1:n], nothing, fit,
        reshape(q0,6,1), [rms])
end

function prepare!(orbits...)
    empty!(calls)
    empty!(results)
    append!(results, orbits)
end

function testbridge(seed; kwargs...)
    apps = [NEOs.Apparition(view(observations,1:4)),
            NEOs.Apparition(view(observations,5:8))]
    return bridge(apps,seed,params,overrides;kwargs...)
end

@testset "findorbit refinement" begin
    seed = testorbit(4,0.5; dynamics=newtonian!)
    preliminary = testorbit(8,3.0; dynamics=newtonian!)
    refined = testorbit(8,0.6)
    rejected = testorbit(8,0.55)
    invalid = Matrix{Float64}(I,6,6)
    invalid[1,2] = invalid[2,1] = 2.0
    bad = testorbit(8,0.1; covariance=invalid)
    emptyorbit = zero(typeof(refined))

    @testset "Automatic rejection percentage" begin
        @test parse_commandline(String[])["max-rej-perc"] == 33.3
        @test parse_commandline(["--max-rej-perc", "40"])["max-rej-perc"] == 40.0
        # Invalid values must fail before reading or fetching any observations.
        for value in (-1.0, 100.1, Inf, -Inf, NaN)
            @test_throws ArgumentError("--max-rej-perc must be finite and between 0 and 100") findorbit(
                "unused.obs"; max_rej_perc=value)
        end
        apps = [NEOs.Apparition(view(observations,1:4)),
                NEOs.Apparition(view(observations,5:8))]
        for percentage in (0.0, 33.3, 40.0, 100.0)
            settings = Parameters(params; max_per=percentage)
            prepare!(preliminary,refined,rejected)
            @test bridge(copy(apps),seed,settings,overrides) === rejected
            @test all(c -> c.params.max_per == percentage, calls)
            prepare!(refined,rejected)
            @test finalrefinement(gravityonly!,seed,observations,settings,overrides) === rejected
            @test all(c -> c.params.max_per == percentage, calls)
        end
    end

    @testset "Admissible-region seed intervals" begin
        for (file, ncomponents) in (("2024BX1.txt", 1), ("895907.txt", 2))
            obs = read_optical_mpc80(joinpath(@__DIR__, "../../test/data", file))[1:3]
            A = AdmissibleRegion(only(reduce_tracklets(obs)), params)
            limits = NEOs.rangedomain(A)
            seeds = profileseeds(A)
            @test length(limits) == 2ncomponents
            @test all(s -> limits[1] <= s[1] <= limits[2], initcond(A))
            for i in 1:2:length(limits)-1
                @test count(s -> (s[1], s[2]) == (limits[i], limits[i+1]), seeds) == 7
            end
            @test all(s -> s[1] < s[3] < s[2] && (s[3], s[4]) in A, seeds)
        end
    end

    @testset "Covariance validity" begin
        @test hasvalidcovariance(refined)
        @test !hasvalidcovariance(emptyorbit)
        # Positive diagonal entries are not sufficient.
        @test all(isfinite, sigmas(bad))
        @test !hasvalidcovariance(bad)
        for entry in (-1.0,0.0,NaN,Inf)
            covariance = Matrix{Float64}(I,6,6)
            covariance[1,1] = entry
            @test !hasvalidcovariance(testorbit(8,0.5; covariance))
        end
    end

    @testset "Single-apparition tracklet holdouts" begin
        # Four pairs on four nights, so each omission leaves three tracklets.
        obs = NEOs.parse_optical_mpc80(join(map(1:8) do i
            line = chomp(observations[i].source)
            string(line[1:15], @sprintf("2000 01 %09.6f", cld(i,2)+i/1000),
                   line[33:end], "\n")
        end))
        fits = [testorbit(6, 0.1; optical=obs[includedindices(8,opticalindices(t))],
                          excluded=Int[]) for t in reduce_tracklets(obs)]
        prepare!()
        @test isnothing(trackletholdoutseed(obs, Parameters(params; max_per=10.0), overrides))
        @test isempty(calls)
        # Two successful omissions must not be decided on RMS.
        prepare!(fits[1], emptyorbit, fits[3], emptyorbit)
        @test isnothing(trackletholdoutseed(obs, params, overrides))
        @test length(calls) == 4
        @test all(c -> !c.params.outrej && c.params.χ2_rej == params.χ2_rej, calls)

        NEOs.set_od_order(Float64, 1, 6)
        x = NEOs.TaylorSeries.variables(Float64, 1)
        W = weightmatrix(radeccovariance(1.0,1.0,0.5))
        r = NEOs.OpticalResidual{Float64,eltype(x)}(5+x[1], x[2], W, 0.0, 0.0)
        x0 = zeros(6)
        @test predictionchi2(r, x0, zeros(6,6)) ≈ 25/(1-0.5^2)
        @test predictionchi2(r, x0, 4.0 * Matrix(I,6,6)) ≈ 25/(5-0.5^2/5)
        @test isnan(predictionchi2(r, x0, fill(NaN,6,6)))
        held = setoutlier(r(x0), true)
        @test residualchi(held)^2 ≈ predictionchi2(r, x0, zeros(6,6))
    end

    @testset "Tracklet RMS is unweighted and includes outliers" begin
        rejected_tracklet = testorbit(4, 2.5; excluded=collect(1:4))
        @test trackletrms(collect(1:4), rejected_tracklet) == 2.5
        rejected_tracklet.ores[1] = NEOs.OpticalResidual{Float64,Float64}(
            3.0, -2.0, weightmatrix(radeccovariance(0.5,0.25)), 0.0, 0.0, false)
        rejected_tracklet.ores[2] = NEOs.OpticalResidual{Float64,Float64}(
            -1.0, 4.0, weightmatrix(radeccovariance(0.2,1/3)), 0.0, 0.0, true)
        @test trackletrms([1,2], rejected_tracklet) ≈ sqrt(7.5)
        @test trackletrms([2], rejected_tracklet) ≈ sqrt(8.5)
        @test isnan(trackletrms(Int[], rejected_tracklet))
        rejected_tracklet.ores[2] = testresidual(NaN, true)
        @test isnan(trackletrms([1,2], rejected_tracklet))
        @test all(isspace, motionarcvalue(trackletrms([1,2], rejected_tracklet)))
    end

    @testset "Full-arc mean shifts use assigned uncertainties" begin
        reference = testorbit(4,0.01;excluded=Int[])
        shifted = testorbit(8,0.2;excluded=Int[])
        @test istrackletregression(reference,shifted)
        @test !istrackletregression(reference,shifted;full_arc=true)
        # The exception does not increase the unweighted RMS allowance.
        @test istrackletregression(reference,testorbit(8,0.3;excluded=Int[]);full_arc=true)
        # A good global fit cannot hide changes in precisely weighted data.
        precise = testorbit(8,0.2;excluded=Int[])
        for i in 1:4
            precise.ores[i] = NEOs.OpticalResidual{Float64,Float64}(
                0.2,0.2,weightmatrix(radeccovariance(0.08,0.08)),0.0,0.0,false)
        end
        @test istrackletregression(reference,precise;full_arc=true)
        @test istrackletregression(testorbit(4,-2.0;excluded=Int[]),
                                  testorbit(8,0.3;excluded=Int[]);full_arc=true)
        # Protected observations cannot be dropped to pass the relaxed check.
        dropped = testorbit(8,0.2;excluded=[1])
        @test istrackletregression(reference,dropped;full_arc=true)
        nonfinite = testorbit(8,NaN;excluded=Int[])
        @test istrackletregression(reference,nonfinite;full_arc=true)
        @test istrackletregression(testorbit(8,0.01;excluded=Int[]),reference;full_arc=true)
        prepare!(shifted,shifted)
        @test finalrefinement(gravityonly!,reference,observations,params,overrides;
                              reference) === reference
        prepare!(shifted,shifted)
        @test finalrefinement(gravityonly!,reference,observations,params,overrides;
                              reference,full_arc=true) === shifted
        partial = testorbit(7,0.2;excluded=Int[])
        prepare!(partial,partial)
        @test finalrefinement(gravityonly!,reference,observations,params,overrides;
                              reference,full_arc=true) === reference
    end

    @testset "Singleton allowance is limited to validated full arcs" begin
        reference = testorbit(1,0.061;excluded=Int[])
        shifted = testorbit(8,0.01;excluded=Int[])
        shifted.ores[1] = NEOs.OpticalResidual{Float64,Float64}(
            0.25,0.264,weightmatrix(radeccovariance(0.2,0.2)),0.0,0.0,false)
        @test istrackletregression(reference,shifted)
        @test !istrackletregression(reference,shifted;full_arc=true)
        # Use the configured rejection threshold, not a separate fixed limit.
        @test istrackletregression(reference,shifted;full_arc=true,χ2_rej=2.0)
        precise = testorbit(8,0.01;excluded=Int[])
        precise.ores[1] = NEOs.OpticalResidual{Float64,Float64}(
            0.25,0.264,weightmatrix(radeccovariance(0.1,0.1)),0.0,0.0,false)
        @test istrackletregression(reference,precise;full_arc=true)
        # The original RMS cap and residual-change check still apply.
        @test istrackletregression(reference,testorbit(8,0.4;excluded=Int[]);full_arc=true)
        @test istrackletregression(testorbit(1,-0.2;excluded=Int[]),shifted;full_arc=true)
        dropped = testorbit(8,0.01;excluded=[1])
        dropped.ores[1] = setoutlier(shifted.ores[1],true)
        @test istrackletregression(reference,dropped;full_arc=true)
        @test istrackletregression(reference,testorbit(8,NaN;excluded=Int[]);full_arc=true)
        # Two measurements on the same night remain a multi-observation tracklet,
        # even when only one was fitted by the reference orbit.
        obs = first(observations)
        later = typeof(obs)((name == :date ? date(obs) + Minute(1) : getfield(obs,name)
                             for name in fieldnames(typeof(obs)))...)
        pair = [obs,later]
        @test length(reduce_tracklets(pair)) == 1
        multiple = testorbit(2,0.061;excluded=[2],optical=pair)
        pair_candidate = testorbit(2,0.01;excluded=Int[],optical=pair)
        pair_candidate.ores[1] = pair_candidate.ores[2] = shifted.ores[1]
        @test istrackletregression(multiple,pair_candidate;full_arc=true)
        prepare!(shifted,shifted)
        @test finalrefinement(gravityonly!,reference,observations,params,overrides;
                              reference,full_arc=true) === shifted
        prepare!(shifted,shifted)
        @test finalrefinement(gravityonly!,reference,observations,
            Parameters(params;χ2_rej=2.0),overrides;reference,full_arc=true) === reference
        partial = testorbit(7,0.01;excluded=Int[])
        partial.ores[1] = shifted.ores[1]
        prepare!(partial,partial)
        @test finalrefinement(gravityonly!,reference,observations,params,overrides;
                              reference,full_arc=true) === reference
    end

    @testset "Requested cometary fallback keeps the guards" begin
        reference = testorbit(4,0.01;excluded=Int[])
        gravity = testorbit(8,0.4;excluded=Int[])
        cometary = testorbit(8,0.02;dynamics=nongravs!,excluded=Int[])
        for options in ((;full_arc=true), (;cometary_nongravs=true))
            prepare!(gravity,gravity)
            @test finalrefinement(gravityonly!,reference,observations,params,overrides;
                                  reference,options...) === reference
            @test length(calls) == 2
        end
        prepare!(gravity,gravity,cometary,cometary)
        @test finalrefinement(gravityonly!,reference,observations,params,overrides;
                              reference,full_arc=true,cometary_nongravs=true) === cometary
        @test length(calls) == 4
        @test calls[3].params.marsden_scalings == COMETARY_NONGRAV_SCALINGS
        bad_cometary = testorbit(8,0.3;dynamics=nongravs!,excluded=Int[])
        prepare!(gravity,gravity,bad_cometary,bad_cometary)
        @test finalrefinement(gravityonly!,reference,observations,params,overrides;
                              reference,full_arc=true,cometary_nongravs=true) === reference
        @test length(calls) == 4
        # A failed cometary fit must not return the rejected gravity candidate.
        prepare!(gravity,gravity,emptyorbit)
        @test finalrefinement(gravityonly!,reference,observations,params,overrides;
                              reference,full_arc=true,cometary_nongravs=true) === reference
        # Improving on the rejected gravity fit is not sufficient if the
        # cometary result violates the original seed's pooled RMS guard.
        low_rms_seed = testorbit(4,0.1;excluded=Int[])
        broad_reference = testorbit(4,1.0;excluded=Int[])
        high_gravity = testorbit(8,2.0;excluded=Int[])
        high_cometary = testorbit(8,1.4;dynamics=nongravs!,excluded=Int[])
        prepare!(high_gravity,high_gravity,high_cometary,high_cometary)
        @test finalrefinement(gravityonly!,low_rms_seed,observations,params,overrides;
            reference=broad_reference,full_arc=true,cometary_nongravs=true) === low_rms_seed
    end

    @testset "Motion table columns" begin
        output = mktemp() do _, io
            redirect_stdout(io) do
                printmotionbytracklet(emptyorbit, params)
            end
            seekstart(io)
            read(io, String)
        end
        header = only(filter(line -> startswith(line, "Date"), split(output, '\n')))
        @test split(strip(header), r"\s{2,}") == [
            "Date", "Obs", "N", "Out", "Span", "RMS", "Mag", "Elev", "SolEl", "LunEl",
            "GeoDist", "Arc obs", "RAcosD obs", "Dec obs", "Rate obs", "Rate eph",
            "PAobs", "PAeph", "dAT", "dCT"]
        @test occursin(lpad("Span", 8) * "  " * lpad("RMS", 8) * "  " * lpad("Mag", 6), header)
        @test motionarcvalue(0.86, 8) == "    0.86"
        @test motionarcvalue(12345.67, 8) == "12345.67"
        @test motionarcvalue(21.125, 6) == " 21.12"
        @test motionarcvalue(NaN, 6) == " "^6
    end

    @testset "Duplicate fits are local and exact" begin
        fits = Any[]
        prepare!(preliminary,refined,rejected)
        @test testbridge(seed;fits) === rejected
        @test testbridge(seed;fits) === rejected
        @test length(calls) == 3
        # Changing a guard must run the fit again, even with the same seed.
        prepare!(preliminary,refined,rejected)
        @test testbridge(seed;fits,max_rms_jump_factor=2.0) === rejected
        @test length(calls) == 3
        prepare!(emptyorbit,emptyorbit)
        @test testbridge(seed;fits=Any[]) === seed

        # Different starting objects, settings, or full observation records must
        # not reuse a result. MPC80 equality alone ignores catalogue metadata.
        compute = () -> nothing
        fits = Any[]
        reusefit(compute,fits,seed,observations,params;stage="test",sigma=0.1)
        reusefit(compute,fits,seed,copy(observations),params;stage="test",sigma=0.1)
        @test length(fits) == 1
        other = testorbit(4,0.5;dynamics=newtonian!)
        reusefit(compute,fits,other,observations,params;stage="test",sigma=0.1)
        reusefit(compute,fits,seed,observations,Parameters(params;outrej=false);stage="test",sigma=0.1)
        reusefit(compute,fits,seed,observations,params;stage="test",sigma=0.2)
        obs = first(observations)
        changed = typeof(obs)((name == :info2 ? "changed" : getfield(obs,name)
                              for name in fieldnames(typeof(obs)))...)
        @test changed == obs
        reusefit(compute,fits,seed,vcat([changed],observations[2:end]),params;stage="test",sigma=0.1)
        @test length(fits) == 5
    end

    @testset "Bridge guard follows gravity refinement" begin
        prepare!(preliminary,refined,rejected)
        @test testbridge(seed) === rejected
        @test [c.method for c in calls] == [:linkage,:jtls,:jtls]
        @test [c.params.outrej for c in calls] == [false,false,true]
        @test all(c -> c.params.χ2_rej == params.χ2_rej &&
                       c.params.χ2_rec == params.χ2_rec, calls)

        # Compare against the original seed, not the poor Newtonian fit.
        prepare!(preliminary,testorbit(8,0.9))
        @test testbridge(seed) === seed
        @test length(calls) == 2

        # A failed gravity refinement may retain only an acceptable Newtonian fit.
        prepare!(preliminary,emptyorbit)
        @test testbridge(seed) === seed
        acceptable = testorbit(8,0.6; dynamics=newtonian!)
        prepare!(acceptable,emptyorbit)
        @test testbridge(seed) === acceptable

        # An intermediate covariance may improve with further refinement or
        # another apparition. Only final-fit selection requires it to be valid.
        prepare!(preliminary,bad,refined)
        @test testbridge(seed) === refined
    end

    @testset "Failed bridges retry once at the seed epoch" begin
        gravity_seed = testorbit(4,0.5)
        fits = Any[]
        prepare!(emptyorbit,gravity_seed,gravity_seed,refined,rejected,rejected)
        @test testbridge(seed;fits) === rejected
        @test [c.method for c in calls] == [:linkage,:jtls,:jtls,:linkage,:jtls,:jtls]
        @test [c.params.outrej for c in calls] == [false,false,false,false,true,true]
        @test isempty(calls[1].kwargs)
        @test calls[4].kwargs == (;jd0=epoch(gravity_seed)+PE.J2000,maxiter=20)
        @test calls[4].orbit === gravity_seed
        @test all(c -> c.params.χ2_rej == params.χ2_rej &&
                       c.params.χ2_rec == params.χ2_rec &&
                       c.params.max_per == params.max_per, calls)
        @test testbridge(seed;fits) === rejected
        @test length(calls) == 6
        @test length(fits) == 2

        # A failed or invalid retry must not replace the original seed.
        partial = testorbit(7,0.6)
        for candidate in (emptyorbit,partial,bad,testorbit(8,0.9))
            prepare!(emptyorbit,gravity_seed,gravity_seed,candidate)
            @test testbridge(seed) === seed
            @test length(calls) == 4
        end
        # Losing previously fitted seed data cannot pass on pooled RMS alone.
        lost = testorbit(8,0.5;excluded=[1,2])
        prepare!(emptyorbit,gravity_seed,gravity_seed,lost)
        @test testbridge(seed) === seed
        @test length(calls) == 4
        # A valid fixed-epoch fit survives a failed weighted-mean refinement.
        prepare!(emptyorbit,gravity_seed,gravity_seed,refined,emptyorbit)
        @test testbridge(seed) === refined
        @test length(calls) == 5
        # Final refinement must still respect the original seed's RMS guard.
        broad = testorbit(8,0.7)
        high = testorbit(8,0.9)
        prepare!(emptyorbit,gravity_seed,gravity_seed,broad,high,high)
        @test testbridge(seed) === broad
        # Rejections after the arcs join are not permanent seed exclusions.
        changed = testorbit(8,0.55;excluded=[2])
        prepare!(emptyorbit,gravity_seed,gravity_seed,refined,changed,changed)
        @test testbridge(seed) === changed
        @test !isoutlier(first(changed.ores))
    end

    @testset "Final linkage delays new rejections" begin
        prepare!(refined,rejected)
        @test finalrefinement(gravityonly!,seed,observations,params,overrides) === rejected
        @test [c.method for c in calls] == [:linkage,:jtls]
        @test [c.params.outrej for c in calls] == [false,true]
        @test isoutlier(first(calls[1].orbit.ores))
        @test all(c -> c.params.χ2_rej == params.χ2_rej &&
                       c.params.χ2_rec == params.χ2_rec, calls)

        prepare!(refined,rejected)
        finalrefinement(gravityonly!,seed,observations,params,overrides; force_all_fit=true)
        @test all(!isoutlier, calls[1].orbit.ores)
        @test [c.params.outrej for c in calls] == [false,true]

        prepare!(refined,rejected)
        finalrefinement(gravityonly!,seed,observations,Parameters(params;outrej=false),overrides)
        @test all(c -> !c.params.outrej, calls)

        # Complete-arc refinement still enables rejection immediately.
        prepare!(refined,rejected)
        finalrefinement(gravityonly!,refined,observations,params,overrides)
        @test [c.method for c in calls] == [:jtls,:jtls]
        @test all(c -> c.params.outrej, calls)
    end

    @testset "Two-apparition retries remain candidates" begin
        apps = [NEOs.Apparition(view(observations,1:4)),
                NEOs.Apparition(view(observations,5:8))]
        prepare!()
        trial = multipleapparition(copy(apps),refined,params,overrides;
                                   reference=seed,fallback=false)
        @test trial.orbit === refined
        @test trial.reference === seed
        @test !trial.screened
        @test isempty(calls)
        trial = multipleapparition(copy(apps),bad,params,overrides;
                                   reference=seed,fallback=false)
        @test isnothing(trial.reference)
    end

    @testset "Additional nights and nights-first selection" begin
        # Two observations on each of six nights, grouped into three apparitions.
        days = [1,1,2,2,10,10,11,11,20,20,21,21]
        text = join(map(eachindex(days)) do i
            line = chomp(observations[mod1(i,length(observations))].source)
            string(line[1:15],@sprintf("2000 01 %09.6f",days[i]+i/1000),line[33:end],"\n")
        end)
        obs = NEOs.parse_optical_mpc80(text)
        reference = testorbit(4,0.1;optical=obs[1:4],excluded=Int[],dynamics=newtonian!)
        candidate = testorbit(8,0.1;optical=obs[1:8],excluded=Int[])
        for ranges in ((1:4,5:8),(1:4,5:6,7:8))
            apps = [NEOs.Apparition(view(obs,r)) for r in ranges]
            fits = Any[]
            prepare!(candidate,candidate)
            multipleapparition(copy(apps),candidate,params,overrides;reference,fits,fallback=false)
            multipleapparition(copy(apps),candidate,params,overrides;reference,fits,fallback=false)
            @test [c.method for c in calls] == [:jtls,:jtls]
        end
        # Rejecting a whole night must remove it from the readiness count.
        short = testorbit(8,0.1;optical=obs[1:8],excluded=[7,8])
        apps = [NEOs.Apparition(view(obs,r)) for r in (1:4,5:8)]
        prepare!()
        multipleapparition(apps,short,params,overrides;reference,fallback=false)
        @test isempty(calls)
        rejected_app = testorbit(8,0.1;optical=obs[1:8],excluded=collect(5:8))
        multipleapparition(apps,rejected_app,params,overrides;reference,fallback=false)
        @test isempty(calls)

        apps = [NEOs.Apparition(view(obs,r)) for r in (1:4,5:8,9:12)]
        four_nights = testorbit(12,0.2;optical=obs,excluded=collect(9:12))
        three_nights = testorbit(12,0.1;optical=obs,excluded=[3,4,7,8,11,12])
        @test preferorbit(four_nights,three_nights,apps) === four_nights
        @test preferorbit(three_nights,four_nights,apps) === four_nights
    end

    @testset "Invalid covariance cannot win on RMS" begin
        prepare!(refined,bad)
        @test finalrefinement(gravityonly!,seed,observations,params,overrides) === refined
        prepare!(bad,refined)
        @test finalrefinement(gravityonly!,seed,observations,params,overrides) === refined
        prepare!(bad,bad)
        @test finalrefinement(gravityonly!,seed,observations,params,overrides) === seed
        prepare!(bad,emptyorbit)
        @test finalrefinement(gravityonly!,seed,observations,params,overrides) === seed
        prepare!(emptyorbit)
        @test finalrefinement(gravityonly!,seed,observations,params,overrides) === seed
    end
end

end
