# Run with julia --project=scripts/findorbit scripts/findorbit/test_refinement.jl.
# Use real orbit and observation types, with prescribed numerical fit results,
# to check acceptance and rejection order without depending on an orbit solver.
module FindOrbitRefinementTests

using Test

const calls = Any[]
const results = Any[]

function linkage(od, orbit, params; kwargs...)
    push!(calls, (; method=:linkage, params, orbit))
    return popfirst!(results)
end

function jtls(od, orbit, params; kwargs...)
    push!(calls, (; method=:jtls, params, orbit))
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
    NEOs.OpticalResidual{Float64,Float64}(rms, rms, 1.0, 1.0, 0.0, 0.0, 0.0, outlier)

function testorbit(n, rms; dynamics=gravityonly!, covariance=Matrix{Float64}(I,6,6),
                   excluded=[1])
    optical = observations[1:n]
    q0 = [2.0,0.0,0.0,0.0,0.01,0.0]
    polynomials = reshape([NEOs.Taylor1([q]) for q in q0], 1, 6)
    propagation = NEOs.TaylorSolution([0.0,1.0], polynomials)
    fit = NEOs.LeastSquaresFit(true, zeros(6), covariance, NEOs.Newton{Float64})
    return LeastSquaresOrbit(dynamics, collect(1:6), optical, reduce_tracklets(optical),
        nothing, propagation, propagation,
        [testresidual(rms,i in excluded) for i in 1:n], nothing, fit,
        reshape(q0,6,1), [rms])
end

function prepare!(orbits...)
    empty!(calls)
    empty!(results)
    append!(results, orbits)
end

function testbridge(seed)
    apps = [NEOs.Apparition(view(observations,1:4)),
            NEOs.Apparition(view(observations,5:8))]
    return bridge(apps,seed,params,overrides)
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
