# Run with julia --project=scripts/findorbit scripts/findorbit/test_geocentric.jl.
module FindOrbitGeocentricTests
using Test
include("findorbit.jl")

@testset "Earth-bound starting orbit" begin
    data = joinpath(@__DIR__, "../../test/data")
    optical = read_optical_mpc80(joinpath(data, "C46XZL1.txt"))
    @test isnothing(geocentrictrial(optical[1:3]))
    # A fast-moving asteroid approaching Earth is not necessarily Earth-bound.
    @test isnothing(geocentrictrial(read_optical_mpc80(joinpath(data, "2024BX1.txt"))))
    @test !isnothing(geocentrictrial(optical))

    result = findorbit(joinpath(data, "C46XZL1.txt"); srp_nongravs=true, force_all_fit=true)
    orbit = result.orbit
    @test nfitoptical(orbit) == length(optical) == 28
    @test hasvalidcovariance(orbit)
    @test geocentricc3(result.attr) + 3geocentricc3sigma(result.attr) < 0
    @test sqrt(2) * NEOs.opticalrms(orbit) ≈ 2.95 atol=0.1
    @test orbit()[end] ≈ 5.82e-6 rtol=0.02
    with_rejection = findorbit(joinpath(data, "C46XZL1.txt"); srp_nongravs=true,
                               max_rej_perc=40).orbit
    @test 0 < NEOs.nout(with_rejection) <= round(Int, 0.4 * length(optical))
    @test NEOs.opticalrms(with_rejection) < NEOs.opticalrms(orbit)
    @test hasvalidcovariance(with_rejection)

    gravity = findorbit(joinpath(data, "C46XZL1.txt"); max_rej_perc=40).orbit
    @test NEOs.dynamicalmodel(gravity) === gravityonly!
    @test NEOs.nout(gravity) <= round(Int, 0.4 * length(optical))
    @test nrms(gravity) < MAX_ACCEPTABLE_NRMS
end
end
