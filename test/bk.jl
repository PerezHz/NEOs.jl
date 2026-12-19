using NEOs, Dates, LinearAlgebra, Test
using NEOs: ZeroDebiasing

@testset "Bernstein-Khushalani preliminary fit" begin
    params = Parameters()
    # Single-opposition X05 astrometry from the MPC Observations API.
    obs = read_optical_mpc80(joinpath(@__DIR__, "data", "2026JL48.txt"))
    od = ODProblem(newtonian!, obs; debias = ZeroDebiasing)
    seed = bklinear(od, params)
    frame = seed.frame
    @test frame.rotation * frame.rotation' ≈ I
    @test det(frame.rotation) ≈ 1
    @test frame.rotation * NEOs.topounit(first(obs)) ≈ [0, 0, 1]
    @test !seed.slope
    @test 37 < inv(seed.abg[3]) < 40
    @test iszero(seed.abg[6])
    abg = [0.01, -0.02, 0.025, -2E-5, 3E-5, 1E-5]
    q = bk2bary(frame, abg)
    @test bary2bk(frame, q) ≈ abg
    @test q[4:6] ≈ frame.rotation' * abg[4:6] / abg[3]

    # Check the dates before converting UTC to TDB or evaluating the Earth.
    o = first(obs)
    for t in (NEOs.MINDTTDB - Day(1), NEOs.MAXDTTDB + Day(1))
        outside = NEOs.OpticalMPC80("", "", ' ', ' ', 'C', t, o.ra, o.dec,
            "", o.mag, o.band, o.catalogue, "", o.observatory, "",
            NEOs.TimeOfDay(o.observatory, t))
        problem = ODProblem(newtonian!, sort([o, outside]); debias = ZeroDebiasing)
        @test isnothing(bklinear(problem, params))
    end

    # A pair can measure motion but not curvature. Do not use flagged
    # observations to estimate the distance or choose the reference epoch.
    pair = ODProblem(newtonian!, obs[1:2]; debias = ZeroDebiasing)
    @test bklinear(pair, params).slope
    NEOs.outliers(od)[3:end] .= true
    @test bklinear(od, params).abg ≈ bklinear(pair, params).abg
    NEOs.outliers(od)[1] = true
    @test isnothing(bklinear(od, params))
end
