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

@testset "Bernstein-Khushalani differential corrections" begin
    obs = read_optical_mpc80(joinpath(@__DIR__, "data", "2026JL48.txt"))
    od = ODProblem(newtonian!, obs; debias = ZeroDebiasing)
    params = Parameters(threads = false)
    orbit = bkmethod(od, params)
    @test orbit isa BKOrbit
    @test orbit.regime == :full
    @test notout(orbit) == length(obs)
    @test nrms(orbit) < 0.2
    @test bk2bary(orbit.frame, orbit.abg) ≈ orbit()
    @test isposdef(Symmetric(NEOs.covariance(orbit)))
    @test 42 < NEOs.semimajoraxis(keplerian(orbit, params)) < 43
    @test isnothing(bkmethod(od, params; maxiter = 1))

    pair = ODProblem(newtonian!, obs[1:2]; debias = ZeroDebiasing)
    short = bkmethod(pair, params)
    @test short.regime == :slope
    @test iszero(short.abg[6])
    @test iszero(short.Γ[6, 1:5])
    @test short.Γ[6, 6] > 0
    @test isposdef(Symmetric(NEOs.covariance(short)))
    @test (short.abg[4]^2 + short.abg[5]^2) / (NEOs.μ_S * short.abg[3]^3) ≈ 1 atol = 1E-4

    # A zero nominal O-C still has a well-defined signed derivative.
    dx = NEOs.TaylorN(1, order = 1)
    @test NEOs.anglediff(1.0, 1 + dx) == -dx
    @test NEOs.anglediff(0.0, 1_296_000 + dx) == -dx
    @test NEOs.anglediff(1_296_000 + dx, 0.0) == dx
end
