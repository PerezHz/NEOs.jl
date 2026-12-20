using NEOs, Dates, LinearAlgebra, Test
using Distributions: Chisq, quantile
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

    # With this initial radial velocity the first correction increases
    # chi-square. A half step recovers the original six-parameter fit.
    seed = bklinear(od, params)
    seed.abg[6] = 0.01
    @test isnothing(bkmethod(od, params, seed; maxiter = 2))
    retried = bkmethod(od, params, seed)
    @test retried.regime == :full
    @test retried() ≈ orbit()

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

@testset "Bernstein-Khushalani recovery predictions" begin
    params = Parameters(threads = false)
    # Compare with the PE Pluto barycenter within the installed ephemeris.
    # The Newtonian model does not include Pluto as a perturber.
    pluto = NEOs.selecteph(NEOs.sseph, 11)
    o = first(read_optical_mpc80(joinpath(@__DIR__, "data", "2026JL48.txt")))
    ts = DateTime(2020, 6, 1) .+ Day.([0, 1, 10, 11, 300, 301, 1000, 1001])
    synthetic = map(ts) do t
        α, δ = NEOs.compute_radec(o.observatory, t;
            xvs = et -> NEOs.auday2kmsec(params.eph_su(et / NEOs.daysec)),
            xve = et -> NEOs.auday2kmsec(params.eph_ea(et / NEOs.daysec)),
            xva = et -> NEOs.auday2kmsec(pluto(et / NEOs.daysec)))
        NEOs.OpticalMPC80("", "", ' ', ' ', 'C', t, deg2rad(α / 3600), deg2rad(δ / 3600),
            "", o.mag, o.band, o.catalogue, "", o.observatory, "",
            NEOs.TimeOfDay(o.observatory, t))
    end
    # MPC observations of 2025 NE671: 16 at discovery and 10 at recovery.
    realobs = read_optical_mpc80(joinpath(@__DIR__, "data", "2025NE671.txt"))
    # On this subset the five-parameter fit converges one iteration sooner.
    # Running out of iterations must not turn it into a radial velocity prior.
    subset = ODProblem(newtonian!, realobs[7:26]; debias = ZeroDebiasing)
    @test isnothing(bkmethod(subset, params; maxiter = 3))
    recovered = bkmethod(subset, params)
    @test recovered.regime == :full
    @test nrms(recovered) < 0.15

    for (obs, n, regime) in ((synthetic, 2, :slope), (synthetic, 6, :acceleration),
                              (realobs, 16, :acceleration))
        od = ODProblem(newtonian!, obs[1:n]; debias = ZeroDebiasing)
        orbit = bkmethod(od, params)
        @test orbit.regime == regime
        @test notout(orbit) == n
        @test iszero(orbit.abg[6])
        @test iszero(orbit.Γ[1:5, 6])
        # The radial variance is one third of the squared velocity
        # remaining before escape, in scaled coordinates.
        q = orbit()
        escape2 = 2 * NEOs.μ_S / norm(q[1:3])
        @test 3 * orbit.Γ[6, 6] / orbit.abg[3]^2 ≈ escape2 - sum(abs2, q[4:6])

        # Check the other five parameters independently of jet transport
        # and the QR factorization, including the slope constraint.
        jd0 = epoch(orbit) + NEOs.JD_J2000
        p = Parameters(params; coeffstol = 200.0)
        function valuesat(x)
            _, _, residuals = propres(od, bk2bary(orbit.frame, x), jd0, p)
            v = NEOs.normalized_residuals(residuals)
            if regime == :slope
                push!(v, (sum(abs2, x[4:5]) / (NEOs.μ_S * x[3]^3) - 1) / sqrt(3))
            end
            return v
        end
        columns = map(1:5) do j
            h = zeros(6)
            h[j] = j <= 3 ? 1E-6 : 1E-8
            (valuesat(orbit.abg + h) - valuesat(orbit.abg - h)) / (2h[j])
        end
        B = pinv(reduce(hcat, columns))
        @test B * B' ≈ orbit.Γ[1:5, 1:5] rtol = 1E-4

        # Now predict the omitted positions, adding their measurement
        # covariance to that of the prediction before measuring the offset.
        allod = ODProblem(newtonian!, obs; debias = ZeroDebiasing)
        scale = 1E-5
        dx = [scale * NEOs.TaylorN(i, order = 1) for i in 1:6]
        _, _, res = propres(allod, q .+ dx, jd0, p)
        @test length(res) == length(obs)
        for i in n+1:length(res)
            V = collect(residual(res[i]))
            v = NEOs.cte.(V)
            Γ = project(V, zeros(6), NEOs.covariance(orbit)) ./ scale^2
            Γ += covariances(allod)[i]
            @test isposdef(Symmetric(Γ))
            @test dot(v, Γ \ v) < 9.21
        end
        # The predictions share the same orbit. Project all of them together
        # and add unit measurement variance to the normalized residuals.
        V = NEOs.normalized_residuals(res[n+1:end])
        v = NEOs.cte.(V)
        Γ = project(V, zeros(6), NEOs.covariance(orbit)) ./ scale^2 + I
        @test dot(v, Γ \ v) < quantile(Chisq(length(v)), 0.99)
    end
    for obs in (synthetic, realobs)
        od = ODProblem(newtonian!, obs; debias = ZeroDebiasing)
        orbit = bkmethod(od, params)
        @test orbit.regime == :full
        @test notout(orbit) == length(obs)
        if obs === synthetic
            @test nrms(orbit) < 1E-5
            @test orbit() ≈ pluto(epoch(orbit)) rtol = 1E-7
        else
            @test nrms(orbit) < 0.15
            @test 160 < NEOs.semimajoraxis(keplerian(orbit, params)) < 190
        end
    end
end

@testset "Bernstein-Khushalani as a Gauss fallback" begin
    params = Parameters(threads = false, verbose = false)
    obs = read_optical_mpc80(joinpath(@__DIR__, "data", "2026JL48.txt"))
    od = ODProblem(newtonian!, obs; debias = ZeroDebiasing)
    @test iszero(initialorbitdetermination(od, params; methods = (Gauss(),)))
    orbit = initialorbitdetermination(od, params)
    @test orbit isa BKOrbit
    @test notout(orbit) == length(obs)
    @test nrms(orbit) < 0.2
    direct = initialorbitdetermination(od, params; methods = (BernsteinKhushalani(),))
    @test direct() ≈ orbit()
    @test NEOs.covariance(direct) ≈ NEOs.covariance(orbit)

    # A view must work both when Gauss fails and when BK is tried directly.
    subset = ODProblem(newtonian!, view(obs, :); debias = ZeroDebiasing)
    @test iszero(initialorbitdetermination(subset, params; methods = (Gauss(),)))
    fallback = initialorbitdetermination(subset, params)
    direct = initialorbitdetermination(subset, params; methods = (BernsteinKhushalani(),))
    @test fallback() ≈ direct() ≈ orbit()

    refined = orbitdetermination(od, orbit, params)
    @test refined isa LeastSquaresOrbit
    @test notout(refined) == length(obs)
    @test nrms(refined) ≈ nrms(orbit) rtol = 1E-5
    @test 42 < NEOs.semimajoraxis(keplerian(refined, params)) < 43

    # A pair without a parallax measurement is not an automatic distance
    # determination. Nearby objects should continue to the next method too.
    pair = ODProblem(newtonian!, obs[1:2]; debias = ZeroDebiasing)
    near = read_optical_mpc80(joinpath(@__DIR__, "data", "2024MK.txt"))[10:21]
    for problem in (pair, ODProblem(newtonian!, near; debias = ZeroDebiasing))
        result = initialorbitdetermination(problem, params; methods = (BernsteinKhushalani(),))
        @test iszero(result)
    end
    short = orbitdetermination(pair, bkmethod(pair, params), params)
    @test short.regime == :slope
    @test iszero(short.abg[6])

    # Preserve the radial velocity constraint at discovery, but release it
    # when the second opposition determines all six parameters.
    realobs = read_optical_mpc80(joinpath(@__DIR__, "data", "2025NE671.txt"))
    discovery = ODProblem(newtonian!, realobs[1:16]; debias = ZeroDebiasing)
    initial = initialorbitdetermination(discovery, params; methods = (BernsteinKhushalani(),))
    constrained = orbitdetermination(discovery, initial, params)
    @test constrained.regime == :acceleration
    @test iszero(constrained.abg[6])
    @test constrained.Γ ≈ initial.Γ
    @test notout(constrained) == 16

    recovery = ODProblem(newtonian!, realobs; debias = ZeroDebiasing)
    for seed in (constrained, bkmethod(recovery, params))
        fitted = orbitdetermination(recovery, seed, params)
        @test fitted isa LeastSquaresOrbit
        @test notout(fitted) == length(realobs)
        @test nrms(fitted) < 0.15
        @test 160 < NEOs.semimajoraxis(keplerian(fitted, params)) < 190
        @test isposdef(Symmetric(NEOs.covariance(fitted)))
    end
    # A different first observation requires a new frame.
    later = ODProblem(newtonian!, view(realobs, 7:26); debias = ZeroDebiasing)
    fitted = orbitdetermination(later, constrained, params)
    @test notout(fitted) == 20
    @test nrms(fitted) < 0.15
    @test params.jtlsmask
    @test params.coeffstol == 10.0
end
