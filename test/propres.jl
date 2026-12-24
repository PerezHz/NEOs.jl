# This file is part of the NEOs.jl package; MIT licensed

using NEOs
using Dates
using PlanetaryEphemeris
using Test

@testset "Residuals with an epoch outside the observational arc" begin
    loadjpleph()
    optical = read_optical_mpc80(joinpath(pkgdir(NEOs), "data", "99942_2004_2020.dat"))
    radar = read_radar_jpl(joinpath(pkgdir(NEOs), "test", "data", "99942_RADAR_2005_2013.json"))
    filter!(x -> Date(2005, 1, 27) < date(x) < Date(2005, 1, 31), optical)
    filter!(x -> Date(2005, 1, 27) < date(x) < Date(2005, 1, 31), radar)
    params = Parameters(coeffstol = Inf, bwdoffset = 0.05, fwdoffset = 0.05)
    jd0 = datetime2julian(DateTime(2005, 1, 29))
    q0 = kmsec2auday(apophisposvel199(julian2etsecs(jd0)))

    for od in (ODProblem(newtonian!, optical), ODProblem(newtonian!, optical, radar))
        _, _, reference = propres(od, q0, jd0, params)
        reference_sets = NEOs.hasradar(od) ? reference : (reference,)
        @test sum(length, reference_sets) == nobs(od)
        # Changing the optical convention must not change the radar residuals.
        p = Parameters(params; deflection = DifferentialDeflection())
        bwd, fwd, res = propres(od, q0, jd0, p)
        ores = NEOs.hasradar(od) ? res[1] : res
        x = first(optical)
        buffer = NEOs.OpticalBuffer(q0[1], x)
        eph = (xva = (bwd, fwd), xvs = p.eph_su, xve = p.eph_ea)
        @test residuals(optical, od.weights, od.debias; eph..., deflection = p.deflection) == ores
        absolute = compute_radec(x, buffer; eph...)
        differential = compute_radec(x, buffer; eph..., deflection = p.deflection)
        Δα, Δδ = absolute .- differential
        @test ra(ores[1]) - ra(reference_sets[1][1]) ≈ Δα * cos(dec(x)) atol = 1e-9
        @test dec(ores[1]) - dec(reference_sets[1][1]) ≈ Δδ atol = 1e-9
        inplace = deepcopy(reference)
        propres!(inplace, od, q0, jd0, p)
        @test inplace == res
        if NEOs.hasradar(od)
            @test res[2] == reference[2]
        end
        ti, tf = dtutc2jdtdb.(minmaxdates(od))

        for jd in (ti - 1, ti, jd0, tf, tf + 1)
            t0, t1, tref, yb, yf = NEOs._proprestimes(od, jd, params)
            @test t0 == min(ti, jd)
            @test t1 == max(tf, jd)
            @test yb < 0 < yf
            @test tref + yb * yr ≈ t0 - params.bwdoffset
            @test tref + yf * yr ≈ t1 + params.fwdoffset
            # Propagate the same orbit to each epoch, then compare its residuals.
            q = jd == jd0 ? q0 : NEOs.propagate(newtonian!, q0, jd0,
                (jd - jd0) / yr, params)(jd - PE.J2000)
            bwd, fwd, res = propres(od, q, jd, params)
            @test NEOs.issuccessfulprop(bwd, t0 - PE.J2000; tol = Inf)
            @test NEOs.issuccessfulprop(fwd, t1 - PE.J2000; tol = Inf)
            result_sets = NEOs.hasradar(od) ? res : (res,)
            @test map(length, result_sets) == map(length, reference_sets)
            @test ra.(result_sets[1]) ≈ ra.(reference_sets[1]) atol = 1e-5
            @test dec.(result_sets[1]) ≈ dec.(reference_sets[1]) atol = 1e-5
            if NEOs.hasradar(od)
                @test residual.(res[2]) ≈ residual.(reference[2]) atol = 1e-4
            end
            # The in-place methods must retain the same complete residual sets.
            inplace = deepcopy(reference)
            propres!(inplace, od, q, jd, params)
            @test inplace == res
        end
    end
end
