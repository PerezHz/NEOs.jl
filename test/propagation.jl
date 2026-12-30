# This file is part of the NEOs.jl package; MIT licensed

using NEOs
using PlanetaryEphemeris
using Dates
using TaylorIntegration
using JLD2
using Test

using NEOs: isdelay, isdoppler

loadjpleph()

const atol = 5E-10
# Relative tolerance of the taylorized vs non-taylorized astrometry tests
const TAYLORIZED_RTOL = 1E-10
const TEST_DATA = joinpath(pkgdir(NEOs), "test", "data")

function warmuptests(dynamics, q00, jd0, nyears, params)
    @testset "$dynamics warmup (parse_eqs = $(params.parse_eqs))" begin
        fwd = NEOs.propagate(dynamics, q00, jd0, nyears, params)
        @test isa(fwd, DensePropagation2{Float64, Float64})
        @test firsttime(fwd) == jd0 - PE.J2000
        @test length(fwd.t) == 2
        @test size(fwd.p) == (1, NEOs.dof(Val(dynamics)))
    end
end

function compute_radec_rad(x; kwargs...)
    α, δ = compute_radec(x; kwargs...)
    return arcsec2rad(α), arcsec2rad(δ)
end

scalarra(x) = -arcsec2rad(ra(x) + dra(x))
scalardec(x) = -arcsec2rad(dec(x) + ddec(x))
scalarradar(x) = -(residual(x) + debias(x))
isapproxtuple(x, y; kwargs...) = isapprox(x[1], y[1]; kwargs...) &&
    isapprox(x[2], y[2]; kwargs...)

# Ephemerides for the non-taylorized methods of compute_radec and compute_delay,
# equivalent to those used by the taylorized methods
nontaylorizedephs(bwd, fwd, params) = (
    xvs = et -> PE.auday2kmsec(params.eph_su(et/PE.daysec)),
    xve = et -> PE.auday2kmsec(params.eph_ea(et/PE.daysec)),
    xva = et -> bwdfwdeph(et, bwd, fwd)
)

# Check that the taylorized and non-taylorized methods of compute_radec agree
# at the given observatories and dates
function taylorizedradectests(observatories, dates, q0, bwd, fwd, params)
    ephs = nontaylorizedephs(bwd, fwd, params)
    for (obs, dt) in zip(observatories, dates)
        buffer = NEOs.OpticalBuffer(q0[1], obs, dt)
        radec1 = compute_radec(obs, dt; ephs...)
        radec2 = compute_radec(obs, dt, buffer; xvs = params.eph_su,
            xve = params.eph_ea, xva = (bwd, fwd))
        # Right ascension and declination [arcsec]
        @test isapproxtuple(radec1, radec2; rtol = TAYLORIZED_RTOL)
    end
    return nothing
end

# Compare reception-time derivatives with differences of positions. In the
# spacecraft case the position of the observer must also change with time.
function opticalmotiontests(x, q0, bwd, fwd, params)
    eph = (xva = (bwd, fwd), xvs = params.eph_su, xve = params.eph_ea)
    callbacks = nontaylorizedephs(bwd, fwd, params)
    t = date(x)
    buffer = NEOs.OpticalBuffer(Taylor1([zero(q0[1]), one(q0[1])], 1), x)
    prediction = deepcopy(optical_astrometry(x, buffer; eph...))
    @test optical_astrometry(x, buffer; eph...) == prediction
    @test optical_astrometry(x; eph...) == prediction
    fixed = optical_astrometry(x, buffer; niter = 5, eph...)
    @test all(isapprox.(prediction, fixed; rtol = TAYLORIZED_RTOL))
    for deflection in (DifferentialDeflection(), NoDeflection(), AbsoluteDeflection())
        motion = optical_astrometry(x, buffer; eph..., deflection)
        if deflection isa AbsoluteDeflection
            @test motion == prediction
        end
        @test isapproxtuple(motion, compute_radec(x; callbacks..., deflection); atol = 1e-7)
        before = compute_radec(observatory(x), t - Second(5); callbacks..., deflection)
        after = compute_radec(observatory(x), t + Second(5); callbacks..., deflection)
        @test isapproxtuple(motion[3:4], (after .- before) ./ 10; atol = 1e-7)
    end

    site = observatory(first(read_optical_ades(joinpath(TEST_DATA, "satellite.xml"))))
    unknown = optical_astrometry(site, t; eph...)
    @test isapproxtuple(unknown, compute_radec(site, t; callbacks...); atol = 1e-7)
    @test all(isnan, NEOs.cte.(unknown[3:4]))

    velocity = typeof(site.coords)(0.1, 7.5, -0.2)
    moving = NEOs.ObservatoryMPC(site; velocity)
    prediction = optical_astrometry(moving, t; eph...)
    @test isapproxtuple(prediction, unknown; atol = 1e-7)
    before = compute_radec(NEOs.ObservatoryMPC(site; coords = site.coords - 5velocity),
        t - Second(5); callbacks...)
    after = compute_radec(NEOs.ObservatoryMPC(site; coords = site.coords + 5velocity),
        t + Second(5); callbacks...)
    @test isapproxtuple(prediction[3:4], (after .- before) ./ 10; atol = 1e-7)
end

# Check that the taylorized and non-taylorized methods of compute_delay agree
# at the given observatories and dates
function taylorizeddelaytests(observatories, dates, q0, bwd, fwd, params;
                              tord::Int = 10, niter::Int = 10)
    ephs = nontaylorizedephs(bwd, fwd, params)
    eph = (xvs = params.eph_su, xve = params.eph_ea, xva = (bwd, fwd))
    for (obs, dt) in zip(observatories, dates)
        buffer = NEOs.RadarBuffer(q0[1], obs, dt, tord)
        τ1 = compute_delay(obs, dt; tord, niter, ephs...)
        τ2 = deepcopy(compute_delay(obs, dt, buffer; niter, eph...))
        @test isapprox(τ1, τ2; rtol = TAYLORIZED_RTOL)
        # Use the same ephemerides for both iteration rules and compare
        # the delay and its time derivative (used for Doppler shifts).
        adaptive = compute_delay(obs, dt, buffer; eph...)
        @test isapprox(τ2[0], adaptive[0]; rtol = TAYLORIZED_RTOL)
        @test isapprox(τ2[1], adaptive[1]; rtol = TAYLORIZED_RTOL)
    end
    return nothing
end

@testset "Propagation" begin

    @testset "Light-time convergence" begin
        c = LightTimeTolerance()
        @test Parameters().opticaliter == Parameters().radariter == c
        @test (c.atol, c.miniter, c.maxiter) == (1e-10, 2, 5)
        @test_throws AssertionError LightTimeTolerance(atol = Inf)
        @test_throws AssertionError LightTimeTolerance(atol = 0.0)
        @test_throws AssertionError LightTimeTolerance(miniter = 0)
        @test_throws AssertionError LightTimeTolerance(miniter = 3, maxiter = 2)
        @test !NEOs.delayconverged(c, 1, 0.0, 100.0)
        @test !NEOs.delayconverged(c, 2, -2c.atol, 100.0)
        @test NEOs.delayconverged(c, 2, -c.atol, 100.0)
        # For a distant object a correction can exceed the requested
        # tolerance but be too small to change the nominal light time.
        τ = 21900.0
        tight = LightTimeTolerance(atol = 1e-12)
        @test NEOs.delayconverged(tight, 2, eps(τ)/2, τ)
        @test !NEOs.delayconverged(tight, 2, 2eps(τ), τ)

        # A fast target with both radial and transverse motion needs a
        # second correction of about 2 ns. Only the tighter tolerance
        # should require a third correction.
        receiver = [NEOs.au, 0.0, 0.0]
        calls = Ref(0)
        xva = t -> begin
            calls[] += 1
            [NEOs.au + 500t, NEOs.au + 500t, 0.0, 500.0, 500.0, 0.0]
        end
        xvs = t -> zeros(3)
        ref = NEOs.downleg!(nothing, 0.0, receiver, NEOs.au, xva, xvs, 5)
        for (criterion, count) in ((LightTimeTolerance(atol = 1e-8), 2), (c, 3))
            calls[] = 0
            leg = NEOs.downleg!(nothing, 0.0, receiver, NEOs.au, xva, xvs, criterion)
            @test calls[] == count + 2 # Initial and final asteroid positions
            @test leg.τ ≈ ref.τ atol = criterion.atol
        end
    end

    @testset "Solar deflection" begin
        @test Parameters().deflection == AbsoluteDeflection()
        obs = search_observatory_code("500")
        t = DateTime(2005, 1, 1)
        # At 1 au from the Sun and 1 au from the target the observer sees
        # a right angle. The heliocentric target direction is at 45 degrees.
        eph = (xvs = t -> zeros(6), xve = t -> [au, 0., 0., 0., 0., 0.],
               xva = t -> [au, au, 0., 0., 0., 0.])
        star = NEOs.g1coeff
        target = star / (1 + sqrt(2))
        @test compute_radec(obs, t; eph...) ==
            compute_radec(obs, t; eph..., deflection = AbsoluteDeflection())
        # Displace the target by x au along the Sun-observer axis. At x = 0
        # the derivatives of the two shifts are -target/sqrt(2) and -star.
        x = Taylor1(Float64, 1)
        e = au * one(x)
        r = [e, zero(x), zero(x)]
        u = [au*x, e, zero(x)]
        q = r + u
        geometry = (u, NEOs.euclid3D(u), q, NEOs.euclid3D(q))
        buffer = NEOs.OpticalBuffer(x, obs, t)
        for (deflection, shift, slope) in ((AbsoluteDeflection(), target, -target/sqrt(2)),
                (DifferentialDeflection(), target - star, star - target/sqrt(2)),
                (NoDeflection(), 0.0, 0.0))
            α, δ = compute_radec(obs, t; eph..., deflection)
            @test α ≈ 90 * 3600 - rad2arcsec(atan(shift)) atol = 1e-9
            @test iszero(δ)
            a, d = NEOs.deflected_radec!(buffer, r, e, geometry, deflection)
            @test a[0] ≈ α atol = 1e-9
            @test a[1] ≈ rad2arcsec(-1 - slope/(1 + shift^2)) atol = 1e-9
            @test iszero(d)
        end

        # At inferior conjunction only the background star is singular.
        xva = t -> [au/2, 0., 0., 0., 0., 0.]
        @test compute_radec(obs, t; eph..., xva) ==
            compute_radec(obs, t; eph..., xva, deflection = NoDeflection())
        @test_throws DomainError compute_radec(obs, t; eph..., xva,
            deflection = DifferentialDeflection())
        u = [-e/2, au*x, zero(x)]
        q = r + u
        geometry = (u, NEOs.euclid3D(u), q, NEOs.euclid3D(q))
        @test_throws DomainError NEOs.deflected_radec!(buffer, r, e, geometry,
            DifferentialDeflection())
        # A nearby line of sight is not singular.
        xva = t -> [au/2, 0.005au, 0., 0., 0., 0.]
        @test all(isfinite, compute_radec(obs, t; eph..., xva,
            deflection = DifferentialDeflection()))
    end

    @testset "Right ascension at 90 and 270 degrees" begin
        dx = TaylorN(1; order = 2)
        obs = search_observatory_code("500")
        for t in (Taylor1(Float64, 3), Taylor1([dx, one(dx)], 1))
            buffer = NEOs.OpticalBuffer(t, obs, DateTime(2005, 1, 1))
            # Parallel heliocentric directions give zero light deflection.
            e = 1e8 * one(t)
            r = [zero(t), e, zero(t)]
            for s in (1, -1), b in (nothing, buffer)
                u = [t, s * one(t), zero(t)]
                geometry = (u, NEOs.euclid3D(u), r, e)
                α, δ = NEOs.deflected_radec!(b, r, e, geometry)
                α0 = s == 1 ? π/2 : 3π/2
                @test α ≈ rad2arcsec(α0 - s * atan(t))
                @test iszero(δ)
            end
        end
    end

    @testset "One light-time correction at constant radial velocity" begin
        # Without gravitational delay the equation is linear, so one step
        # must be exact. The moving endpoint is evaluated at time -τ.
        x = Taylor1(Float64, 1)
        for b in (nothing, NEOs.LightTimeBuffer(() -> zero(x))), uplink in (false, true)
            D = isnothing(b) ? 1e8 : 1e8 + x
            v = 30.0 * one(D)
            w = uplink ? v : -v
            τ0 = D / NEOs.clightkms
            ρ = D + w * τ0
            z = zero(D)
            τ, t = NEOs.correctdelay!(b, τ0, -τ0, z, [ρ, z, z], ρ, [v, z, z], z; uplink)
            @test τ ≈ D / (NEOs.clightkms - w) rtol = 1e-14
            @test t == -τ
        end
    end

    @testset "Integration methods" begin

        using InteractiveUtils: methodswith
        using TaylorIntegration: jetcoeffs!, _allocate_jetcoeffs!
        using NEOs: SSEPHNBODIES, numvars, bodyindices, gm

        for dynamics in (nongravs!, gravityonly!, newtonian!, sunearthmoon!)
            # Parsed methods
            @test !isempty(methodswith(Val{dynamics}, jetcoeffs!))
            @test !isempty(methodswith(Val{dynamics}, _allocate_jetcoeffs!))
            # Serial and multi-threaded versions generated by @cyclicbarrier
            @test length(methodswith(Val{dynamics}, NEOs._jetcoeffs!)) == 2
            @test length(methodswith(Val{dynamics}, NEOs._allocate!)) == 2
            @test !isempty(methodswith(Val{false}, dynamics))
            @test !isempty(methodswith(Val{true}, dynamics))
        end

        @test NEOs.dof(Val(nongravs!)) == 9
        @test NEOs.dof(Val(gravityonly!)) == 6
        @test NEOs.dof(Val(newtonian!)) == 6
        @test NEOs.dof(Val(sunearthmoon!)) == 6

        params = Parameters()
        @test numvars(Val(nongravs!), params) == 6
        params = Parameters(params; marsden_scalings = (1E-14, 1E-14, 1E-14))
        @test numvars(Val(nongravs!), params) == 9
        @test numvars(Val(gravityonly!), params) == 6
        @test numvars(Val(newtonian!), params) == 6
        @test numvars(Val(sunearthmoon!), params) == 6

        @test numberofbodies(Val(nongravs!)) == SSEPHNBODIES + 1
        @test numberofbodies(Val(gravityonly!)) == SSEPHNBODIES + 1
        @test numberofbodies(Val(newtonian!)) == 11
        @test NEOs.SSEPHSPKIDS[bodyindices(Val(newtonian!))] ==
            [10, 199, 299, 399, 301, 4, 5, 6, 7, 8]
        @test numberofbodies(Val(sunearthmoon!)) == 4

        @test length(bodyindices((Val(nongravs!)))) == numberofbodies(Val(nongravs!)) - 1
        @test length(bodyindices((Val(gravityonly!)))) == numberofbodies(Val(gravityonly!)) - 1
        @test length(bodyindices((Val(newtonian!)))) == numberofbodies(Val(newtonian!)) - 1
        @test length(bodyindices((Val(sunearthmoon!)))) == numberofbodies(Val(sunearthmoon!)) - 1

        @test length(gm((Val(nongravs!)))) == numberofbodies(Val(nongravs!)) - 1
        @test length(gm((Val(gravityonly!)))) == numberofbodies(Val(gravityonly!)) - 1
        @test length(gm((Val(newtonian!)))) == numberofbodies(Val(newtonian!)) - 1
        @test length(gm((Val(sunearthmoon!)))) == numberofbodies(Val(sunearthmoon!)) - 1

        @test iszero(length(nbodyind(SSEPHNBODIES, bodyindices((Val(nongravs!))))) % 6)
        @test iszero(length(nbodyind(SSEPHNBODIES, bodyindices((Val(gravityonly!))))) % 6)
        @test iszero(length(nbodyind(SSEPHNBODIES, bodyindices((Val(newtonian!))))) % 6)
        @test iszero(length(nbodyind(SSEPHNBODIES, bodyindices((Val(sunearthmoon!))))) % 6)
    end

    @testset "Warmup (2023 DW)" begin
        using NEOs: DensePropagation2

        # Initial time [Julian date TDB]
        jd0 = datetime2julian(DateTime(2023, 2, 25, 0, 0, 0))
        # Initial condition
        q00 = [-9.759018085743707E-01, 3.896554445697074E-01, 1.478066121706831E-01,
               -9.071450085084557E-03, -9.353197026254517E-03, -5.610023032269034E-03]
        q00NG = vcat(q00, 0.0, 0.0, 0.0)
        # Time of integration [years]
        nyears = 0.1
        # Propagation parameters
        params1 = Parameters(maxsteps = 1, order = 15, abstol = 1E-12, parse_eqs = false)
        params2 = Parameters(maxsteps = 1, order = 15, abstol = 1E-12, parse_eqs = true)

        # Warmup propagations
        warmuptests(nongravs!, q00NG, jd0, nyears, params1)
        warmuptests(nongravs!, q00NG, jd0, nyears, params2)
        warmuptests(gravityonly!, q00, jd0, nyears, params1)
        warmuptests(gravityonly!, q00, jd0, nyears, params2)
        warmuptests(newtonian!, q00, jd0, nyears, params1)
        warmuptests(newtonian!, q00, jd0, nyears, params2)
        warmuptests(sunearthmoon!, q00, jd0, nyears, params1)
        warmuptests(sunearthmoon!, q00, jd0, nyears, params2)
    end

    @testset "Parsed/non-parsed and serial/multithreaded consistency (2023 DW)" begin
        # Initial time [Julian date TDB]
        jd0 = datetime2julian(DateTime(2023, 2, 25, 0, 0, 0))
        # Initial condition
        q00 = [-9.759018085743707E-01, 3.896554445697074E-01, 1.478066121706831E-01,
               -9.071450085084557E-03, -9.353197026254517E-03, -5.610023032269034E-03]
        q00NG = vcat(q00, 0.0, 0.0, 0.0)
        # Time of integration [years]
        nyears = 0.1
        # Ephemeris timespan [days since J2000]
        tlim = (jd0, jd0 + nyears * PE.yr) .- PE.J2000
        # Propagation parameters: all combinations of parsed / non-parsed
        # and serial / multithreaded integrations
        params0 = Parameters(maxsteps = 10, order = 15, abstol = 1E-12)
        paramsv = [Parameters(params0; parse_eqs, threads)
                   for parse_eqs in (true, false) for threads in (false, true)]
        @test [(p.parse_eqs, p.threads) for p in paramsv] ==
            [(true, false), (true, true), (false, false), (false, true)]

        Threads.threadpoolsize() == 1 && @warn "Running with a single thread; " *
            "all integrations use serial code"
        # Jet transport variables of the Taylor1S and TaylorN initial conditions
        dσ = NEOs.Taylor1S(Float64, Val(5))
        dx = TaylorN(1; order = 2)

        for (dynamics, q0) in ((nongravs!, q00NG), (gravityonly!, q00),
                               (newtonian!, q00), (sunearthmoon!, q00))
            @testset "$dynamics" begin
                # Plain, Taylor1S and TaylorN initial conditions
                for x0 in (q0, q0 .+ 1E-8 * dσ, q0 .+ 1E-8 * dx)
                    # The parsed methods are actually used when parse_eqs = true (a
                    # parsed method that throws makes TaylorIntegration silently fall
                    # back to parse_eqs = false)
                    for p in paramsv
                        buffer = NEOs.PropagationBuffer(dynamics, x0, jd0, tlim, p)
                        @test buffer.cache.parse_eqs === Val(p.parse_eqs)
                        @test fieldtype(typeof(buffer), :cache) === typeof(buffer.cache)
                    end
                    sols = [NEOs.propagate(dynamics, x0, jd0, nyears, p) for p in paramsv]
                    # More than one step was taken
                    @test length(first(sols).t) > 2
                    # All integrations must agree exactly with the parsed serial one
                    for (p, sol) in zip(paramsv[2:end], sols[2:end])
                        @testset "$(eltype(x0)), parse_eqs = $(p.parse_eqs), \
                                  threads = $(p.threads)" begin
                            @test sol == first(sols)
                        end
                    end
                end
            end
        end
    end

    @testset "Newtonian point-mass accelerations" begin
        jd0 = datetime2julian(DateTime(2023, 2, 25))
        t0 = jd0 - PE.J2000
        dt = 1e-4 # days
        q0 = [-9.759018085743707E-01, 3.896554445697074E-01, 1.478066121706831E-01,
              -9.071450085084557E-03, -9.353197026254517E-03, -5.610023032269034E-03]
        for model in (newtonian!, sunearthmoon!), parsed in (false, true)
            params = Parameters(order = 4, parse_eqs = parsed, threads = false)
            buf = NEOs.PropagationBuffer(model, q0, jd0, (t0, t0 + dt), params)
            @test buf.cache.parse_eqs === Val(parsed)
            # The linear coefficient of velocity is the acceleration at the epoch
            sol = NEOs._propagate(model, q0, jd0, dt / PE.yr, buf, params)
            # The non-parsed method does not need auxiliary variables.
            if !parsed
                (; tv, xv, psol, xaux, t, x, dx, parse_eqs) = buf.cache
                cache = NEOs.VectorCache(tv, xv, psol, xaux, t, x, dx, nothing, parse_eqs)
                alt = @inferred NEOs.PropagationBuffer(cache, buf.dparams)
                @test alt.cache === cache
                @test NEOs._propagate(model, q0, jd0, dt / PE.yr, alt, params) == sol
            end
            acc = getindex.(sol.p[1, 4:6], 1)
            # Direct sum of the Newtonian accelerations of the perturbers
            μ = NEOs.gm(Val(model))
            expected = sum(enumerate(NEOs.bodyindices(Val(model)))) do (k, i)
                d = selecteph(NEOs.sseph, i)(t0)[1:3] - q0[1:3]
                return μ[k] * d / sqrt(sum(abs2, d))^3
            end
            @test acc ≈ expected rtol = 1e-13
        end
    end

    @testset "Earth J2 acceleration" begin
        jd0 = datetime2julian(DateTime(2023, 2, 25))
        t0 = jd0 - PE.J2000
        dt = 1e-4 # days
        R = 42_000 / PE.au # geocentric distance [au]
        M = NEOs.EARTH_ORIENTATION_MODEL == "DE430" ? PE.t2c_jpl_de430(t0) : PE.t2c_jpl_de440(t0)
        earth = Parameters().eph_ea(t0)
        for lat in (-45, 0, 45, 90)
            s = sind(lat)
            u = M * [cosd(lat), 0.0, s]
            # Cartesian J2 acceleration in the inertial frame, in au/day^2.
            expected = (1.5 * NEOs.SSEPHGMS[PE.ea] * NEOs.Λ2[PE.ea] / R^4) *
                       ((5s^2 - 1) * u - 2s * M[:, 3])
            state = vcat(earth[1:3] + R * u, earth[4:6])
            for (model, q0) in ((gravityonly!, state), (nongravs!, vcat(state, zeros(3)))),
                    parsed in (false, true)
                params = Parameters(order = 4, parse_eqs = parsed, threads = false)
                buf = NEOs.PropagationBuffer(model, q0, jd0, (t0, t0 + dt), params)
                @test buf.cache.parse_eqs === Val(parsed)
                # The linear coefficient of velocity is the acceleration at the epoch.
                sol = NEOs._propagate(model, q0, jd0, dt / PE.yr, buf, params)
                with_j2 = getindex.(sol.p[1, 4:6], 1)
                buf.dparams.UJ_interaction[PE.ea] = false
                sol = NEOs._propagate(model, q0, jd0, dt / PE.yr, buf, params)
                without_j2 = getindex.(sol.p[1, 4:6], 1)
                @test with_j2 - without_j2 ≈ expected rtol = 1e-8
            end
        end
    end

    @testset "Solar system ephemeris evaluation" begin
        using NEOs: EphemerisEvaluationBuffer, SSEPHORDER, POST_NEWTONIAN_BODIES,
            sseph, acceph, poteph

        # New vs previous (TaylorSeries._horner! with a Taylor1 argument) evaluation of
        # the active columns at random times, including segment boundaries; inactive
        # columns stay zero
        actives = (axes(sseph.p, 2), 1:3length(POST_NEWTONIAN_BODIES), POST_NEWTONIAN_BODIES)
        for (eph, active) in zip((sseph, acceph, poteph), actives), order in (SSEPHORDER, 2)
            ts = eph.t
            y = EphemerisEvaluationBuffer(eph, (ts[1], ts[end]), order; active)
            ok = true
            for t in vcat(ts[1:3], ts[1] .+ (ts[end] - ts[1]) .* rand(50), ts[end])
                tt = Taylor1([t, 1.0], SSEPHORDER)
                ephT = y(tt, false)
                ind, δt = TaylorIntegration.timeindex(eph, tt)
                for i in axes(eph.p, 2)
                    s, aux = zero(tt), zero(tt)
                    TS._horner!(s, eph.p[ind, i], δt, aux)
                    ok &= i in active ? ephT[i].coeffs == s.coeffs[1:order+1] :
                        iszero(ephT[i])
                end
            end
            @test ok
        end
    end

    @testset "Unread ephemeris columns" begin
        # Filling the inactive ephemeris columns with NaNs leaves the integration unchanged
        jd0 = datetime2julian(DateTime(2023, 2, 25, 0, 0, 0))
        q00 = [-9.759018085743707E-01, 3.896554445697074E-01, 1.478066121706831E-01,
               -9.071450085084557E-03, -9.353197026254517E-03, -5.610023032269034E-03]
        tlim = (jd0, jd0 + 0.1 * PE.yr) .- PE.J2000
        for (dynamics, q0) in ((nongravs!, vcat(q00, 0.0, 0.0, 0.0)), (gravityonly!, q00),
                (newtonian!, q00), (sunearthmoon!, q00)), parse_eqs in (true, false)
            params = Parameters(; maxsteps = 10, order = 15, abstol = 1E-12, parse_eqs)
            buffer = NEOs.PropagationBuffer(dynamics, q0, jd0, tlim, params)
            sol = NEOs._propagate(dynamics, q0, jd0, 0.1, buffer, params)
            ys = (buffer.dparams.sseph, buffer.dparams.acceph, buffer.dparams.poteph)
            for y in Iterators.filter(!isnothing, ys),
                    i in setdiff(eachindex(y.ephT), y.active)
                fill!(y.ephT[i].coeffs, NaN)
            end
            @test NEOs._propagate(dynamics, q0, jd0, 0.1, buffer, params) == sol
        end
    end

    using NEOs: chi, logchi, log10chi
    using PlanetaryEphemeris: ea, su, daysec, auday2kmsec
    using Statistics

    @testset "Orbit propagation without nongravs: 2023 DW" begin

        # Dynamical function
        dynamics = gravityonly!
        # Initial time [Julian date TDB, days since J2000 TDB]
        jd0 = datetime2julian(DateTime(2023, 2, 25, 0, 0, 0))
        t0 = jd0 - PE.J2000
        # Time of integration [years]
        nyears = 0.2
        # Unperturbed initial condition
        q0 = [-9.759018085743707E-01, 3.896554445697074E-01, 1.478066121706831E-01,
              -9.071450085084557E-03, -9.353197026254517E-03, -5.610023032269034E-03]
        # Read optical astrometry file
        optical_2023DW = read_optical_mpc80(joinpath(TEST_DATA, "2023DW.txt"))
        # Time of first and last observation
        ti, tf = dtutc2days(first(optical_2023DW)), dtutc2days(last(optical_2023DW))
        # Orbit determination problem
        OD = ODProblem(dynamics, optical_2023DW, weights = Veres17, debias = Eggl20)
        # Weigths and debiasing corrections
        w8s, bias = weightmatrix.(covariances(OD)), debias(OD)
        # Pad the interval containing the epoch and the observations to reach both reference times.
        params = Parameters(
            bwdoffset = nyears * yr - (t0 - min(ti, t0)),
            fwdoffset = nyears * yr - (max(tf, t0) - t0),
            maxsteps = 1_000, order = 25, abstol = 1e-20, parse_eqs = true
        )

        # Propagate orbit and compute optical residuals
        sol_bwd, sol_fwd, _res_ = propres(OD, q0, jd0, params)

        # Check that solution saves correctly
        jldsave("test.jld2"; sol_bwd, sol_fwd)
        recovered_sol_fwd = JLD2.load("test.jld2", "sol_fwd")
        recovered_sol_bwd = JLD2.load("test.jld2", "sol_bwd")
        @test sol_fwd == recovered_sol_fwd
        @test sol_bwd == recovered_sol_bwd
        rm("test.jld2")

        @test firsttime(sol_bwd) == firsttime(sol_fwd) == t0
        @test (lasttime(sol_bwd) - firsttime(sol_bwd)) / yr ≈ -nyears
        @test (lasttime(sol_fwd) - firsttime(sol_fwd)) / yr ≈ nyears
        @test sol_fwd(firsttime(sol_fwd)) == q0
        q_fwd_end = [-1.0168239304400228, -0.3800432452351079, -0.2685901784950398,
                     0.007623614213394988, -0.00961901551025335, -0.004682171726467166]
        @test norm(sol_fwd(lasttime(sol_fwd)) - q_fwd_end, Inf) < 1e-12
        @test sol_bwd(firsttime(sol_bwd)) == q0
        q_bwd_end = [0.2689956497466164, 0.4198851302334139, 0.2438053951982368,
                     -0.018875911266050937, 0.0167349306087375, 0.007789382070881366]
        @test norm(sol_bwd(lasttime(sol_bwd)) - q_bwd_end, Inf) < 1e-12

        @test iszero(zero(eltype(_res_)))
        @test all(@. isa(string(_res_), String))
        @test all(@. residual(_res_) == tuple(ra(_res_), dec(_res_)))
        @test all(@. weight(_res_) == w8s)
        @test all(@. debias(_res_) == bias)
        @test sqrt(chi2(_res_)) ≤ sum(chi, _res_)
        @test all(@. logchi(_res_) < log10chi(_res_) || chi(_res_) > 1)

        res = NEOs.normalized_residuals(_res_)
        mean_optical0 = mean(res)
        std_optical0 = std(res)
        chi2_optical0 = chi2(res)
        nms_optical0 = nms(res)
        nrms_optical0 = nrms(res)

        @test mean_optical0 ≈ -0.900 atol=1e-3
        @test std_optical0 ≈ 1.070 atol=1e-3
        @test chi2_optical0 ≈ 479.85 atol=1e-2
        @test nms_optical0 ≈ 1.951 atol=1e-3
        @test nrms_optical0 ≈ 1.397 atol=1e-3

        radecOBS = measure.(optical_2023DW)
        radecJPL = compute_radec_rad.(optical_2023DW; xva = et -> bwdfwdeph(et, sol_bwd, sol_fwd))
        radecNEOs = @.(tuple(
            scalarra(_res_)  / cos(last(radecOBS)) + first(radecOBS),
            scalardec(_res_) + last(radecOBS)
        ))
        @test all(isapproxtuple(x, y; atol) for (x, y) in zip(radecJPL, radecNEOs))

        # Taylorized vs non-taylorized optical and radar astrometry; since there is
        # no radar astrometry of 2023 DW, compute the time-delays as seen by Arecibo
        # at the dates of the optical observations
        dates = date.(optical_2023DW)
        taylorizedradectests(observatory.(optical_2023DW), dates, q0, sol_bwd, sol_fwd, params)
        arecibo = fill(search_observatory_code("251"), length(dates))
        taylorizeddelaytests(arecibo, dates, q0, sol_bwd, sol_fwd, params)

        # Propagate orbit with perturbed initial conditions and compute optical residuals
        q1 = q0 + vcat(1e-3randn(3), 1e-5randn(3))
        sol1_bwd, sol1_fwd, _res1_ = propres(OD, q1, jd0, params)

        # Check that solution saves correctly
        jldsave("test.jld2"; sol1_bwd, sol1_fwd)
        recovered_sol1_fwd = JLD2.load("test.jld2", "sol1_fwd")
        recovered_sol1_bwd = JLD2.load("test.jld2", "sol1_bwd")
        @test sol1_fwd == recovered_sol1_fwd
        @test sol1_bwd == recovered_sol1_bwd
        rm("test.jld2")

        @test iszero(zero(eltype(_res1_)))
        @test all(@. isa(string(_res1_), String))
        @test all(@. residual(_res1_) == tuple(ra(_res1_), dec(_res1_)))
        @test all(@. weight(_res1_) == w8s)
        @test all(@. debias(_res1_) == bias)
        @test sqrt(chi2(_res1_)) ≤ sum(chi, _res1_)
        @test all(@. logchi(_res1_) < log10chi(_res1_) || chi(_res1_) > 1)

        res1 = NEOs.normalized_residuals(_res1_)
        mean_optical1 = mean(res1)
        std_optical1 = std(res1)
        chi2_optical1 = chi2(res1)
        nms_optical1 = nms(res1)
        nrms_optical1 = nrms(res1)

        @test abs(mean_optical1) ≥ abs(mean_optical0)
        @test std_optical1 ≥ std_optical0
        @test chi2_optical1 ≥ chi2_optical0
        @test nms_optical1 ≥ nms_optical0
        @test nrms_optical1 ≥ nrms_optical0

        radecJPL = compute_radec_rad.(optical_2023DW; xva = et -> bwdfwdeph(et, sol1_bwd, sol1_fwd))
        radecNEOs = @.(tuple(
            scalarra(_res1_)  / cos(last(radecOBS)) + first(radecOBS),
            scalardec(_res1_) + last(radecOBS)
        ))
        @test all(isapproxtuple(x, y; atol) for (x, y) in zip(radecJPL, radecNEOs))
    end

    @testset "Orbit propagation with nongravs: (99942) Apophis" begin

        # Dynamical function
        dynamics = nongravs!
        # Initial time [Julian date TDB, days since J2000 TDB]
        jd0 = datetime2julian(DateTime(2004, 6, 1))
        t0 = jd0 - PE.J2000
        # Time of integration [years]
        nyears = 9.0
        # JPL #199 solution for Apophis at June 1st, 2004
        q0 = [-1.0506628055913627, -0.06064314196134998, -0.04997102228887035,
              0.0029591421121582077, -0.01423233538611057, -0.005218412537773594,
              -5.592839897872e-14, 0.0, 0.0]
        # Read optical astrometry file
        optical_Apophis = read_optical_mpc80(joinpath(TEST_DATA, "99942_Tholen_etal_2013.dat"))
        # Read radar astrometry file
        radar_Apophis = read_radar_jpl(joinpath(TEST_DATA, "99942_RADAR_2005_2013.json"))
        # Time of first and last observation
        ti, tf = dtutc2days(first(optical_Apophis)), dtutc2days(last(optical_Apophis))
        # Orbit determination problem
        OD = ODProblem(dynamics, optical_Apophis, radar_Apophis, weights = Veres17, debias = Eggl20)
        # Weigths and debiasing corrections
        w8s, bias = weightmatrix.(covariances(OD)), debias(OD)
        # Propagation parameters
        params = Parameters(
            bwdoffset = (ti - t0) + 1,
            fwdoffset = (t0 - tf) + nyears * yr,
            maxsteps = 5_000, order = 25, abstol = 1e-20, parse_eqs = true,
            radariter = 4, radarord = 5
        )

        # Propagate orbit and compute astrometric residuals
        sol_bwd, sol_fwd, _res_ = propres(OD, q0, jd0, params)
        res_optical, res_radar = _res_

        # Check that solution saves correctly
        jldsave("test.jld2"; sol_bwd, sol_fwd)
        recovered_sol_fwd = JLD2.load("test.jld2", "sol_fwd")
        recovered_sol_bwd = JLD2.load("test.jld2", "sol_bwd")
        @test sol_fwd == recovered_sol_fwd
        @test sol_bwd == recovered_sol_bwd
        rm("test.jld2")

        @test iszero(zero(eltype(res_optical)))
        @test all(@. isa(string(res_optical), String))
        @test all(@. residual(res_optical) == tuple(ra(res_optical), dec(res_optical)))
        @test all(@. weight(res_optical) == w8s)
        @test all(@. debias(res_optical) == bias)
        @test sqrt(chi2(res_optical)) ≤ sum(chi, res_optical)
        @test all(@. logchi(res_optical) < log10chi(res_optical) || chi(res_optical) > 1)

        # Compute mean optical astrometric residual (right ascension and declination)
        z_optical = NEOs.normalized_residual.(res_optical)
        res_ra, res_dec = first.(z_optical), last.(z_optical)
        mean_ra, mean_dec = mean(res_ra), mean(res_dec)
        std_ra, std_dec = std(res_ra), std(res_dec)
        chi2_ra, chi2_dec = chi2(res_ra), chi2(res_dec)
        nms_ra, nms_dec = nms(res_ra), nms(res_dec)
        nrms_ra, nrms_dec = nrms(res_ra), nrms(res_dec)

        @test mean_ra ≈ 0.0096 atol=1e-4
        @test mean_dec ≈ -0.0048 atol=1e-4
        @test std_ra ≈ 0.0852 atol=1e-4
        @test std_dec ≈ 0.0414 atol=1e-4
        @test chi2_ra ≈ 3.1699 atol=1e-4
        @test chi2_dec ≈ 0.7496 atol=1e-4
        @test nms_ra ≈ 0.0073 atol=1e-4
        @test nms_dec ≈ 0.0017 atol=1e-4
        @test nrms_ra ≈ 0.0857 atol=1e-4
        @test nrms_dec ≈ 0.0417 atol=1e-4

        radecOBS = measure.(optical_Apophis)
        radecJPL = compute_radec_rad.(optical_Apophis; xva = et -> bwdfwdeph(et, sol_bwd, sol_fwd))
        radecNEOs = @.(tuple(
            scalarra(res_optical)  / cos(last(radecOBS)) + first(radecOBS),
            scalardec(res_optical) + last(radecOBS)
        ))
        @test all(isapproxtuple(x, y; atol) for (x, y) in zip(radecJPL, radecNEOs))

        # Taylorized vs non-taylorized optical and radar astrometry
        taylorizedradectests(observatory.(optical_Apophis), date.(optical_Apophis),
            q0, sol_bwd, sol_fwd, params)
        taylorizeddelaytests(observatory.(radar_Apophis), date.(radar_Apophis),
            q0, sol_bwd, sol_fwd, params)

        opticalmotiontests(first(optical_Apophis), q0, sol_bwd, sol_fwd, params)
        @testset "Light time and reuse of astrometry buffers" begin
            optical = first(optical_Apophis)
            radar = first(radar_Apophis)
            ob = NEOs.OpticalBuffer(q0[1], optical)
            rb = NEOs.RadarBuffer(q0[1], radar, 10)
            eph = (xva = (sol_bwd, sol_fwd), xvs = params.eph_su, xve = params.eph_ea)
            x = nontaylorizedephs(sol_bwd, sol_fwd, params)

            # Each correction evaluates the asteroid once on the down-leg
            # and the Earth once on the up-leg, in addition to the initial
            # and final evaluations outside the loops.
            for (criterion, count) in ((LightTimeTolerance(), 2),
                                       (LightTimeTolerance(atol = 1.0, miniter = 3), 3),
                                       (LightTimeTolerance(miniter = 1, maxiter = 1), 1),
                                       (4, 4))
                na, ne = Ref(0), Ref(0)
                xva = t -> (na[] += 1; x.xva(t))
                xve = t -> (ne[] += 1; x.xve(t))
                compute_delay(observatory(radar), date(radar); niter = criterion,
                              xva, xve, xvs = x.xvs)
                @test na[] == count + 3
                @test ne[] == count + 1
            end

            # For these observations one correction already recovers the
            # converged values to the precision tested here.
            for niter in (0, 1, 5)
                angles, echo = if iszero(niter)
                    (526045.09008520, 47930.57255528), (188252021.807837, -100899.62817936)
                else
                    (526045.08939155, 47930.57269834), (188248038.414928, -100849.11426395)
                end
                @test isapproxtuple(compute_radec(optical, ob; niter, eph...), angles; atol = 1e-6)
                @test isapproxtuple(radar_astrometry(radar, rb; niter, eph...), echo; rtol = 1e-10)
                @test isapproxtuple(compute_radec(optical; niter, x...), angles; atol = 1e-6)
                τ = compute_delay(observatory(radar), date(radar); niter, x...)
                @test isapproxtuple((τ[0], -NEOs.frequency(radar) * τ[1]), echo; rtol = 1e-10)
            end

            # Independently solve for the emission time by successive substitution.
            tr = dtutc2et(date(optical))
            receiver = x.xve(tr)[1:3] + ob.observer[1:3]
            e = norm(receiver - x.xvs(tr)[1:3])
            tb = tr
            for _ in 1:8
                asteroid = x.xva(tb)[1:3]
                ρ = norm(asteroid - receiver)
                p = norm(asteroid - x.xvs(tb)[1:3])
                tb = tr - (ρ / NEOs.clightkms + NEOs.shapiro_delay(e, p, ρ))
            end
            @test NEOs.losvector(ob) ≈ x.xva(tb)[1:3] - receiver atol = 1e-6
            angles = compute_radec(optical, ob; eph...)
            @test NEOs.observables(optical, ob; eph...) == angles

            # Differencing delays temporarily shifts the cached reception time.
            delay, doppler = radar_astrometry(radar, rb; eph...)
            τ, ν = radar_astrometry(radar, rb; autodiff = false, tc = 10.0, eph...)
            @test τ ≈ delay
            @test ν ≈ doppler atol = 0.005
            @test NEOs.observables(radar, rb; eph...) == (delay, doppler)

            # An incompatible order makes the first shifted delay fail.
            @test_throws AssertionError radar_astrometry(radar, rb; autodiff = false,
                                                       tord = 8, eph...)
            @test radar_astrometry(radar, rb; eph...) == (delay, doppler)

            # Both intervals sample the same dates, 500 ms on either side.
            one_second = radar_astrometry(radar, rb; autodiff = false, eph...)
            @test radar_astrometry(radar, rb; autodiff = false, tc = 1.001, eph...) == one_second
            # A 1001 ms offset is not exactly representable in seconds.
            station, t, freq = observatory(radar), date(radar), NEOs.frequency(radar)
            τs, _ = radar_astrometry(station, t - Millisecond(1001), freq; eph...)
            τe, _ = radar_astrometry(station, t + Millisecond(1001), freq; eph...)
            _, ν = radar_astrometry(radar, rb; autodiff = false, tc = 2.002, eph...)
            @test ν ≈ -freq * (τe - τs) / 2.002
            for tc in (0.0, 0.0005, -1.0, Inf, NaN)
                @test_throws ArgumentError radar_astrometry(radar, rb; autodiff = false, tc, eph...)
            end
        end

        res_del = NEOs.normalized_residual.(res_radar[isdelay.(radar_Apophis)])
        res_dop = NEOs.normalized_residual.(res_radar[isdoppler.(radar_Apophis)])

        mean_del, mean_dop = mean(res_del), mean(res_dop)
        std_del, std_dop = std(res_del), std(res_dop)
        chi2_del, chi2_dop = chi2(res_del), chi2(res_dop)
        nms_del, nms_dop = nms(res_del), nms(res_dop)
        nrms_del, nrms_dop = nrms(res_del), nrms(res_dop)

        @test mean_del ≈ -0.852 atol=1e-3
        @test mean_dop ≈ -0.096 atol=1e-3
        @test std_del ≈ 1.012 atol=1e-3
        @test std_dop ≈ 0.419 atol=1e-3
        @test chi2_del ≈ 28.767 atol=1e-3
        @test chi2_dop ≈ 5.185 atol=1e-3
        @test nms_del ≈ 1.692 atol=1e-3
        @test nms_dop ≈ 0.179 atol=1e-3
        @test nrms_del ≈ 1.300 atol=1e-3
        @test nrms_dop ≈ 0.423 atol=1e-3

        res = vcat(res_ra, res_dec, res_del, res_dop)

        # Total statistics
        @test mean(res) ≈ -0.017 atol=1e-3
        @test std(res) ≈ 0.203 atol=1e-3
        @test chi2(res) ≈ 37.871 atol=1e-3
        @test nms(res) ≈ 0.042 atol=1e-3
        @test nrms(res) ≈ 0.204 atol=1e-3
    end

    @testset "Jet transport propagation and TaylorN serialization" begin

        # Test integration (Apophis)

        # Dynamical function
        dynamics = gravityonly!
        # Initial date of integration [Julian date TDB]
        jd0 = dtutc2jdtdb(DateTime(2029, 4, 13, 20))
        # Time of integration [years]
        nyears = 0.02
        # Perturbation to nominal initial condition (Taylor1 jet transport)
        dq = scaled_variables(order = 1)
        # Initial conditions
        q0 = [-0.9170913888342959, -0.37154308794738056, -0.1610606989484252,
              0.009701519087787077, -0.012766026792868212, -0.0043488589639194275] + dq
        # Propagation parameters
        params = Parameters(maxsteps = 10, order = 25, abstol = 1e-20, parse_eqs = true)

        # Test parsed vs non-parsed propagation
        sol = NEOs.propagate(dynamics, q0, jd0, 1.0, params)
        params = Parameters(params, parse_eqs = false)
        solnp = NEOs.propagate(dynamics, q0, jd0, 1.0, params)
        @test sol.t == solnp.t
        # TODO: fix roundoff differences near deep close approach in 2029
        @test norm(sol.p - solnp.p, Inf) / norm(solnp.p, Inf) < 4e-18 # 3.757708512785821e-20
        @test JLD2.writeas(typeof(sol)) == TaylorIntegration.TaylorSolutionNSerialization{Float64, 2}
        jldsave("test.jld2"; sol)
        recovered_sol = JLD2.load("test.jld2", "sol")
        @test sol == recovered_sol
        rm("test.jld2")

        params = Parameters(params; maxsteps = 1)
        sol, tvS, xvS, gvS = NEOs.propagate_root(dynamics, q0, jd0, nyears, params)

        @test JLD2.writeas(typeof(sol)) == TaylorIntegration.TaylorSolutionNSerialization{Float64, 2}
        jldsave("test.jld2"; sol, tvS, xvS, gvS)
        recovered_sol = JLD2.load("test.jld2", "sol")
        recovered_tvS = JLD2.load("test.jld2", "tvS")
        recovered_xvS = JLD2.load("test.jld2", "xvS")
        recovered_gvS = JLD2.load("test.jld2", "gvS")
        @test sol == recovered_sol
        @test tvS == recovered_tvS
        @test xvS == recovered_xvS
        @test gvS == recovered_gvS
        rm("test.jld2")

        # It is unlikely that such a short integration generates a non-trivial tvS, xvS and gvS.
        # Therefore, to test TaylorNSerialization we generate here a random TaylorN and check
        # it saves correctly...
        random_TaylorN = [cos(sum(dq .* rand(6))), sin(sum(dq .* rand(6))), tan(sum(dq .* rand(6)))]
        jldsave("test.jld2"; random_TaylorN)
        recovered_taylorN = JLD2.load("test.jld2", "random_TaylorN")
        @test recovered_taylorN == random_TaylorN
        rm("test.jld2")

    end

    @testset "Jet transport orbit propagation and astrometric observables: (99942) Apophis" begin

        # Dynamical functions
        dynamicsg  = gravityonly!
        dynamicsng = nongravs!
        # Integration parameters
        nyears = 10.0
        varorder = 1
        # Initial time [Julian date TDB, days since J2000 TDB]
        jd0 = datetime2julian(DateTime(2004, 6, 1))
        t0 = jd0 - PE.J2000
        # 7-DOF nominal solution from pha/apophis.jl script at epoch 2004-06-01T00:00:00.000 (TDB)
        q00 = [-1.0506627988664696, -0.060643124245514164, -0.0499709975200415,
               0.0029591416313078838, -0.014232335581939919, -0.0052184125285361415,
               -2.898870403031058e-14, 0.0, 0.0]
        scalings = vcat(fill(1e-8, 6), 1e-14)
        dq = scaled_variables("δx", scalings, order = varorder)
        q0 = q00 + vcat(dq, zero(dq[1]), zero(dq[1]))
        # Read optical astrometry file
        optical_Apophis = read_optical_mpc80(joinpath(TEST_DATA, "99942_Tholen_etal_2013.dat"))
        # Read radar astrometry file
        radar_Apophis = read_radar_jpl(joinpath(TEST_DATA, "99942_RADAR_2005_2013.json"))
        filter!(x -> year(date(x)) == 2005, radar_Apophis)
        mask_del, mask_dop = @. isdelay(radar_Apophis), isdoppler(radar_Apophis)
        del, dop = radar_Apophis[mask_del], radar_Apophis[mask_dop]
        # Time of first and last observation
        ti, tf = dtutc2days(first(optical_Apophis)), dtutc2days(last(optical_Apophis))
        # Orbit determination problem
        OD = ODProblem(dynamicsng, optical_Apophis, radar_Apophis, weights = Veres17, debias = Eggl20)
        # Weigths and debiasing corrections
        w8s, bias = weightmatrix.(covariances(OD)), debias(OD)

        # Test parsed vs non-parsed propagation: gravity-only model
        params = Parameters(maxsteps = 10, order = 25, abstol = 1e-20, parse_eqs = true,
                            radariter = 10, radarord = 10)
        sol   = NEOs.propagate(dynamicsg, q0[1:6], jd0, nyears, params)
        params = Parameters(params, parse_eqs = false)
        solnp = NEOs.propagate(dynamicsg, q0[1:6], jd0, nyears, params)
        @test sol.t == solnp.t
        @test norm(sol.p - solnp.p, Inf) < 1e-16
        @test sol == solnp

        # Test parsed vs non-parsed propagation: nongravitational model
        params = Parameters(params, parse_eqs = true)
        sol   = NEOs.propagate(dynamicsng, q0, jd0, nyears, params)
        params = Parameters(params, parse_eqs = false)
        solnp = NEOs.propagate(dynamicsng, q0, jd0, nyears, params)
        @test sol.t == solnp.t
        @test norm(sol.p - solnp.p, Inf) < 1e-16
        @test sol == solnp

        # Propagate orbit (nongrav model) and compute astrometric residuals
        params = Parameters(params;
            bwdoffset = (ti - t0) + 1,
            fwdoffset = (t0 - tf) + nyears * yr,
            maxsteps = 2_000, parse_eqs = true
        )
        sol_bwd, sol_fwd, _res_ = propres(OD, q0, jd0, params)
        res_optical, res_radar = _res_

        @test iszero(zero(eltype(res_optical)))
        @test all(@. isa(string(res_optical), String))
        @test all(@. residual(res_optical) == tuple(ra(res_optical), dec(res_optical)))
        @test all(@. weight(res_optical) == w8s)
        @test all(@. debias(res_optical) == bias)
        @test sqrt(chi2(res_optical)) ≤ sum(chi, res_optical)
        # @test all(@. logchi(res_optical) < log10chi(res_optical) || chi(res_optical) > 1)

        # Compute mean optical astrometric residual (right ascension and declination)
        z_optical = NEOs.normalized_residual.(res_optical)
        res_ra, res_dec = first.(z_optical), last.(z_optical)
        mean_ra, mean_dec = mean(res_ra), mean(res_dec)
        std_ra, std_dec = std(res_ra), std(res_dec)
        chi2_ra, chi2_dec = chi2(res_ra), chi2(res_dec)
        nms_ra, nms_dec = nms(res_ra), nms(res_dec)
        nrms_ra, nrms_dec = nrms(res_ra), nrms(res_dec)

        @test mean_ra ≈ 0.0047 atol=1e-4
        @test mean_dec ≈ -0.0061 atol=1e-4
        @test std_ra ≈ 0.0858 atol=1e-4
        @test std_dec ≈ 0.0413 atol=1e-4
        @test chi2_ra ≈ 3.1824 atol=2e-4
        @test chi2_dec ≈ 0.7517 atol=1e-4
        @test nms_ra ≈ 0.0074 atol=1e-4
        @test nms_dec ≈ 0.0017 atol=1e-4
        @test nrms_ra ≈ 0.0858 atol=1e-4
        @test nrms_dec ≈ 0.0417 atol=1e-4

        radecOBS = measure.(optical_Apophis)
        radecJPL = compute_radec_rad.(optical_Apophis; xva = et -> bwdfwdeph(et, sol_bwd, sol_fwd))
        radecNEOs = @.(tuple(
            scalarra(res_optical)  / cos(last(radecOBS)) + first(radecOBS),
            scalardec(res_optical) + last(radecOBS)
        ))
        @test all(isapproxtuple(x, y; atol) for (x, y) in zip(radecJPL, radecNEOs))

        # Taylorized vs non-taylorized optical and radar astrometry
        taylorizedradectests(observatory.(optical_Apophis), date.(optical_Apophis),
            q0, sol_bwd, sol_fwd, params)
        taylorizeddelaytests(observatory.(radar_Apophis), date.(radar_Apophis),
            q0, sol_bwd, sol_fwd, params)

        opticalmotiontests(first(optical_Apophis), q0, sol_bwd, sol_fwd, params)

        # Reusing the optical buffer must also reproduce the derivatives.
        let x = first(optical_Apophis)
            buffer = NEOs.OpticalBuffer(q0[1], x)
            eph = (xvs = params.eph_su, xve = params.eph_ea, xva = (sol_bwd, sol_fwd))
            angles = deepcopy(compute_radec(x, buffer; eph...))
            @test compute_radec(x, buffer; eph...) == angles
        end

        # Compute mean radar (time-delay and Doppler-shift) residuals
        res_del = residual.(res_radar[mask_del])
        res_dop = residual.(res_radar[mask_dop])

        # Doppler astrometry residuals at nominal solution are within one sigma
        @test abs(res_dop[1]()) ≤ rms(dop[1])
        @test abs(res_dop[2]()) ≤ rms(dop[2])
        @test abs(res_dop[3]()) ≤ rms(dop[3])
        @test abs(res_dop[4]()) ≤ rms(dop[4])
        # Delay astrometry residuals at nominal solution are within one sigma
        @test abs(res_del[1]()) ≤ rms(del[1])
        @test abs(res_del[2]()) ≤ rms(del[2])

        dq_sample = 2ones(7)
        # Doppler astrometry residuals at non-nominal solution
        @test abs(res_dop[1]()) ≤ abs(res_dop[1](dq_sample))
        @test abs(res_dop[2]()) ≤ abs(res_dop[2](dq_sample))
        @test abs(res_dop[3]()) ≤ abs(res_dop[3](dq_sample))
        @test abs(res_dop[4]()) ≤ abs(res_dop[4](dq_sample))
        # Delay astrometry residuals at non-nominal solution
        @test abs(res_del[1]()) ≤ abs(res_del[1](dq_sample))
        @test abs(res_del[2]()) ≤ abs(res_del[2](dq_sample))

    end

end
