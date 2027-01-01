# This file is part of the NEOs.jl package; MIT licensed

using NEOs
using Dates
using PlanetaryEphemeris
using LinearAlgebra
using StaticArraysCore
using TaylorIntegration: TaylorSolution
using TaylorSeries: TaylorSeries, Taylor1, TaylorN
using Test

using NEOs: OpticalMPC80, RadarJPL, AbstractOpticalVector, RadarResidual, KeplerianElements,
      EquinoctialElements, AttributableElements, μ_S, opticalindices, equatorial2ecliptic,
      ecliptic2equatorial, numtypes, sseph, covariance, scalartype, opticaltype, radartype,
      dof, hasradar, μ_E
using SPICE: furnsh, spkgeo
using Statistics: mean

const μ_SUN_DE441 = 2.9591220828411956E-04
const TEST_DATA = joinpath(pkgdir(NEOs), "test", "data")
const OpticalOrbit{T} = LeastSquaresOrbit{typeof(newtonian!), T, T, Vector{OpticalMPC80{T}}}
const RadarOrbit{T} = LeastSquaresOrbit{typeof(newtonian!), T, T, Vector{OpticalMPC80{T}},
    Vector{RadarJPL{T}}, Vector{RadarResidual{T, T}}}

furnsh(joinpath(TEST_DATA, "test.bsp"))

function iodsuboptical(optical::AbstractOpticalVector, N::Int = 3)
    tracklets = reduce_tracklets(optical)
    idxs = opticalindices(tracklets[1:N])
    suboptical = optical[idxs]
    return suboptical
end

# Maximum relative error
mre(x, y, z) = maximum(@. abs(x - y) / z)

# Mahalanobis distance
mahalanobis(x::AbstractVector, μ::AbstractVector, Σ::AbstractMatrix) =
        sqrt((x - μ)' * inv(Diagonal(Σ)) * (x - μ))

function jpl_compatibility_tests(spkid, orbit, params, bounds; propagation_bound = bounds[3],
                                 eqn2kep_bound = bounds[5])
    @testset "Compatibility with JPL" begin
        # Reference epoch
        t0 = epoch(orbit)
        et0 = t0 * daysec
        mjd0 = t0 + MJD2000
        # JPL vectors
        JPL_CAR = kmsec2auday(spkgeo(spkid, et0, "J2000", 0)[1])
        JPL_HEL = kmsec2auday(spkgeo(spkid, et0, "ECLIPJ2000", 10)[1])
        JPL_KEP = cartesian2keplerian(JPL_HEL, mjd0; μ = μ_SUN_DE441)
        JPL_EQN = keplerian2equinoctial(JPL_KEP, mjd0; μ = μ_SUN_DE441)
        JPL_GEO = kmsec2auday(spkgeo(spkid, et0, "J2000", 399)[1])
        JPL_ATTR = cartesian2attributable(JPL_GEO)
        # Barycentric cartesian sate vector
        q0, σ0 = orbit(), sigmas(orbit)
        @test mre(q0, JPL_CAR, σ0) < bounds[1]
        # Osculating elements
        kep = keplerian(orbit, params)
        eqn = equinoctial(orbit, params)
        attr = attributable(orbit, params)
        @test conicsection(kep) == conicsection(eqn) == :elliptic
        @test conicsection(attr) == :hyperbolic
        @test gm(kep) == gm(eqn) == μ_S
        @test gm(attr) == μ_E
        @test epoch(kep) == epoch(eqn) == epoch(attr) == mjd0
        @test frame(kep) == frame(eqn) == :ecliptic
        @test frame(attr) == :equatorial
        @test isa(string(kep), String) && isa(string(eqn), String) &&
              isa(string(attr), String)
        kep0, σkep0 = elements(kep), sigmas(kep)
        eqn0, σeqn0 = elements(eqn), sigmas(eqn)
        attr0, σattr0 = elements(attr), sigmas(attr)
        @test mre(kep0, JPL_KEP, σkep0) < bounds[2]
        @test mre(eqn0, JPL_EQN, σeqn0) < bounds[2]
        @test mre(attr0, JPL_ATTR, σattr0) < bounds[2]
        q1 = equatorial2ecliptic(q0 - params.eph_su(t0))
        q2 = q0 - params.eph_ea(t0)
        @test mre(q1, keplerian2cartesian(kep0, mjd0; μ = μ_S), σ0) < bounds[3]
        @test mre(q1, equinoctial2cartesian(eqn0; μ = μ_S), σ0) < bounds[3]
        @test mre(q2, attributable2cartesian(attr0), σ0) < bounds[3]
        @test mre(kep(mjd0 + yr), eqn(mjd0 + yr), σ0) < propagation_bound
        @test mre(cartesian2keplerian(q1, mjd0; μ = μ_S), kep0, σkep0) < bounds[4]
        @test mre(cartesian2equinoctial(q1; μ = μ_S), eqn0, σeqn0) < bounds[4]
        @test mre(cartesian2attributable(q2), attr0, σattr0) < bounds[4]
        @test mre(keplerian2equinoctial(kep0, mjd0; μ = μ_S), eqn0, σeqn0) < bounds[5]
        @test mre(equinoctial2keplerian(eqn0, mjd0; μ = μ_S), kep0, σkep0) < eqn2kep_bound
        _kep_ = keplerian(orbit, params, t0 - 30)
        _eqn_ = equinoctial(orbit, params, t0 - 30)
        _attr_ = attributable(orbit, params, t0 - 30)
        @test mahalanobis(elements(kep), elements(_kep_), covariance(kep)) > 1
        @test mahalanobis(elements(kep), elements(_kep_), covariance(_kep_)) > 1
        @test mahalanobis(elements(eqn), elements(_eqn_), covariance(eqn)) > 1
        @test mahalanobis(elements(eqn), elements(_eqn_), covariance(_eqn_)) > 1
        @test mahalanobis(elements(attr), elements(_attr_), covariance(attr)) > 1
        @test mahalanobis(elements(attr), elements(_attr_), covariance(_attr_)) > 1
    end
end

@testset "AbstractOsculatingElements" begin

    @testset "Near-parabolic time of flight" begin
        # At D = 1 the first three terms in β follow from integrating
        # (1 + D²) / (1 - βD²)^2 term by term.
        β = Taylor1(Float64, 2)
        τ = NEOs.barkertime(1.0, β)
        @test [τ[k] for k in 0:2] ≈ [4/3, 16/15, 36/35]
        D = NEOs.barkeranomaly(τ, β)
        @test [D[k] for k in 0:2] ≈ [1.0, 0.0, 0.0]
        for b in (-0.02, -1E-10, 0.0, 1E-10, 0.02), d in (-2.0, 0.0, 0.4, 2.0)
            time = first(NEOs.quadgk(x -> (1 + x^2) / (1 - b*x^2)^2, 0.0, d))
            @test NEOs.barkertime(d, b) ≈ time atol = 1E-13
            @test NEOs.barkeranomaly(time, b) ≈ d atol = 1E-13
        end
        @test isnothing(NEOs.barkertime(10.0, 0.1))
        @test isnothing(NEOs.barkeranomaly(100.0, -0.1))
    end

    @testset "Parabolic elements and derivatives" begin
        # Exact periapsis with unit distance and escape speed sqrt(2).
        x = [1.0, 0, 0, 0, 1, 1]
        k = cartesian2keplerian(x, 0.0; μ = 1.0)
        @test k ≈ [1, 1, 45, 0, 0, 0]
        kep = KeplerianElements(1.0, 0.0, :ecliptic, k, SMatrix{6,6}(1.0I))
        @test conicsection(kep) == :parabolic
        @test pericenter(kep) ≈ 1 && iszero(timeperipass(kep))
        @test semimajoraxis(kep) == Inf
        @test_throws ArgumentError meananomaly(kep)
        @test_throws ArgumentError keplerian2equinoctial(k, 0.0; μ = 1.0)
        @test_throws ArgumentError cartesian2equinoctial(x; μ = 1.0)
        @test kep() ≈ x
        # D = ±1 gives true anomaly ±90 degrees.
        for s in (-1, 1)
            @test kep(s * 4sqrt(2)/3) ≈ [0, s*sqrt(2), s*sqrt(2), -s/sqrt(2), 0.5, 0.5]
        end

        NEOs.set_od_order(Float64, 2)
        δ = TaylorSeries.variables(Float64, 2)
        for tp in (-200.0, 0.0, 200.0)
            k0 = [1.3, 1.0, 45.0, 35.0, 160.0, tp] + δ
            x0 = keplerian2cartesian(k0, 0.0)
            for Δe in (-1E-9, 0.0, 1E-9)
                k1 = copy(k0)
                k1[2] += Δe
                x1 = keplerian2cartesian(k1, 0.0; cometary = true)
                # Compare all coefficients through second order with the
                # parabolic limit, then check the inverse map independently.
                @test maximum(norm, x1 - x0) < 1E-7
                k2 = cartesian2keplerian(x1, 0.0; cometary = true)
                @test maximum(norm, k2 - k1) < 1E-9
            end
        end
    end

    @testset "Rotation between the equatorial plane and the ecliptic" begin
        using NEOs: eq2ecl, ecl2eq, ϵ0_deg

        rv = [−0.18034828526, 0.94069105951, 0.34573599029,
              −0.0162659397882, 4.39154800E−5, −0.000395204013]
        drv = [7.12E−9, 1.94E−9, 5.41E−9, 4.79E−11, 6.72E−11, 1.38E−10]

        @test eq2ecl() * ecl2eq() ≈ I
        @test eq2ecl(-ϵ0_deg) * ecl2eq(-ϵ0_deg) ≈ I

        _rv_ = ecliptic2equatorial(equatorial2ecliptic(rv))
        @test mre(rv, _rv_, drv) < 6E-8
    end

    @testset "Pérez-Hernández & Benet (2022) Apophis OR7 orbit" begin
        # Physical parameters

        # https://ssd.jpl.nasa.gov/tools/sbdb_lookup.html#/?sstr=Apophis
        D = 0.34                # km
        p = 0.35
        A = p/3
        # https://en.wikipedia.org/wiki/99942_Apophis
        ρ = 2.6                 # g/cm³
        # https://doi.org/10.1016/j.icarus.2014.01.026
        ϕ = 165.0               # deg

        # Pérez-Hernández & Benet (2022) Apophis OR7 orbit
        # See Tables 2 and 3 of the Supplementary Information in
        # https://doi.org/10.1038/s43247-021-00337-x

        # Reference epoch [TDB]
        jd0 = 2459200.5                      # JD
        mjd0 = jd0 + (MJD2000 - PE.J2000)       # MJD

        # Cartesian state vector [au, au/day]
        rv = [−0.18034828526, 0.94069105951, 0.34573599029,
            −0.0162659397882, 4.39154800E−5, −0.000395204013]
        drv = [7.12E−9, 1.94E−9, 5.41E−9, 4.79E−11, 6.72E−11, 1.38E−10]

        # Keplerian elements
        e, de = 0.19150886716, 1.60E-9
        q, dq = 0.74585305033, 1.54E−9                           # au
        tp, dtp = 2459101.04092537 + (MJD2000 - PE.J2000), 1.17E−6  # MJDTDB
        Ω, dΩ = 204.04199116, 8.81E−6                            # deg
        ω, dω = 126.65396094, 9.37E−6                            # deg
        i, di = 3.336773201, 1.74E−7                             # deg
        a, da = q / (1 - e), hypot(dq/(1-e), q*de/(1-e)^2)       # au
        M = rad2deg(sqrt(μ_S / a^3)) * (mjd0 - tp)               # deg
        dM = hypot(-3*M*da/(2a), -M*dtp/(jd0 - tp))
        A2, dA2 = -2.8988E-14, 2.48E-16                          # au/day^2
        adot, dadot = −199.0, 1.5                                # m/yr
        kep = KeplerianElements(μ_S, mjd0, :ecliptic,
            SVector{6}(a, e, i, ω, Ω, M),
            SMatrix{6, 6}(diagm([da^2, de^2, di^2, dω^2, dΩ^2, dM^2]))
        )

        @test numtypes(kep) == (Float64, Float64)
        @test isa(string(kep), String)
        @test !iscircular(kep) && iselliptic(kep) &&
              !isparabolic(kep) && !ishyperbolic(kep)
        @test conicsection(kep) == :elliptic
        @test gm(kep) == μ_S
        @test epoch(kep) == mjd0
        @test date(kep) == DateTime(2020, 12, 17, 00, 00)
        @test frame(kep) == :ecliptic
        @test sigmas(kep) ≈ [da, de, di, dω, dΩ, dM]

        @test semimajoraxis(kep) ≈ a
        @test pericenter(kep) ≈ q
        @test eccentricity(kep) ≈ e
        @test inclination(kep) ≈ i
        @test argperi(kep) ≈ ω
        @test longascnode(kep) ≈ Ω
        @test meananomaly(kep) ≈ M
        @test timeperipass(kep) ≈ tp

        # Expected vs reported average semimajor axis drift [m/yr]
        _adot_ = expectedadot(a, e, D, ρ, ϕ, A) * au / 1E3
        @test abs(adot / _adot_) ≤ 2
        # Conversion between A2 and adot [au, day]
        _adot_ = yarkp2adot(A2, a, e)
        _A2_ = adot2yarkp(_adot_, a, e)
        @test A2 ≈ _A2_
        # Computed vs reported average semimajor axis drift [m/yr]
        _adot_ = 1E3au * yr * _adot_
        _dadot_ = hypot(_adot_*dA2/A2, -_adot_*da/(2a), 2*_adot_*e*de/(1 - e^2))
        @test abs((adot - _adot_) / adot) < 1.6E-4
        @test abs((dadot - _dadot_) / dadot) < 1.4E-1
    end

    @testset "JPL 3I/ATLAS #44 Orbit" begin
        # JPL 3I/ATLAS #44 orbit
        # See https://ssd.jpl.nasa.gov/tools/sbdb_lookup.html#/?sstr=3I

        # Reference epoch [TDB]
        jd0 = 2460894.5                      # JD
        mjd0 = jd0 + (MJD2000 - PE.J2000)       # MJD

        # Keplerian elements
        a, da = -0.2639243367163182, 5.5149E-7                          # au
        q, dq = 1.356418761995381, 1.6452E-6                            # au
        e, de = 6.139422831829797, 1.4616E-5
        i, di = 175.1130917268881, 1.3912E-5	                        # deg
        ω, dω = 128.0096924001076, 0.00021962	                        # deg
        Ω, dΩ =	322.1566239181344, 0.00021152	                        # deg
        M, dM = -606.8465596139827, 0.0016883                           # deg
        tp, dtp = 2460977.982217865578 + (MJD2000 - PE.J2000), 3.133E-5    # MJDTDB
        kep = KeplerianElements(μ_S, mjd0, :ecliptic,
            SVector{6}(q, e, i, ω, Ω, tp),
            SMatrix{6, 6}(diagm([dq^2, de^2, di^2, dω^2, dΩ^2, dtp^2]))
        )

        @test numtypes(kep) == (Float64, Float64)
        @test isa(string(kep), String)
        @test !iscircular(kep) && !iselliptic(kep) &&
              !isparabolic(kep) && ishyperbolic(kep)
        @test conicsection(kep) == :hyperbolic
        @test gm(kep) == μ_S
        @test epoch(kep) == mjd0
        @test date(kep) == DateTime(2025, 8, 7, 00, 00)
        @test frame(kep) == :ecliptic
        @test sigmas(kep) ≈ [dq, de, di, dω, dΩ, dtp]

        @test semimajoraxis(kep) ≈ a
        @test pericenter(kep) ≈ q
        @test eccentricity(kep) ≈ e
        @test inclination(kep) ≈ i
        @test argperi(kep) ≈ ω
        @test longascnode(kep) ≈ Ω
        @test meananomaly(kep) ≈ M
        @test timeperipass(kep) ≈ tp

        # Conversions to other sets of elements
        kep0, σkep0 = elements(kep), sigmas(kep)
        kep1 = cartesian2keplerian(keplerian2cartesian(kep0, mjd0; μ = μ_S), mjd0; μ = μ_S)
        kep2 = equinoctial2keplerian(keplerian2equinoctial(kep0, mjd0; μ = μ_S), mjd0; μ = μ_S)
        @test mre(kep0, kep1, σkep0) < 3.1E-10
        @test mre(kep0, kep2, σkep0) < 1.3E-10
    end

end

@testset "Admissible region" begin
    using NEOs: AdmissibleRegion, R_SI, k_gauss, μ_ES, numberofcomponents,
          rangedomain, rangeratedomain, rangerate, rangerates, arenergydis,
          argoldensearch, arboundary, opposition_angle, boundary_projection,
          topo2bary, bary2topo, arW, ardW, ard2W, arS, ardS, ard2S, arG, G⁻¹0

    function distance(A, x, m, ρ, v_ρ)
        y = rangerate(A, x, m)
        return hypot(x - ρ, y - v_ρ)
    end

    @testset "One component" begin

        # Read optical astrometry
        optical = read_optical_mpc80(joinpath(TEST_DATA, "2024BX1.txt"))
        # Parameters
        params = Parameters()
        # First tracklet
        optical = optical[1:3]
        tracklet = reduce_tracklets(optical)[1]
        # Admissible region
        A = AdmissibleRegion(tracklet, params)

        # Values by November 11, 2026

        # Zero AdmissibleRegion
        @test iszero(zero(AdmissibleRegion{Float64}))
        # Custom print
        @test sprint(show, A) ==
            "Admissible region around 2024-01-20T21:50:15.360 at GINOP-KHK, Piszkesteto"
        @test sprint(show, MIME("text/plain"), A) == """
        AdmissibleRegion{Float64}
            Observatory:         GINOP-KHK, Piszkesteto
            Date:                2024-01-20T21:50:15.360
            Attributable:        [116.61547, 45.39840, -3.21667, 5.76667, 18.03]\
        """
        # Number of components
        @test numberofcomponents(A) == 1
        # Coefficients
        α, δ, v_α, v_δ, h = attributable(A)
        @test length(A.coeffs) == 6
        @test A.coeffs[1] ≈ dot(A.observer[1:3], A.observer[1:3])
        @test A.coeffs[3] == v_α^2 * cos(δ)^2 + v_δ^2  # proper motion squared
        @test A.coeffs[5] ≈ dot(A.observer[4:6], A.observer[4:6])
        @test opposition_angle(A) == acos(A.coeffs[6] / (2 * sqrt(A.coeffs[1])))
        # Boundary functions
        xmin, xmax = rangedomain(A)
        @test arW(A, xmin) * arW(A, xmax) > 0
        @test ardW(A, xmin) * ardW(A, xmax) < 0
        @test ard2W(A, xmin) * ard2W(A, xmax) > 0
        @test arS(A, xmin) * arS(A, xmax) > 0
        @test ardS(A, xmin) * ardS(A, xmax) > 0
        @test ard2S(A, xmin) * ard2S(A, xmax) > 0
        @test arG(A, xmin) * arG(A, xmax) < 0
        # Energy discriminant
        @test arenergydis(A, xmin, :outer) > 0
        @test arenergydis(A, xmax, :outer) ≈ 0 atol = 1E-18
        @test arenergydis(A, nextfloat(xmax), :outer) < 0
        ρ0 = min(R_SI, G⁻¹0(A))
        @test arenergydis(A, xmin, :inner) > 0
        @test arenergydis(A, ρ0, :inner) ≈ 0 atol = 1E-18
        @test arenergydis(A, nextfloat(ρ0), :inner) < 0
        @test_throws ArgumentError arenergydis(A, xmin, :invalid)
        # Range-rate
        ymin, ymax = rangeratedomain(A)
        xmid, ymid = (xmin + xmax) / 2, (ymin + ymax) / 2
        @test rangerates(A, xmin, :outer) == A.v_ρ_domain
        @test minimum(rangerates(A, xmax, :outer)) ≈ ymid atol = 8E-10
        @test isempty(rangerates(A, nextfloat(xmax), :outer))
        @test rangerate(A, xmin, :min, :outer) == A.v_ρ_domain[1]
        @test rangerate(A, xmin, :max, :outer) == A.v_ρ_domain[2]
        @test rangerate(A, xmax, :min, :outer) ≈ rangerate(A, xmax, :max, :outer) atol= 8E-10
        a, b = rangerates(A, xmin, :inner)
        @test a ≈ -b atol = 1E-18
        @test rangerates(A, ρ0, :inner) == [zero(ρ0)]
        @test isempty(rangerates(A, nextfloat(ρ0), :inner))
        @test rangerate(A, xmin, :min, :inner) ≈ -rangerate(A, xmin, :max, :inner) atol = 1E-18
        @test_throws ArgumentError rangerates(A, xmin, :invalid)
        @test_throws ArgumentError rangerate(A, xmin, :min, :invalid)
        @test_throws ArgumentError rangerate(A, xmin, :max, :invalid)
        @test_throws ArgumentError rangerate(A, xmin, :invalid, :outer)
        @test_throws ArgumentError rangerate(A, xmin, :invalid, :inner)
        @test_throws AssertionError rangerate(A, ρ0, :min, :inner)
        @test_throws AssertionError rangerate(A, ρ0, :max, :inner)
        # Golden section search
        ρ, v_ρ = argoldensearch(A, xmin, xmax, :min, :outer, 1E-20)
        @test xmin ≤ ρ ≤ xmax
        @test v_ρ ≤ ymin
        @test (ρ, v_ρ) == argoldensearch(A, ρ, ρ, :min, :outer, 1E-20)
        ρ, v_ρ = argoldensearch(A, xmin, xmax, :max, :outer, 1E-20)
        @test xmin ≤ ρ ≤ xmax
        @test v_ρ ≥ ymax
        @test (ρ, v_ρ) == argoldensearch(A, ρ, ρ, :max, :outer, 1E-20)
        ρ, v_ρ = argoldensearch(A, xmin, ρ0, :min, :inner, 1E-20)
        @test xmin ≤ ρ ≤ ρ0
        @test ymin ≤ v_ρ ≤ ymax
        @test (ρ, v_ρ) == argoldensearch(A, ρ, ρ, :min, :inner, 1E-20)
        ρ, v_ρ = argoldensearch(A, xmin, ρ0, :max, :inner, 1E-20)
        @test xmin ≤ ρ ≤ ρ0
        @test ymin ≤ v_ρ ≤ ymax
        @test (ρ, v_ρ) == argoldensearch(A, ρ, ρ, :max, :inner, 1E-20)
        # Boundary parametrization
        O0 = arboundary(A, 0.0, :outer, :linear)
        O1 = arboundary(A, 1.0, :outer, :linear)
        O2 = arboundary(A, 2.0, :outer, :linear)
        O3 = arboundary(A, 3.0, :outer, :linear)
        @test O0[1] == O1[1] == xmin
        @test [O0[2], O1[2]] == A.v_ρ_domain
        @test O2[1] == xmax
        @test norm(O0 - O3) < 9E-18
        L0 = arboundary(A, 0.0, :outer, :log)
        L1 = arboundary(A, 1.0, :outer, :log)
        L2 = arboundary(A, 2.0, :outer, :log)
        L3 = arboundary(A, 3.0, :outer, :log)
        @test L0[1] == log10(O0[1])
        @test L1[1] == log10(O1[1])
        @test L2[1] == log10(O2[1])
        @test L3[1] ≈ log10(O3[1]) atol = 8E-15
        I0 = arboundary(A, 0.0, :inner, :linear)
        I1 = arboundary(A, 1.0, :inner, :linear)
        I2 = arboundary(A, 2.0, :inner, :linear)
        @test I0[1] ≈ I2[1] atol = 1E-18
        @test I0[2] ≈ -I2[2] atol = 1E-18
        @test I1[1] ≈ ρ0 atol = 1E-18
        @test I1[2] ≈ 0.0 atol = 1E-10
        P0 = arboundary(A, 0.0, :inner, :log)
        P1 = arboundary(A, 1.0, :inner, :log)
        P2 = arboundary(A, 2.0, :inner, :log)
        @test P0[1] == P2[1] == log10(I0[1]) == log10(I2[1])
        @test P1[1] == log10(I1[1])
        @test_throws ArgumentError arboundary(A, 0.0, :invalid, :log)
        @test_throws ArgumentError arboundary(A, 0.0, :invalid, :linear)
        @test_throws ArgumentError arboundary(A, 0.0, :inner, :invalid)
        @test_throws ArgumentError arboundary(A, 0.0, :outer, :invalid)
        # In
        @test O0 in A
        @test O1 in A
        @test O2 in A
        @test O3 in A
        @test I0 in A
        @test I1 in A
        @test I2 in A
        @test (xmin, ymid) in A
        @test !( (prevfloat(xmin), ymid) in A )
        @test !( (nextfloat(xmax), ymid) in A )
        @test !( (xmin, prevfloat(ymin)) in A )
        @test !( (xmin, nextfloat(ymax)) in A )
        # Topocentric to barycentric conversion
        @test norm(bary2topo(A, topo2bary(A, O0...)) .- O0) < 8E-6
        @test norm(bary2topo(A, topo2bary(A, O1...)) .- O1) < 8E-6
        @test norm(bary2topo(A, topo2bary(A, O2...)) .- O2) < 8E-6
        @test norm(bary2topo(A, topo2bary(A, O3...)) .- O3) < 8E-6
        @test norm(bary2topo(A, topo2bary(A, I0...)) .- I0) < 8E-6
        @test norm(bary2topo(A, topo2bary(A, I1...)) .- I1) < 8E-6
        @test norm(bary2topo(A, topo2bary(A, I2...)) .- I2) < 8E-6
        # Curvature
        w8s = Veres17(optical)
        C, Γ_C = curvature(optical, w8s)
        σ_C = sqrt.(diag(Γ_C))
        @test all( abs.(C) ./ σ_C .> 0.02)
        χ2 = C' * inv(Γ_C) * C
        @test χ2 > 2.7
        # Boundary projection
        ρs = [prevfloat(xmin), xmin, xmid, xmax, nextfloat(xmax)]
        v_ρs = [prevfloat(ymin), ymin, ymid, ymax, nextfloat(ymax)]
        for (ρ, v_ρ) in Iterators.product(ρs, v_ρs)
            x, y = boundary_projection(A, ρ, v_ρ)
            if (ρ, v_ρ) in A
                @test x == ρ && y == v_ρ
            elseif ρ ≤ xmin
                @test x == xmin && ymin ≤ y ≤ ymax
            elseif ρ ≥ xmax
                @test x == xmax && y == ymid
            else
                m = v_ρ > ymid ? :max : :min
                @test distance(A, x, m, ρ, v_ρ) < distance(A, x - 1E-4, m, ρ, v_ρ)
                @test distance(A, x, m, ρ, v_ρ) < distance(A, x + 1E-4, m, ρ, v_ρ)
            end
        end

    end

    @testset "Two components" begin

        # Read optical astrometry
        optical = read_optical_mpc80(joinpath(TEST_DATA, "895907.txt"))
        # Parameters
        params = Parameters()
        # First tracklet
        optical = optical[1:3]
        tracklet = reduce_tracklets(optical)[1]
        # Admissible region
        A = AdmissibleRegion(tracklet, params)

        # Values by November 11, 2026

        # Zero AdmissibleRegion
        @test iszero(zero(AdmissibleRegion{Float64}))
        # Custom print
        @test sprint(show, A) ==
            "Admissible region around 2016-01-09T10:42:51.523 at Pan-STARRS 1, Haleakala"
        @test sprint(show, MIME("text/plain"), A) == """
        AdmissibleRegion{Float64}
            Observatory:         Pan-STARRS 1, Haleakala
            Date:                2016-01-09T10:42:51.523
            Attributable:        [132.58380, 6.56995, -0.02594, 0.00865, 23.32]\
        """
        # Number of components
        @test numberofcomponents(A) == 2
        # Coefficients
        α, δ, v_α, v_δ, h = attributable(A)
        @test length(A.coeffs) == 6
        @test A.coeffs[1] ≈ dot(A.observer[1:3], A.observer[1:3])
        @test A.coeffs[3] == v_α^2 * cos(δ)^2 + v_δ^2  # proper motion squared
        @test A.coeffs[5] ≈ dot(A.observer[4:6], A.observer[4:6])
        @test opposition_angle(A) == acos(A.coeffs[6] / (2 * sqrt(A.coeffs[1])))
        # Boundary functions
        xmin, xleft, xright, xmax = rangedomain(A)
        @test arW(A, xmin) * arW(A, xleft) > 0
        @test arW(A, xright) * arW(A, xmax) > 0
        @test ardW(A, xmin) * ardW(A, xleft) > 0
        @test ardW(A, xright) * ardW(A, xmax) < 0
        @test ard2W(A, xmin) * ard2W(A, xleft) > 0
        @test ard2W(A, xright) * ard2W(A, xmax) > 0
        @test arS(A, xmin) * arS(A, xleft) > 0
        @test arS(A, xright) * arS(A, xmax) > 0
        @test ardS(A, xmin) * ardS(A, xleft) > 0
        @test ardS(A, xright) * ardS(A, xmax) > 0
        @test ard2S(A, xmin) * ard2S(A, xleft) > 0
        @test ard2S(A, xright) * ard2S(A, xmax) > 0
        @test arG(A, xmin) * arG(A, xleft) < 0
        @test arG(A, xright) * arG(A, xmax) > 0
        # Energy discriminant
        @test arenergydis(A, xmin, :outer) > 0
        @test arenergydis(A, xleft, :outer) ≈ 0 atol = 1E-18
        @test arenergydis(A, nextfloat(xleft), :outer) < 0
        @test arenergydis(A, prevfloat(xright), :outer) < 0
        @test arenergydis(A, xright, :outer) ≈ 0 atol = 1E-18
        @test arenergydis(A, xmax, :outer) ≈ 0 atol = 1E-18
        @test arenergydis(A, nextfloat(xmax), :outer) < 0
        ρ0 = min(R_SI, G⁻¹0(A))
        @test arenergydis(A, xmin, :inner) > 0
        @test arenergydis(A, ρ0, :inner) ≈ 0 atol = 8E-7
        @test arenergydis(A, nextfloat(ρ0), :inner) > 0
        @test_throws ArgumentError arenergydis(A, xmin, :invalid)
        # Range-rate
        ymin, ymax = rangeratedomain(A)
        ymid = (ymin + ymax) / 2
        @test rangerates(A, xmin, :outer) == A.v_ρ_domain
        @test minimum(rangerates(A, xleft, :outer)) ≈ ymid atol = 8E-10
        @test isempty(rangerates(A, nextfloat(xleft), :outer))
        @test isempty(rangerates(A, prevfloat(xright), :outer))
        @test minimum(rangerates(A, xright, :outer)) ≈ ymid atol = 8E-10
        @test minimum(rangerates(A, xmax, :outer)) ≈ ymid atol = 8E-10
        @test isempty(rangerates(A, nextfloat(xmax), :outer))
        @test rangerate(A, xmin, :min, :outer) == A.v_ρ_domain[1]
        @test rangerate(A, xmin, :max, :outer) == A.v_ρ_domain[2]
        @test rangerate(A, xleft, :min, :outer) ≈ rangerate(A, xleft, :max, :outer) atol = 8E-10
        # @test rangerate(A, xright, :min, :outer) ≈ rangerate(A, xright, :max, :outer) atol = 8E-10
        # @test rangerate(A, xmax, :min, :outer) ≈ rangerate(A, xmax, :max, :outer) atol = 8E-10
        a, b = rangerates(A, xmin, :inner)
        @test a ≈ -b atol = 1E-18
        @test sum(rangerates(A, ρ0, :inner)) / 2 == zero(ρ0)
        @test isempty(rangerates(A, nextfloat(ρ0), :inner))
        @test rangerate(A, xmin, :min, :inner) ≈ -rangerate(A, xmin, :max, :inner) atol = 1E-18
        @test rangerate(A, ρ0, :min, :inner) ≈ -rangerate(A, ρ0, :max, :inner) atol = 1E-18
        @test_throws ArgumentError rangerates(A, xmin, :invalid)
        @test_throws ArgumentError rangerate(A, xmin, :min, :invalid)
        @test_throws ArgumentError rangerate(A, xmin, :max, :invalid)
        @test_throws ArgumentError rangerate(A, xmin, :invalid, :outer)
        @test_throws ArgumentError rangerate(A, xmin, :invalid, :inner)
        # Golden section search
        ρ, v_ρ = argoldensearch(A, xmin, xleft, :min, :outer, 1e-20)
        @test xmin ≤ ρ ≤ xleft
        @test v_ρ ≥ ymin
        @test (ρ, v_ρ) == argoldensearch(A, ρ, ρ, :min, :outer, 1e-20)
        ρ, v_ρ = argoldensearch(A, xright, xmax, :min, :outer, 1e-20)
        @test xright ≤ ρ ≤ xmax
        @test v_ρ ≤ ymid
        @test (ρ, v_ρ) == argoldensearch(A, ρ, ρ, :min, :outer, 1e-20)
        ρ, v_ρ = argoldensearch(A, xmin, xleft, :max, :outer, 1E-20)
        @test xmin ≤ ρ ≤ xleft
        @test v_ρ ≤ ymax
        @test (ρ, v_ρ) == argoldensearch(A, ρ, ρ, :max, :outer, 1E-20)
        ρ, v_ρ = argoldensearch(A, xright, xmax, :max, :outer, 1E-20)
        @test xright ≤ ρ ≤ xmax
        @test v_ρ ≥ ymid
        @test (ρ, v_ρ) == argoldensearch(A, ρ, ρ, :max, :outer, 1E-20)
        ρ, v_ρ = argoldensearch(A, xmin, ρ0, :min, :inner, 1E-20)
        @test xmin ≤ ρ ≤ ρ0
        @test ymin ≤ v_ρ ≤ ymax
        @test (ρ, v_ρ) == argoldensearch(A, ρ, ρ, :min, :inner, 1E-20)
        ρ, v_ρ = argoldensearch(A, xmin, ρ0, :max, :inner, 1E-20)
        @test xmin ≤ ρ ≤ ρ0
        @test ymin ≤ v_ρ ≤ ymax
        @test (ρ, v_ρ) == argoldensearch(A, ρ, ρ, :max, :inner, 1E-20)
        # Boundary parametrization
        O0 = arboundary(A, 0.0, :outer, :linear)
        O1 = arboundary(A, 1.0, :outer, :linear)
        O2 = arboundary(A, 2.0, :outer, :linear)
        O3 = arboundary(A, 3.0, :outer, :linear)
        O4 = arboundary(A, 4.0, :outer, :linear)
        O5 = arboundary(A, 5.0, :outer, :linear)
        @test O0[1] == O1[1] == xmin
        @test [O0[2], O1[2]] == A.v_ρ_domain
        @test O2[1] == xleft
        @test norm(O0 - arboundary(A, prevfloat(3.0), :outer, :linear)) < 7E-16
        @test O3[1] == xright
        @test O3[2] ≈ ymid atol = 2E-10
        @test O4[1] == xmax
        @test O4[2] ≈ ymid atol = 2E-10
        @test norm(O3 - O5) < 3E-10
        L0 = arboundary(A, 0.0, :outer, :log)
        L1 = arboundary(A, 1.0, :outer, :log)
        L2 = arboundary(A, 2.0, :outer, :log)
        L3 = arboundary(A, 3.0, :outer, :log)
        L4 = arboundary(A, nextfloat(4.0), :outer, :log)
        L5 = arboundary(A, 5.0, :outer, :log)
        @test L0[1] == log10(O0[1])
        @test L1[1] == log10(O1[1])
        @test L2[1] == log10(O2[1])
        @test norm(L0 - arboundary(A, prevfloat(3.0), :outer, :log)) < 2E-15
        @test L3[1] == log10(O3[1])
        @test L4[1] ≈ log10(O4[1])
        @test L5[1] == log10(O5[1])
        I0 = arboundary(A, 0.0, :inner, :linear)
        I1 = arboundary(A, 1.0, :inner, :linear)
        I2 = arboundary(A, 2.0, :inner, :linear)
        @test I0[1] ≈ I2[1] atol = 1E-18
        @test I0[2] ≈ -I2[2] atol = 1E-18
        @test I1[1] ≈ ρ0 atol = 1E-18
        @test I1[2] ≈ -arboundary(A, prevfloat(1.0), :inner, :linear)[2] atol = 1E-18
        P0 = arboundary(A, 0.0, :inner, :log)
        P1 = arboundary(A, 1.0, :inner, :log)
        P2 = arboundary(A, 2.0, :inner, :log)
        @test P0[1] == P2[1] == log10(I0[1]) == log10(I2[1])
        @test P1[1] == log10(I1[1])
        @test_throws ArgumentError arboundary(A, 0.0, :invalid, :log)
        @test_throws ArgumentError arboundary(A, 0.0, :invalid, :linear)
        @test_throws ArgumentError arboundary(A, 0.0, :inner, :invalid)
        @test_throws ArgumentError arboundary(A, 0.0, :outer, :invalid)
        # In
        @test O0 in A
        @test O1 in A
        @test O2 in A
        @test O3 in A
        @test O4 in A
        @test O5 in A
        @test I0 in A
        @test I1 in A
        @test I2 in A
        @test ((xmin + xleft) / 2, ymid) in A
        @test ((xright + xmax) / 2, ymid) in A
        @test !( (prevfloat(xmin), ymid) in A )
        @test !( (nextfloat(xleft), ymid) in A )
        @test !( (prevfloat(xright), ymid) in A )
        @test !( (nextfloat(xmax), ymid) in A )
        @test !( (xmin, prevfloat(ymin)) in A )
        @test !( (xmin, nextfloat(ymax)) in A )
        # Topocentric to barycentric conversion
        @test norm(bary2topo(A, topo2bary(A, O0...)) .- O0) < 8E-6
        @test norm(bary2topo(A, topo2bary(A, O1...)) .- O1) < 8E-6
        @test norm(bary2topo(A, topo2bary(A, O2...)) .- O2) < 8E-6
        @test norm(bary2topo(A, topo2bary(A, O3...)) .- O3) < 8E-6
        @test norm(bary2topo(A, topo2bary(A, O4...)) .- O4) < 8E-6
        @test norm(bary2topo(A, topo2bary(A, O5...)) .- O5) < 8E-6
        @test norm(bary2topo(A, topo2bary(A, I0...)) .- I0) < 8E-6
        @test norm(bary2topo(A, topo2bary(A, I1...)) .- I1) < 8E-6
        @test norm(bary2topo(A, topo2bary(A, I2...)) .- I2) < 8E-6
        # Curvature
        w8s = Veres17(optical)
        C, Γ_C = curvature(optical, w8s)
        σ_C = sqrt.(diag(Γ_C))
        @test all( abs.(C) ./ σ_C .> 0.03)
        χ2 = C' * inv(Γ_C) * C
        @test χ2 > 13.0
        # Boundary projection
        ρs = [prevfloat(xmin), xmin, (xmin + xleft) / 2, xleft, nextfloat(xleft),
              (xleft + xright) / 2, prevfloat(xright), xright, xmax, nextfloat(xmax)]
        v_ρs = [prevfloat(ymin), ymin, ymid, ymax, nextfloat(ymax)]
        for (ρ, v_ρ) in Iterators.product(ρs, v_ρs)
            x, y = boundary_projection(A, ρ, v_ρ)
            if (ρ, v_ρ) in A
                @test x == ρ && y == v_ρ
            elseif ρ ≤ xmin
                @test x == xmin && ymin ≤ y ≤ ymax
            elseif xleft ≤ ρ xright
                x == (abs(ρ - xleft) < abs(ρ - xright) ? xleft : xright) && y == ymid
            elseif ρ ≥ xmax
                @test x == xmax && y == ymid
            else
                m = v_ρ > ymid ? :max : :min
                @test distance(A, x, m, ρ, v_ρ) < distance(A, x - 1E-4, m, ρ, v_ρ)
                @test distance(A, x, m, ρ, v_ρ) < distance(A, x + 1E-4, m, ρ, v_ρ)
            end
        end

    end

end

@testset "Least squares" begin
    x, y = NEOs.TaylorSeries.variables!(Float64, "dx"; order = 2, numvars = 2)
    x0 = zeros(2)
    W = weightmatrix(radeccovariance(1.0, 1.0))
    R = NEOs.OpticalResidual{Float64, typeof(x)}

    @testset "Projection with a different number of Taylor variables" begin
        space = NEOs.TaylorSeries.JetSpace(2, ["u"])
        u = only(NEOs.TaylorSeries.variables(space))
        Γ = fill(3.0, 1, 1)
        @test only(project([u^2], Γ)) == 12u^2
        @test only(project([u^2], [2.0], Γ)) == 48
    end

    @testset "Optical position and motion on the sky" begin
        prediction = (360000.0, 60 * 3600.0, 6.0, 4.0)
        motion = skymotion(prediction)
        @test motion.east ≈ 3
        @test motion.north == 4
        @test motion.rate ≈ 5
        @test motion.pa ≈ 36.86989764584402
        @test skymotion((0., 0., -1., 0.)).pa == 270
        @test isnan(skymotion((0., 0., 0., 0.)).pa)
        res = NEOs.OpticalResidual{Float64, Float64}(1., 3., W, 0., 0.)
        track = track_residuals(res, prediction)
        @test first(track.atct) ≈ 3
        @test last(track.atct) ≈ 1
        @test track.dt ≈ 0.6
        @test isnan(track_residuals(res, 0., 0.).dt)
        @test all(isnan, track_residuals(res, NaN, NaN).atct)

        # A change in declination changes the eastward rate even when
        # the RA rate is constant. Compare with a central difference.
        jets = prediction .+ (x, y, zero(x), x)
        Γ = [1.0 0.2; 0.2 2.0]
        fit = NEOs.LeastSquaresFit(true, x0, Γ, DifferentialCorrections{Float64})
        above = skymotion(prediction .+ (0, 0.5, 0, 0))
        below = skymotion(prediction .- (0, 0.5, 0, 0))
        J = [0.5 0; 0 1; 0 (above.east - below.east); 1 0]
        @test all(isapprox.(skyplanecovariance(jets, fit), J * Γ * J'; rtol = 1e-8))
    end

    @testset "Squared Mahalanobis distance" begin
        # The normal matrix is diag(1, -4). Using its inverse reverses the sign.
        res = [R(1 + x, 1 - 3y - 6.5y^2, W, 0.0, 0.0)]
        ls = Newton(res, x0)
        Δx, accepted = NEOs.lsstep(ls, x0)
        @test dot(Δx, NEOs.normalmatrix(ls, x0), Δx) ≈ -1.25
        @test !accepted

        # With a large derivative the distance computed with the inverse underflows.
        res = [R(1 + 1E100 * x, y, W, 0.0, 0.0)]
        ls = DifferentialCorrections(res, x0)
        Δx, accepted = NEOs.lsstep(ls, x0)
        @test dot(Δx, NEOs.normalmatrix(ls, x0), Δx) ≈ 1
        @test accepted
    end

    @testset "One new rejection per iteration" begin
        res = [R(x + a, y, W, 0.0, 0.0) for a in (5, 7, 6, 0, 0)]
        res[4] = NEOs.setoutlier(res[4], true)
        res[5] = NEOs.setoutlier(res[5], true)
        Γ = Matrix(0.1I, 2, 2)
        mro = [false, false, false, false, true]
        normal = copy(res)
        outlier_rejection!(normal, x0, Γ; mro, fudge = 0.0, max_per = 100.0)
        @test isoutlier.(normal) == [true, true, true, false, true]
        # Recover the fourth observation but keep the manual rejection.
        outlier_rejection!(res, x0, Γ; mro, fudge = 0.0, max_per = 100.0, max_new = 1)
        @test isoutlier.(res) == [false, true, false, false, true]
        # The limit does not override the overall rejection budget.
        outlier_rejection!(res, x0, Γ; mro, fudge = 0.0, max_per = 40.0, max_new = 1)
        @test isoutlier.(res) == [false, true, false, false, true]
    end

    @testset "Remaining JTLS correction" begin
        # A small change in NRMS need not mean a small correction along
        # a weakly constrained direction. The distance is scale independent.
        for scale in (1.0, 1E-6, 1E-16)
            res = [R(0.6 + scale * x, y, W, 0.0, 0.0)]
            step, U = NEOs.jtlsstep(res, x0, nothing)
            @test step ≈ [-0.6 / scale, 0.0]
            @test norm(U * step) ≈ 0.6
        end
        @test isnothing(NEOs.jtlsstep([R(x, x, W, 0.0, 0.0)], x0, nothing))
        @test isnothing(NEOs.jtlsstep([R(x + y, x + y, W, 0.0, 0.0)], x0, nothing))
        res = [R(x - 1, y, W, 0.0, 0.0)]
        step, U = NEOs.jtlsstep(res, x0, (x + y)^2 / 2)
        @test step ≈ [2/3, -1/3]
        @test U' * U ≈ [2 1; 1 2]
        @test !NEOs.convergenceconditions(3, [1., 2., 3.], [4, 4, 4], Parameters())
    end

    @testset "Penalized differential corrections" begin
        # Minimize ((x - 1)^2 + y^2 + (x + y)^2) / 2.
        res = [R(x - 1, y, W, 0.0, 0.0)]
        penalty = (x + y)^2 / 2
        ls = DifferentialCorrections(res, x0; penalty)
        @test NEOs.normalmatrix(ls, x0) ≈ [2 1; 1 2]
        @test first(NEOs.lsstep(ls, x0)) ≈ [2/3, -1/3]

        # Fit only x and double the number of observations. The minimum
        # stays at 1/2, and the variance halves.
        ls = DifferentialCorrections(res, x0, 1:1)
        cache = LeastSquaresCache(x0, 1:1, 5)
        for n in (1, 2)
            NEOs.update!(ls, repeat(res, n), x0, cache.idxs; penalty)
            fit = leastsquares!(ls, cache)
            @test fit.success
            @test fit.x ≈ [0.5, 0.0]
            @test fit.Γ[1, 1] ≈ 1 / (2n)
        end
    end

    @testset "Covariance after reusing differential corrections" begin
        res = [R(1 + 2x, 1 + y, W, 0.0, 0.0)]
        ls = DifferentialCorrections(res, x0)
        cache = LeastSquaresCache(x0, eachindex(x0), 1)
        fit = NEOs.leastsquares!(ls, cache)
        @test fit.success
        @test fit.Γ ≈ Diagonal([0.25, 1.0])
        NEOs.update!(ls, vcat(res, res), x0, cache.idxs)
        @test fit.Γ ≈ Diagonal([0.25, 1.0])
    end

    @testset "Exact least squares fit" begin
        # The minimum can be the initial guess or the result of a correction.
        for a in (0, 1)
            res = [R(x - a, y, W, 0.0, 0.0)]
            fit = tryls(res, x0)
            @test fit.success
            @test fit.x == [a, 0]
            @test fit.Γ == I
        end

        # Without damping, this Levenberg-Marquardt step reaches zero exactly.
        ls = LevenbergMarquardt([R(x - 1, y, W, 0.0, 0.0)], x0)
        ls.λ = 0.0
        Δx, accepted = NEOs.lsstep(ls, x0)
        @test accepted && Δx == [1, 0]

        # An exact fit still needs an invertible normal matrix.
        @test !tryls([R(x, x, W, 0.0, 0.0)], x0).success
    end

    @testset "Choice of least squares fit" begin
        # The quadratic expansion of the mean square favours x = 2 over x = 1.
        # Evaluating the residual first gives 2 and 1/4, respectively.
        res = [R(x - 1 + x^2 / 4, y, W, 0.0, 0.0),
               R(2one(x), zero(y), W, 0.0, 0.0)]
        fit = tryls(res, x0; maxiter = 1)
        @test fit.routine == DifferentialCorrections{Float64}
        @test fit.x ≈ [1.0, 0.0]

        # Newton gives the same (a = 0) or a smaller (a = 10) mean square
        # residual, but only differential corrections give a valid covariance.
        for a in (0, 10)
            res = [R(0.01 + x + a * x^2, 1 - 2y^2, W, 0.0, 0.0),
                   R(y, one(x), W, 0.0, 0.0)]
            fit = tryls(res, x0)
            @test fit.routine == DifferentialCorrections{Float64}
            @test isposdef(fit.Γ)
            methods = (DifferentialCorrections(res, x0), Newton(res, x0))
            @test tryls(res, x0, LeastSquaresCache(x0), methods) == fit
            @test tryls(res, x0, LeastSquaresCache(x0), methods; penalty = nothing) == fit
        end

        # Keep the best correction if none has a positive definite covariance.
        res = [R(0.01 + x, 1 - 2y^2, W, 0.0, 0.0)]
        fit = tryls(res, x0)
        @test fit.success && fit.routine == Newton{Float64}
        @test !isposdef(fit.Γ)

        # Positive variances alone do not imply a valid covariance matrix.
        @test !NEOs.isposdefcov([1.0 2.0; 2.0 1.0])
        @test !NEOs.isposdefcov([1.0 0.0; 0.0 Inf])
        @test !NEOs.isposdefcov([1.0 0.5; 0.1 1.0])
        @test NEOs.isposdefcov([1.0 0.5; nextfloat(0.5) 1.0])

        # Near singularity the variance of x - y depends on both triangles
        # and must be the same for the transpose.
        for (a, b, valid) in ((0.999999999, 1.000000003, false),
                              (0.999999997, 1.000000001, true))
            Γ = [1.0 a; b 1.0]
            @test (only(project([x - y], x0, Γ)) > 0) == valid
            @test NEOs.isposdefcov(Γ) == valid
            @test NEOs.isposdefcov(copy(Γ')) == valid
        end
    end
end

@testset "Orbit Determination" begin

    @testset "Alternating outliers (2015 VZ1)" begin
        # The Newtonian linkage of the 2015 and 2026 apparitions leads to
        # alternating selections when refining with the reported uncertainties.
        optical = read_optical_ades(joinpath(TEST_DATA, "K15V01Z.psv"))
        od = ODProblem(gravityonly!, optical; weights = SourceWeights)
        params = Parameters(order = 15, abstol = 1E-12, maxsteps = 20_000, coeffstol = Inf,
            threads = false, jtlsmask = false, jtlsiter = 15, lsiter = 30, outrej = true,
            χ2_rec = 8.21, χ2_rej = 9.21, fudge = 100.0, max_per = 40.0)
        jd0 = 2460971.900869021
        q0 = [-2.638152992228, 0.4363199204471, 0.4600645995836,
               0.001804622343213, -0.006734594837969, -0.004326787735510]
        seed = LeastSquaresOrbit(od, q0, jd0, params)
        buffer = NEOs.JTLSBuffer(od, seed, params)
        orbit = jtls(od, seed, params; buffer)
        @test !iszero(orbit)
        @test findall(isoutlier, orbit.ores) == [32, 35, 37]
        @test nrms(orbit) ≈ 0.78238 atol = 1E-4
        @test isposdef(Symmetric(covariance(orbit)))

        a, b, c, d, e = buffer.orbits[1:5]
        @test !NEOs.rejectioncycle(buffer.orbits, 4, 42, false)
        @test NEOs.rejectioncycle(buffer.orbits, 5, 42, false)
        @test !NEOs.rejectioncycle([a, a, a, a], 5, 42, false)
        # The same number of outliers does not imply the same selection.
        @test nout(d) == nout(e)
        @test !NEOs.rejectioncycle([a, b, c, e], 5, 42, false)
        @test !NEOs.rejectioncycle(buffer.orbits, 5, 43, true)

        # An inactive energy constraint must not change the converged
        # solution or reintroduce observations rejected by JTLS.
        bound = NEOs.boundjtls(od, orbit, params)
        @test NEOs.sameoutliers(bound, orbit)
        @test bound() ≈ orbit()
    end

    @testset "Bound gravity refinement (P22u1cW)" begin
        optical = read_optical_ades(joinpath(TEST_DATA, "P22u1cW.psv"))
        od = ODProblem(gravityonly!, optical; weights = SourceWeights)
        params = Parameters(order = 15, abstol = 1E-12, coeffstol = Inf, threads = false,
            jtlsmask = false, jtlsproject = false, jtlsiter = 20, lsiter = 30, outrej = false)
        jd0 = 2461399.955429858
        q0 = [-3.787103451498, 3.299825804848, -0.1782631878505,
               0.0002501421075809, 0.002446711145757, 0.008752402063087]
        seed = LeastSquaresOrbit(od, q0, jd0, params)
        free = jtls(od, seed, params; jd0)
        @test ishyperbolic(keplerian(free, params))
        @test 36 * nrms(free)^2 ≈ 24.34 atol = 0.01

        # Merely retaining the elliptic seed gives χ² = 48.56. Refit the
        # other five degrees of freedom at two different energy limits.
        for (a_max, χ²) in ((100.0, 25.484), (567.08, 25.228))
            bound = NEOs.boundjtls(od, free, Parameters(params; a_max))
            @test !isnothing(bound)
            @test epoch(bound) == epoch(free)
            @test nobs(bound) == 18 && iszero(nout(bound))
            @test NEOs.semimajoraxis(keplerian(bound, params)) ≈ a_max rtol = 1E-6
            @test 36 * nrms(bound)^2 ≈ χ² atol = 0.001
            @test nrms(free) < nrms(bound) < nrms(seed)
            @test isposdef(Symmetric(covariance(bound)))
        end
        @test isnothing(NEOs.boundjtls(od, free, Parameters(params; jtlsiter = 1)))
        @test isnothing(NEOs.boundjtls(od, free, Parameters(params; a_max = NaN)))
        @test isnothing(NEOs.boundjtls(od, free, Parameters(params; a_max = 0.0)))

        # The parabolic boundary is not an additional measurement.
        p = Parameters(params; a_max = Inf)
        par = NEOs.boundjtls(od, free, p)
        @test nobs(par) == 18 && iszero(nout(par))
        @test 36 * nrms(par)^2 ≈ 25.178 atol = 0.001
        kep = keplerian(par, p)
        @test isparabolic(kep)
        @test pericenter(kep) ≈ 4.91063 atol = 1E-4
        @test timeperipass(kep) ≈ 61657.01 atol = 0.02
        @test kep() ≈ equatorial2ecliptic(par() - p.eph_su(epoch(par)))
        @test isposdef(Symmetric(covariance(kep)))
        @test sigmas(kep)[2] ≈ 0.326 atol = 0.001
        @test_throws ArgumentError uncertaintyparameter(par, p)
        @test_throws ArgumentError earthmoid(par, p)
        @test occursin("MJD TDB", sprint(print_mpec_elements, par, p))
        @test occursin("q,e,i", sprint(print_mpec_ephemeris, par, p, [Day(0)]))
    end

    @testset "Jet transport perturbations" begin
        params = Parameters(verbose = false, threads = false, coeffstol = Inf,
                            marsden_scalings = (1E-14, 1E-8, 1E-9))
        optical = read_optical_mpc80(joinpath(TEST_DATA, "2023DW.txt"))[1:2]
        t0 = mean(dtutc2days, date.(optical))
        q00 = [1.5, 0.5, 0.2, -0.005, 0.012, 0.004, 0.0, 1E-8, 0.0]
        polynomials = reshape([NEOs.Taylor1([q]) for q in q00], 1, 9)
        propagation = NEOs.TaylorSolution([t0, t0 + 1], polynomials)
        ws = CustomWeights(UniformWeights(optical))
        res = [NEOs.OpticalResidual{Float64, Float64}(0.0, 0.0, weightmatrix(Γ),
                0.0, 0.0) for Γ in covariances(ws)]
        # Exercise every subset of A2, A1 and A3, including a six-parameter fit.
        variable_sets = [vcat(collect(1:6), [6 + i for i in 1:3 if !iszero(mask & (1 << (i-1)))])
                         for mask in 0:7]
        for source in variable_sets
            ss = collect(1.0:length(source))
            fit = NEOs.LeastSquaresFit(true, zeros(length(source)), diagm(ss .^ 2),
                                      NEOs.Newton{Float64})
            orbit = LeastSquaresOrbit(nongravs!, source, NEOs.MarsdenModel(params, source),
                optical, reduce_tracklets(optical), nothing, ws, propagation, propagation, res, nothing, fit,
                reshape(q00[source], length(source), 1), [0.0])
            # Match uncertainties by parameter even when the next fit uses a different subset.
            for target in variable_sets
                Ndof = length(target) == 6 ? 6 : 9
                Npar = length(target)
                NEOs.set_od_order(Float64, 2, Npar)
                dq = NEOs.jtperturbation(orbit, target, Ndof, 2, params)
                expected = zeros(Ndof, Npar)
                for (k, i) in enumerate(target)
                    j = findfirst(==(i), source)
                    expected[i, k] = isnothing(j) ? params.marsden_scalings[i-6] : ss[j]
                end
                @test NEOs.TS.jacobian(dq, zeros(Npar)) == expected
                @test all(iszero, NEOs.cte.(dq))
            end
            Npar = length(source)
            NEOs.set_od_order(Float64, 2, Npar)
            # Full-state unit scales must give unit derivatives for every fitted parameter.
            dq = NEOs.jtperturbation(ones(9), source, 9, 2, params)
            @test NEOs.TS.jacobian(dq, zeros(Npar)) == Matrix{Float64}(I, 9, 9)[:, source]
            # Missing or NaN scales retain the existing Cartesian and nongrav defaults.
            fallback = vcat(fill(1E-8, 6), collect(params.marsden_scalings))
            for scales in (Float64[], fill(NaN, 9), fill(1E-8, 6))
                dq = NEOs.jtperturbation(scales, source, 9, 2, params)
                @test NEOs.TS.jacobian(dq, zeros(Npar))[source, :] == diagm(fallback[source])
            end

            if source == vcat(collect(1:6), 8)
                # Compare propagated osculating covariances with explicit unit perturbations.
                vars = NEOs.TS.variables(Float64, 2)
                q0 = NEOs.initialcondition(orbit, t0 + PE.J2000, 9, params)
                q0jet = [q0[i] + (i in source ? vars[findfirst(==(i), source)] : zero(vars[1]))
                         for i in 1:9]
                t = t0 + 2
                prop = NEOs.propagate(nongravs!, q0jet, t0 + PE.J2000,
                                     (t - t0 + params.fwdoffset) / yr, params)
                heliocentric = equatorial2ecliptic(prop(t)[1:6] - params.eph_su(t))
                geocentric = prop(t)[1:6] - params.eph_ea(t)
                for (convert, elements0) in (
                    (keplerian, cartesian2keplerian(heliocentric, t + MJD2000; μ = μ_S)),
                    (equinoctial, cartesian2equinoctial(heliocentric; μ = μ_S)),
                    (attributable, cartesian2attributable(geocentric)),
                )
                    result = convert(orbit, params, t)
                    expected = NEOs.project(elements0, zeros(Npar), covariance(orbit))
                    @test elements(result) ≈ NEOs.cte.(elements0)
                    @test covariance(result) ≈ expected
                end
            end
            # An unavailable fitted uncertainty must also use its own coordinate's default.
            fit.Γ[end, end] = NaN
            dq = NEOs.jtperturbation(orbit, source, 9, 2, params)
            expected = copy(ss)
            expected[end] = fallback[last(source)]
            @test NEOs.TS.jacobian(dq, zeros(Npar))[source, :] == diagm(expected)
        end
    end

    @testset "Deprecated observations" begin
        using NEOs: closest_tracklet, _initialtracklets

        # Both observations have the same date, but only one is deprecated
        text = read(joinpath(TEST_DATA, "2018LA.txt"), String)
        text = replace(text, "X2018 06 02.34330 " => "X2018 06 02.343295")
        optical = NEOs.parse_optical_mpc80(text)[[1, 2, 6, 7]]
        tracklets = reduce_tracklets(optical)
        i = only(findall(isdeprecated, optical))
        j = only(findall(x -> isdeprecated(x, optical), tracklets))
        @test opticalindices(tracklets[j]) == [i]
        @test closest_tracklet(dtutc2days(optical[i]), tracklets, optical) != j
        # The deprecated observation does not count towards the minimum of three
        for k in eachindex(tracklets)
            trksin, trksout, idxs = _initialtracklets(tracklets, tracklets[k:k], optical)
            @test count(!isdeprecated, optical[idxs]) == 3
            @test issetequal(vcat(trksin, trksout), tracklets)
        end
    end

    @testset "Straight Gauss Method" begin
        # Load observations
        optical = read_optical_mpc80(joinpath(TEST_DATA, "2023DW.txt"))
        # Subset of optical for IOD
        suboptical = iodsuboptical(optical, 3)

        # Parameters
        params = Parameters(
           coeffstol = Inf, bwdoffset = 0.007, fwdoffset = 0.007,
           gaussorder = 2, jtlsorder = 2, jtlsiter = 20, lsiter = 20,
           significance = 0.99, outrej = false, parse_eqs = false
        )
        params = Parameters(params, parse_eqs = true)

        # Orbit determination problem
        od = ODProblem(newtonian!, suboptical)

        @test isa(string(od), String)
        @test scalartype(od) == Float64
        @test opticaltype(od) == OpticalMPC80{Float64}
        @test radartype(od) == Nothing && !hasradar(od)
        @test dof(od) == 6
        @test NEOs.optical(od) == suboptical && isnothing(NEOs.radar(od))

        # Initial Orbit Determination
        orbit = initialorbitdetermination(od, params)

        # Values by November 11, 2026

        # Check type
        @test isa(orbit, OpticalOrbit{Float64})
        # Tracklets
        @test designation(orbit) == "2023 DW"
        @test length(suboptical) == nobs(od) == nobs(orbit) == 9
        @test numberofdays(suboptical) == numberofdays(orbit) < 0.18
        @test minmaxdates(orbit) == (date(suboptical[1]), date(suboptical[end]))
        @test length(od.tracklets) == length(orbit.tracklets) == 3
        @test od.tracklets == orbit.tracklets
        @test orbit.tracklets[1].indices[1] == 1
        @test orbit.tracklets[end].indices[end] == length(suboptical)
        @test issorted(orbit.tracklets)
        # Backward (forward) integration
        @test meanepoch(od) == meanepoch(orbit) == epoch(orbit)
        @test dtutc2days(date(suboptical[1])) > firsttime(orbit)
        @test maximum(Base.Fix2(norm, Inf), orbit.bwd.p) < 2
        @test dtutc2days(date(suboptical[end])) < lasttime(orbit)
        @test maximum(Base.Fix2(norm, Inf), orbit.fwd.p) < 2
        # Vector of residuals
        @test notout(orbit) == notout(orbit.ores) == 9
        @test nout(orbit) == nout(orbit.ores) == 0
        # Least squares fit
        @test isa(string(orbit.fit), String)
        @test orbit.fit.success
        @test maximum(sigmas(orbit)) < 9E-04
        @test minimum(snr(orbit)) > 14.5
        @test chi2(orbit) < 0.53
        @test nrms(orbit) < 0.18
        # Covariance matrix
        Γ = covariance(orbit)
        @test size(Γ) == (6, 6)
        @test eigmin(Γ) > 0
        @test isapprox(Γ, Γ')
        # Convergence history
        @test size(orbit.qs, 1) == 6
        @test size(orbit.qs, 2) == length(orbit.Qs) <= 2
        @test issorted(orbit.Qs, rev = true)
        @test orbit.Qs[end] == nrms(orbit)
        # Compatibility with JPL
        jpl_compatibility_tests(54342500, orbit, params, (7.6E-01, 8.3E-01, 8.3E-12,
            7.3E-14, 1.3E-13))
        # Absolute magnitude
        H, dH = absolutemagnitude(orbit, params)
        @test H - dH ≤ 24.3 ≤ H + dH
        # The same astrometry without reported magnitudes.
        faint = deepcopy(orbit)
        lines = [x.source[1:65] * "     " * x.source[71:end] for x in orbit.optical]
        faint.optical .= NEOs.parse_optical_mpc80(join(lines))
        @test all(isnan, absolutemagnitude(faint, params))
        # MPC Uncertainty Parameter
        @test uncertaintyparameter(orbit, params) == 9
        # Diameter
        Da, Db = minmax(diameter(H, 0.05), diameter(H, 0.25))
        Dc = diameter(orbit, params)
        @test 34.2 < Da < Dc < Db < 77.0
        # Mass
        Ma, Mb = minmax(mass(2_600, Da), mass(2_600, Db))
        Mc = mass(orbit, params)
        @test 5.4E7 < Ma < Mc < Mb < 6.3E8
        # MPEC
        @test isnothing(print_mpec(orbit, params))
        println()

        # Add observations
        suboptical = iodsuboptical(optical, 15)

        # Refine orbit
        NEOs.update!(od, suboptical)
        orbit1 = orbitdetermination(od, orbit, params)

        # Check type
        @test isa(orbit1, OpticalOrbit{Float64})
        # Tracklets
        @test designation(orbit1) == "2023 DW"
        @test length(suboptical) == nobs(od) == nobs(orbit1) == 43
        @test numberofdays(suboptical) == numberofdays(orbit1) < 2.76
        @test minmaxdates(orbit1) == (date(suboptical[1]), date(suboptical[end]))
        @test length(od.tracklets) == length(orbit1.tracklets) == 15
        @test od.tracklets == orbit1.tracklets
        @test orbit1.tracklets[1].indices[1] == 1
        @test orbit1.tracklets[end].indices[end] == length(suboptical)
        @test issorted(orbit1.tracklets)
        # Backward (forward) integration
        @test meanepoch(od) == meanepoch(orbit1) == epoch(orbit1)
        @test dtutc2days(date(suboptical[1])) > firsttime(orbit1)
        @test maximum(Base.Fix2(norm, Inf), orbit1.bwd.p) < 1.2
        @test dtutc2days(date(suboptical[end])) < lasttime(orbit1)
        @test maximum(Base.Fix2(norm, Inf), orbit1.fwd.p) < 1.2
        # Vector of residuals
        @test notout(orbit1) == notout(orbit1.ores) == 43
        @test nout(orbit1) == nout(orbit1.ores) == 0
        # Least squares fit
        @test isa(string(orbit1.fit), String)
        @test orbit1.fit.success
        @test maximum(sigmas(orbit1)) < 2E-04
        @test minimum(snr(orbit1)) > 866
        @test chi2(orbit1) < 11.64
        @test nrms(orbit1) < 0.37
        # Covariance matrix
        Γ = covariance(orbit1)
        @test size(Γ) == (6, 6)
        @test eigmin(Γ) > 0
        @test isapprox(Γ, Γ')
        # Convergence history
        @test size(orbit1.qs, 1) == 6
        @test size(orbit1.qs, 2) == length(orbit1.Qs) <= 5
        @test issorted(orbit1.Qs, rev = true)
        @test orbit1.Qs[end] == nrms(orbit1)
        # Compatibility with JPL
        jpl_compatibility_tests(54342500, orbit1, params, (3.1E-01, 6.3E-01, 5.7E-11,
            8.2E-12, 1.0E-11); eqn2kep_bound = 7.2E-12)
        # Absolute magnitude
        H, dH = absolutemagnitude(orbit1, params)
        @test H - dH ≤ 24.3 ≤ H + dH
        # MPC Uncertainty Parameter
        @test uncertaintyparameter(orbit1, params) == 7
        # Diameter
        Da, Db = minmax(diameter(H, 0.05), diameter(H, 0.25))
        Dc = diameter(orbit1, params)
        @test 36.2 < Da < Dc < Db < 81.4
        # Mass
        Ma, Mb = minmax(mass(2_600, Da), mass(2_600, Db))
        Mc = mass(orbit1, params)
        @test 6.4E7 < Ma < Mc < Mb < 7.4E8
        # MPEC
        @test isnothing(print_mpec(orbit1, params))
        println()
    end

    @testset "Unsafe Gauss Method" begin
        # Load observations
        optical = read_optical_mpc80(joinpath(TEST_DATA, "2005TM173.txt"))
        # Subset of optical for IOD
        # suboptical = iodsuboptical(optical, 3)
        # In this case: optical == suboptical

        # Parameters
        params = Parameters(
           coeffstol = Inf, bwdoffset = 0.007, fwdoffset = 0.007,
           gaussorder = 2, jtlsorder = 2, jtlsiter = 20, lsiter = 10,
           significance = 0.99, outrej = false, safegauss = false
        )
        # Orbit determination problem
        od = ODProblem(newtonian!, optical)

        @test isa(string(od), String)
        @test scalartype(od) == Float64
        @test opticaltype(od) == OpticalMPC80{Float64}
        @test radartype(od) == Nothing && !hasradar(od)
        @test dof(od) == 6
        @test NEOs.optical(od) == optical && isnothing(NEOs.radar(od))

        # Initial Orbit Determination
        orbit = initialorbitdetermination(od, params)

        # Values by November 11, 2026

        # Check type
        @test isa(orbit, OpticalOrbit{Float64})
        # Tracklets
        @test designation(orbit) == "2005 TM173"
        @test length(optical) == nobs(od) == nobs(orbit) == 6
        @test numberofdays(optical) == numberofdays(orbit) < 1.95
        @test minmaxdates(orbit) == (date(optical[1]), date(optical[end]))
        @test length(od.tracklets) == length(orbit.tracklets) == 2
        @test od.tracklets == orbit.tracklets
        @test orbit.tracklets[1].indices[1] == 1
        @test orbit.tracklets[end].indices[end] == length(optical)
        @test issorted(orbit.tracklets)
        # Backward (forward) integration
        @test meanepoch(od) == meanepoch(orbit) == epoch(orbit)
        @test dtutc2days(date(optical[1])) > firsttime(orbit)
        @test maximum(Base.Fix2(norm, Inf), orbit.bwd.p) < 2
        @test dtutc2days(date(optical[end])) < lasttime(orbit)
        @test maximum(Base.Fix2(norm, Inf), orbit.fwd.p) < 2
        # Vector of residuals
        @test notout(orbit) == notout(orbit.ores) == 6
        @test nout(orbit) == nout(orbit.ores) == 0
        # Least squares fit
        @test isa(string(orbit.fit), String)
        @test orbit.fit.success
        @test maximum(sigmas(orbit)) < 5E-03
        @test minimum(snr(orbit)) > 21.4
        @test chi2(orbit) < 2.53
        @test nrms(orbit) < 0.46
        # Covariance matrix
        Γ = covariance(orbit)
        @test size(Γ) == (6, 6)
        @test eigmin(Γ) > 0
        @test isapprox(Γ, Γ')
        # Convergence history
        @test size(orbit.qs, 1) == 6
        @test size(orbit.qs, 2) == length(orbit.Qs) <= 3
        @test issorted(orbit.Qs, rev = true)
        @test orbit.Qs[end] == nrms(orbit)
        # Compatibility with JPL
        jpl_compatibility_tests(50303239, orbit, params, (8.0E-03, 8.0E-03, 2.4E-11,
            1.4E-12, 5.0E-12); propagation_bound = 3.0E-11)
        # Absolute magnitude
        H, dH = absolutemagnitude(orbit, params)
        @test H - dH ≤ 24.0 ≤ H + dH
        # MPC Uncertainty Parameter
        @test uncertaintyparameter(orbit, params) == 9
        # Diameter
        Da, Db = minmax(diameter(H, 0.05), diameter(H, 0.25))
        Dc = diameter(orbit, params)
        @test 41.1 < Da < Dc < Db < 92.3
        # Mass
        Ma, Mb = minmax(mass(2_600, Da), mass(2_600, Db))
        Mc = mass(orbit, params)
        @test 9.4E7 < Ma < Mc < Mb < 1.2E9
        # MPEC
        @test isnothing(print_mpec(orbit, params))
        println()
    end

    @testset "Gauss Method with ADAM refinement" begin
        # Load observations
        optical = read_optical_mpc80(joinpath(TEST_DATA, "2024MK.txt"))
        # Subset of optical for IOD
        suboptical = view(optical, 10:21)

        # Parameters
        params = Parameters(
            coeffstol = Inf, bwdoffset = 0.007, fwdoffset = 0.007,
            gaussorder = 2, safegauss = true,
            mmovorder = 2, mmoviter = 500, mmovQtol = 1e-5, jtlsorder = 4,
            jtlsmask = false, jtlsiter = 20, lsiter = 10, significance = 0.99,
            outrej = true, χ2_rec = sqrt(9.21), χ2_rej = sqrt(10),
            fudge = 100.0, max_per = 34.0,
        )
        # Orbit determination problem
        od = ODProblem(newtonian!, suboptical)

        @test isa(string(od), String)
        @test scalartype(od) == Float64
        @test opticaltype(od) == OpticalMPC80{Float64}
        @test radartype(od) == Nothing && !hasradar(od)
        @test dof(od) == 6
        @test NEOs.optical(od) == suboptical && isnothing(NEOs.radar(od))

        # Initial Orbit Determination
        orbit = gaussiod(od, params)

        # Values by November 11, 2026

        # Check type
        @test isa(orbit, OpticalOrbit{Float64})
        # Tracklets
        @test designation(orbit) == "2024 MK"
        @test length(suboptical) == nobs(od) == nobs(orbit) == 12
        @test numberofdays(suboptical) == numberofdays(orbit) < 42.8
        @test minmaxdates(orbit) == (date(suboptical[1]), date(suboptical[end]))
        @test length(od.tracklets) == length(orbit.tracklets) == 3
        @test od.tracklets == orbit.tracklets
        @test orbit.tracklets[1].indices[1] == 1
        @test orbit.tracklets[end].indices[end] == length(suboptical)
        @test issorted(orbit.tracklets)
        # Backward (forward) integration
        @test meanepoch(od) == meanepoch(orbit) == epoch(orbit)
        @test dtutc2days(date(suboptical[1])) > firsttime(orbit)
        @test maximum(Base.Fix2(norm, Inf), orbit.bwd.p) < 2
        @test dtutc2days(date(suboptical[end])) < lasttime(orbit)
        @test maximum(Base.Fix2(norm, Inf), orbit.fwd.p) < 2
        # Vector of residuals
        @test notout(orbit) == notout(orbit.ores) == 12
        @test nout(orbit) == nout(orbit.ores) == 0
        # Least squares fit
        @test isa(string(orbit.fit), String)
        @test orbit.fit.success
        @test maximum(sigmas(orbit)) < 1.6E-03
        @test minimum(snr(orbit)) > 17.1
        @test chi2(orbit) < 2.46
        @test nrms(orbit) < 0.32
        # Covariance matrix
        Γ = covariance(orbit)
        @test size(Γ) == (6, 6)
        @test eigmin(Γ) > 0
        @test isapprox(Γ, Γ')
        # Convergence history
        @test size(orbit.qs, 1) == 6
        @test size(orbit.qs, 2) == length(orbit.Qs) <= 11
        # @test issorted(orbit.Qs, rev = true)
        @test orbit.Qs[end] == nrms(orbit)
        # Compatibility with JPL
        jpl_compatibility_tests(54448601, orbit, params, (1.6E-01, 2.4E0, 2.5E-11,
            4.3E-12, 1.7E-12))
        # Absolute magnitude
        H, dH = absolutemagnitude(orbit, params)
        @test H - dH ≤ 21.7 ≤ H + dH
        # MPC Uncertainty Parameter
        @test uncertaintyparameter(orbit, params) == 9
        # Diameter
        Da, Db = minmax(diameter(H, 0.05), diameter(H, 0.25))
        Dc = diameter(orbit, params)
        @test 120.0 < Da < Dc < Db < 269.2
        # Mass
        Ma, Mb = minmax(mass(2_600, Da), mass(2_600, Db))
        Mc = mass(orbit, params)
        @test 2.2E9 < Ma < Mc < Mb < 2.8E10
        # MPEC
        @test isnothing(print_mpec(orbit, params))
        println()
    end

    @testset "Too Short Arc" begin
        # Read optical astrometry
        optical = read_optical_mpc80(joinpath(TEST_DATA, "2008EK68.txt"))
        # Subset of optical for IOD
        # suboptical = iodsuboptical(optical, 3)
        # In this case: optical == suboptical

        # Parameters
        params = Parameters(
           coeffstol = Inf, bwdoffset = 0.007, fwdoffset = 0.007,
           mmovorder = 2, mmoviter = 500, mmovQtol = 1e-5,
           jtlsorder = 2, jtlsiter = 20, lsiter = 10,
           significance = 0.99, outrej = false
        )
        # Orbit determination problem
        od = ODProblem(newtonian!, view(optical, :))

        @test isa(string(od), String)
        @test scalartype(od) == Float64
        @test opticaltype(od) == OpticalMPC80{Float64}
        @test radartype(od) == Nothing && !hasradar(od)
        @test dof(od) == 6
        @test NEOs.optical(od) == optical && isnothing(NEOs.radar(od))

        # Initial Orbit Determination
        orbit = tsaiod(od, params)

        # Values by November 11, 2026

        # Curvature
        C, Γ_C = curvature(optical, od.weights)
        σ_C = sqrt.(diag(Γ_C))
        @test all( abs.(C) ./ σ_C .> 3.4)
        χ2 = C' * inv(Γ_C) * C
        @test χ2 > 1_006
        # Check type
        @test isa(orbit, OpticalOrbit{Float64})
        # Tracklets
        @test designation(orbit) == "2008 EK68"
        @test length(optical) == nobs(od) == nobs(orbit) == 10
        @test numberofdays(optical) == numberofdays(orbit) < 0.05
        @test minmaxdates(orbit) == (date(optical[1]), date(optical[end]))
        @test length(od.tracklets) == length(orbit.tracklets) == 1
        @test od.tracklets == orbit.tracklets
        @test orbit.tracklets[1].indices[1] == 1
        @test orbit.tracklets[end].indices[end] == length(optical)
        @test issorted(orbit.tracklets)
        # Backward (forward) integration
        @test meanepoch(od) == meanepoch(orbit) == epoch(orbit)
        @test dtutc2days(date(optical[1])) > firsttime(orbit)
        @test maximum(Base.Fix2(norm, Inf), orbit.bwd.p) < 2
        @test dtutc2days(date(optical[end])) < lasttime(orbit)
        @test maximum(Base.Fix2(norm, Inf), orbit.fwd.p) < 2
        # Vector of residuals
        @test notout(orbit) == notout(orbit.ores) == 10
        @test nout(orbit) == nout(orbit.ores) == 0
        # Least squares fit
        @test isa(string(orbit.fit), String)
        @test orbit.fit.success
        @test maximum(sigmas(orbit)) < 6E-03
        @test minimum(snr(orbit)) > 4.1
        @test chi2(orbit) < 14.24
        @test nrms(orbit) < 0.85
        # Covariance matrix
        Γ = covariance(orbit)
        @test size(Γ) == (6, 6)
        @test eigmin(Γ) > 0
        @test isapprox(Γ, Γ')
        # Convergence history
        @test size(orbit.qs, 1) == 6
        @test size(orbit.qs, 2) == length(orbit.Qs) <= 2
        # @test issorted(orbit.Qs, rev = true)
        @test orbit.Qs[end] == nrms(orbit)
        # Compatibility with JPL
        jpl_compatibility_tests(50405637, orbit, params, (1.3E-02, 1.7E-02, 2.2E-11,
            3.8E-13, 3.8E-13))
        # Absolute magnitude
        H, dH = absolutemagnitude(orbit, params)
        @test H - dH ≤ 29.6 ≤ H + dH
        # MPC Uncertainty Parameter
        @test uncertaintyparameter(orbit, params) == 9
        # Diameter
        Da, Db = minmax(diameter(H, 0.05), diameter(H, 0.25))
        Dc = diameter(orbit, params)
        @test 3.1 < Da < Dc < Db < 7.3
        # Mass
        Ma, Mb = minmax(mass(2_600, Da), mass(2_600, Db))
        Mc = mass(orbit, params)
        @test 4.3E4 < Ma < Mc < Mb < 5.2E5
        # MPEC
        @test isnothing(print_mpec(orbit, params))
        println()
    end

    @testset "Outlier Rejection" begin
        # Read optical astrometry
        optical = read_optical_mpc80(joinpath(TEST_DATA, "2007VV7.txt"))
        # Subset of optical for IOD
        suboptical = iodsuboptical(optical, 3)

        # Parameters
        params = Parameters(
            bwdoffset = 0.007, fwdoffset = 0.007,
            gaussorder = 2, jtlsorder = 2, jtlsiter = 20, lsiter = 20,
            outrej = true, χ2_rec = 7.0, χ2_rej = 8.0, fudge = 0.0
        )
        # Orbit determination problem
        od = ODProblem(newtonian!, suboptical)

        @test isa(string(od), String)
        @test scalartype(od) == Float64
        @test opticaltype(od) == OpticalMPC80{Float64}
        @test radartype(od) == Nothing && !hasradar(od)
        @test dof(od) == 6
        @test NEOs.optical(od) == suboptical && isnothing(NEOs.radar(od))

        # Initial Orbit Determination (with outlier rejection)
        orbit = initialorbitdetermination(od, params)

        # Values by November 11, 2026

        # Check type
        @test isa(orbit, OpticalOrbit{Float64})
        # Tracklets
        @test designation(orbit) == "2007 VV7"
        @test length(suboptical) == nobs(od) == nobs(orbit) == 18
        @test numberofdays(suboptical) == numberofdays(orbit) < 2.16
        @test minmaxdates(orbit) == (date(suboptical[1]), date(suboptical[end]))
        @test length(od.tracklets) == length(orbit.tracklets) == 3
        @test od.tracklets == orbit.tracklets
        @test orbit.tracklets[1].indices[1] == 1
        @test orbit.tracklets[end].indices[end] == length(suboptical)
        @test issorted(orbit.tracklets)
        # Backward (forward) integration
        @test meanepoch(od) == meanepoch(orbit) == epoch(orbit)
        @test dtutc2days(date(suboptical[1])) > firsttime(orbit)
        @test maximum(Base.Fix2(norm, Inf), orbit.bwd.p) < 2
        @test dtutc2days(date(suboptical[end])) < lasttime(orbit)
        @test maximum(Base.Fix2(norm, Inf), orbit.fwd.p) < 2
        # Vector of residuals
        @test notout(orbit) == notout(orbit.ores) == 18
        @test nout(orbit) == nout(orbit.ores) == 0
        # Least squares fit
        @test isa(string(orbit.fit), String)
        @test orbit.fit.success
        @test maximum(sigmas(orbit)) < 4E-03
        @test minimum(snr(orbit)) > 50
        @test chi2(orbit) < 7.50
        @test nrms(orbit) < 0.46
        # Covariance matrix
        Γ = covariance(orbit)
        @test size(Γ) == (6, 6)
        @test eigmin(Γ) > 0
        @test isapprox(Γ, Γ')
        # Convergence history
        @test size(orbit.qs, 1) == 6
        @test size(orbit.qs, 2) == length(orbit.Qs) <= 7
        # @test issorted(orbit.Qs, rev = true)
        @test orbit.Qs[end] == nrms(orbit)
        # Compatibility with JPL
        jpl_compatibility_tests(50392393, orbit, params, (1.8E+00, 1.1E+01, 1.5E-10,
            1.9E-12, 1.2E-10))
        # Absolute magnitude
        H, dH = absolutemagnitude(orbit, params)
        @test H - dH ≤ 26.7 ≤ H + dH
        # MPC Uncertainty Parameter
        @test uncertaintyparameter(orbit, params) == 9
        # Diameter
        Da, Db = minmax(diameter(H, 0.05), diameter(H, 0.25))
        Dc = diameter(orbit, params)
        @test 11.9 < Da < Dc < Db < 27.3
        # Mass
        Ma, Mb = minmax(mass(2_600, Da), mass(2_600, Db))
        Mc = mass(orbit, params)
        @test 2.2E6 < Ma < Mc < Mb < 2.8E7
        # MPEC
        @test isnothing(print_mpec(orbit, params))
        println()

        # Add remaining observations
        NEOs.update!(od, optical)
        # Refine orbit (with outlier rejection)
        orbit1 = orbitdetermination(od, orbit, params)

        # Check type
        @test isa(orbit1, OpticalOrbit{Float64})
        # Tracklets
        @test designation(orbit1) == "2007 VV7"
        @test length(optical) == nobs(od) == nobs(orbit1) == 21
        @test numberofdays(optical) == numberofdays(orbit1) < 3.03
        @test minmaxdates(orbit1) == (date(optical[1]), date(optical[end]))
        @test length(od.tracklets) == length(orbit1.tracklets) == 4
        @test od.tracklets == orbit1.tracklets
        @test orbit1.tracklets[1].indices[1] == 1
        @test orbit1.tracklets[end].indices[end] == length(optical)
        @test issorted(orbit1.tracklets)
        # Backward (forward) integration
        @test meanepoch(od) == meanepoch(orbit1) == epoch(orbit1)
        @test dtutc2days(date(optical[1])) > firsttime(orbit1)
        @test maximum(Base.Fix2(norm, Inf), orbit1.bwd.p) < 2
        @test dtutc2days(date(optical[end])) < lasttime(orbit1)
        @test maximum(Base.Fix2(norm, Inf), orbit1.fwd.p) < 2
        # Vector of residuals
        @test notout(orbit1) == notout(orbit1.ores) == 19
        @test nout(orbit1) == nout(orbit1.ores) == 2
        # Least squares fit
        @test isa(string(orbit1.fit), String)
        @test orbit1.fit.success
        @test maximum(sigmas(orbit1)) < 3E-04
        @test minimum(snr(orbit1)) > 574
        @test chi2(orbit1) < 2.38
        @test nrms(orbit1) < 0.25
        # Covariance matrix
        Γ = covariance(orbit1)
        @test size(Γ) == (6, 6)
        @test eigmin(Γ) > 0
        @test isapprox(Γ, Γ')
        # Convergence history
        @test size(orbit1.qs, 1) == 6
        # (26/04/2025) There are roundoff differences in the nrms of the two
        # jtls iterations; hence, in some os/julia versions, the first (second)
        # iteration has the lowest nrms.
        # @test size(orbit1.qs, 2) == length(orbit1.Qs) == 1
        @test issorted(orbit1.Qs, rev = true)
        @test orbit1.Qs[end] == nrms(orbit1)
        # Compatibility with JPL
        jpl_compatibility_tests(50392393, orbit1, params, (4.0E-03, 1.2E-02, 1.6E-10,
            1.7E-10, 1.1E-10))
        # Absolute magnitude
        H, dH = absolutemagnitude(orbit1, params)
        @test H - dH ≤ 26.7 ≤ H + dH
        # MPC Uncertainty Parameter
        @test uncertaintyparameter(orbit1, params) == 9
        # Diameter
        Da, Db = minmax(diameter(H, 0.05), diameter(H, 0.25))
        Dc = diameter(orbit1, params)
        @test 11.8 < Da < Dc < Db < 26.8
        # Mass
        Ma, Mb = minmax(mass(2_600, Da), mass(2_600, Db))
        Mc = mass(orbit1, params)
        @test 2.2E6 < Ma < Mc < Mb < 2.7E7
        # MPEC
        @test isnothing(print_mpec(orbit1, params))
        println()
    end

    @testset "Interesting NEOs" begin

        # 2014 AA hit the Earth around January 2, 2014, 02:49 UTC

        # Read optical astrometry
        optical = read_optical_mpc80(joinpath(TEST_DATA, "2014AA.txt"))
        # Subset of optical for IOD
        # suboptical = iodsuboptical(optical, 3)
        # In this case: optical == suboptical

        # Parameters
        params = Parameters(
           coeffstol = Inf, bwdoffset = 0.007, fwdoffset = 0.007,
           mmovorder = 2, mmoviter = 500, mmovQtol = 1e-5,
           jtlsorder = 2, jtlsiter = 20, lsiter = 10,
           significance = 0.99, outrej = false
        )
        # Orbit determination problem
        od = ODProblem(newtonian!, optical)

        @test isa(string(od), String)
        @test scalartype(od) == Float64
        @test opticaltype(od) == OpticalMPC80{Float64}
        @test radartype(od) == Nothing && !hasradar(od)
        @test dof(od) == 6
        @test NEOs.optical(od) == optical && isnothing(NEOs.radar(od))

        # Initial Orbit Determination
        orbit = tsaiod(od, params)

        # Values by November 11, 2026

        # Curvature
        C, Γ_C = curvature(optical, od.weights)
        σ_C = sqrt.(diag(Γ_C))
        @test all( abs.(C) ./ σ_C .> 5.7)
        χ2 = C' * inv(Γ_C) * C
        @test χ2 > 5.93e5
        # Check type
        @test isa(orbit, OpticalOrbit{Float64})
        # Tracklets
        @test designation(orbit) == "2014 AA"
        @test length(optical) == nobs(od) == nobs(orbit) == 7
        @test numberofdays(optical) == numberofdays(orbit) < 0.05
        @test minmaxdates(orbit) == (date(optical[1]), date(optical[end]))
        @test length(od.tracklets) == length(orbit.tracklets) == 1
        @test od.tracklets == orbit.tracklets
        @test orbit.tracklets[1].indices[1] == 1
        @test orbit.tracklets[end].indices[end] == length(optical)
        @test issorted(orbit.tracklets)
        # Backward (forward) integration
        @test meanepoch(od) == meanepoch(orbit) == epoch(orbit)
        @test dtutc2days(date(optical[1])) > firsttime(orbit)
        @test maximum(Base.Fix2(norm, Inf), orbit.bwd.p) < 2
        @test dtutc2days(date(optical[end])) < lasttime(orbit)
        @test maximum(Base.Fix2(norm, Inf), orbit.fwd.p) < 1E+09
        # Vector of residuals
        @test notout(orbit) == notout(orbit.ores) == 7
        @test nout(orbit) == nout(orbit.ores) == 0
        # Least squares fit
        @test isa(string(orbit.fit), String)
        @test orbit.fit.success
        @test maximum(sigmas(orbit)) < 3E-04
        @test minimum(snr(orbit)) > 20.5
        @test chi2(orbit) < 0.23
        @test nrms(orbit) < 0.13
        # Covariance matrix
        Γ = covariance(orbit)
        @test size(Γ) == (6, 6)
        @test eigmin(Γ) > 0
        @test isapprox(Γ, Γ')
        # Convergence history
        @test size(orbit.qs, 1) == 6
        @test size(orbit.qs, 2) == length(orbit.Qs) <= 2
        # @test issorted(orbit.Qs, rev = true)
        @test orbit.Qs[end] == nrms(orbit)
        # Compatibility with JPL
        jpl_compatibility_tests(50655753, orbit, params, (3.0E-01, 3.8E-01, 1.5E-10,
            4.0E-12, 3.2E-12))
        # Absolute magnitude
        H, dH = absolutemagnitude(orbit, params)
        @test H - dH ≤ 30.9 ≤ H + dH
        # MPC Uncertainty Parameter
        @test uncertaintyparameter(orbit, params) == 9
        # Diameter
        Da, Db = minmax(diameter(H, 0.05), diameter(H, 0.25))
        Dc = diameter(orbit, params)
        @test 1.6 < Da < Dc < Db < 4.0
        # Mass
        Ma, Mb = minmax(mass(2_600, Da), mass(2_600, Db))
        Mc = mass(orbit, params)
        @test 6.9E3 < Ma < Mc < Mb < 8.1E4
        # MPEC
        @test isnothing(print_mpec(orbit, params))
        println()

        # 2008 TC3 entered the Earth's atmosphere around October 7, 2008, 02:46 UTC

        # Read optical astrometry
        optical = read_optical_mpc80(joinpath(TEST_DATA, "2008TC3.txt"))
        # Subset of optical for IOD
        suboptical = iodsuboptical(optical, 3)

        # Parameters
        params = Parameters(
           coeffstol = Inf, bwdoffset = 0.007, fwdoffset = 0.007,
           gaussorder = 2, jtlsorder = 2, jtlsiter = 20, lsiter = 10,
           significance = 0.99, outrej = false, parse_eqs = false
        )
        # Orbit determination problem
        od = ODProblem(newtonian!, suboptical)

        @test isa(string(od), String)
        @test scalartype(od) == Float64
        @test opticaltype(od) == OpticalMPC80{Float64}
        @test radartype(od) == Nothing && !hasradar(od)
        @test dof(od) == 6
        @test NEOs.optical(od) == suboptical && isnothing(NEOs.radar(od))

        @test isa(string(od), String)
        @test scalartype(od) == Float64
        @test opticaltype(od) == OpticalMPC80{Float64}
        @test radartype(od) == Nothing && !hasradar(od)
        @test dof(od) == 6
        @test NEOs.optical(od) == suboptical && isnothing(NEOs.radar(od))

        # Initial Orbit Determination
        orbit = tsaiod(od, params)

        # Values by November 11, 2026

        # Check type
        @test isa(orbit, OpticalOrbit{Float64})
        # Tracklets
        @test designation(orbit) == "2008 TC3"
        @test length(suboptical) == nobs(od) == nobs(orbit) == 18
        @test numberofdays(suboptical) == numberofdays(orbit) < 0.34
        @test minmaxdates(orbit) == (date(suboptical[1]), date(suboptical[end]))
        @test length(od.tracklets) == length(orbit.tracklets) == 3
        @test od.tracklets == orbit.tracklets
        @test orbit.tracklets[1].indices[1] == 1
        @test orbit.tracklets[end].indices[end] == length(suboptical)
        @test issorted(orbit.tracklets)
        # Backward (forward) integration
        @test meanepoch(od) == meanepoch(orbit) == epoch(orbit)
        @test dtutc2days(date(suboptical[1])) > firsttime(orbit)
        @test maximum(Base.Fix2(norm, Inf), orbit.bwd.p) < 2
        @test dtutc2days(date(suboptical[end])) < lasttime(orbit)
        @test maximum(Base.Fix2(norm, Inf), orbit.fwd.p) < 1E+04
        # Vector of residuals
        @test notout(orbit) == notout(orbit.ores) == 18
        @test nout(orbit) == nout(orbit.ores) == 0
        # Least squares fit
        @test isa(string(orbit.fit), String)
        @test orbit.fit.success
        @test maximum(sigmas(orbit)) < 2E-05
        @test minimum(snr(orbit)) > 644
        @test chi2(orbit) < 4.35
        @test nrms(orbit) < 0.35
        # Covariance matrix
        Γ = covariance(orbit)
        @test size(Γ) == (6, 6)
        @test eigmin(Γ) > 0
        @test isapprox(Γ, Γ')
        # Convergence history
        @test size(orbit.qs, 1) == 6
        @test size(orbit.qs, 2) == length(orbit.Qs) <= 9
        @test issorted(orbit.Qs, rev = true)
        @test orbit.Qs[end] == nrms(orbit)
        # Compatibility with JPL
        jpl_compatibility_tests(50430314, orbit, params, (5.2E-01, 3.6E-01, 2.1E-08,
            1.5E-9, 1.5E-09))
        # Absolute magnitude
        H, dH = absolutemagnitude(orbit, params)
        @test H - dH ≤ 30.4 ≤ H + dH
        # MPC Uncertainty Parameter
        @test uncertaintyparameter(orbit, params) == 8
        # Diameter
        Da, Db = minmax(diameter(H, 0.05), diameter(H, 0.25))
        Dc = diameter(orbit, params)
        @test 2.0 < Da < Dc < Db < 5.0
        # Mass
        Ma, Mb = minmax(mass(2_600, Da), mass(2_600, Db))
        Mc = mass(orbit, params)
        @test 1.3E4 < Ma < Mc < Mb < 1.7E5
        # MPEC
        @test isnothing(print_mpec(orbit, params))
        println()

        # Add observations
        suboptical = iodsuboptical(optical, 10)

        # Refine orbit
        NEOs.update!(od, suboptical)
        orbit1 = orbitdetermination(od, orbit, params)

        # Check type
        @test isa(orbit1, OpticalOrbit{Float64})
        # Tracklets
        @test designation(orbit1) == "2008 TC3"
        @test length(suboptical) == nobs(od) == nobs(orbit1) == 97
        @test numberofdays(suboptical) == numberofdays(orbit1) < 0.70
        @test minmaxdates(orbit1) == (date(suboptical[1]), date(suboptical[end]))
        @test length(od.tracklets) == length(orbit1.tracklets) == 10
        @test od.tracklets == orbit1.tracklets
        @test orbit1.tracklets[1].indices[1] == 1
        @test orbit1.tracklets[end].indices[end] == 93
        @test issorted(orbit1.tracklets)
        # Backward (forward) integration
        @test meanepoch(od) == meanepoch(orbit1) == epoch(orbit1)
        @test dtutc2days(date(suboptical[1])) > firsttime(orbit1)
        @test maximum(Base.Fix2(norm, Inf), orbit1.bwd.p) < 8.0E+02
        @test dtutc2days(date(suboptical[end])) < lasttime(orbit1)
        @test maximum(Base.Fix2(norm, Inf), orbit1.fwd.p) < 3.3E+16
        # Vector of residuals
        @test notout(orbit1) == notout(orbit1.ores) == 97
        @test nout(orbit1) == nout(orbit1.ores) == 0
        # Least squares fit
        @test isa(string(orbit1.fit), String)
        @test orbit1.fit.success
        @test maximum(sigmas(orbit1)) < 4E-07
        @test minimum(snr(orbit1)) > 21_850
        @test chi2(orbit1) < 54.85
        @test nrms(orbit1) < 0.53
        # Covariance matrix
        Γ = covariance(orbit1)
        @test size(Γ) == (6, 6)
        @test eigmin(Γ) > 0
        @test isapprox(Γ, Γ')
        # Convergence history
        @test size(orbit1.qs, 1) == 6
        @test size(orbit1.qs, 2) == length(orbit1.Qs) == 2
        # The two expansions agree even if the first slightly underestimates the NRMS.
        @test orbit1.Qs[1] ≈ orbit1.Qs[2] atol = 1E-6
        @test orbit1.Qs[end] == nrms(orbit1)
        # Compatibility with JPL
        # Allow for roundoff in the conversion to Keplerian elements and
        # after one year of two-body propagation.
        jpl_compatibility_tests(50430314, orbit1, params, (2.0E+01, 7.6E-01, 4.1E-07,
            1.8E-8, 1.4E-09); propagation_bound = 5.0E-07, eqn2kep_bound = 3.0E-09)
        # Absolute magnitude
        H, dH = absolutemagnitude(orbit1, params)
        @test H - dH ≤ 30.4 ≤ H + dH
        # Parameters uncertainty
        @test all(sigmas(orbit1) .< sigmas(orbit))
        # TODO: understand better differences wrt JPL solutions
        # @test nrms(orbit1) < nrms(orbit)
        # MPC Uncertainty Parameter
        @test uncertaintyparameter(orbit1, params) == 5
        # Diameter
        Da, Db = minmax(diameter(H, 0.05), diameter(H, 0.25))
        Dc = diameter(orbit1, params)
        @test 2.1 < Da < Dc < Db < 5.0
        # Mass
        Ma, Mb = minmax(mass(2_600, Da), mass(2_600, Db))
        Mc = mass(orbit1, params)
        @test 1.3E4 < Ma < Mc < Mb < 1.7E5
        # MPEC
        @test isnothing(print_mpec(orbit1, params))
        println()
    end

    @testset "research/2025CMDA/orbitdetermination.jl" begin
        using NEOs: iodinitcond, issatellite, hascoord

        function opticalfilter(optical::AbstractOpticalVector)
            # Eliminate observations before oficial discovery
            firstobs = findfirst(r -> !isempty(r.discovery), optical)
            isnothing(firstobs) && return false, optical
            optical = optical[firstobs:end]
            # Filter out incompatible observations
            filter!(optical) do r
                hascoord(r.observatory) && !issatellite(r.observatory) &&
                date(r) > DateTime(2000, 1, 1, 12)
            end
            length(optical) < 3 && return false, optical
            # Find the first set of 3 tracklets with a < 15 days timespan
            tracklets = reduce_tracklets(optical)
            for i in 1:length(tracklets)-2
                numberofdays(tracklets[i:i+2]) > 15.0 && continue
                tracklets = tracklets[i:i+2]
                optical = optical[opticalindices(tracklets)]
                sort!(optical)
                break
            end
            return numberofdays(optical) <= 15.0, optical
        end

        # Fetch and filter optical astrometry
        optical = read_optical_mpc80(joinpath(TEST_DATA, "2023QR6.txt"))
        flag, optical = opticalfilter(optical)

        # Parameters
        params = Parameters(
            coeffstol = Inf, bwdoffset = 0.042, fwdoffset = 0.042,          # Propagation
            gaussorder = 2, safegauss = true, refscale = :log,              # Gauss method
            mmovorder = 2, mmoviter = 500, mmovQtol = 1e-5,                  # ADAM
            jtlsorder = 2, jtlsiter = 20, lsiter = 20, significance = 0.99, # Least squares
            outrej = true, χ2_rec = 7.0, χ2_rej = 8.0,                      # Outlier rejection
            fudge = 100.0, max_per = 20.0
        )
        # Orbit determination problem
        od = ODProblem(newtonian!, optical)

        @test isa(string(od), String)
        @test scalartype(od) == Float64
        @test opticaltype(od) == OpticalMPC80{Float64}
        @test radartype(od) == Nothing && !hasradar(od)
        @test dof(od) == 6
        @test NEOs.optical(od) == optical && isnothing(NEOs.radar(od))

        # Initial Orbit Determination
        orbit = initialorbitdetermination(od, params; initcond = iodinitcond)

        # Values by November 11, 2026

        # Check type
        @test isa(orbit, OpticalOrbit{Float64})
        # Tracklets
        @test flag
        @test designation(orbit) == "2023 QR6"
        @test length(optical) == nobs(od) == nobs(orbit) == 6
        @test numberofdays(optical) == numberofdays(orbit) < 6.22
        @test minmaxdates(orbit) == (date(optical[1]), date(optical[end]))
        @test length(od.tracklets) == length(orbit.tracklets) == 3
        @test od.tracklets == orbit.tracklets
        @test orbit.tracklets[1].indices[1] == 1
        @test orbit.tracklets[end].indices[end] == length(optical)
        @test issorted(orbit.tracklets)
        # Backward (forward) integration
        @test meanepoch(od) == meanepoch(orbit) == epoch(orbit)
        @test dtutc2days(date(optical[1])) > firsttime(orbit)
        @test maximum(Base.Fix2(norm, Inf), orbit.bwd.p) < 2
        @test dtutc2days(date(optical[end])) < lasttime(orbit)
        @test maximum(Base.Fix2(norm, Inf), orbit.fwd.p) < 2
        # Vector of residuals
        @test notout(orbit) == notout(orbit.ores) == 6
        @test nout(orbit) == nout(orbit.ores) == 0
        # Least squares fit
        @test isa(string(orbit.fit), String)
        @test orbit.fit.success
        @test maximum(sigmas(orbit)) < 1.8E-02
        @test minimum(snr(orbit)) > 6.95
        @test chi2(orbit) < 0.91
        @test nrms(orbit) < 0.28
        # Covariance matrix
        Γ = covariance(orbit)
        @test size(Γ) == (6, 6)
        @test eigmin(Γ) > 0
        @test isapprox(Γ, Γ')
        # Convergence history
        @test size(orbit.qs, 1) == 6
        @test size(orbit.qs, 2) == length(orbit.Qs) <= 6
        # @test issorted(orbit.Qs, rev = true)
        @test orbit.Qs[end] == nrms(orbit)
        # Compatibility with JPL
        jpl_compatibility_tests(54378773, orbit, params, (6.0E-01, 1.4E+00, 3.4E-12,
            5.9E-14, 5.9E-14))
        # Absolute magnitude
        H, dH = absolutemagnitude(orbit, params)
        @test H - dH ≤ 18.5 ≤ H + dH
        # MPC Uncertainty Parameter
        @test uncertaintyparameter(orbit, params) == 9
        # Diameter
        Da, Db = minmax(diameter(H, 0.05), diameter(H, 0.25))
        Dc = diameter(orbit, params)
        @test 558.7 < Da < Dc < Db < 1250.1
        # Mass
        Ma, Mb = minmax(mass(2_600, Da), mass(2_600, Db))
        Mc = mass(orbit, params)
        @test 2.2E11 < Ma < Mc < Mb < 2.8E12
        # MPEC
        @test isnothing(print_mpec(orbit, params))
        println()
    end

    @testset "Radar astrometry" begin

        # Load observations
        optical = read_optical_mpc80(joinpath(pkgdir(NEOs), "data",
            "99942_2004_2020.dat"))
        filter!(x -> Date(2005, 1, 27) < date(x) < Date(2005, 1, 31), optical)
        radar = read_radar_jpl(joinpath(pkgdir(NEOs, "test", "data",
            "99942_RADAR_2005_2013.json")))
        filter!(x -> Date(2005, 1, 27) < date(x) < Date(2005, 1, 31), radar)

        # Parameters
        params = Parameters(
           coeffstol = Inf, bwdoffset = 0.007, fwdoffset = 0.007,
           gaussorder = 2, safegauss = false,
           mmovorder = 2, mmoviter = 500, mmovQtol = 1e-5, jtlsorder = 2,
           jtlsmask = false, jtlsiter = 20, lsiter = 10, significance = 0.99,
           outrej = true, χ2_rec = 7.0, χ2_rej = 8.0,
           fudge = 100.0, max_per = 34.0,
       )
        # Orbit determination problem (only optical astrometry)
        od0 = ODProblem(newtonian!, optical)

        @test isa(string(od0), String)
        @test scalartype(od0) == Float64
        @test opticaltype(od0) == OpticalMPC80{Float64}
        @test radartype(od0) == Nothing && !hasradar(od0)
        @test dof(od0) == 6
        @test NEOs.optical(od0) == optical && isnothing(NEOs.radar(od0))

        # Preliminary orbit (only optical astrometry)
        loadjpleph()
        jd0 = datetime2julian(DateTime(2005, 1, 29))
        q00 = kmsec2auday(apophisposvel199(julian2etsecs(jd0)))
        orbit0 = LeastSquaresOrbit(od0, q00, jd0, params)

        @testset "Projection with a fitted A1" begin
            # Put the orbit outside the admissible region by increasing the range rate.
            t = epoch(orbit0)
            p = Parameters(params; jtlsproject = true, marsden_scalings = (0.0, 1E-9, 0.0))
            vars = NEOs.fittedvariables(9, p)
            NEOs.set_od_order(Float64, 2, length(vars))
            δ = TaylorSeries.variables(Float64, 2)
            q = [q00; 0.0] + δ
            prop = TaylorSolution([t, t + 1], reshape([Taylor1([z]) for z in q], 1, :))
            x = zeros(7)
            x[4:6] .= 0.1 .* normalize(q00[1:3] - p.eph_ea(t)[1:3])
            x[7] = 1E-9
            res = NEOs.init_optical_residuals(TaylorN{Float64}, od0)
            # Give the synthetic fit a nonsingular normal matrix.
            method = NEOs.Newton(res, x; penalty = sum(abs2, δ))
            fit = NEOs.LeastSquaresFit(true, copy(x), zeros(7, 7), typeof(method))
            jet = LeastSquaresOrbit(nongravs!, vars, NEOs.MarsdenModel(orbit0, p, vars),
                optical, od0.tracklets, nothing, orbit0.weights, prop, prop, res, nothing,
                fit, zeros(7, 1), [0.0])
            projected = NEOs.updateorbit(jet, (method,), p)
            @test projected.fit.x[1:6] != x[1:6]
            @test NEOs.nongravcoeffs(projected)[2] == x[7]
            @test covariance(projected) ≈ I / NEOs.notoutobs(res)
            NEOs.set_od_order(Float64, 2, 6)
        end

        # Shift reference epoch
        _jd0_ = mean(dtutc2days, minmaxdates(orbit0)) + PE.J2000
        _orbit0_ = shiftepoch(orbit0, _jd0_, params)
        t0, _t0_ = epoch(orbit0), epoch(_orbit0_)
        @test mre(orbit0(t0), _orbit0_(t0), sigmas(orbit0)) < eps()
        @test mre(orbit0(_t0_), _orbit0_(_t0_), sigmas(_orbit0_)) < eps()

        # Orbit determination problem (both optical and radar astrometry)
        od1 = ODProblem(newtonian!, optical, radar)

        @test isa(string(od1), String)
        @test scalartype(od1) == Float64
        @test opticaltype(od1) == OpticalMPC80{Float64}
        @test radartype(od1) == RadarJPL{Float64} && hasradar(od1)
        @test dof(od1) == 6
        @test NEOs.optical(od1) == optical && NEOs.radar(od1) == radar

        @testset "Outlier flags for selected radar observations" begin
            idxs = [3, 1]
            flags = falses(nradar(od1))
            flags[3] = true
            @test !any(isoutlier, NEOs.init_radar_residuals(Float64, od1, idxs))
            @test_throws DimensionMismatch NEOs.init_radar_residuals(Float64, od1, idxs, falses(3))
            for outs in (flags, flags[idxs])
                res = NEOs.init_radar_residuals(Float64, od1, idxs, outs)
                @test isoutlier.(res) == [true, false]
            end
        end

        @testset "Adding radar observations" begin
            # Start with only part of the radar arc so JTLS adds the remaining observations.
            partial = ODProblem(newtonian!, optical, radar[1:3])
            seed = LeastSquaresOrbit(partial, q00, jd0, params)
            extended = jtls(od1, seed, params)
            @test extended.radar == radar
            @test notout(extended.rres) == length(radar)
        end

        @testset "Covariance for outlier rejection" begin
            # Inspect a single correction, before convergence replaces its
            # covariance with the one linearized at the accepted state.
            p = Parameters(params; jtlsiter = 1)
            for od in (od0, od1)
                buffer = NEOs.JTLSBuffer(od, orbit0, p)
                @test buffer.prbuffer.prop.dparams.jd0 == meanepoch(od) + PE.J2000
                jtls(od, orbit0, p; buffer)
                orbit = only(buffer.orbits)
                @test epoch(orbit) + PE.J2000 == buffer.prbuffer.prop.dparams.jd0
                # The cache holds the last optical residual. Express its derivatives
                # in the same coordinates as the fitted orbit's covariance.
                cache = buffer.orcache
                A = cache.A ./ sigmas(orbit0)
                @test cache.γ_ξ ≈ I - A' * covariance(orbit) * A
            end
        end

        # Refine orbit (both optical and radar astrometry)
        orbit1 = orbitdetermination(od1, orbit0, params)

        @testset "Optical RMS" begin
            expected = sqrt(mean(sum(abs2, residual(r)) for r in orbit1.ores) / 2)
            @test opticalrms(orbit1) ≈ expected
            @test occursin("Optical RMS: $(opticalrms(orbit1)) arcsec", summary(orbit1))
            flagged = deepcopy(orbit1)
            flagged.ores[2:end] .= setoutlier.(flagged.ores[2:end], true)
            @test opticalrms(flagged) ≈ hypot(residual(first(orbit1.ores))...) / sqrt(2)
            flagged.ores[1] = setoutlier(first(flagged.ores), true)
            @test isnan(opticalrms(flagged))
        end

        @testset "Fitting epoch with radar" begin
            jd0 = epoch(orbit0) + PE.J2000
            fixed = jtls(od1, orbit1, params; jd0)
            @test !iszero(fixed)
            @test epoch(fixed) + PE.J2000 == jd0
            @test noptical(fixed) == noptical(od1)
            @test nradar(fixed) == nradar(od1)
            @test abs(nrms(fixed) - nrms(orbit1)) < 0.01
            buffer = NEOs.JTLSBuffer(od1, fixed, params; jd0)
            @test buffer.prbuffer.prop.dparams.jd0 == jd0
            buffered = jtls(od1, fixed, params; jd0, buffer)
            @test !iszero(buffered)
            @test epoch(buffered) + PE.J2000 == jd0

            # Reuse the same buffer for a fit before the first observation.
            earlier = dtutc2jdtdb(first(minmaxdates(od1))) - 15
            refit = jtls(od1, fixed, params; jd0 = earlier, buffer)
            @test !iszero(refit)
            @test epoch(refit) + PE.J2000 == earlier
            @test nradar(refit) == nradar(fixed)
            @test nrms(refit) ≈ nrms(jtls(od1, fixed, params; jd0 = earlier))
        end

        @testset "Shift epoch outside the observational arc" begin
            jd = epoch(orbit1) + PE.J2000
            @test_throws ArgumentError shiftepoch(orbit1, NaN, params; beyondarc = true)
            for t in (firsttime(orbit1) - 2, lasttime(orbit1) + 2)
                jdnew = t + PE.J2000
                @test_throws AssertionError shiftepoch(orbit1, jdnew, params)
                shifted = shiftepoch(orbit1, jdnew, params; beyondarc = true)
                @test epoch(shifted) + PE.J2000 == jdnew
                @test minmaxdates(shifted) == minmaxdates(orbit1)
                @test shifted(epoch(orbit1)) ≈ orbit1()
                @test covariance(shifted) != covariance(orbit1)
                restored = shiftepoch(shifted, jd, params)
                @test restored() ≈ orbit1()
                @test covariance(restored) ≈ covariance(orbit1)
            end
        end

        # Values by November 11, 2026

        # Check type
        @test isa(orbit1, RadarOrbit{Float64})
        # Astrometry
        @test designation(orbit1) == "99942"
        @test length(optical) == noptical(od1) == noptical(orbit1) == 24
        @test length(radar) == nradar(od1) == nradar(orbit1) == 5
        @test length(optical) + length(radar) == nobs(od1) == nobs(orbit1) == 24 + 5
        @test numberofdays(radar) == numberofdays(orbit1) < 2.04
        @test minmaxdates(orbit1) == (date(radar[1]), date(radar[end]))
        @test length(od1.tracklets) == length(orbit1.tracklets) == 7
        @test od1.tracklets == orbit1.tracklets
        @test od1.radar == orbit1.radar
        @test orbit1.tracklets[1].indices[1] == 1
        @test orbit1.tracklets[end].indices[end] == 23
        @test issorted(orbit1.tracklets)
        @test issorted(orbit1.radar)
        # Backward (forward) integration
        @test meanepoch(od1) == meanepoch(orbit1) == epoch(orbit1)
        @test dtutc2days(date(optical[1])) > firsttime(orbit1)
        @test dtutc2days(date(radar[1])) > firsttime(orbit1)
        @test maximum(Base.Fix2(norm, Inf), orbit1.bwd.p) < 2
        @test dtutc2days(date(optical[end])) < lasttime(orbit1)
        @test dtutc2days(date(radar[end])) < lasttime(orbit1)
        @test maximum(Base.Fix2(norm, Inf), orbit1.fwd.p) < 2
        # Vectors of residuals
        @test notout(orbit1.ores) == 24
        @test notout(orbit1.rres) == 5
        @test notout(orbit1) == notout((orbit1.ores, orbit1.rres)) == 24 + 5
        @test nout(orbit1.ores) == 0
        @test nout(orbit1.rres) == 0
        @test nout(orbit1) == nout((orbit1.ores, orbit1.rres)) == 0
        # Least squares fit
        @test isa(string(orbit1.fit), String)
        @test orbit1.fit.success
        @test maximum(sigmas(orbit1)) < 2.9E-07
        @test minimum(snr(orbit1)) > 8_342
        @test chi2(orbit1) < 19.7
        @test nrms(orbit1) < 0.61
        # Covariance matrix
        Γ = covariance(orbit1)
        @test size(Γ) == (6, 6)
        @test eigmin(Γ) > 0
        @test isapprox(Γ, Γ')
        # Convergence history
        @test size(orbit1.qs, 1) == 6
        @test size(orbit1.qs, 2) == length(orbit1.Qs) <= 2
        @test issorted(orbit1.Qs, rev = true)
        @test orbit1.Qs[end] == nrms(orbit1)
        # Compatibility with JPL
        jpl_compatibility_tests(20099942, orbit1, params, (4.5E+00, 1.9E+02, 4.0E-08,
            2.9E-11, 1.1E-09))
        # Absolute magnitude
        H, dH = absolutemagnitude(orbit1, params)
        @test H - dH ≤ 18.93 ≤ H + dH
        # MPC Uncertainty Parameter
        @test uncertaintyparameter(orbit1, params) == 5
        # Diameter
        Da, Db = minmax(diameter(H, 0.05), diameter(H, 0.25))
        Dc = diameter(orbit1, params)
        @test 433.3 < Da < Dc < Db < 969.8
        # Mass
        Ma, Mb = minmax(mass(2_600, Da), mass(2_600, Db))
        Mc = mass(orbit1, params)
        @test 1.0E11 < Ma < Mc < Mb < 1.4E12
        # MPEC
        @test isnothing(print_mpec(orbit1, params))
        println()
    end

    @testset "Linkage" begin
        # Read optical astrometry
        optical = read_optical_mpc80(joinpath(TEST_DATA, "2020NB1.txt"))

        # Parameters
        params = Parameters(
            maxsteps = 20_000, order = 15, abstol = 1E-12, parse_eqs = true,
            coeffstol = Inf, bwdoffset = 0.05, fwdoffset = 0.05,
            gaussorder = 2, safegauss = false, refscale = :log,
            mmovorder = 2, mmoviter = 500, mmovQtol = 1E-5,
            jtlsorder = 2, jtlsmask = false, jtlsiter = 20, lsiter = 10,
            jtlsproject = true, significance = 0.99, verbose = true,
            outrej = true, χ2_rec = sqrt(9.21), χ2_rej = sqrt(10), fudge = 100.0,
            max_per = 33.3
        )

        # Orbit determination problem with only the observations from 2020
        idxs = findall(x -> date(x) > Date(2020), optical)
        od = ODProblem(newtonian!, optical[idxs]; weights = Veres17, debias = Eggl20)

        @test isa(string(od), String)
        @test scalartype(od) == Float64
        @test opticaltype(od) == OpticalMPC80{Float64}
        @test radartype(od) == Nothing && !hasradar(od)
        @test dof(od) == 6
        @test NEOs.optical(od) == optical[idxs] && isnothing(NEOs.radar(od))

        # Orbit Determination with only the observations from 2020
        orbit = initialorbitdetermination(od, params)
        seed = orbit

        @testset "Covariance on the boundary of the admissible region" begin
            # Move the boundary just inside the fitted semimajor axis. Such a
            # small correction should hardly change the Cartesian uncertainties.
            a = semimajoraxis(keplerian(orbit, params))
            p = Parameters(params; a_max = a - 5E-6, outrej = false)
            projected = jtls(od, orbit, p)
            @test semimajoraxis(keplerian(projected, p)) ≈ p.a_max
            @test all(isapprox.(sigmas(projected), sigmas(orbit); rtol = 0.01))
            # Independently linearize at the returned state, using only the
            # observations retained by the fit and a different jet scaling.
            q = projected() .+ 1E-6 .* TaylorSeries.variables(Float64, 2)
            res = last(NEOs.propres(od, q, epoch(projected) + PE.J2000, p))
            kept = res[.!NEOs.isoutlier.(projected.ores)]
            J = TaylorSeries.jacobian(NEOs.normalized_residuals(kept))
            L = 1E-6 * inv(UpperTriangular(qr(J).R))
            @test covariance(projected) ≈ L * L' rtol = 1E-6
        end

        # Include the observations from 2010
        NEOs.update!(od, optical)
        @testset "Original weights after limited linkage" begin
            Γs = copy(covariances(od))
            limited = linkage(od, orbit, params; maxiter = 1)
            @test covariances(od) == Γs
            @test covariances(limited) == Γs
            @test notout(limited) == 43
            @test 0.33 < nrms(limited) < 0.34

            # Restore the weights even if the first scaled fit fails.
            @test iszero(linkage(od, orbit, Parameters(params; jtlsiter = 1)))
            @test covariances(od) == Γs
        end

        # Linkage
        orbit = linkage(od, orbit, params)

        @testset "Fitting epoch" begin
            jd0 = epoch(seed) + PE.J2000
            Γs = copy(covariances(od))
            fixed = linkage(od, seed, params; jd0)
            @test !iszero(fixed)
            @test epoch(fixed) + PE.J2000 == jd0
            @test noptical(fixed) == noptical(od)
            @test notout(fixed) == notout(orbit)
            @test abs(nrms(fixed) - nrms(orbit)) < 0.01
            @test covariances(od) == Γs

            # The scaled fits reuse the residual buffer beyond the last observation.
            later = dtutc2jdtdb(date(last(optical))) + 15
            extended = linkage(od, seed, params; jd0 = later)
            @test !iszero(extended)
            @test epoch(extended) + PE.J2000 == later
            @test notout(extended) == notout(orbit)
            @test covariances(od) == Γs

            buffer = NEOs.JTLSBuffer(od, fixed, params; jd0)
            @test buffer.prbuffer.prop.dparams.jd0 == jd0
            buffered = jtls(od, fixed, params; jd0, buffer)
            @test !iszero(buffered)
            @test epoch(buffered) + PE.J2000 == jd0
            @test noptical(buffered) == noptical(od)
            # The buffer for the seed epoch does not cover the later fit.
            refit = jtls(od, fixed, params; jd0 = later, buffer)
            @test !iszero(refit)
            @test epoch(refit) + PE.J2000 == later
            @test notout(refit) == notout(fixed)
            @test nrms(refit) ≈ nrms(jtls(od, fixed, params; jd0 = later))
            # Omitting jd0 still selects the weighted mean observational epoch.
            ordinary = jtls(od, fixed, params)
            @test !iszero(ordinary)
            @test epoch(ordinary) == meanepoch(od)
            for invalid in (NaN, Inf, -Inf)
                @test_throws ArgumentError("Reference epoch must be finite") jtls(
                    od, seed, params; jd0 = invalid)
                @test_throws ArgumentError("Reference epoch must be finite") linkage(
                    od, seed, params; jd0 = invalid)
                @test_throws ArgumentError("Reference epoch must be finite") NEOs.JTLSBuffer(
                    od, seed, params; jd0 = invalid)
            end
        end

        # Values by November 11, 2026

        # Check type
        @test isa(orbit, OpticalOrbit{Float64})
        # Tracklets
        @test designation(orbit) == "2020 NB1"
        @test length(optical) == nobs(od) == nobs(orbit) == 44
        @test numberofdays(optical) == numberofdays(orbit) < 3766
        @test minmaxdates(orbit) == (date(optical[1]), date(optical[end]))
        @test length(od.tracklets) == length(orbit.tracklets) == 17
        @test od.tracklets == orbit.tracklets
        @test orbit.tracklets[1].indices == [1, 2]
        @test orbit.tracklets[end].indices[end] == length(optical)
        @test issorted(orbit.tracklets)
        # Backward (forward) integration
        @test meanepoch(od) == meanepoch(orbit) == epoch(orbit)
        @test dtutc2days(date(optical[1])) > firsttime(orbit)
        @test maximum(Base.Fix2(norm, Inf), orbit.bwd.p) < 3.7
        @test dtutc2days(date(optical[end])) < lasttime(orbit)
        @test maximum(Base.Fix2(norm, Inf), orbit.fwd.p) < 3.3
        # Vector of residuals
        @test notout(orbit) == notout(orbit.ores) == 43
        @test nout(orbit) == nout(orbit.ores) == 1
        # Least squares fit
        @test isa(string(orbit.fit), String)
        @test orbit.fit.success
        @test maximum(sigmas(orbit)) < 7.9E-06
        @test minimum(snr(orbit)) > 6.7E+04
        @test chi2(orbit) < 10.40
        @test nrms(orbit) < 0.35
        # Covariance matrix
        Γ = covariance(orbit)
        @test size(Γ) == (6, 6)
        @test eigmin(Γ) > 0
        @test isapprox(Γ, Γ')
        # Convergence history
        @test size(orbit.qs, 1) == 6
        @test size(orbit.qs, 2) == length(orbit.Qs) <= 2
        @test issorted(orbit.Qs, rev = true)
        @test orbit.Qs[end] == nrms(orbit)
        # Compatibility with JPL
        jpl_compatibility_tests(54041668, orbit, params, (2.8E+0, 3.8E+0, 1.8E-7,
            9.2E-9, 1.7E-8); eqn2kep_bound = 2.5E-8)
        # Absolute magnitude
        H, dH = absolutemagnitude(orbit, params)
        @test H - dH ≤ 20.59 ≤ H + dH
        # MPC Uncertainty Parameter
        @test uncertaintyparameter(orbit, params) == 1
        # Diameter
        Da, Db = minmax(diameter(H, 0.05), diameter(H, 0.25))
        Dc = diameter(orbit, params)
        @test 200 < Da < Dc < Db < 448
        # Mass
        Ma, Mb = minmax(mass(2_600, Da), mass(2_600, Db))
        Mc = mass(orbit, params)
        @test 1.0E+10 < Ma < Mc < Mb < 1.3E+11
        # MPEC
        @test isnothing(print_mpec(orbit, params))
        println()
    end

end
