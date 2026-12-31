# This file is part of the NEOs.jl package; MIT licensed

using NEOs
using Dates
using Distributions
using LinearAlgebra
using TaylorSeries
using PlanetaryEphemeris
using Test

using NEOs: dynamicalmodel, opticalindices, numtypes, nominaltime, radius,
      initialcondition, nominalstate, difft, domain_radius, convergence_radius,
      convergence_domain, isconvergent, timeofca, edgedistance, radialvelocity,
      concavity, width, isoutlov, vinf, closeapproaches, issamereturn, escapevelocity,
      trusted_domain, tpderivatives, edgederivatives, linkstatus, holes, segments,
      coverage, unresolvedprobability, iscandidate, lovdensity, refinereturns,
      centerdistance, centerderivatives

const TEST_DATA = joinpath(pkgdir(NEOs), "test", "data")

# Copy of a Taylor1 as a Taylor1S of the same order, and vice versa
t1s(x::Taylor1) = NEOs.Taylor1S(Tuple(x.coeffs))
t1(x::NEOs.Taylor1S) = Taylor1(collect(x.coeffs), TaylorSeries.order(x))

@testset "Impact monitoring" begin

    @testset "Taylor1S" begin
        using NEOs: Taylor1S

        # Nested Taylor1 kernels and their Taylor1S analogues must agree exactly, except
        # the series kernels that divide by a Taylor1S (`div!`, `sqrt!` and `pow!`),
        # which must agree up to rounding and be as accurate as the nested Taylor1
        # ones with respect to a BigFloat reference
        n, m = 12, 4
        inner(k, s) = Taylor1([cos(s * k + j) / (1 + k + j) for j in 0:m], m)
        a = Taylor1([inner(k, 3) + 2.0 * (k == 0) for k in 0:n], n)
        b = Taylor1([inner(k, 5) + 1.5 * (k == 0) for k in 0:n], n)
        T1S = Taylor1S{m + 1, Float64}
        A, B = Taylor1(t1s.(a.coeffs), n), Taylor1(t1s.(b.coeffs), n)
        tobig(x) = Taylor1([Taylor1(big.(y.coeffs), m) for y in x.coeffs], n)
        aB, bB = tobig(a), tobig(b)
        # Maximum error of the coefficients of `c`, relative to the largest coefficient
        # of `r`, in each order
        relerr(c, r) = maximum(k -> Float64(maximum(abs, big.(collect(c[k].coeffs)) .-
            r[k].coeffs) / maximum(abs, r[k].coeffs)), 0:n)
        function samekernel(f!; exact::Bool = true)
            cN, cS, cB = zero(a), zero(A), zero(aB)
            auxN, auxS, auxB = zero(a), zero(A), zero(aB)
            for k in 0:n
                f!(cN, a, b, auxN, k)
                f!(cS, A, B, auxS, k)
                exact || f!(cB, aB, bB, auxB, k)
            end
            exact && return all(t1s(cN[k]) == cS[k] for k in 0:n)
            eS, eN = relerr(cS, cB), relerr(cN, cB)
            return eS ≤ 2 * max(eN, eps()) && relerr(cS, tobig(cN)) ≤ 32 * eps()
        end
        @test samekernel((c, x, y, aux, k) -> TaylorSeries.mul!(c, x, y, k))
        @test samekernel((c, x, y, aux, k) -> TaylorSeries.div!(c, x, y, k); exact = false)
        @test samekernel((c, x, y, aux, k) -> TaylorSeries.div!(c, 0.7, y, k); exact = false)
        @test samekernel((c, x, y, aux, k) -> TaylorSeries.subst!(c, x, 0.3, k))
        @test samekernel((c, x, y, aux, k) -> TaylorSeries.sqrt!(c, x, aux, k); exact = false)
        @test samekernel((c, x, y, aux, k) -> TaylorSeries.pow!(c, x, aux, 2, k))
        for r in (-2.0, 1.5, -0.5, -1.5)
            @test samekernel((c, x, y, aux, k) -> TaylorSeries.pow!(c, x, aux, r, k);
                             exact = false)
        end
        # Division with leading zeros (factorization of the first non-zero order)
        a0 = Taylor1([zero(a[0]); a.coeffs[2:end]], n)
        b0 = Taylor1([zero(b[0]); b.coeffs[2:end]], n)
        A0, B0 = Taylor1(t1s.(a0.coeffs), n), Taylor1(t1s.(b0.coeffs), n)
        cN, cS = zero(a0), zero(A0)
        for k in 0:n-1
            TaylorSeries.div!(cN, a0, b0, k)
            TaylorSeries.div!(cS, A0, B0, k)
        end
        @test all(k -> maximum(abs, cS[k].coeffs .- Tuple(cN[k].coeffs)) ≤
            32 * eps() * maximum(abs, cN[k].coeffs), 0:n-1)
        x, y = A[0], B[0]
        @test x + y == t1s(a[0] + b[0]) && x - y == t1s(a[0] - b[0])
        @test x * y == t1s(a[0] * b[0]) && x / y == t1s(a[0] / b[0])
        @test (x < y) == (a[0] < b[0]) && x + 1.0 == t1s(a[0] + 1.0)
        @test x + Taylor1S{m + 1, Float32}(1.0) isa T1S
        xN, xS = [zero(a[0])], [zero(A[0])]
        TaylorSeries.evaluate!([a], 0.25, xN)
        TaylorSeries.evaluate!([A], 0.25, xS)
        @test t1s(xN[1]) == xS[1]
        @test t1s(evaluate(a, b[0])) == evaluate(A, B[0])
        @test (a < 3.0) == (A < 3.0) && (a > 3.0) == (A > 3.0)
        # Series interface
        p = a[1]
        P = t1s(p)
        @test TaylorSeries.order(P) == m && all(getcoeff(P, i) == p[i] for i in 0:m)
        @test Taylor1S(Float64, Val(m + 1)) == t1s(Taylor1(m))
        @test P(0.3) == p(0.3) && evaluate(P, -0.2) == evaluate(p, -0.2)
        # Elementary functions must reproduce the Taylor1 ones exactly
        q = Taylor1([0.4, 0.3, -0.2, 0.1, 0.05], m)
        Q = t1s(q)
        samefunc(f, q) = f(t1s(q)) == t1s(f(q))
        for f in (sin, cos, tan, tanh, sinh, cosh, acos, atan, atanh,
                  mod2pi, rad2deg, deg2rad)
            @test samefunc(f, q)
        end
        @test samefunc(mod2pi, q + 7)
        s, c = sincos(Q)
        sN, cN = sincos(q)
        @test s == t1s(sN) && c == t1s(cN)
        @test_throws DomainError acos(T1S(1.0))
        @test_throws DomainError atanh(T1S(-1.0))
        # The B-plane conversion must preserve the full static jet, including
        # eccentricity derivatives at the parabolic boundary.
        for e in (1.0, 3.0)
            k = T1S.([1.3, e, 45.0, 35.0, 160.0, -200.0])
            k[2] += Taylor1S(Float64, Val(m + 1))
            state = NEOs.keplerian2cartesian(k, 0.0)
            kep = NEOs.cartesian2keplerian(state, 0.0; cometary = true)
            @test maximum(z -> maximum(abs, z.coeffs), k .- kep) < 1e-10
        end
        # Dense TaylorSolution evaluated at a Taylor1S time: exact composition, i.e.
        # all the time coefficients contribute (Taylor1 arguments of lower order
        # truncate the time polynomials)
        ts = [0.0, 1.0, 2.0]
        ps = [Taylor1([(1.0 + i + j) / (1 + k)^2 for k in 0:m+2], m + 2) for i in 1:2, j in 1:3]
        τS, τN = 1.3 + 0.1 * Taylor1S(Float64, Val(m + 1)), 1.3 + 0.1 * Taylor1(m + 2)
        sol2, sol1 = NEOs.TaylorSolution(ts, ps), NEOs.TaylorSolution(ts, ps[:, 1])
        @test sol2(τS) isa Vector{T1S} && sol1(τS) isa T1S
        @test all(sol2(τS)[i].coeffs == Tuple(sol2(τN)[i].coeffs[1:m+1]) for i in 1:3)
        @test sol1(τS).coeffs == Tuple(sol1(τN).coeffs[1:m+1])
        # Taylor1S must not fall into the Number method of convergence_radius (Inf)
        @test isfinite(convergence_radius(Q, 1E-8))
        # Printing, as for Taylor1, with σ as the default variable
        X = t1s(Taylor1([1.0, -0.5, 0.0, 2.0], 3))
        @test sprint(show, X) == " 1.0 - 0.5 σ + 2.0 σ³ + 𝒪(σ⁴)"
        @test sprint(show, zero(X)) == " 0.0 + 𝒪(σ⁴)"
        @test NEOs.set_taylor1s_varname(" s ") == "s"
        @test sprint(show, X) == " 1.0 - 0.5 s + 2.0 s³ + 𝒪(s⁴)"
        NEOs.set_taylor1s_varname("σ")
        TaylorSeries.set_taylor1_varname("t")
        Y = Taylor1([t1s(Taylor1([0.0, 0.1], 1)), t1s(Taylor1([-2.0, -0.3], 1))], 1)
        @test sprint(show, Y) == "  0.1 σ + 𝒪(σ²) + ( - 2.0 - 0.3 σ + 𝒪(σ²)) t + 𝒪(t²)"
    end

    @testset "Close approaches and returns" begin
        T1S = NEOs.Taylor1S{5, Float64}
        # Convergence radius from the last two coefficients
        X = T1S((1.0, 0.0, 0.0, 1E-3, 0.0))
        @test convergence_radius(X, 1.0) ≈ 10.0
        @test isinf(convergence_radius(T1S((1.0, 2.0, 0.0, 0.0, 0.0)), 1.0))
        # Synthetic close approaches: expansions around σ over `dom` of a smooth
        # target plane trace with a pole of ξ at σ = 2
        fξ(s, Δ, a1 = 100.0) = 10.0 + a1 * s + 1.0 / (2.0 - s) + Δ
        fζ(s) = -50.0 + 2000.0 * s^2
        TP = BPlane{T1S}
        function CA(σ, dom; Δ = 0.0, tp = TP, t0 = 1000.0, a1 = 100.0, b1 = 0.0)
            s = σ + max(dom[2] - σ, σ - dom[1]) * NEOs.Taylor1S(Float64, Val(5))
            return CloseApproach(σ, dom, t0 + 3.0 * s, -0.01 + 0.0 * s, fξ(s, Δ, a1),
                                 fζ(s), 2.0 + b1 * s, tp)
        end
        x, y = CA(0.0, (-0.1, 0.1)), CA(0.2, (0.1, 0.3))
        # Intersection of domains
        @test NEOs.intersection((0.0, 2.0), (1, 3)) === (1.0, 2.0)
        @test NEOs.intersection((0.0, 1.0), (2.0, 3.0)) == (2.0, 1.0)
        # Trusted domain
        a, b = convergence_domain(x, 1E-3)
        @test trusted_domain(x, 1E-3, (-5.0, 5.0)) == (a, b)
        @test trusted_domain(x, 1E-3, (0.0, 0.05)) == (0.0, 0.05)
        # Derivatives with respect to the LOV index
        σ = 0.05
        D = tpderivatives(x, σ)
        @test D.x[1] ≈ fξ(σ, 0.0) && D.y[1] ≈ fζ(σ) && D.z[1] ≈ 2 && D.t[1] ≈ 1000 + 3σ
        @test D.x[2] ≈ 100 + 1 / (2 - σ)^2 rtol = 1E-6
        @test D.x[3] ≈ 2 / (2 - σ)^3 rtol = 1E-3
        @test D.y[2] ≈ 4000σ && D.y[3] ≈ 4000 && D.t[2] ≈ 3
        @test D.t[3] ≈ 0 atol = 1E-10
        d0, d1, d2 = edgederivatives(x, σ)
        ε = 1E-5
        @test d0 == edgedistance(x, σ)
        @test d1 ≈ (edgedistance(x, σ + ε) - edgedistance(x, σ - ε)) / 2ε rtol = 1E-6
        @test d2 ≈ (edgederivatives(x, σ + ε)[2] -
                    edgederivatives(x, σ - ε)[2]) / 2ε rtol = 1E-6
        r0, r1, r2 = centerderivatives(x, σ)
        @test r0 == centerdistance(x, σ) ≈ hypot(fξ(σ, 0.0), fζ(σ))
        @test r1 == radialvelocity(x, σ) && r2 == concavity(x, σ)
        @test r1 ≈ (centerdistance(x, σ + ε) - centerdistance(x, σ - ε)) / 2ε rtol = 1E-6
        @test r2 ≈ (radialvelocity(x, σ + ε) - radialvelocity(x, σ - ε)) / 2ε rtol = 1E-6
        @test (d0, d1, d2) == (r0, r1, r2) .- D.z
        # Links
        @test linkstatus(x, y, 1E-3, 1E-3) == :linked
        @test linkstatus(x, CA(0.2, (0.1, 0.3); Δ = 1.0), 1E-3, 1E-3) == :mismatch
        @test linkstatus(x, CA(0.2, (0.1, 0.3); tp = MTP{T1S}), 1E-3, 1E-3) == :mismatch
        @test linkstatus(x, y, 1E-12, 1E-3) == :gap
        @test linkstatus(x, y, Inf, 1E-3) == :linked
        @test_throws AssertionError linkstatus(y, x, 1E-3, 1E-3)
        # Returns: the last virtual asteroid has two close approaches that can continue
        # the return; `z` is earlier in time, but `y` matches at the shared boundary
        w = CA(-0.2, (-0.3, -0.1))
        z = CA(0.2, (0.1, 0.3); Δ = 100.0, t0 = 999.6)
        CAs = [y, z, x, w]
        RTs = showersnreturns(CAs)
        @test RTs == showersnreturns([[w, x], [y, z]])
        @test length(RTs) == 2
        @test closeapproaches(RTs[1]) == [w, x, y]
        @test closeapproaches(RTs[2]) == [z]
        @test RTs[1].domain == (-0.3, 0.3) && RTs[2].domain == (0.1, 0.3)
        @test isempty(holes(RTs[1])) && isempty(holes(RTs[2]))
        # Different target planes or times out of the window split the return
        RTs = showersnreturns([w, x, CA(0.2, (0.1, 0.3); tp = MTP{T1S})])
        @test length.(closeapproaches.(RTs)) == [2, 1]
        RTs = showersnreturns([w, x, CA(0.2, (0.1, 0.3); t0 = 1100.0)])
        @test length.(closeapproaches.(RTs)) == [2, 1]
        # Segments: a single segment covers a linked return
        ctol = 1E-3
        RT = only(showersnreturns([w, x, y]; ctol))
        S = only(segments(RT))
        @test RT.ctol == ctol && RT.ltol == 10.0
        @test S.idxs == 1:3
        @test S.domain == (convergence_domain(w, ctol)[1], convergence_domain(y, ctol)[2])
        @test isconvergent(RT)
        @test length(S.cuts) == length(S.hws) == 2
        @test all(S.cuts .- S.hws .> [sigma(w), sigma(x)])
        @test all(S.cuts .+ S.hws .< [sigma(x), sigma(y)])
        # Outside the blending windows, the owner polynomial is evaluated exactly
        for (c, σ) in ((w, -0.2), (x, 0.0), (y, 0.2))
            @test edgedistance(RT, S, σ) == edgedistance(c, σ) == edgedistance(RT, σ)
            @test tpderivatives(RT, σ) == tpderivatives(c, σ)
            @test targetplane(RT, σ) == targetplane(c, σ)
            @test timeofca(RT, σ) == timeofca(c, σ)
            @test edgederivatives(RT, σ) == edgederivatives(c, σ)
            @test centerdistance(RT, S, σ) == centerdistance(c, σ) == centerdistance(RT, σ)
            @test centerderivatives(RT, σ) == centerderivatives(c, σ)
        end
        # Within a blending window, the result is smooth and consistent
        σ, ε = S.cuts[1] + S.hws[1] / 2, 1E-6
        @test edgedistance(RT, σ) ≈ hypot(fξ(σ, 0.0), fζ(σ)) - 2
        @test radialvelocity(RT, σ) ≈
            (centerdistance(RT, σ + ε) - centerdistance(RT, σ - ε)) / 2ε rtol = 1E-6
        @test concavity(RT, σ) ≈
            (radialvelocity(RT, σ + ε) - radialvelocity(RT, σ - ε)) / 2ε rtol = 1E-6
        D, Dp, Dm = tpderivatives(RT, σ), tpderivatives(RT, σ + ε), tpderivatives(RT, σ - ε)
        @test [D.x[1], D.y[1], D.z[1]] ≈ targetplane(RT, σ)
        @test D.x[2] ≈ (Dp.x[1] - Dm.x[1]) / 2ε rtol = 1E-6
        @test D.y[3] ≈ (Dp.y[2] - Dm.y[2]) / 2ε rtol = 1E-6
        C = centerderivatives(RT, σ)
        Cp, Cm = centerderivatives(RT, σ + ε), centerderivatives(RT, σ - ε)
        @test C[1] ≈ centerdistance(RT, σ) ≈ hypot(fξ(σ, 0.0), fζ(σ))
        @test C[2] == radialvelocity(RT, σ) && C[3] == concavity(RT, σ)
        @test C[2] ≈ (Cp[1] - Cm[1]) / 2ε rtol = 1E-6
        @test C[3] ≈ (Cp[2] - Cm[2]) / 2ε rtol = 1E-6
        @test all(edgederivatives(RT, σ) .≈ C .- D.z)
        @test_throws AssertionError edgedistance(RT, S, 1.0)
        @test_throws ArgumentError edgedistance(RT, 1.0)
        # Gaps split the return and leave holes uncovered
        RTg = only(showersnreturns([w, x, y]; ctol = 1E-12))
        Ss = segments(RTg)
        @test length(Ss) == 3
        @test [S.idxs for S in Ss] == [1:1, 2:2, 3:3]
        @test [S.domain for S in Ss] == convergence_domain.([w, x, y], 1E-12)
        @test !isconvergent(RTg)
        @test_throws ArgumentError edgedistance(RTg, -0.1)
        # Mismatched close approaches leave their overlap uncovered
        ym = CA(0.2, (0.1, 0.3); Δ = 1.0)
        dx, dy = convergence_domain(x, ctol), convergence_domain(ym, ctol)
        RTm = only(showersnreturns([x, ym]; ctol, ltol = 1E-3))
        @test [S.domain for S in segments(RTm)] == [(dx[1], dy[1]), (dx[2], dy[2])]
        @test length(segments(only(showersnreturns([x, ym]; ctol)))) == 1
        # Holes: none in a linked return covered beyond its extended domain
        @test isempty(holes(RT))
        @test coverage(RT) == 1
        # Holes of a return with gaps
        Hs = holes(RTg)
        cw, cx, cy = convergence_domain.((w, x, y), 1E-12)
        lo, hi = lbound(w) - domain_radius(w), ubound(y) + domain_radius(y)
        @test [H.kind for H in Hs] == [:head, :gap, :gap, :tail]
        @test [H.domain for H in Hs] ==
            [(lo, cw[1]), (cw[2], cx[1]), (cx[2], cy[1]), (cy[2], hi)]
        @test all(H -> H.status == :pending && iszero(H.nprobes), Hs)
        @test coverage(RTg) < 3E-3
        # Gap between w and x: probability bound from the minimum stretching
        H = Hs[2]
        a, b = H.domain
        @test lbound(H) == a && ubound(H) == b && width(H) == b - a
        @test NEOs.Hole(H, :unresolved, 2).status == :unresolved
        @test NEOs.Hole(H, :unresolved, 2).nprobes == 2
        Dw, Dx = tpderivatives(w, a), tpderivatives(x, b)
        Smin = min(hypot(Dw.x[2], Dw.y[2]), hypot(Dx.x[2], Dx.y[2]))
        @test H.ipbound ≈ min(impact_probability(a, b), 2 * 2 * lovdensity(b) / Smin)
        @test !H.tip
        # Second-order extrapolation of the trace into the gap
        dtrue = minimum(σ -> hypot(fξ(σ, 0.0), fζ(σ)) - 2, range(a, b, length = 10_000))
        @test H.dmin ≈ dtrue atol = 0.1
        @test a ≤ H.σmin ≤ b
        @test H.σmin ≈ -sqrt(50 / 2000) atol = 5E-3
        @test iscandidate(H, 1E-6, 100.0) && !iscandidate(H, 1E-6, 1.0)
        @test iszero(unresolvedprobability([RTg]))
        @test unresolvedprobability([RTg]; status = (:pending,)) ≈ sum(H -> H.ipbound, Hs)
        # Mismatched close approaches leave a hole over their overlap
        Hm = only(holes(RTm))
        @test Hm.kind == :mismatch && Hm.domain == (dy[1], dx[2])
        # Tip: the stretching vanishes at σ = 0, within the tail of a singleton
        Ht = holes(only(showersnreturns([CA(-0.1, (-0.2, 0.0); a1 = -0.25)]; ctol = 1E-12)))
        @test [H.kind for H in Ht] == [:head, :tail]
        @test !Ht[1].tip && Ht[2].tip
        # Virtual impactors: shift ξ so that the trace crosses the planet where ζ = 0
        σz = -sqrt(50 / 2000)
        Δ = -fξ(σz, 0.0)
        RTv = only(showersnreturns([CA(σ, (σ - 0.1, σ + 0.1); Δ) for σ in (-0.2, 0.0, 0.2)];
                                   ctol))
        VIs = virtualimpactors(RTv)
        @test length(VIs) == 2
        VI, VIo = VIs
        @test VI.domain[1] < σz < VI.domain[2] && width(VI) < 0.01
        @test edgedistance(RTv, VI.domain[1]) ≈ 0 atol = 1E-8
        @test edgedistance(RTv, VI.domain[2]) ≈ 0 atol = 1E-8
        # Overlapping on-LOV virtual impactors are merged, off-LOV ones are kept
        @test virtualimpactors([RTv, RTv]) == [VI, VIo, VIo]
        @test all(x -> x.status == :candidate && isempty(initialcondition(x)), VIs)
        # Off-LOV candidate: local minimum of the center distance outside the impact
        # cross section
        σo = sigma(VIo)
        @test isoutlov(VIo) && 0 < edgedistance(RTv, σo) < 200
        @test abs(radialvelocity(RTv, σo)) < 1E-6 && concavity(RTv, σo) > 0
        @test VIo.ip == NEOs.offlovbound(RTv, σo) > 1E-6
        # The bound exceeds the 2D linearized impact probability, whatever the semi-width
        D = tpderivatives(RTv, σo)
        r, Λ, b = hypot(D.x[1], D.y[1]), hypot(D.x[2], D.y[2]), D.z[1]
        Pmax = maximum(w -> NEOs.impact_probability((r, 0.0, b, σo, w, Λ)),
                       exp10.(range(-1, 4, length = 1_000)))
        @test 0.5 * VIo.ip < Pmax ≤ VIo.ip
        # The bound uses the maximum of the LOV density over the chord of the impact
        # cross section
        @test VIo.ip ≈ sqrt(π / 2ℯ) * NEOs.maxlovdensity(σo, b / Λ) * b^2 /
            (Λ * (r - b)) rtol = 1E-12
        for σ in (-3.0, -0.001, 0.0, 0.002, 4.0), h in (0.01, 1.0)
            M = maximum(lovdensity, range(σ - h, σ + h, length = 100_001))
            @test NEOs.maxlovdensity(σ, h) ≈ M rtol = 1E-8
        end
        # Beyond `dmax` or below `ipmin`, the off-LOV minimum is negligible
        for kw in ((dmax = 10.0,), (ipmin = 1.0,))
            VIsn = virtualimpactors(RTv; kw...)
            @test VIsn == [VI, VirtualImpactor(VIo, :negligible)]
        end
        @test unverifiedprobability(virtualimpactors(RTv; ipmin = 1.0)) == VIo.ip
        # With an impact cross section that varies along the LOV, the off-LOV candidate
        # is a minimum of the center distance, not of the edge distance
        RTb = only(showersnreturns([CA(σ, (σ - 0.1, σ + 0.1); Δ, b1 = 5.0)
                                    for σ in (-0.2, 0.0, 0.2)]; ctol))
        VIb = only(filter(isoutlov, virtualimpactors(RTb)))
        σb = sigma(VIb)
        @test abs(radialvelocity(RTb, σb)) < 1E-6 && concavity(RTb, σb) > 0
        @test edgederivatives(RTb, σb)[2] ≈ -5.0 rtol = 1E-6
        @test 0 < edgedistance(RTb, σb) < 200
        @test any(!isoutlov, virtualimpactors(RTb))
        # The root search does not evaluate the function outside the segment
        S, nout = only(segments(RTv)), Ref(0)
        f = σ -> (σ in S || (nout[] += 1); radialvelocity(RTv, S, σ))
        @test σo in NEOs._segmentroots(f, S, S.domain, 20) && iszero(nout[])
        # Status predicates and probability of the unverified virtual impactors
        VIn, VIu = VirtualImpactor(VI, :negligible), VirtualImpactor(VI, :unresolved)
        @test isnegligible(VIn) && isunresolved(VIu) && !isverified(VIn)
        @test VirtualImpactor(VIn, :spurious) == VirtualImpactor(VI, :spurious)
        @test isspurious(VirtualImpactor(VI, :spurious))
        @test unverifiedprobability([VI, VIn, VIu]) == 2 * impact_probability(VI)
        @test unverifiedprobability([VI, VIn, VIu]; status = (:negligible,)) ==
            impact_probability(VI)
        @test iszero(unverifiedprobability(VIs))
        @test isempty(virtualimpactors(RTv; σmax = 0.1))
        @test isempty(virtualimpactors(RTv; trange = (0.0, 999.0)))
    end

    @testset "Common" begin
        using NEOs: PLANET_NAMES_TO_INDEX, PLANET_RADII, sseph, numtype,
              μ_S, lovtransform, SSEPHGMS

        # Impact monitoring scales
        Es  = [1E2,  1E4,  1E5,  1E1,  1E3,  1E4,  1E7,  1E7,  1E1,   1E4,   1E7] # Mt
        IPs = [1E-6, 1E-4, 1E-3, 1E-1, 1E-1, 1E-1, 1E-3, 1E-1, 0.999, 0.999, 0.999]
        ΔT = 50.0

        TS = torinoscale.(Es, IPs)
        @test issorted(TS)
        @test TS == collect(0:10)

        PS = palermoscale.(Es, IPs, Ref(ΔT))
        perm = sortperm(@. IPs / Es^(-0.8))
        @test issorted(PS[perm])

        # Impact target
        t = dtutc2days(now())
        planets = Symbol.(first.(sort(collect(PLANET_NAMES_TO_INDEX), by = last)))
        for (i, planet) in enumerate(planets)
            target = ImpactTarget(:($planet))
            @test gm(target) == SSEPHGMS[i]
            @test radius(target) == PLANET_RADII[i]
            @test escapevelocity(target) == sqrt(2 * gm(target) / radius(target)) * (au/daysec)
            @test target(t) == sseph(i, t)
        end

        # Target plane
        TP1 = BPlane(rand(5)...)
        TP2 = MTP(rand(2)...)

        @test numtype(TP1) == numtype(TP2) == Float64
        @test isa(string(TP1), String)
        @test isa(string(TP2), String)

        R, D = valsecchi_circle(1.0, 0.5, 0.0, 1, 1)
        @test isinf(R) && isinf(D)

        # Pérez-Hernández & Benet (2022) Apophis OR7 orbit
        # See Tables 2 and 3 of the Supplementary Information in
        # https://doi.org/10.1038/s43247-021-00337-x

        # Reference epoch [TDB]
        jd0 = 2459200.5                      # JD
        mjd0 = jd0 + (MJD2000 - PE.J2000)       # MJD
        # Sun's state vector at jd0
        sun = sseph(su, jd0 - PE.J2000)

        # Cartesian state vector [au, au/day]
        car = [−0.18034828526, 0.94069105951, 0.34573599029,
               −0.0162659397882, 4.39154800E−5, −0.000395204013]

        # Keplerian elements
        e   = 0.19150886716
        q   = 0.74585305033                             # au
        tp  = 2459101.04092537 + (MJD2000 - PE.J2000)   # MJDTDB
        Ω   = 204.04199116                              # deg
        ω   = 126.65396094                              # deg
        i   = 3.336773201                               # deg
        a   = q / (1 - e)                               # au
        M   = rad2deg(sqrt(μ_S / a^3)) * (mjd0 - tp)    # deg
        kep = [a, e, i, ω, Ω, M]

        @test lovtransform(mjd0, car, sun, Val(:cartesian), Val(:cartesian)) == car
        @test lovtransform(mjd0, car, sun, Val(:cartesian), Val(:keplerian)) ≈ kep
        @test lovtransform(mjd0, kep, sun, Val(:keplerian), Val(:cartesian)) ≈ car

        eqn = lovtransform(mjd0, car, sun, Val(:cartesian), Val(:equinoctial))
        @test lovtransform(mjd0, eqn, sun, Val(:equinoctial), Val(:cartesian)) ≈ car
        attr = lovtransform(mjd0, car, sun, Val(:cartesian), Val(:attributable))
        @test lovtransform(mjd0, attr, sun, Val(:attributable), Val(:cartesian)) ≈ car

        # Additional fitted parameters (e.g. the Yarkovsky coefficient A2) must be
        # passed through unchanged
        carA2 = vcat(car, -2.9E-14)
        for coord in (:cartesian, :equinoctial, :keplerian, :attributable)
            y = lovtransform(mjd0, carA2, sun, Val(:cartesian), Val(coord))
            @test length(y) == 7 && y[7] == carA2[7]
            @test y[1:6] == lovtransform(mjd0, car, sun, Val(:cartesian), Val(coord))
            z = lovtransform(mjd0, y, sun, Val(coord), Val(:cartesian))
            @test z[1:6] ≈ car && z[7] == carA2[7]
        end
    end

    @testset "Nongravitational parameters" begin
        using NEOs: jtperturbation, set_od_order

        params = Parameters(marsden_coeffs = (1E-14, 2E-14, 3E-14))
        q00 = collect(1.0:6.0)
        # Non-fitted coefficients are taken from `marsden_coeffs`
        @test initialcondition(q00, collect(1:6), 9, params) ==
            vcat(q00, 1E-14, 2E-14, 3E-14)
        # Fitted coefficients are never overwritten, even if they are zero
        @test initialcondition(vcat(q00, 0.0), [1:6; 7], 9, params) ==
            vcat(q00, 0.0, 2E-14, 3E-14)
        @test initialcondition(vcat(q00, 5E-14), [1:6; 8], 9, params) ==
            vcat(q00, 1E-14, 5E-14, 3E-14)
        @test initialcondition(vcat(q00, 4E-14, 5E-14), [1:6; 7; 9], 9, params) ==
            vcat(q00, 4E-14, 2E-14, 5E-14)
        # Full state vectors are returned unchanged
        q = vcat(q00, 0.0, 0.0, 0.0)
        @test initialcondition(q, collect(1:6), 9, params) === q
        @test initialcondition(q00, collect(1:6), 6, params) === q00
        # The length of the initial condition must match the fitted variables
        @test_throws AssertionError initialcondition(q00[1:5], collect(1:6), 9, params)
        # Polynomial initial conditions
        dσ = NEOs.Taylor1S(Float64, Val(3))
        q0 = initialcondition(vcat(q00, 5E-14) .+ 1E-8 * dσ, [1:6; 8], 9, params)
        @test eltype(q0) == typeof(dσ)
        @test q0[7] == 1E-14 && q0[9] == 3E-14 && q0[8] == 5E-14 + 1E-8 * dσ
        # The coefficients can also be given directly
        @test initialcondition(q00, collect(1:6), 9, (4E-14, 5E-14, 6E-14)) ==
            vcat(q00, 4E-14, 5E-14, 6E-14)

        # Nongravitational model of an orbit computed from scratch
        model = MarsdenModel(params, [1:6; 8])
        @test model.coeffs == params.marsden_coeffs
        @test model.radial == params.marsden_radial
        @test model.fitted == (false, true, false)
        @test MarsdenModel(params, collect(1:6)).fitted == (false, false, false)
        @test zero(MarsdenModel{Float64}) ==
            MarsdenModel((0.0, 0.0, 0.0), (0.0, 0.0, 0.0, 0.0, 0.0), (false, false, false))

        # Jet transport perturbation: `sigmas[k]` scales the `k`-th fitted variable
        set_od_order(Float64, 1, 7)
        params = Parameters(params; marsden_scalings = (0.0, 1E-15, 0.0))
        dq = jtperturbation(vcat(fill(1E-6, 6), 4E-13), [1:6; 8], 9, 1, params)
        @test iszero(dq[7]) && iszero(dq[9])
        @test getcoeff(dq[8], [0, 0, 0, 0, 0, 0, 1]) == 4E-13
        # Missing uncertainties fall back to `marsden_scalings`
        dq = jtperturbation(fill(1E-6, 6), [1:6; 8], 9, 1, params)
        @test getcoeff(dq[8], [0, 0, 0, 0, 0, 0, 1]) == 1E-15
    end

    @testset "BPlane" begin
        # Fetch optical astrometry
        optical = read_optical_mpc80(joinpath(TEST_DATA, "2018LA.txt"))
        # Parameters
        params = Parameters(
            maxsteps = 100, order = 15, abstol = 1E-12, parse_eqs = true,
            coeffstol = Inf, bwdoffset = 0.007, fwdoffset = 0.007,
            gaussorder = 2, mmovorder = 2, mmoviter = 500, mmovQtol = 1e-5,
            jtlsorder = 2, jtlsiter = 20, lsiter = 10,
            significance = 0.99, outrej = false
        )
        # Orbit determination problem
        od = ODProblem(newtonian!, optical)

        # Initial Orbit Determination
        orbit = initialorbitdetermination(od, params)

        # Values by October 8, 2026

        # Impact target
        target = ImpactTarget(:earth)
        # Impact monitoring problem
        IM = IMProblem(orbit, target)

        @test dynamicalmodel(IM) == newtonian!
        @test NEOs.dof(IM) == 6
        @test epoch(IM) == epoch(orbit)
        @test noptical(IM) == length(optical)
        @test opticalindices(IM) == eachindex(optical)
        @test gm(IM) == gm(target)
        @test mass(IM, params) == mass(orbit, params)
        @test escapevelocity(IM) == escapevelocity(target)
        @test minmaxdates(IM) == (date(optical[1]), date(optical[end]))
        @test isa(string(IM), String) && isa(string(target), String)

        # Line of variations
        σmax, lovorder, lovtol = 5.0, 4, 1E-8
        lov = lineofvariations(IM, params; σmax, lovorder, lovtol)

        @test numtypes(lov) == (typeof(newtonian!), Float64)
        @test dynamicalmodel(lov) == newtonian!
        @test epoch(lov) == nominaltime(lov) == epoch(orbit)
        @test round(date(lov), Minute) == round(days2dtutc(epoch(orbit)), Minute)
        @test sigma(lov) == 0.0
        @test TaylorSeries.order(lov) == lovorder
        @test lov(0.0) == orbit()
        @test constant_term(lov(0.0, (-σmax, σmax))) == orbit()
        # The Taylor1S expansion of the LOV must reproduce the Taylor1 one exactly
        @test lov(0.0, (-σmax, σmax)) == t1s.(lov(σmax * Taylor1(lovorder)))
        @test lov(0.5, (0.0, 1.5), Val(3)) ==
            [t1s(Taylor1(x.coeffs[1:3], 2)) for x in lov(0.5 + Taylor1(lovorder))]
        @test isa(string(lov), String)
        # The covariance matrix along the first step of the LOV must be exact up to
        # order `lovorder - 1`, i.e. agree with that of a higher order jet
        buffer = NEOs.LineOfVariationsBuffer(IM, lovorder, params)
        @test TaylorSeries.order(buffer) == lovorder + 1
        q = lov.fwd.p[1, :]
        dx = buffer.Linv * (q .- constant_term.(q))
        Γ1 = NEOs.covariance(IM, orbit(), :cartesian, buffer, params)(dx)
        buffer2 = NEOs.LineOfVariationsBuffer(IM, lovorder + 1, params)
        Γ2 = NEOs.covariance(IM, orbit(), :cartesian, buffer2, params)(dx)
        @test all(k -> isapprox(getcoeff.(Γ1, k), getcoeff.(Γ2, k); rtol = 1E-6),
                  0:lovorder-1)
        # The jet transport scaling cancels out in the LOV: both scaling methods must
        # agree to a small fraction of the nominal uncertainty
        @test NEOs.numvars(IM) == 6 && NEOs.variables(IM) == collect(1:6)
        L, Linv = NEOs.lovscalings(orbit, params)
        @test L * Linv ≈ I(6) && L * L' ≈ NEOs.covariance(orbit)
        Ls, Lsinv = NEOs.lovscalings(orbit, params; lovscaling = :sigmas)
        @test Ls ≈ Diagonal(sigmas(orbit)) && Ls * Lsinv ≈ I(6)
        lovs = lineofvariations(IM, params; σmax, lovorder, lovtol, lovscaling = :sigmas)
        @test lovs.domain == lov.domain
        @test all(σ -> maximum(abs, Linv * (lovs(σ) - lov(σ))) < 1E-3,
                  (-σmax, -1.0, 0.0, 1.0, σmax))

        @test lov.domain == (-σmax, σmax)
        @test lbound(lov) == -σmax
        @test ubound(lov) == σmax
        @test width(lov) == 2σmax
        @test all(Base.Fix2(in, lov), [-σmax, 0.0, σmax])

        # Virtual asteroids
        N = 11
        R_TP, R_P, IP, Δσmax = 0.2, radius(target), 1E-5, 0.1
        VAs1 = virtualasteroids(lov, :uniform; N)
        VAs2 = virtualasteroids(lov, :normal; N)
        VAs3 = virtualasteroids(lov, :DelVigna19; R_TP, R_P, IP, Δσmax)

        @test sigma(VAs1[(N ÷ 2) + 1]) == 0.0
        @test lbound(VAs1[1]) == -σmax
        @test ubound(VAs1[end]) == σmax
        @test all(ubound(VAs1[i]) == lbound(VAs1[i+1]) for i in 1:N-1)
        d1 = Uniform(-σmax, σmax)
        ps = @. cdf(d1, lbound(VAs1)) - cdf(d1, ubound(VAs1))
        @test all(Base.Fix1(isapprox, ps[1]), ps)

        @test sigma(VAs2[(N ÷ 2) + 1]) == 0.0
        @test lbound(VAs2[1]) == -σmax
        @test ubound(VAs2[end]) == σmax
        @test all(ubound(VAs2[i]) == lbound(VAs2[i+1]) for i in 1:N-1)
        d2 = Normal(0.0, 1.0)
        ps = @. cdf(d2, lbound(VAs2)) - cdf(d2, ubound(VAs2))
        @test all(Base.Fix1(isapprox, ps[1]), ps)

        @test lbound(VAs3[1]) == -σmax
        @test ubound(VAs3[end]) == σmax
        @test all(ubound(VAs3[i]) == lbound(VAs3[i+1]) for i in 1:length(VAs3)-1)
        @test maximum(width, VAs3) < Δσmax

        N = 1
        vaorder = 4
        VAs = virtualasteroids(lov, :uniform, vaorder; N)
        VA = VAs[1]
        @test epoch(VA) == epoch(lov)
        @test nominaltime(VA) == nominaltime(lov)
        @test sigma(VA) == sigma(lov)
        @test initialcondition(VA) == lov(0.0, (-σmax, σmax))
        @test TaylorSeries.order(VA) == vaorder
        @test isa(string(VA), String)

        # Close approaches
        nyears = 0.4 / yr
        ctol = 1.0
        CAs = closeapproaches(IM, VA, nyears, params; ctol)
        # Serial and multi-threaded close approaches must agree exactly
        @test params.threads
        Threads.threadpoolsize() == 1 && @warn "Running with a single thread; " *
            "both close approaches computations use serial code"
        @test closeapproaches(IM, VA, nyears, Parameters(params; threads = false); ctol) == CAs
        buffer = NEOs.CloseApproachesBuffer(IM, initialcondition(VA), nyears, params)
        @test NEOs.timespan(buffer) == (epoch(IM.orbit), epoch(IM.orbit) + nyears * yr)
        @test closeapproaches(IM, VA, nyears, params; ctol, buffer) == CAs
        @test_throws ArgumentError closeapproaches(IM, VA, 2nyears, params; ctol, buffer)
        # Nested Taylor1 propagations are not supported
        VAN = VirtualAsteroid(epoch(VA), sigma(VA), VA.domain, t1.(initialcondition(VA)))
        @test_throws AssertionError closeapproaches(IM, VAN, nyears, params; ctol)
        @test length(CAs) == 1
        CA = CAs[1]

        @test nominaltime(CA) == constant_term(CA.t) == timeofca(CA, 0.0)
        @test sigma(CA) == sigma(VA)
        @test semimajoraxis(CA) < 0
        @test TaylorSeries.order(CA) == TaylorSeries.order(VA) == vaorder
        @test nominalstate(CA) == constant_term.([CA.x, CA.y, CA.z]) == targetplane(CA, 0.0)
        @test difft(CA, CA) == 0.0
        @test domain_radius(CA) == σmax

        @test 0.0 in CA
        @test lbound(CA) == lbound(VA)
        @test ubound(CA) == ubound(VA)
        @test isinf(convergence_radius(0.0, ctol))
        @test convergence_radius(CA, ctol) > 1
        a, b = convergence_domain(CA, ctol)
        @test a < -σmax && σmax < b
        @test isconvergent(CA, ctol)
        @test targetplane(CA) == BPlane{NEOs.Taylor1S{vaorder + 1, Float64}}
        @test isa(string(CA), String)

        # Returns
        RTs = showersnreturns(CAs; ctol)
        @test length(RTs) == 1
        RT = RTs[1]

        @test isa(string(RT), String)
        @test RT[1] == CA
        @test closeapproaches(RT) == RT[1:end] == [CA]
        @test firstindex(RT) == lastindex(RT) == 1
        @test !issamereturn(CA, CA, 45.0)
        @test showersnreturns(CAs) == showersnreturns([CAs])

        @test round(date(CA), Minute) == round(date(RT), Minute) == DateTime(2018, 06, 02, 16, 48)
        @test sigma(RT) == sigma(CA)
        @test lbound(RT) == lbound(CA)
        @test ubound(RT) == ubound(CA)

        @test 0.0 in RT
        @test TaylorSeries.order(RT) == TaylorSeries.order(CA)
        @test timeofca(RT, 0.0) ≈ nominaltime(CA)
        @test targetplane(RT, 0.0) ≈ nominalstate(CA)
        @test only(segments(RT)).domain == convergence_domain(CA, ctol)
        @test isconvergent(RT)

        @test edgedistance(CA, 0.0) ≈ edgedistance(RT, 0.0) < 0
        @test radialvelocity(CA, 0.0) ≈ radialvelocity(RT, 0.0)
        @test concavity(CA, 0.0) ≈ concavity(RT, 0.0) > 0

        # Virtual impactors
        VIs = virtualimpactors(IM, lov, RTs, params)
        @test length(VIs) == 1
        @test virtualimpactors(IM, lov, RTs, params; keepall = true) == VIs
        VI1 = VIs[1]

        σ = sigma(VI1)
        domain = (σ, σ)
        subVI2 = VirtualImpactor(RT, σ, 0.0, domain)
        VI2 = verifyvirtualimpactor(IM, lov, subVI2, params)

        @test round(date(VI1), Minute) == round(date(VI2), Minute) == DateTime(2018, 06, 02, 16, 48)
        @test sigma(VI1) == sigma(VI2) == 0.0
        @test impact_probability(VI1) ≈ impact_probability(VI2) atol = 0.01
        @test width(VI1) == 2σmax
        @test width(VI2) == 0.0
        @test isverified(VI1) && isverified(VI2)
        @test !isspurious(VI1) && !isspurious(VI2)
        @test !isoutlov(VI1) && isoutlov(VI2)
        # The LOV orbit at σ = 0 impacts, so it is the impacting orbit of both
        @test initialcondition(VI1) == initialcondition(VI2) == lov(0.0)
        # Below `ipmin`, the virtual impactor is negligible
        @test isnegligible(verifyvirtualimpactor(IM, lov, subVI2, params; ipmin = 2.0))
        # The residuals of a buffer emptied by a failed propagation are restored
        buffer = NEOs.VirtualImpactorsBuffer(IM, params)
        empty!(buffer.res)
        @test verifyvirtualimpactor(IM, lov, subVI2, params; buffer) == VI2
        @test length(buffer.res) == noptical(IM) + 1
        # The time span of the buffer lies within the ephemeris, whatever the epoch
        @test last(NEOs.timespan(buffer.CAs)) ≤ NEOs.MAXDAYSTDB
        @test all(t0 -> t0 + NEOs._nyears(t0, NEOs.MAXDAYSTDB) * yr ≤ NEOs.MAXDAYSTDB,
                  Base.range(0.0, 10_000.0, length = 1_000))
        # The correction factor of an off-LOV virtual impactor is one in the linear case
        @test NEOs.koff(25.0, 3.0, 4.0) == 1
        @test NEOs.koff(30.0, 3.0, 4.0) < 1 < NEOs.koff(20.0, 3.0, 4.0)

        # Refinement: the close approach covers the whole LOV, so there are no
        # candidate holes within the domain of the LOV and no probes
        RTr = only(refinereturns(IM, lov, RTs, params))
        @test closeapproaches(RTr) == closeapproaches(RT)
        @test segments(RTr) == segments(RT)
        @test all(H -> H.status == :negligible && iszero(H.nprobes), holes(RTr))
        # With a tiny convergence tolerance, the candidate holes are probed
        RTs2 = showersnreturns(CAs; ctol = 1E-12)
        RT2 = only(RTs2)
        @test any(H -> iscandidate(H, 1E-6, 100.0), holes(RT2))
        RTr2 = only(refinereturns(IM, lov, RTs2, params; maxprobes = 2,
                                  maxprobes_total = 3))
        @test RTr2.ctol == RT2.ctol && RTr2.ltol == RT2.ltol
        @test issorted(closeapproaches(RTr2), by = sigma)
        @test length(closeapproaches(RTr2)) ≤ 4
        @test any(H -> H.nprobes > 0, holes(RTr2))
        @test all(H -> H.status in (:negligible, :linked, :broken, :unresolved),
                  holes(RTr2))
        # Without probes, the candidate holes are unresolved
        RTr3 = only(refinereturns(IM, lov, RTs2, params; maxprobes_total = 0))
        @test closeapproaches(RTr3) == closeapproaches(RT2)
        @test any(H -> H.status == :unresolved, holes(RTr3))
        @test all(H -> iszero(H.nprobes), holes(RTr3))
        # The time windows are capped at the final time of a given buffer
        CAbuffer = NEOs.CloseApproachesBuffer(IM, initialcondition(VA), nyears, params)
        tf = last(NEOs.timespan(CAbuffer))
        RTr4 = only(refinereturns(IM, lov, RTs2, params; maxprobes = 2,
                                  maxprobes_total = 3, buffer = CAbuffer))
        @test all(c -> nominaltime(c) ≤ tf, closeapproaches(RTr4))
        @test_throws ArgumentError refinereturns(IM, lov, RTs2, params;
                                                 tmax = tf + 1, buffer = CAbuffer)
        # Holes beyond the search horizon are unresolved and not probed
        tmax = minimum(nominaltime, closeapproaches(RT2)) - 1
        RTr5 = only(refinereturns(IM, lov, RTs2, params; tmax))
        @test closeapproaches(RTr5) == closeapproaches(RT2)
        @test any(H -> H.status == :unresolved, holes(RTr5))
        @test all(H -> H.status in (:negligible, :unresolved) && iszero(H.nprobes),
                  holes(RTr5))

        @test semiwidth(VI1) == semiwidth(VI2) > 0
        @test stretching(VI1) == stretching(VI2) > 0
        @test semimajoraxis(VI1) == semimajoraxis(VI2) < 0
        @test ishyperbolic(VI1) && ishyperbolic(VI2)

        @test vinf(IM, VI1) == vinf(IM, VI2) > 0
        @test impactenergy(IM, VI1, params) == impactenergy(IM, VI2, params) > 0
        @test palermoscale(IM, VI1, params) ≈ palermoscale(IM, VI2, params) atol=0.01
        @test torinoscale(IM, VI1, params) == torinoscale(IM, VI1, params) == 0

        VIs = [VI1, VI2]
        impactor_table(VIs)
        @test isa(summary(VIs), String)
        @test sprint(show, VI1) == sprint(show, VI2) ==
            "VI t: 2018-06-02 16:48 σ: +0.0000 ip: 1.00E+00 status: verified"
        @test sprint(show, MIME("text/plain"), VI1) ==
              sprint(show, MIME("text/plain"), VI2) == """
        VirtualImpactor{Float64}
            Status:              verified
            Date:                2018-06-02 16:48
            Sigma:               +0.0000
            Impact probability:  1.00E+00\
        """
    end

    @testset "Modified target plane" begin
        # Fetch optical astrometry
        optical = read_optical_mpc80(joinpath(TEST_DATA, "2024PT5.txt"))
        filter!(x -> Date(2024, 10) < date(x) < Date(2024, 11), optical)
        # Parameters
        params = Parameters(
            maxsteps = 100, order = 15, abstol = 1E-12, parse_eqs = true,
            coeffstol = Inf, bwdoffset = 0.007, fwdoffset = 0.007,
            gaussorder = 2, safegauss = false, gaussntrip = 1,
            mmovorder = 2, mmoviter = 500, mmovQtol = 1e-5,
            jtlsorder = 2, jtlsiter = 20, lsiter = 10,
            significance = 0.99, outrej = false
        )
        # Orbit determination problem
        od = ODProblem(newtonian!, optical[1:9])

        # Initial Orbit Determination
        orbit = initialorbitdetermination(od, params)

        # Values by October 8, 2026

        # Impact target
        target = ImpactTarget(:earth)
        # Impact monitoring problem
        IM = IMProblem(orbit, target)

        @test dynamicalmodel(IM) == newtonian!
        @test NEOs.dof(IM) == 6
        @test epoch(IM) == epoch(orbit)
        @test noptical(IM) == 9
        @test opticalindices(IM) == 1:9
        @test gm(IM) == gm(target)
        @test mass(IM, params) == mass(orbit, params)
        @test escapevelocity(IM) == escapevelocity(target)
        @test minmaxdates(IM) == (date(optical[1]), date(optical[9]))
        @test isa(string(IM), String) && isa(string(target), String)

        # Line of variations
        σmax, lovorder, lovtol = 5.0, 4, 1E-8
        lov = lineofvariations(IM, params; σmax, lovorder, lovtol)

        @test numtypes(lov) == (typeof(newtonian!), Float64)
        @test dynamicalmodel(lov) == newtonian!
        @test epoch(lov) == nominaltime(lov) == epoch(orbit)
        @test round(date(lov), Minute) == round(days2dtutc(epoch(orbit)), Minute)
        @test sigma(lov) == 0.0
        @test TaylorSeries.order(lov) == lovorder
        @test lov(0.0) == orbit()
        @test constant_term(lov(0.0, (-σmax, σmax))) == orbit()
        # The Taylor1S expansion of the LOV must reproduce the Taylor1 one exactly
        @test lov(0.0, (-σmax, σmax)) == t1s.(lov(σmax * Taylor1(lovorder)))
        @test lov(0.5, (0.0, 1.5), Val(3)) ==
            [t1s(Taylor1(x.coeffs[1:3], 2)) for x in lov(0.5 + Taylor1(lovorder))]
        @test isa(string(lov), String)

        @test lov.domain == (-σmax, σmax)
        @test lbound(lov) == -σmax
        @test ubound(lov) == σmax
        @test width(lov) == 2σmax
        @test all(Base.Fix2(in, lov), [-σmax, 0.0, σmax])

        # Virtual asteroids
        N = 11
        R_TP, R_P, IP, Δσmax = 0.2, radius(target), 1E-5, 0.1
        VAs1 = virtualasteroids(lov, :uniform; N)
        VAs2 = virtualasteroids(lov, :normal; N)
        VAs3 = virtualasteroids(lov, :DelVigna19; R_TP, R_P, IP, Δσmax)

        @test sigma(VAs1[(N ÷ 2) + 1]) == 0.0
        @test lbound(VAs1[1]) == -σmax
        @test ubound(VAs1[end]) == σmax
        @test all(ubound(VAs1[i]) == lbound(VAs1[i+1]) for i in 1:N-1)
        d1 = Uniform(-σmax, σmax)
        ps = @. cdf(d1, lbound(VAs1)) - cdf(d1, ubound(VAs1))
        @test all(Base.Fix1(isapprox, ps[1]), ps)

        @test sigma(VAs2[(N ÷ 2) + 1]) == 0.0
        @test lbound(VAs2[1]) == -σmax
        @test ubound(VAs2[end]) == σmax
        @test all(ubound(VAs2[i]) == lbound(VAs2[i+1]) for i in 1:N-1)
        d2 = Normal(0.0, 1.0)
        ps = @. cdf(d2, lbound(VAs2)) - cdf(d2, ubound(VAs2))
        @test all(Base.Fix1(isapprox, ps[1]), ps)

        @test lbound(VAs3[1]) == -σmax
        @test ubound(VAs3[end]) == σmax
        @test all(ubound(VAs3[i]) == lbound(VAs3[i+1]) for i in 1:length(VAs3)-1)
        @test maximum(width, VAs3) < Δσmax

        N = 1
        vaorder = 4
        VAs = virtualasteroids(lov, :uniform, vaorder; N)
        VA = VAs[1]
        @test epoch(VA) == epoch(lov)
        @test nominaltime(VA) == nominaltime(lov)
        @test sigma(VA) == sigma(lov)
        @test initialcondition(VA) == lov(0.0, (-σmax, σmax))
        @test TaylorSeries.order(VA) == vaorder
        @test isa(string(VA), String)

        # Close approaches
        nyears = 26 / yr
        ctol = 1.0
        CAs = closeapproaches(IM, VA, nyears, params; ctol)
        # Serial and multi-threaded close approaches must agree exactly
        @test params.threads
        Threads.threadpoolsize() == 1 && @warn "Running with a single thread; " *
            "both close approaches computations use serial code"
        @test closeapproaches(IM, VA, nyears, Parameters(params; threads = false); ctol) == CAs
        buffer = NEOs.CloseApproachesBuffer(IM, initialcondition(VA), nyears, params)
        @test NEOs.timespan(buffer) == (epoch(IM.orbit), epoch(IM.orbit) + nyears * yr)
        @test closeapproaches(IM, VA, nyears, params; ctol, buffer) == CAs
        @test_throws ArgumentError closeapproaches(IM, VA, 2nyears, params; ctol, buffer)
        @test length(CAs) == 1
        CA = CAs[1]

        @test nominaltime(CA) == constant_term(CA.t) == timeofca(CA, 0.0)
        @test sigma(CA) == sigma(VA)
        @test semimajoraxis(CA) > 0
        @test TaylorSeries.order(CA) == TaylorSeries.order(VA) == vaorder
        @test nominalstate(CA) == constant_term.([CA.x, CA.y, CA.z]) == targetplane(CA, 0.0)
        @test difft(CA, CA) == 0.0
        @test domain_radius(CA) == σmax

        @test 0.0 in CA
        @test lbound(CA) == lbound(VA)
        @test ubound(CA) == ubound(VA)
        @test isinf(convergence_radius(0.0, ctol))
        @test convergence_radius(CA, ctol) > 1
        a, b = convergence_domain(CA, ctol)
        @test a < -σmax && σmax < b
        @test isconvergent(CA, ctol)
        @test targetplane(CA) == MTP{NEOs.Taylor1S{vaorder + 1, Float64}}
        @test isa(string(CA), String)

        # Returns
        RTs = showersnreturns(CAs; ctol)
        @test length(RTs) == 1
        RT = RTs[1]

        @test isa(string(RT), String)
        @test RT[1] == CA
        @test closeapproaches(RT) == RT[1:end] == [CA]
        @test firstindex(RT) == lastindex(RT) == 1
        @test !issamereturn(CA, CA, 45.0)
        @test showersnreturns(CAs) == showersnreturns([CAs])

        @test round(date(CA), Minute) == round(date(RT), Minute) == DateTime(2024, 10, 28, 23, 41)
        @test sigma(RT) == sigma(CA)
        @test lbound(RT) == lbound(CA)
        @test ubound(RT) == ubound(CA)

        @test 0.0 in RT
        @test TaylorSeries.order(RT) == TaylorSeries.order(CA)
        @test timeofca(RT, 0.0) ≈ nominaltime(CA)
        @test targetplane(RT, 0.0) ≈ nominalstate(CA)
        @test only(segments(RT)).domain == convergence_domain(CA, ctol)
        @test isconvergent(RT)

        @test edgedistance(CA, 0.0) ≈ edgedistance(RT, 0.0) > 0
        @test radialvelocity(CA, 0.0) ≈ radialvelocity(RT, 0.0)
        @test concavity(CA, 0.0) ≈ concavity(RT, 0.0) > 0

        # Virtual impactors
        VIs = virtualimpactors(IM, lov, RTs, params)
        @test isempty(VIs)
        @test all(!isverified, virtualimpactors(IM, lov, RTs, params; keepall = true))

        σ = 0.0
        domain1, domain2 = (-σmax, σmax), (0.0, 0.0)
        subVI1 = VirtualImpactor(RT, σ, 0.0, domain1)
        subVI2 = VirtualImpactor(RT, σ, 0.0, domain2)
        VI1 = verifyvirtualimpactor(IM, lov, subVI1, params)
        VI2 = verifyvirtualimpactor(IM, lov, subVI2, params)

        @test round(date(VI1), Minute) == round(date(VI2), Minute) == DateTime(2024, 10, 28, 23, 41)
        @test sigma(VI1) == sigma(VI2) == 0.0
        @test impact_probability(VI1) == impact_probability(VI2) == 0.0
        @test width(VI1) == 2σmax
        @test width(VI2) == 0.0
        # The LOV orbit at σ = 0 does not impact and its 2D linearized impact
        # probability vanishes, so both virtual impactors are negligible
        @test isnegligible(VI1) && isnegligible(VI2)
        @test isempty(initialcondition(VI1)) && isempty(initialcondition(VI2))
        @test !isoutlov(VI1) && isoutlov(VI2)
        @test sigmaimp(VI1) == sigmaimp(VI2) > 0

        @test semiwidth(VI1) == semiwidth(VI2) > 0
        @test stretching(VI1) == stretching(VI2) > 0
        @test semimajoraxis(VI1) ≈ semimajoraxis(VI2) > 0
        @test !ishyperbolic(VI1) && !ishyperbolic(VI2)

        @test vinf(IM, VI1) == vinf(IM, VI2) == 0.0
        @test impactenergy(IM, VI1, params) == impactenergy(IM, VI2, params) > 0
        @test palermoscale(IM, VI1, params) == palermoscale(IM, VI2, params) == -Inf
        @test torinoscale(IM, VI1, params) == torinoscale(IM, VI1, params) == 0

        VIs = [VI1, VI2]
        impactor_table(VIs)
        @test isa(summary(VIs), String)
        @test sprint(show, VI1) == sprint(show, VI2) ==
            "VI t: 2024-10-28 23:41 σ: +0.0000 ip: 0.00E+00 status: negligible"
        @test sprint(show, MIME("text/plain"), VI1) ==
              sprint(show, MIME("text/plain"), VI2) == """
        VirtualImpactor{Float64}
            Status:              negligible
            Date:                2024-10-28 23:41
            Sigma:               +0.0000
            Impact probability:  0.00E+00\
        """
    end

end
