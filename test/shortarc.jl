module TestShortArc

using Test, NEOs, LinearAlgebra, Dates

# Outside packages can supply their own sampling methods.
struct FixedSample <: AbstractShortArcMethod end

function NEOs.shortarcod(od, params, ::FixedSample; weights = nothing)
    states = [ShortArcOrbit(i, ones(6), 0.0, -2.0) for i in (8, 3)]
    measure = isnothing(weights) ? :confidence_set : :importance
    return ShortArcSolution(od.dynamics, dtutc2jdtdb(date(first(od.optical))), states,
                            (; status = :success, measure); weights)
end

const obs = read_optical_mpc80(joinpath(@__DIR__, "data", "2024BX1.txt"))[1:4]
const params = Parameters()
const od = ODProblem(newtonian!, obs; debias = ZeroDebiasing)

@testset "Short-arc solutions" begin
    sol = shortarcod(od, params, FixedSample())
    @test isnothing(sampleweights(sol))
    @test isnothing(nominalorbit(sol))
    @test diagnostics(sol).status == :success
    @test [x.id for x in orbits(sol)] == [8, 3]
    for w in ([2.0, 1.0], [1e308, 5e307])
        s = shortarcod(od, params, FixedSample(); weights = w)
        @test sampleweights(s) ≈ [2/3, 1/3]
    end
    for w in ([0, 0], [-1, 1], [NaN, 1])
        @test_throws ArgumentError shortarcod(od, params, FixedSample(); weights = w)
    end
    samples = ShortArcOrbit{Float64}[]
    @test_throws ArgumentError ShortArcSolution(newtonian!, epoch(sol), samples, diagnostics(sol))
    failure = ShortArcSolution(newtonian!, epoch(sol), samples,
                               (status = :no_solution, measure = :importance))
    @test isempty(orbits(failure))
    @test isnothing(sampleweights(failure))
end

@testset "Short-arc geometry and observation model" begin
    ctx = NEOs.ShortArcContext(od, params)
    @test ctx.anchor == first(od.tracklets)
    @test_throws ArgumentError NEOs.ShortArcContext(od, params; anchor = 2)
    @test ctx.idxs == 1:4
    @test ctx.jd ≈ (dtutc2jdtdb(date(first(obs))) + dtutc2jdtdb(date(last(obs)))) / 2
    A = NEOs.AdmissibleRegion(ctx.anchor, params)
    z = [NEOs.attributable(A)[1:4]; 0.01; -0.002]
    prior = NEOs.FlatRangePrior((0.0, 0.02), (-0.01, 0.01))
    @test NEOs.logprior(prior, z[5:6], ctx) == 0
    @test NEOs.logprior(prior, z, ctx) == -Inf
    @test_throws ArgumentError NEOs.FlatRangePrior((0.1, 0.0), (-0.01, 0.01))
    cart = NEOs.BoundedCartesianPrior(rmin = 0.01, rmax = 10.0, vmax = 1.0)
    model = NEOs.OpticalGaussian()
    @test NEOs.loglikelihood(model, fill(NaN, 6), ctx) == -Inf
    W = NEOs.SMatrix{2, 2}(4.0, 1.0, 1.0, 2.0)
    r = NEOs.OpticalResidual{Float64, Float64}(1., -2., W, 0., 0.)
    res = fill(r, 4)
    @test NEOs.loglikelihood(model, res, ctx) ≈ 4 * (-4 + log(7)/2 - log(2π))
    @test NEOs.loglikelihood(model, res[1:3], ctx) == -Inf
    res[2] = NEOs.setoutlier(r, true)
    @test NEOs.loglikelihood(model, res, ctx) == -Inf
    other = read_optical_mpc80(joinpath(@__DIR__, "data", "2024BX1.txt"))[15:17]
    two = ODProblem(newtonian!, vcat(obs, other); debias = ZeroDebiasing)
    NEOs.setoutlier!(two.weights, 2, true)
    both = NEOs.ShortArcContext(two, params)
    @test both.idxs == [1, 3, 4, 5, 6, 7]
    @test both.anchor.indices == [1, 3, 4]
    @test NEOs.ShortArcContext(two, params; anchor = 2).anchor.indices == [5, 6, 7]
    @test isfinite(NEOs.loglikelihood(model, NEOs.to_state(A, z, both), both))
    @test NEOs.outliers(two) == [false, true, false, false, false, false, false]
    for f in (newtonian!, sunearthmoon!)
        c = NEOs.ShortArcContext(ODProblem(f, obs; debias = ZeroDebiasing), params)
        x = NEOs.to_state(A, z, c)
        @test NEOs.insupport(cart, x, c)
        @test isfinite(NEOs.loglikelihood(model, x, c))
        wrapped = copy(z)
        wrapped[1] += 2π
        @test NEOs.to_state(A, wrapped, c) ≈ x
        wrapped[2] = π/2
        @test isnothing(NEOs.to_state(A, wrapped, c))
        # Change the initial range, and hence also the epoch of emission.
        dz = Diagonal([1e-5, 1e-5, 1e-5, 1e-5, 1e-5, 1e-5])
        J = hcat([(NEOs.to_state(A, z + d, c) - NEOs.to_state(A, z - d, c)) / 2e-5
                  for d in eachcol(dz)]...)
        @test NEOs.logabsdetjac(A, z, c) ≈ first(logabsdet(J)) atol = 1e-6
    end
end

end
