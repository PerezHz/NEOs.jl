module TestMetropolis

using Test, LinearAlgebra, Statistics, Random, Distributions
using NEOs: gaussianwalk, metropolishastings, mhsteps!, mhdiagnostics, SVector

@testset "Metropolis-Hastings transitions" begin
    # After two warm-up steps the next point is accepted, then every
    # proposal falls outside the support. Retain the full residence time.
    step(rng, z) = (; z = z + 1, kernel = :step, logforward = 0., logreverse = 0.)
    target(z) = z > 3 ? -Inf : (; logdensity = 0., state = z^2)
    chain = metropolishastings(Xoshiro(10), target, step, 0; draws = 4, warmup = 2)
    @test chain.status == :success
    @test chain.accepted == [true, false, false, false]
    @test all(x -> x.z == 3 && x.state == 9, chain.samples)
    @test chain.outside == 3
    @test isempty(chain.failures)
    stuck = metropolishastings(Xoshiro(10), target, step, 3; draws = 4)
    @test stuck.status == :stuck
    @test !any(stuck.accepted)
    @test_throws ArgumentError metropolishastings(Xoshiro(10), target, step, 4; draws = 2)
    @test_throws ArgumentError metropolishastings(Xoshiro(10), target, step, 0; draws = 0)
    @test_throws ArgumentError gaussianwalk(I; fraction = 0.1)

    one_way(rng, z) = (; step(rng, z)..., logreverse = -Inf)
    start_only(z) = iszero(z) ? 0. : error("Irreversible move evaluated")
    blocked = metropolishastings(Xoshiro(1), start_only, one_way, 0; draws = 3)
    @test blocked.status == :stuck
    @test blocked.outside == 0 && isempty(blocked.failures)
    @test all(x -> x.z == 0, blocked.samples)
    invalid(rng, z) = (; step(rng, z)..., logforward = NaN)
    failed = metropolishastings(Xoshiro(1), start_only, invalid, 0; draws = 3)
    @test failed.status == :failure_limit
    @test failed.failures == Dict(:proposal => 1)

    # A numerical failure in the first block still counts in the second.
    rng = Xoshiro(7)
    limit(z) = z < 2 ? 0.0 : :propagation
    part = metropolishastings(rng, limit, step, 0; draws = 2, maxfailures = 1)
    @test part.status == :success && part.failures[:propagation] == 1
    continued = mhsteps!(rng, limit, step, last(part.samples), part, 2, 0, 1)
    @test continued.status == :failure_limit
    @test continued == metropolishastings(Xoshiro(7), limit, step, 0; draws = 4, maxfailures = 1)

    for (error, reason) in ((:propagation, :propagation), (NaN, :nonfinite), (Inf, :nonfinite))
        score = z -> iszero(z) ? 0.0 : error
        @test_throws ArgumentError metropolishastings(Xoshiro(1), score, step, 1; draws = 2)
        bad = metropolishastings(Xoshiro(1), score, step, 0; draws = 4, maxfailures = 1)
        @test bad.status == :failure_limit
        @test bad.failures == Dict(reason => 2)
        @test bad.outside == 0
        @test length(bad.samples) == length(bad.accepted) == length(bad.kernels) == 2
        @test all(x -> x.z == 0, bad.samples)
        early = metropolishastings(Xoshiro(1), score, step, 0; draws = 4, warmup = 5)
        @test early.status == :failure_limit && isempty(early.samples)
    end

    # The proposal prefers 1 with probability 4/5. The target prefers
    # 0 with probability 3/4. Only one in twelve 0 -> 1 moves should pass.
    function asymmetric(rng, z)
        y = rand(rng) < 0.8
        return (; z = y, kernel = :coin, logforward = log(y ? 0.8 : 0.2),
                logreverse = log(z ? 0.8 : 0.2))
    end
    coin = metropolishastings(Xoshiro(22), z -> log(z ? 0.25 : 0.75), asymmetric, false;
                              draws = 20_000, warmup = 100)
    @test mean(x -> x.z, coin.samples) ≈ 0.25 atol = 0.035
end

@testset "Metropolis-Hastings distributions" begin
    # Independent streams and warm-up per chain, with a correlated walk.
    Σ = [1.0 0.8; 0.8 2.0]
    dist = MvNormal([1.0, -2.0], Σ)
    walk = gaussianwalk(cholesky(Σ).L)
    chains = map(1:4) do k
        metropolishastings(Xoshiro(k), x -> logpdf(dist, x), walk, SVector(k-2., 1.);
                           draws = 5000, warmup = 500)
    end
    @test all(c -> c.status == :success && length(c.samples) == 5000, chains)
    draws = [x.z for c in chains for x in c.samples]
    @test mean(draws) ≈ mean(dist) atol = 0.15
    @test cov(stack(draws); dims = 2) ≈ Σ atol = 0.25
    trace = [c.samples[j].z[i] for j in 1:5000, c in chains, i in 1:2]
    stats = mhdiagnostics(trace)
    @test stats.converged
    @test length(stats.rhat) == length(stats.mcse) == 2
    @test all(>(0), stats.mcse)
    trace[:, 1, 1] .+= 10
    @test !mhdiagnostics(trace).converged
    @test !mhdiagnostics(ones(1000, 4, 1)).converged
    @test_throws ArgumentError mhdiagnostics(ones(100, 1, 1))

    # Unit exponential density in log coordinates, including the Jacobian.
    logtarget(z) = (; logdensity = z[1] - exp(z[1]), state = exp(z[1]))
    positive = metropolishastings(Xoshiro(60), logtarget, gaussianwalk(1.5I), [0.];
                                  draws = 12_000, warmup = 500)
    @test mean(x -> x.state, positive.samples) ≈ 1 atol = 0.09

    # Local moves alone rarely change modes. The independence kernel
    # proposes the two modes equally, but the target masses are 1:3.
    modes = [MvNormal([x], ones(1, 1)) for x in (-7., 7.)]
    mixture = MixtureModel(modes, [0.25, 0.75])
    propose = gaussianwalk(I; independent = MixtureModel(modes), fraction = 0.25)
    args = (x -> logpdf(mixture, x), propose, [-7.])
    a = metropolishastings(Xoshiro(72), args...; draws = 16_000, warmup = 200)
    rng = Xoshiro(72)
    part = metropolishastings(rng, args...; draws = 8000, warmup = 200)
    b = mhsteps!(rng, args[1], propose, last(part.samples), part, 8000, 0, 0)
    @test a == b
    @test mean(x -> x.z[1] < 0, a.samples) ≈ 0.25 atol = 0.045
    @test Set(a.kernels[a.accepted]) == Set((:walk, :independent))
end

end
