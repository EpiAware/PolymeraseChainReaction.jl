@testitem "the reported concentration is a Gamma by default" begin
    using Distributions, QuadGK

    # The Gamma density written out, with shape 1 / cv^2.
    k = 1 / 0.3^2
    θ = 50.0 / k
    logγ = quadgk(x -> x^(k - 1) * exp(-x), 0, 40, Inf)[1] |> log
    density(x) = (k - 1) * log(x) - x / θ - logγ - k * log(θ)
    d = measured_concentration(50.0; cv = 0.3)
    @test mean(d) ≈ 50
    @test std(d) ≈ 15
    for x in (5.0, 40.0, 50.0, 120.0)
        @test logpdf(d, x) ≈ density(x) rtol = 1.0e-6
    end

    # At the limit, the probability of anything below it.
    seen = measured_concentration(50.0, 40.0; cv = 0.3)
    below = quadgk(x -> exp(density(x)), 0, 40)[1]
    @test logpdf(seen, 40.0) ≈ log(below) rtol = 1.0e-6
    @test logpdf(seen, 60.0) ≈ density(60.0) rtol = 1.0e-6
    @test logpdf(seen, 39.0) == -Inf
    @test logpdf(d, -1.0) == -Inf
end

@testitem "samples below the limit come back as the limit" begin
    using Distributions, StableRNGs

    seen = measured_concentration(50.0, 40.0; cv = 0.3)
    xs = rand(StableRNG(1), seen, 100_000)
    @test minimum(xs) == 40
    @test isapprox(mean(==(40), xs), exp(logpdf(seen, 40.0)); atol = 0.005)
end

@testitem "concentrations can be truncated and rounded" begin
    using CensoredDistributions, Distributions

    d = measured_concentration(50.0; cv = 0.3)
    cut = truncated(d; upper = 60.0)
    @test logpdf(cut, 50.0) ≈ logpdf(d, 50.0) - logcdf(d, 60.0)
    @test logpdf(cut, 61.0) == -Inf
    seen = measured_concentration(50.0, 40.0; cv = 0.3)
    @test logpdf(truncated(seen; upper = 60.0), 50.0) ≈ logpdf(cut, 50.0)

    # Rounded down to whole tens, then reported with a limit.
    rounded = censored(interval_censored(d, 10.0); lower = 40.0)
    @test exp(logpdf(rounded, 50.0)) ≈ cdf(d, 60.0) - cdf(d, 50.0)
end

@testitem "measured_concentration is inferred and broadcasts" begin
    using Distributions

    f(x) = logpdf(measured_concentration(x, 1.0; cv = 0.3), 2.0)
    g(x) = logpdf(measured_concentration(x; cv = 0.3), 2.0)
    @test @inferred(f(3.0)) isa Float64
    @test @inferred(g(3.0)) isa Float64
    seen = measured_concentration.([2.0, 3.0], 1.0; cv = 0.3)
    @test isconcretetype(eltype(seen))
    @test sum(logpdf.(seen, 2.0)) ≈ f(2.0) + f(3.0)
end

@testitem "measured_concentration says what is wrong" begin
    @test_throws "above 0" measured_concentration(0.0; cv = 0.3)
    @test_throws "above 0" measured_concentration(NaN; cv = 0.3)
    @test_throws "cv = 0.3" measured_concentration(10.0; cv = 0.0)
    @test_throws UndefKeywordError measured_concentration(10.0)
    for limit in (-1.0, NaN, Inf)
        @test_throws "leave it out" measured_concentration(
            10.0, limit; cv = 0.3
        )
    end
end

@testitem "measured_concentration takes another family" begin
    using Distributions

    # The log scale parameters of a LogNormal with this mean and spread.
    s = sqrt(log(1 + 0.3^2))
    same = LogNormal(log(50.0) - s^2 / 2, s)
    d = measured_concentration(LogNormal, 50.0; cv = 0.3)
    @test logpdf(d, 60.0) ≈ logpdf(same, 60.0)
    limited = measured_concentration(LogNormal, 50.0, 40.0; cv = 0.3)
    @test logpdf(limited, 40.0) ≈ logcdf(same, 40.0)
    f(xs) = measured_concentration.(LogNormal, xs, 1.0; cv = 0.3)
    @test isconcretetype(eltype(@inferred(f([2.0, 3.0]))))
end

@testitem "limits can differ between samples" begin
    using Distributions

    ds = measured_concentration.([20.0, 30.0], [10.0, 25.0]; cv = 0.3)
    @test minimum.(ds) == [10.0, 25.0]
    same = measured_concentration(30.0; cv = 0.3)
    @test logpdf(ds[2], 25.0) ≈ logcdf(same, 25.0)
end
