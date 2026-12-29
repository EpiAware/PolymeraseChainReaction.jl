@testitem "the reported concentration is a Gamma by default" begin
    using Distributions, QuadGK

    # The Gamma density written out, with shape 1 / cv^2.
    k = 1 / 0.3^2
    θ = 50.0 / k
    logγ = quadgk(x -> x^(k - 1) * exp(-x), 0, 40, Inf)[1] |> log
    density(x) = (k - 1) * log(x) - x / θ - logγ - k * log(θ)
    d = measured_concentration(50.0, 0.3)
    @test mean(d) ≈ 50
    @test std(d) ≈ 15
    for x in (5.0, 40.0, 50.0, 120.0)
        @test logpdf(d, x) ≈ density(x) rtol = 1.0e-6
    end

    # At the limit, the probability of anything below it.
    seen = measured_concentration(50.0, 0.3, 40.0)
    below = quadgk(x -> exp(density(x)), 0, 40)[1]
    @test logpdf(seen, 40.0) ≈ log(below) rtol = 1.0e-6
    @test logpdf(seen, 60.0) ≈ density(60.0) rtol = 1.0e-6
    @test logpdf(seen, 39.0) == -Inf
    @test logpdf(d, -1.0) == -Inf
end

@testitem "samples below the limit come back as the limit" begin
    using Distributions, StableRNGs

    seen = measured_concentration(50.0, 0.3, 40.0)
    xs = rand(StableRNG(1), seen, 100_000)
    @test minimum(xs) == 40
    @test isapprox(mean(==(40), xs), exp(logpdf(seen, 40.0)); atol = 0.005)
end

@testitem "concentrations can be truncated and rounded" begin
    using CensoredDistributions, Distributions

    d = measured_concentration(50.0, 0.3)
    cut = truncated(d; upper = 60.0)
    @test logpdf(cut, 50.0) ≈ logpdf(d, 50.0) - logcdf(d, 60.0)
    @test logpdf(cut, 61.0) == -Inf
    seen = measured_concentration(50.0, 0.3, 40.0)
    @test logpdf(truncated(seen; upper = 60.0), 50.0) ≈ logpdf(cut, 50.0)

    # Rounded down to whole tens, then reported with a limit.
    rounded = censored(interval_censored(d, 10.0); lower = 40.0)
    @test exp(logpdf(rounded, 50.0)) ≈ cdf(d, 60.0) - cdf(d, 50.0)
end

@testitem "measured_concentration is inferred and broadcasts" begin
    using Distributions

    f(x) = logpdf(measured_concentration(x, 0.3, 1.0), 2.0)
    g(x) = logpdf(measured_concentration(x, 0.3), 2.0)
    @test @inferred(f(3.0)) isa Float64
    @test @inferred(g(3.0)) isa Float64
    seen = measured_concentration.([2.0, 3.0], 0.3, 1.0)
    @test isconcretetype(eltype(seen))
    @test sum(logpdf.(seen, 2.0)) ≈ f(2.0) + f(3.0)
end

@testitem "measured_concentration says what is wrong" begin
    using Distributions: LogNormal

    @test_throws "0 or more" measured_concentration(-1.0, 0.3)
    @test_throws "0 or more" measured_concentration(NaN, 0.3)
    @test_throws "cv must be" measured_concentration(10.0, 0.0)
    order = "measured_concentration(concentration, cv, limit)"
    for family in ((), (LogNormal,)), x in ((10.0,), (10.0, 5.0))
        @test_throws order measured_concentration(family..., x...; cv = 0.3)
    end
    @test_throws order measured_concentration(
        10.0, detection(5.0); cv = 0.3
    )
    @test_throws order measured_concentration(
        LogNormal, 10.0, 0.3, detection(5.0); cv = 0.3
    )
    @test_throws order measured_concentration(10.0)
    @test_throws "measured_concentration(LogNormal, concentration, cv)" begin
        measured_concentration(10.0, 0.3, LogNormal)
    end
    for limit in (-1.0, NaN, Inf)
        @test_throws "leave it out" measured_concentration(
            10.0, 0.3, limit
        )
    end
end

@testitem "measured_concentration takes another family" begin
    using Distributions

    # The log scale parameters of a LogNormal with this mean and spread.
    s = sqrt(log(1 + 0.3^2))
    same = LogNormal(log(50.0) - s^2 / 2, s)
    d = measured_concentration(LogNormal, 50.0, 0.3)
    @test logpdf(d, 60.0) ≈ logpdf(same, 60.0)
    limited = measured_concentration(LogNormal, 50.0, 0.3, 40.0)
    @test logpdf(limited, 40.0) ≈ logcdf(same, 40.0)
    f(xs) = measured_concentration.(LogNormal, xs, 0.3, 1.0)
    @test isconcretetype(eltype(@inferred(f([2.0, 3.0]))))
end

@testitem "errors can differ between samples" begin
    using Distributions

    for limit in ((), (1.0,), (detection(5.0),))
        ds = measured_concentration.([20.0, 30.0], [0.1, 0.4], limit...)
        @test isconcretetype(eltype(ds))
        for (d, x, cv) in zip(ds, (20.0, 30.0), (0.1, 0.4))
            same = measured_concentration(x, cv, limit...)
            @test logpdf(d, 25.0) ≈ logpdf(same, 25.0)
        end
    end
end

@testitem "limits can differ between samples" begin
    using Distributions

    ds = measured_concentration.([20.0, 30.0], 0.3, [10.0, 25.0])
    @test minimum.(ds) == [10.0, 25.0]
    same = measured_concentration(30.0, 0.3)
    @test logpdf(ds[2], 25.0) ≈ logcdf(same, 25.0)
end

@testitem "a concentration of 0 is measured as 0" begin
    using Distributions

    for family in (Gamma, LogNormal)
        d = measured_concentration(family, 0.0, 0.3)
        @test pdf(d, 0.0) == 1
        @test logpdf(d, 1.0) == -Inf
        @test rand(d) == 0
        limited = measured_concentration(family, 0.0, 0.3, 5.0)
        @test logpdf(limited, 5.0) == 0
        @test logpdf(limited, 6.0) == -Inf
        missed = measured_concentration(family, 0.0, 0.3, detection(20.0))
        @test logpdf(missed, 0.0) == 0
        @test logpdf(missed, 1.0) == -Inf
        # The same as for a concentration that is nearly 0.
        near = measured_concentration(family, 1.0e-12, 0.3, detection(20.0))
        @test logpdf(near, 0.0) ≈ 0 atol = 1.0e-9
        @test typeof(near) == typeof(missed)
    end
end
