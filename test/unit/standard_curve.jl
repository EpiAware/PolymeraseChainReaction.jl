@testsnippet Curve begin
    using Distributions

    curve(copies) = standard_curve(copies; intercept = 38.0, sd = 0.3)
    mean_ct(copies) = 38.0 - log2(copies)
end

@testitem "standard_curve matches its formula" setup = [Curve] begin
    for copies in (1.0e-3, 0.5, 2.0, 8.0, 40.0, 300.0)
        d = curve(copies)
        none = exp(-big(copies))
        some = -expm1(-big(copies))
        z = (40 - mean_ct(copies)) / 0.3
        late = exp(big(logccdf(Normal(), z)))
        @test isapprox(
            logpdf(d, 40.0), Float64(log(none + some * late));
            rtol = 1.0e-9, atol = 1.0e-12
        )
        for ct in (25.0, 37.0)
            density = -((ct - mean_ct(copies)) / 0.3)^2 / 2 -
                log(0.3 * sqrt(2π))
            @test logpdf(d, ct) ≈ Float64(log(some)) + density rtol = 1.0e-9
        end
        @test logpdf(d, 40.5) == -Inf
    end
    # No copies never give a signal.
    @test logpdf(curve(0), 40.0) == 0
    @test logpdf(curve(0), 30.0) == -Inf
end

@testitem "standard_curve matches copies dropped into reactions" setup = [Curve] begin
    using StableRNGs

    # Count the copies in each reaction, and give those with none no signal.
    rng = StableRNG(1)
    n = 100_000
    for copies in (0.7, 2.0, 50.0)
        d = curve(copies)
        cts = map(1:n) do _
            ct = mean_ct(copies) + 0.3 * randn(rng)
            rand(rng, Poisson(copies)) == 0 ? 40.0 : min(ct, 40.0)
        end
        draws = rand(rng, d, n)
        for ct in (mean_ct(copies), mean_ct(copies) + 0.3, 39.99, 40.0)
            @test isapprox(cdf(d, ct), mean(<=(ct), cts); atol = 0.008)
            @test isapprox(cdf(d, ct), mean(<=(ct), draws); atol = 0.008)
        end
        for q in (0.1, 0.4, 0.95)
            x = quantile(d, q)
            @test cdf(d, x) >= q - 1.0e-9
            @test x == 40 || isapprox(cdf(d, x), q; atol = 1.0e-9)
        end
        @test ccdf(d, 38.5) + cdf(d, 38.5) ≈ 1
    end
    @test quantile(curve(2.0), 1.0) == 40
    @test quantile(curve(2.0), 0.0) == -Inf
end

@testitem "standard_curve is inferred and prints in one line" setup = [Curve] begin
    f(copies) = logpdf(curve(copies), 37.0)
    @test @inferred(f(2.0)) isa Float64
    ds = curve.([1.0, 10.0])
    @test isconcretetype(eltype(ds))
    @test rand(ds[1]) isa Float64
    @test repr(ds[1]) ==
        "unless_empty(censored(Normal(38.0, 0.3), nothing, 40.0), 1.0)"
    @test logpdf(truncated(ds[2]; lower = 30.0), 35.0) ≈ logpdf(ds[2], 35.0)
end

@testitem "standard_curve says what is wrong" begin
    build(copies; sd = 0.3, kwargs...) =
        standard_curve(copies; intercept = 38.0, sd, kwargs...)
    @test_throws "0 or more copies" build(-1.0)
    @test_throws "0 or more copies" build(NaN)
    @test_throws "sd = 0.3" build(1.0; sd = 0.0)
    @test_throws "slope = -3.32" build(1.0; slope = 3.32)
    @test_throws "cycles = 40" build(1.0; cycles = 0)
    @test_throws UndefKeywordError standard_curve(1.0; sd = 0.3)
end

@testitem "a measurement that can find nothing says it has no mean" begin
    using Distributions

    for d in (
            standard_curve(2.0; intercept = 38.0, sd = 0.3),
            measured_concentration(10.0, 0.3, detection(20.0)),
        )
        @test_throws "the mean of" mean(d)
        @test_throws "the variance of" var(d)
        @test_throws "quantile(d, 0.5)" std(d)
    end
end

@testitem "unless_empty needs one limit" begin
    using Distributions
    using PolymeraseChainReaction: unless_empty

    @test_throws "one end" unless_empty(
        censored(Normal(); lower = 0.0, upper = 1.0), 2.0
    )
    @test_throws "0 or more" unless_empty(censored(Normal(); upper = 1.0), -1)
end
