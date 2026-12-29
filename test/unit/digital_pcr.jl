@testsnippet HighPrecision begin
    # The binomial in the copies per partition, in big floats, from sums of
    # logs.
    const N = 20_000
    const LOG_FACTORIAL = accumulate(+, [big(0.0); log.(big.(1:N))])
    function log_mass(copies, k)
        choose = LOG_FACTORIAL[N + 1] - LOG_FACTORIAL[k + 1] -
            LOG_FACTORIAL[N - k + 1]
        some = k == 0 ? big(0.0) : k * log(-expm1(-big(copies)))
        return choose + some - (N - k) * big(copies)
    end
    log_sum(copies, ks) = log(sum(exp(log_mass(copies, k)) for k in ks))
    close(x, y) = isapprox(x, Float64(y); rtol = 1.0e-9, atol = 1.0e-9)
end

@testitem "the density is right from almost none to almost all" setup = [HighPrecision] begin
    using Distributions

    for copies in (1.0e-17, 1.0e-12, 1.0e-4, 0.08, 1.0, 38.0, 100.0, 800.0)
        d = digital_pcr(copies, N; volume = 1.0)
        for k in (0, 1, 1_620, 19_990, 19_999, N)
            @test close(logpdf(d, k), log_mass(copies, k))
        end
    end
end

@testitem "limits and cut-offs are right at both ends" setup = [HighPrecision] begin
    using Distributions

    cases = (
        (1.0e-12, 3), (1.0e-4, 3), (0.08, 1_500), (0.6, 9_000), (0.8, 11_000),
        (9.0, 19_995), (38.0, 19_999), (101.0, 19_998), (729.0, 19_990),
    )
    for (copies, k) in cases
        d = digital_pcr(copies, N; volume = 1.0)
        low, high = log_sum(copies, 0:k), log_sum(copies, k:N)
        @test close(logcdf(d, k), low)
        @test close(cdf(d, k + 0.5), exp(low))
        @test close(logpdf(censored(d; lower = k), k), low)
        @test close(logpdf(censored(d; upper = k), k), high)
        cut = truncated(d; lower = k)
        @test close(logpdf(cut, k + 1), log_mass(copies, k + 1) - high)
    end
end

@testitem "a cut-off has a gradient when copies are many" begin
    using Distributions, ForwardDiff

    # Distributions finds the chance of less than the cut-off through an
    # internal function, for which the package has a method of its own. This
    # fails if that function goes. Above 99 copies the truncated density of
    # one more than the cut-off falls with the copies at a slope of -1.
    f(c) = logpdf(
        truncated(digital_pcr(c, 20_000; volume = 1.0); lower = 19_998), 19_999
    )
    @test ForwardDiff.derivative(f, 101.0) ≈ -1 rtol = 1.0e-4
end

@testitem "digital_pcr prints as the call that builds it" begin
    d = digital_pcr(100, 20_000; volume = 0.00085)
    @test repr(d) == "digital_pcr(100, 20000; volume = 0.00085)"
    @test eval(Meta.parse(repr(d))) == d
end

@testitem "digital_pcr matches copies dropped into partitions" begin
    using Distributions, StableRNGs

    rng = StableRNG(1)
    partitions, volume, concentration = 500, 0.002, 400.0
    d = digital_pcr(concentration, partitions; volume)
    counts = map(1:20_000) do _
        copies = rand(rng, Poisson(concentration * volume * partitions))
        length(unique(rand(rng, 1:partitions, copies)))
    end
    @test isapprox(mean(counts), mean(d); atol = 0.4)
    @test isapprox(std(counts), std(d); rtol = 0.03)
    xs = rand(rng, d, 20_000)
    @test isapprox(mean(xs), mean(d); atol = 0.4)
    k = round(Int, mean(d))
    @test isapprox(mean(<=(k), counts), cdf(d, k); atol = 0.02)
end

@testitem "digital_pcr is an ordinary count distribution" begin
    using Distributions

    d = digital_pcr(100, 20_000; volume = 0.00085)
    same = Binomial(20_000, 1 - exp(-100 * 0.00085))
    @test d isa DiscreteUnivariateDistribution
    @test rand(d) isa Int
    @test (minimum(d), maximum(d)) == (0, 20_000)
    @test quantile(d, 0.05) == quantile(same, 0.05)
    @test cdf(d, 1_620) ≈ cdf(same, 1_620)
    @test logpdf(d, -1) == -Inf
    @test logpdf(d, 20_001) == -Inf
    @test logpdf(d, 1.5) == -Inf
    @test pdf(d, 1_620) ≈ pdf(same, 1_620)
    for f in (mean, var, mode, skewness, kurtosis, entropy)
        @test f(d) ≈ f(same)
    end
    cut = truncated(d; upper = 1_650)
    @test logpdf(cut, 1_620) ≈ logpdf(truncated(same; upper = 1_650), 1_620)
    low = censored(d; lower = 1_600)
    @test logpdf(low, 1_600) ≈ logcdf(same, 1_600)
end

@testitem "no copies give no positives" begin
    using Distributions

    d = digital_pcr(0, 20_000; volume = 0.00085)
    @test logpdf(d, 0) == 0
    @test logpdf(d, 1) == -Inf
end

@testitem "digital_pcr is inferred and broadcasts" begin
    using Distributions

    f(c) = logpdf(digital_pcr(c, 20_000; volume = 0.001), 150)
    @test @inferred(f(5.0)) isa Float64
    ds = digital_pcr.([5.0, 9.0], 20_000; volume = 0.001)
    @test isconcretetype(eltype(ds))
    @test sum(logpdf.(ds, [150, 150])) ≈ f(5.0) + f(9.0)
    varied = digital_pcr.([5.0, 9.0], [20_000, 18_000]; volume = 0.001)
    @test maximum.(varied) == [20_000, 18_000]
end

@testitem "digital_pcr says what is wrong" begin
    build(c; partitions = 100, volume = 0.001) =
        digital_pcr(c, partitions; volume)
    @test_throws "0 or more copies" build(-1.0)
    @test_throws "0 or more copies" build(NaN)
    @test_throws "partitions must be" build(1.0; partitions = 0)
    @test_throws "microlitres" build(1.0; volume = 0.0)
    @test_throws UndefKeywordError digital_pcr(1.0, 100)
    @test_throws "whole number" build(1.0; partitions = 100.5)
end

@testitem "partitions can be any type of whole number" begin
    using Distributions

    d = digital_pcr(5.0, 20_000; volume = 0.001)
    for partitions in (20_000.0, Int32(20_000)), check_args in (true, false)
        @test digital_pcr(5.0, partitions; volume = 0.001, check_args) === d
    end
end
