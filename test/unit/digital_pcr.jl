@testitem "digital_pcr matches the formula in high precision" begin
    using Distributions, SpecialFunctions

    # The binomial log density in the copies per partition, in big floats.
    n = 20_000
    function truth(copies, k)
        c = big(copies)
        choose = loggamma(big(n + 1)) - loggamma(big(k + 1)) -
            loggamma(big(n - k + 1))
        some = k == 0 ? big(0.0) : k * log(-expm1(-c))
        return Float64(choose + some - (n - k) * c)
    end
    for copies in (1.0e-6, 1.0e-4, 0.08, 1.0, 25.0, 38.0, 100.0, 700.0)
        d = digital_pcr(copies; partitions = n, volume = 1.0)
        for k in (0, 1, 1_620, 19_999, n)
            @test isapprox(
                logpdf(d, k), truth(copies, k); rtol = 1.0e-9, atol = 1.0e-9
            )
        end
    end
end

@testitem "digital_pcr matches copies dropped into partitions" begin
    using Distributions, StableRNGs

    rng = StableRNG(1)
    partitions, volume, concentration = 500, 0.002, 400.0
    d = digital_pcr(concentration; partitions, volume)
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

    d = digital_pcr(100; partitions = 20_000, volume = 0.00085)
    same = Binomial(20_000, 1 - exp(-100 * 0.00085))
    @test d isa DiscreteUnivariateDistribution
    @test rand(d) isa Int
    @test (minimum(d), maximum(d)) == (0, 20_000)
    @test quantile(d, 0.05) == quantile(same, 0.05)
    @test cdf(d, 1_620) ≈ cdf(same, 1_620)
    @test logpdf(d, -1) == -Inf
    @test logpdf(d, 20_001) == -Inf
    cut = truncated(d; upper = 1_650)
    @test logpdf(cut, 1_620) ≈ logpdf(truncated(same; upper = 1_650), 1_620)
    low = censored(d; lower = 1_600)
    @test logpdf(low, 1_600) ≈ logcdf(same, 1_600)
end

@testitem "no copies give no positives" begin
    using Distributions

    d = digital_pcr(0; partitions = 20_000, volume = 0.00085)
    @test logpdf(d, 0) == 0
    @test logpdf(d, 1) == -Inf
end

@testitem "digital_pcr is inferred and broadcasts" begin
    using Distributions

    f(c) = logpdf(digital_pcr(c; partitions = 20_000, volume = 0.001), 150)
    @test @inferred(f(5.0)) isa Float64
    ds = digital_pcr.([5.0, 9.0]; partitions = 20_000, volume = 0.001)
    @test isconcretetype(eltype(ds))
    @test sum(logpdf.(ds, [150, 150])) ≈ f(5.0) + f(9.0)
    volume = 0.001
    varied = [
        digital_pcr(c; partitions = n, volume)
            for (c, n) in zip([5.0, 9.0], [20_000, 18_000])
    ]
    @test maximum.(varied) == [20_000, 18_000]
end

@testitem "digital_pcr says what is wrong" begin
    build(c; partitions = 100, volume = 0.001) =
        digital_pcr(c; partitions, volume)
    @test_throws "0 or more copies" build(-1.0)
    @test_throws "0 or more copies" build(NaN)
    @test_throws "partitions = 20_000" build(1.0; partitions = 0)
    @test_throws "microlitres" build(1.0; volume = 0.0)
    @test_throws UndefKeywordError digital_pcr(1.0; partitions = 100)
end
