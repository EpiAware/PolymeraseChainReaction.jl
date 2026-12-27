@testitem "the chance of a missed sample falls with concentration" begin
    using Distributions

    limit = detection(50.0; probability = 0.9)
    missed(x) = pdf(measured_concentration(x, limit; cv = 0.3), 0)
    @test missed(50.0) ≈ 0.1
    @test missed(100.0) ≈ 0.01
    @test missed(25.0) ≈ sqrt(0.1)
end

@testitem "detected samples keep the mean" begin
    using Distributions, QuadGK, StableRNGs

    for x in (10.0, 50.0, 400.0)
        d = measured_concentration(x, detection(50.0); cv = 0.3)
        density(y) = pdf(d, y)
        ends = (1.0e-9, x, 10x, 60x + 400)
        @test quadgk(density, ends...)[1] + pdf(d, 0) ≈ 1 atol = 1.0e-6
        @test quadgk(y -> y * density(y), ends...)[1] ≈ x rtol = 1.0e-5
        draws = rand(StableRNG(1), d, 100_000)
        @test isapprox(mean(iszero, draws), pdf(d, 0); atol = 0.006)
        @test isapprox(mean(draws), x; rtol = 0.02)
        @test isapprox(quantile(d, 0.9), quantile(draws, 0.9); rtol = 0.02)
        @test cdf(d, 0) ≈ pdf(d, 0)
        @test quantile(d, pdf(d, 0) / 2) == 0
        @test logpdf(d, -1.0) == -Inf
    end
end

@testitem "one detection serves a series" begin
    using Distributions

    limit = detection(50.0)
    ds = measured_concentration.([20.0, 80.0], limit; cv = 0.3)
    @test isconcretetype(eltype(ds))
    @test logpdf(ds[1], 0) > logpdf(ds[2], 0)
    d = measured_concentration(LogNormal, 20.0, limit; cv = 0.3)
    @test logpdf(d, 0) ≈ logpdf(ds[1], 0)
    f(x, limit) = logpdf(measured_concentration(x, limit; cv = 0.3), 30.0)
    @test @inferred(f(20.0, limit)) isa Float64
end

@testitem "detection says what is wrong" begin
    @test_throws "limit above 0" detection(0.0)
    @test_throws "probability = 0.95" detection(50.0; probability = 1.0)
end

@testitem "digital_pcr_cv matches simulated counts" begin
    using Distributions, StableRNGs
    using PolymeraseChainReaction: digital_pcr_cv

    rng = StableRNG(1)
    partitions, volume = 20_000, 0.00085
    for x in (20.0, 200.0, 3_000.0)
        counts = rand(rng, digital_pcr(x, partitions; volume), 50_000)
        found = @. -log1p(-counts / partitions) / volume
        cv = digital_pcr_cv(x, partitions; volume)
        @test isapprox(std(found) / mean(found), cv; rtol = 0.02)
        @test digital_pcr_cv(x, partitions; volume, cv = 0.3) ≈ hypot(cv, 0.3)
    end
end
