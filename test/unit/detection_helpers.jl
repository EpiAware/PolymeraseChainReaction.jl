@testitem "detection_probability matches 1 - P(non-detect)" begin
    using Distributions

    for copies in (0.0, 0.5, 2.0, 10.0, 100.0)
        d = standard_curve(copies; intercept = 38.0, sd = 0.3)
        @test detection_probability(d) ≈ 1 - pdf(d, 40.0) atol = 1.0e-12
    end

    for conc in (0.0, 1.0, 20.0, 500.0)
        det = measured_concentration(conc, 0.3, detection(20.0))
        @test detection_probability(det) ≈ 1 - pdf(det, 0.0) atol = 1.0e-12

        dpcr = digital_pcr(conc, 100; volume = 0.001)
        @test detection_probability(dpcr) ≈ 1 - pdf(dpcr, 0) atol = 1.0e-12
    end

    lim = measured_concentration(20.0, 0.3, 10.0)
    @test detection_probability(lim) ≈ 1 - pdf(lim, 10.0) atol = 1.0e-12

    up = censored(Normal(35.0, 1.0); upper = 40.0)
    @test detection_probability(up) ≈ cdf(Normal(35.0, 1.0), 40.0) atol =
        1.0e-12

    both = censored(Normal(0.0, 1.0); lower = -1.0, upper = 1.0)
    @test_throws "one end" detection_probability(both)
end

@testitem "when_detected strips the non-detect atom" begin
    using Distributions, StableRNGs

    rng = StableRNG(4)
    curve = standard_curve(2.0; intercept = 38.0, sd = 0.3)
    pos = when_detected(curve)
    @test maximum(pos) == 40.0
    @test cdf(pos, 39.999999) ≈ 1.0 atol = 1.0e-5
    draws = rand(rng, curve, 50_000)
    detected_draws = filter(<(40.0), draws)
    @test mean(detected_draws) ≈ mean(pos) atol = 0.02

    det = measured_concentration(25.0, 0.3, detection(20.0))
    pos_det = when_detected(det)
    @test minimum(pos_det) == 0.0
    @test isfinite(logpdf(pos_det, 25.0))

    dpcr = digital_pcr(10.0, 100; volume = 0.001)
    pos_dpcr = when_detected(dpcr)
    @test minimum(pos_dpcr) == 1
    @test pdf(pos_dpcr, 0) == 0.0

    lim = measured_concentration(20.0, 0.3, 10.0)
    pos_lim = when_detected(lim)
    @test minimum(pos_lim) == 10.0

    both = censored(Normal(0.0, 1.0); lower = -1.0, upper = 1.0)
    @test_throws "one end" when_detected(both)
end

@testitem "detection_probability propagates NaN for invalid inputs" begin
    bad_curve = standard_curve(
        -1.0; intercept = 38.0, sd = 0.3, check_args = false
    )
    @test isnan(detection_probability(bad_curve))

    bad_det = measured_concentration(
        -1.0, 0.3, detection(20.0); check_args = false
    )
    @test isnan(detection_probability(bad_det))

    bad_dpcr = digital_pcr(-1.0, 100; volume = 0.001, check_args = false)
    @test isnan(detection_probability(bad_dpcr))
end
