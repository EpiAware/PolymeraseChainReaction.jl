@testsnippet Unchecked begin
    using Distributions

    # Each constructor with its arguments in order, values in range, the bounds
    # of each argument and a measurement.
    limited(x, cv, limit) = measured_concentration(
        x, cv, limit; check_args = false
    )
    missed(x, cv, limit, p) = measured_concentration(
        LogNormal, x, cv, detection(limit; probability = p, check_args = false);
        check_args = false
    )
    curve(copies, intercept, sd, slope, cycles) = standard_curve(
        copies; intercept, sd, slope, cycles, check_args = false
    )
    count(x, volume) = digital_pcr(x, 20_000; volume, check_args = false)
    real = (-Inf, Inf)
    positive = (0.0, Inf)
    cases = (
        (
            (x, cv) -> measured_concentration(x, cv; check_args = false),
            (5.0, 0.3), (positive, positive), 4.0,
        ),
        (limited, (5.0, 0.3, 3.0), (positive, positive, positive), 4.0),
        (
            missed, (5.0, 0.3, 3.0, 0.9),
            (positive, positive, positive, (0.0, 1.0)), 4.0,
        ),
        (
            curve, (5.0, 38.0, 0.3, -3.3, 40.0),
            (positive, real, positive, (-Inf, 0.0), positive), 35.0,
        ),
        (count, (5.0, 0.001), (positive, positive), 90),
    )
end

@testitem "check_args = false changes nothing in range" begin
    using Distributions

    limit = detection(3.0)
    @test logpdf(measured_concentration(5.0, 0.3; check_args = false), 4.0) ==
        logpdf(measured_concentration(5.0, 0.3), 4.0)
    @test logpdf(
        measured_concentration(5.0, 0.3, limit; check_args = false), 4.0
    ) == logpdf(measured_concentration(5.0, 0.3, limit), 4.0)
    settings = (; intercept = 38.0, sd = 0.3)
    @test logpdf(standard_curve(5.0; settings..., check_args = false), 35.0) ==
        logpdf(standard_curve(5.0; settings...), 35.0)
    @test logpdf(
        digital_pcr(5.0, 20_000; volume = 0.001, check_args = false), 90
    ) == logpdf(digital_pcr(5.0, 20_000; volume = 0.001), 90)
end

@testitem "values out of range score -Inf" setup = [Unchecked] begin
    for (build, values, bounds, y) in cases
        good = build(values...)
        @test isfinite(logpdf(good, y))
        for (i, (low, high)) in enumerate(bounds)
            outside = filter(
                v -> !(low < v < high), (-Inf, Inf, NaN, low - 1.0e-9, high + 1)
            )
            for v in outside
                d = build(Base.setindex(values, v, i)...)
                @test typeof(d) == typeof(good)
                for score in (logpdf, logcdf, logccdf)
                    @test score(d, y) == -Inf
                end
                @test pdf(d, y) == 0
                y isa Integer || continue
                @test cdf(d, y) == ccdf(d, y) == 0
                @test logpdf(truncated(d; upper = y + 1), y) == -Inf
            end
        end
    end
    @test logpdf(
        digital_pcr(5.0, 0; volume = 0.001, check_args = false), 0
    ) == -Inf
    empty = PolymeraseChainReaction.unless_empty(
        censored(Normal(); upper = 1.0), -1; check_args = false
    )
    @test logpdf(empty, 1.0) == -Inf
end

@testitem "the type does not depend on the values" begin
    using Distributions

    f(x, cv) = logpdf(measured_concentration(x, cv; check_args = false), 1.0)
    g(x, limit) = logpdf(
        measured_concentration(x, 0.3, limit; check_args = false), 1.0
    )
    h(x) = logpdf(digital_pcr(x, 100; volume = 0.1, check_args = false), 1)
    k(x) = logpdf(
        standard_curve(x; intercept = 38.0, sd = 0.3, check_args = false), 36.0
    )
    @test @inferred(f(1.0, 0.3)) isa Float64
    @test @inferred(g(1.0, 2.0)) isa Float64
    @test @inferred(g(1.0, detection(2.0))) isa Float64
    @test @inferred(h(1.0)) isa Float64
    @test @inferred(k(1.0)) isa Float64
end

@testitem "an error says how to fit" begin
    using Distributions

    settings = (; intercept = 38.0, sd = 0.3)
    @test_throws "check_args = false" measured_concentration(-1.0, 0.3)
    @test_throws "check_args = false" measured_concentration(1.0, 0.3, -1.0)
    @test_throws "check_args = false" detection(0.0)
    @test_throws "check_args = false" standard_curve(-1.0; settings...)
    @test_throws "check_args = false" digital_pcr(-1.0, 100; volume = 0.1)
end

@testitem "an array without a dot is told about the dot" begin
    using PolymeraseChainReaction: digital_pcr_cv

    several = [10.0, 20.0]
    curve = (; intercept = 38.0, sd = 0.3)
    for check_args in (true, false)
        @test_throws "digital_pcr.(...)" digital_pcr(
            several, 100; volume = 0.1, check_args
        )
        @test_throws "digital_pcr.(...)" digital_pcr(
            10.0, [100, 200]; volume = 0.1, check_args
        )
        @test_throws "each keyword is one" digital_pcr.(
            several, 100; volume = [0.1, 0.2], check_args
        )
        @test_throws "standard_curve.(...)" standard_curve(
            several; curve..., check_args
        )
        for limit in ((), (5.0,), (detection(5.0),))
            @test_throws "measured_concentration.(...)" measured_concentration(
                several, 0.3, limit...; check_args
            )
        end
        @test_throws "measured_concentration.(...)" measured_concentration(
            10.0, 0.3, several; check_args
        )
        @test_throws "detection.(...)" detection(several; check_args)
        @test_throws "detection.(...)" detection(100, several; check_args)
    end
    @test_throws "digital_pcr_cv.(...)" digital_pcr_cv(
        several, 100; volume = 0.1
    )
end
