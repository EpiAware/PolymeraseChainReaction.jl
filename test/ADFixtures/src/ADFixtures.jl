# PACKAGE-OWNED — scaffold writes this once and never overwrites it.
#
# AD-fixture registry implementing the EpiAwarePackageTools `ADRegistry`
# contract: scenarios (each with a ForwardDiff reference), a backend list,
# and broken/skip bookkeeping, consumed by the shared harness
# (`test/ad/setup.jl`). Each package log density gets one scenario here.
module ADFixtures

using ADTypes: AutoForwardDiff, AutoReverseDiff, AutoEnzyme, AutoMooncake,
    AutoMooncakeForward
using DifferentiationInterface: DifferentiationInterface, Constant
import DifferentiationInterfaceTest as DIT
import ForwardDiff, ReverseDiff, Enzyme, Mooncake
using CensoredDistributions: interval_censored
using Distributions: Gamma, LogNormal, censored, logpdf, truncated
using PolymeraseChainReaction: detection, detection_probability, digital_pcr,
    digital_pcr_cv, measured_concentration, standard_curve, when_detected

export scenarios, backends, broken_scenario_names,
    backend_broken_scenarios, backend_skip_scenarios, reference_skip_scenarios,
    replay_points

# ForwardDiff reference gradient for a scenario function.
function _reference(f, θ, contexts)
    return DifferentiationInterface.gradient(
        f, AutoForwardDiff(), θ, contexts...
    )
end

# A scenario with its reference, when one is asked for.
function _scenario(f, θ, contexts...; name, with_reference)
    res1 = with_reference ? _reference(f, θ, contexts) : nothing
    return DIT.Scenario{:gradient, :out}(f, θ, contexts...; name, res1)
end

const PARTITIONS = 20_000

# Every input is on the log scale, so that the zeroed inputs some backends
# prepare with are valid.

# The log density of counts from concentrations that grow steadily, with the
# log starting concentration, the growth and the log volume fitted at once.
function _every_parameter(θ, counts)
    concentrations = [exp(θ[1] + θ[2] * t) for t in eachindex(counts)]
    positives = digital_pcr.(concentrations, PARTITIONS; volume = exp(θ[3]))
    return sum(logpdf.(positives, counts))
end

# The same with the growth written as a parameter times a range. Enzyme alone
# gives 0 there with no error, and a rule in EpiAwareADTools puts it right.
function _dotted_growth(θ, counts)
    concentrations = exp(θ[1]) .* exp.(θ[2] .* (1:length(counts)))
    positives = digital_pcr.(concentrations, PARTITIONS; volume = exp(θ[3]))
    return sum(logpdf.(positives, counts))
end

# The log density of one count in the log copies per partition.
function _one_count(θ, count)
    positives = digital_pcr(exp(θ[1]), PARTITIONS; volume = 1.0)
    return logpdf(positives, count)
end

# The log density of one count in the copies per partition, which may be 0.
function _natural_scale(θ, count)
    return logpdf(digital_pcr(θ[1], PARTITIONS; volume = 1.0), count)
end

# The log density of a count at a limit, and of one above a cut-off.
function _limit_and_cut(θ, limit)
    positives = digital_pcr(exp(θ[1]), PARTITIONS; volume = 1.0)
    return logpdf(censored(positives; lower = limit), limit) +
        logpdf(truncated(positives; lower = limit), limit + 1)
end

# The log density of Ct values from a dilution series with known copies, with
# the curve and the copies in one unknown sample fitted at once. The third
# and last reactions gave no signal.
function _curve(θ, log_copies, cts)
    copies = [exp.(log_copies); exp(θ[4])]
    ds = standard_curve.(
        copies; intercept = θ[1], slope = -exp(θ[2]), sd = exp(θ[3])
    )
    return sum(logpdf.(ds, cts))
end

# The log density of no signal in the copies, which may be 0.
_no_signal(θ, ct) =
    logpdf(standard_curve(θ[1]; intercept = 38.0, sd = 0.3), ct)

# The log density of concentrations of which some were missed, with the
# starting concentration, the growth, the error before the machine and the
# limit fitted at once.
function _missed_samples(θ, samples)
    concentrations = [exp(θ[1] + θ[2] * t) for t in eachindex(samples)]
    limit = detection(exp(θ[4]))
    cvs = digital_pcr_cv.(
        concentrations, PARTITIONS; volume = 0.00085, cv = exp(θ[3])
    )
    ds = measured_concentration.(concentrations, cvs, limit)
    return sum(logpdf.(ds, samples))
end

# The same samples in one broadcast, with the family written out.
function _missed_broadcast(θ, samples)
    concentrations = [exp(θ[1] + θ[2] * t) for t in eachindex(samples)]
    ds = measured_concentration.(
        Gamma, concentrations, exp(θ[3]), detection(exp(θ[4]))
    )
    return sum(logpdf.(ds, samples))
end

# The log density of concentrations that grow steadily, each with its own
# limit, in the log starting concentration, the growth and the log error.
function _limited_samples(θ, log_samples, log_limits)
    concentrations = [exp(θ[1] + θ[2] * t) for t in eachindex(log_samples)]
    seen = measured_concentration.(
        concentrations, exp(θ[3]), exp.(log_limits)
    )
    return sum(logpdf.(seen, exp.(log_samples)))
end

# The same with log-normal error.
function _limited_lognormal(θ, log_samples, log_limits)
    concentrations = [exp(θ[1] + θ[2] * t) for t in eachindex(log_samples)]
    seen = measured_concentration.(
        LogNormal, concentrations, exp(θ[3]), exp.(log_limits)
    )
    return sum(logpdf.(seen, exp.(log_samples)))
end

# One sample from a distribution cut off above.
function _truncated_sample(θ, log_sample, log_upper)
    d = measured_concentration(exp(θ[1]), exp(θ[2]))
    return logpdf(truncated(d; upper = exp(log_upper)), exp(log_sample))
end

# One sample rounded to whole units, with a limit applied after rounding.
function _rounded_sample(θ, log_sample)
    d = measured_concentration(exp(θ[1]), exp(θ[2]))
    rounded = censored(interval_censored(d, 1.0); lower = 2.0)
    return logpdf(rounded, exp(log_sample))
end

# Concentrations from digital PCR, with the partitions and volume estimated.
function _estimated_partitions(θ, samples)
    concentrations = [exp(θ[1] + θ[2] * t) for t in eachindex(samples)]
    partitions, volume = exp(θ[4]), exp(θ[5])
    cvs = digital_pcr_cv.(concentrations, partitions; volume, cv = exp(θ[3]))
    ds = measured_concentration.(
        concentrations, cvs, detection(partitions, volume)
    )
    return sum(logpdf.(ds, samples))
end

# One measurement of each kind in a fit, where a sampler may try any value, on
# the natural scale so that values at and beyond the bounds can be given.
function _any_concentration(θ, y, limit)
    d = measured_concentration(θ[1], θ[2], limit; check_args = false)
    return logpdf(d, y)
end
function _any_detection(θ, y)
    limit = detection(θ[3]; check_args = false)
    return logpdf(
        measured_concentration(θ[1], θ[2], limit; check_args = false), y
    )
end
function _any_count(θ, count)
    d = digital_pcr(θ[1], PARTITIONS; volume = θ[2], check_args = false)
    cut = truncated(d; upper = PARTITIONS - 1)
    return logpdf(d, count) + logpdf(cut, count)
end
function _any_ct(θ, ct)
    d = standard_curve(
        θ[1]; intercept = θ[2], sd = θ[3], slope = θ[4], check_args = false
    )
    return logpdf(d, ct)
end
function _detection_prob_curve(θ, log_copies)
    d = standard_curve(
        exp(log_copies); intercept = θ[1], slope = -exp(θ[2]), sd = exp(θ[3])
    )
    return detection_probability(d)
end
function _when_detected_curve(θ, ct)
    d = standard_curve(
        exp(θ[4]); intercept = θ[1], slope = -exp(θ[2]), sd = exp(θ[3])
    )
    return logpdf(when_detected(d), ct)
end
function _detection_prob_dpcr(θ)
    d = digital_pcr(exp(θ[1]), PARTITIONS; volume = exp(θ[2]))
    return detection_probability(d)
end

@doc raw"""
    scenarios(; with_reference = false, category = :marginal)

The AD gradient scenarios. Each is a `DIT.Scenario{:gradient, :out}` whose
`res1` carries a ForwardDiff reference when `with_reference = true`. The
counts, samples and limits are `Constant` contexts.
"""
function scenarios(; with_reference::Bool = false, category::Symbol = :marginal)
    out = DIT.Scenario{:gradient, :out}[]
    category === :marginal || return out
    push!(
        out,
        _scenario(
            _every_parameter, [log(50.0), 0.3, log(0.00085)],
            Constant([1_100, 1_500, 2_000, 0]);
            name = "digital PCR, every parameter", with_reference
        ),
        _scenario(
            _dotted_growth, [log(50.0), 0.3, log(0.00085)],
            Constant([1_100, 1_500, 2_000, 0]);
            name = "growth times a range of days", with_reference
        )
    )
    # From nearly all partitions empty to nearly all positive, with none and
    # all of them positive.
    cases = (
        ("few copies", 1.0e-4, 1), ("none positive", 1.0e-4, 0),
        ("many copies", 38.0, 19_999), ("all positive", 9.0, PARTITIONS),
        ("some empty at high copies", 800.0, 19_990),
    )
    for (name, copies, count) in cases
        push!(
            out,
            _scenario(
                _one_count, [log(copies)], Constant(count);
                name, with_reference
            )
        )
    end
    push!(
        out,
        _scenario(
            _natural_scale, [0.0], Constant(0); name = "no copies",
            with_reference
        ),
        _scenario(
            _limit_and_cut, [log(2.0e-4)], Constant(3);
            name = "limit with few copies", with_reference
        ),
        _scenario(
            _limit_and_cut, [log(9.0)], Constant(19_995);
            name = "limit with many copies", with_reference
        )
    )
    push!(
        out,
        _scenario(
            _curve, [38.0, log(3.3), log(0.3), log(1.5)],
            Constant(log.([1.0e4, 100.0, 1.0, 5.0])),
            Constant([24.8, 31.2, 40.0, 35.9, 40.0]);
            name = "standard curve, every parameter", with_reference
        ),
        _scenario(
            _no_signal, [0.0], Constant(40.0); name = "no copies, no signal",
            with_reference
        ),
        _scenario(
            _missed_samples, [log(20.0), 0.4, log(0.3), log(50.0)],
            Constant([0.0, 48.0, 0.0, 110.0]);
            name = "missed samples, every parameter", with_reference
        ),
        _scenario(
            _missed_broadcast, [log(20.0), 0.4, log(0.3), log(50.0)],
            Constant([0.0, 48.0, 0.0, 110.0]);
            name = "missed samples in one broadcast", with_reference
        ),
        _scenario(
            _estimated_partitions,
            [log(0.1), 0.4, log(0.3), log(20_000.0), log(0.00085)],
            Constant([0.0, 0.2, 0.0, 0.5]);
            name = "estimated partitions, every parameter", with_reference
        )
    )
    # The first and third samples are at their limits.
    samples = Constant(log.([25.0, 31.0, 40.0, 60.0]))
    limits = Constant(log.([25.0, 25.0, 40.0, 40.0]))
    push!(
        out,
        _scenario(
            _limited_samples, [log(20.0), 0.2, log(0.4)], samples, limits;
            name = "concentration, every parameter", with_reference
        ),
        _scenario(
            _limited_lognormal, [log(20.0), 0.2, log(0.4)], samples, limits;
            name = "log-normal concentration", with_reference
        ),
        _scenario(
            _truncated_sample, [log(5.0), log(0.3)], Constant(log(6.0)),
            Constant(log(9.0)); name = "truncated concentration",
            with_reference
        ),
        _scenario(
            _rounded_sample, [log(5.0), log(0.3)], Constant(log(6.0));
            name = "rounded concentration with a limit", with_reference
        )
    )
    push!(
        out,
        _scenario(
            _any_concentration, [5.0, 0.3], Constant(4.0), Constant(3.0);
            name = "concentration in a fit", with_reference
        ),
        _scenario(
            _any_detection, [5.0, 0.3, 20.0], Constant(4.0);
            name = "detected sample in a fit", with_reference
        ),
        _scenario(
            _any_count, [5.0, 0.00085], Constant(80);
            name = "count in a fit", with_reference
        ),
        _scenario(
            _any_ct, [5.0, 38.0, 0.3, -3.3], Constant(35.0);
            name = "Ct in a fit", with_reference
        ),
        _scenario(
            _detection_prob_curve, [38.0, log(3.3), log(0.3)],
            Constant(log(2.0));
            name = "detection probability, standard curve", with_reference
        ),
        _scenario(
            _when_detected_curve, [38.0, log(3.3), log(0.3), log(5.0)],
            Constant(35.5);
            name = "when detected, standard curve", with_reference
        ),
        _scenario(
            _detection_prob_dpcr, [log(0.1), log(0.00085)];
            name = "detection probability, digital PCR", with_reference
        )
    )
    return out
end

@doc raw"""
    bounds()

Log densities at, just above and beyond the bounds of their parameters, as
`(; name, score, θ, value, gradient)`. The finite differences that check the
scenarios would step across the bound. `value` and `gradient` are worked out by
hand, or `nothing` where they are ordinary numbers.
"""
function bounds()
    rate = -log(0.05) / 20
    limited(θ) = _any_concentration(θ, 5.0, 5.0)
    missed(θ) = _any_detection(θ, 0.0)
    detected(θ) = _any_detection(θ, 4.0)
    none(θ) = _any_count(θ, 0)
    some(θ) = _any_count(θ, 3)
    late(θ) = _any_ct(θ, 40.0)
    early(θ) = _any_ct(θ, 36.0)
    nothing_there = [
        (limited, [0.0, 0.3], 0.0, zeros(2)),
        (missed, [0.0, 0.3, 20.0], 0.0, [-rate, 0.0, 0.0]),
        (detected, [0.0, 0.3, 20.0], -Inf, zeros(3)),
        (none, [0.0, 0.00085], 0.0, [-2 * PARTITIONS * 0.00085, 0.0]),
        (late, [0.0, 38.0, 0.3, -3.3], 0.0, zeros(4)),
    ]
    barely = [
        (score, [1.0e-6; θ[2:end]], nothing, nothing)
            for (score, θ) in (
                (limited, [0.0, 0.3]), (missed, [0.0, 0.3, 20.0]),
                (detected, [0.0, 0.3, 20.0]), (none, [0.0, 0.00085]),
                (some, [0.0, 0.00085]), (late, [0.0, 38.0, 0.3, -3.3]),
            )
    ]
    good = [
        (limited, [5.0, 0.3]), (missed, [5.0, 0.3, 20.0]),
        (detected, [5.0, 0.3, 20.0]), (some, [5.0, 0.00085]),
        (early, [5.0, 38.0, 0.3, -3.3]),
    ]
    beyond = [
        (score, Base.setindex!(copy(θ), v, i), -Inf, zero(θ))
            for (score, θ) in good for i in eachindex(θ)
            for v in (-1.0e-6, Inf, NaN)
            # A small negative intercept or slope is in range.
            if !(score === early && iseven(i) && v == -1.0e-6)
    ]
    cases = vcat(nothing_there, barely, beyond)
    return [
        (; name = "$score at $θ", score, θ, value, gradient)
            for (score, θ, value, gradient) in cases
    ]
end

@doc raw"""
    backends()

The AD backends to test, as `(; name, backend)` named tuples. Seeded to match
every backend `test/ad/scenarios.jl` emits a testitem for, so a fresh package
passes its AD suite out of the box; trim to the subset the package actually
supports.
"""
function backends()
    return [
        (name = "ForwardDiff", backend = AutoForwardDiff()),
        (
            name = "ReverseDiff (tape)",
            backend = AutoReverseDiff(compile = false),
        ),
        (
            name = "ReverseDiff (compiled)",
            backend = AutoReverseDiff(compile = true),
        ),
        (name = "Enzyme forward", backend = AutoEnzyme(mode = Enzyme.Forward)),
        (name = "Enzyme reverse", backend = AutoEnzyme(mode = Enzyme.Reverse)),
        (name = "Mooncake reverse", backend = AutoMooncake(config = nothing)),
        (name = "Mooncake forward", backend = AutoMooncakeForward()),
    ]
end

@doc raw"""
Scenarios broken on every backend, as `name => reason`.

Every entry states its cause, and a scenario that starts passing fails the
suite until it is removed from here.
"""
broken_scenario_names() = Dict{String, String}()

@doc raw"""
Per-backend broken scenarios, as `backend => Dict(scenario => reason)`, for
example `Dict("Enzyme reverse" => Dict("AR" => "needs runtime activity"))`.
"""
backend_broken_scenarios() = Dict{String, Dict{String, String}}()

@doc raw"""
Per-backend scenarios too unstable to run at all, in the same shape, with the
reason each cannot run.
"""
backend_skip_scenarios() = Dict{String, Dict{String, String}}()

# Optional, so it is not defined here: define `benchmark_scenario_names()` in
# this module to return the scenario names the docs benchmark page measures,
# when the full registry makes that build too slow. The managed page reads it
# when it exists.

@doc raw"""
Scenarios whose ForwardDiff reference is not cross-checked against finite
differences (non-smooth ones), as `name => reason`.
"""
reference_skip_scenarios() = Dict(
    "no copies" => "a finite difference at 0 needs a negative concentration",
    "no copies, no signal" => "a finite difference at 0 needs negative copies"
)

@doc raw"""
Where a compiled tape is replayed for the scenarios whose parameter cannot be
negative.
"""
replay_points() = Dict(
    "no copies" => [[0.5], [3.0]],
    "no copies, no signal" => [[0.5], [30.0]]
)

end # module ADFixtures
