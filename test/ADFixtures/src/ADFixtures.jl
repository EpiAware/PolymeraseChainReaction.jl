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
using Distributions: logpdf
using PolymeraseChainReaction: digital_pcr

export scenarios, backends, broken_scenario_names,
    backend_broken_scenarios, backend_skip_scenarios, reference_skip_scenarios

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
    positives = digital_pcr.(
        concentrations; partitions = PARTITIONS, volume = exp(θ[3])
    )
    return sum(logpdf.(positives, counts))
end

# The log density of one count in the log copies per partition.
function _one_count(θ, count)
    positives = digital_pcr(exp(θ[1]); partitions = PARTITIONS, volume = 1.0)
    return logpdf(positives, count)
end

@doc raw"""
    scenarios(; with_reference = false, category = :marginal)

The AD gradient scenarios. Each is a `DIT.Scenario{:gradient, :out}` whose
`res1` carries a ForwardDiff reference when `with_reference = true`. The
counts are `Constant` contexts.
"""
function scenarios(; with_reference::Bool = false, category::Symbol = :marginal)
    out = DIT.Scenario{:gradient, :out}[]
    category === :marginal || return out
    push!(
        out,
        _scenario(
            _every_parameter, [log(50.0), 0.3, log(0.00085)],
            Constant([1_100, 1_500, 2_000, 0]);
            name = "every parameter", with_reference
        )
    )
    # From nearly all partitions empty to nearly all positive, with none and
    # all of them positive.
    cases = (
        ("few copies", 1.0e-4, 1), ("none positive", 1.0e-4, 0),
        ("many copies", 38.0, 19_999), ("all positive", 100.0, PARTITIONS),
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
    return out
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
reference_skip_scenarios() = Dict{String, String}()

end # module ADFixtures
