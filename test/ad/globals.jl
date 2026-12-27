# The gradient of a log density that reads ordinary, non-const globals, for
# the backend named on the command line. `test/ad/scenarios.jl` runs it in a
# fresh process, where nothing has been compiled before.
using ADFixtures: backends
using DifferentiationInterface: gradient, AutoForwardDiff
using Distributions: logpdf
using PolymeraseChainReaction

partitions = 20_000
count = 1_620
limit = 90.0

function score(θ)
    positives = digital_pcr(exp(θ[1]), partitions; volume = exp(θ[2]))
    seen = measured_concentration(exp(θ[1]), limit; cv = exp(θ[3]))
    return logpdf(positives, count) + logpdf(seen, limit)
end

θ = [log(100.0), log(0.00085), log(0.3)]
backend = only(b.backend for b in backends() if b.name == ARGS[1])
found = gradient(score, backend, θ)
reference = gradient(score, AutoForwardDiff(), θ)
isapprox(found, reference; rtol = 1.0e-6) ||
    error("got $found, and ForwardDiff gives $reference")
