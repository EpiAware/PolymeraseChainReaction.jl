module PCR
using Distributions, Random, Statistics
export StandardCurve, DigitalPCR, ct, copies, positives, pooled
struct StandardCurve{T}; intercept::T; slope::T; sd::T; cycles::T; few::Bool; end
StandardCurve(; intercept, slope = -1 / log10(2), sd, cycles = 40, few = true) = StandardCurve(promote(float(intercept), float(slope), float(sd), float(cycles))..., few)
# the Ct of a sample: a normal along the curve, with all "no signal" outcomes at the last cycle
struct Ct{T} <: ContinuousUnivariateDistribution; signal::Normal{T}; cycles::Float64; empty::T; end
ct(m::StandardCurve, x) = (μ = m.intercept + m.slope * log10(x); T = promote_type(typeof(μ), typeof(m.sd)); Ct(Normal{T}(μ, m.sd), Float64(m.cycles isa AbstractFloat ? m.cycles : m.cycles.value), T(m.few ? exp(-x) : zero(x))))
Distributions.logpdf(d::Ct, y::Real) = y >= d.cycles ? log(d.empty + (1 - d.empty) * ccdf(d.signal, d.cycles)) : log1p(-d.empty) + logpdf(d.signal, y)
Distributions.pdf(d::Ct, y::Real) = exp(logpdf(d, y)); Base.minimum(d::Ct) = -Inf; Base.maximum(d::Ct) = d.cycles; Distributions.insupport(d::Ct, y::Real) = y <= d.cycles
Base.rand(rng::AbstractRNG, d::Ct) = rand(rng) < d.empty ? d.cycles : min(rand(rng, d.signal), d.cycles)
Distributions.cdf(d::Ct, y::Real) = y >= d.cycles ? 1.0 : (1 - d.empty) * cdf(d.signal, y)
Distributions.quantile(d::Ct, p::Real) = p >= cdf(d, prevfloat(d.cycles)) ? d.cycles : quantile(d.signal, p / (1 - d.empty))
no_signal(d::Ct) = pdf(d, d.cycles)
function copies(m::StandardCurve, cts::AbstractVector; prior = nothing)
    all(>=(m.cycles), cts) && prior === nothing && throw(ArgumentError("no replicate gave a signal, so the data only say the amount is small; give a `prior` for it"))
    g = 10 .^ range(-2, 12; length = 6001); l = [sum(logpdf.(Ref(ct(m, x)), cts)) + (prior === nothing ? 0.0 : logpdf(prior, x) + log(x)) for x in g]
    w = exp.(l .- maximum(l)); return DiscreteNonParametric(g, w ./ sum(w); check_args = false)
end
struct DigitalPCR; partitions::Int; volume::Float64; end
DigitalPCR(; partitions, volume) = DigitalPCR(partitions, volume)
positives(m::DigitalPCR, conc) = Binomial(m.partitions, -expm1(-conc * m.volume))
struct Concentration <: ContinuousUnivariateDistribution; share::Beta{Float64}; volume::Float64; end
copies(m::DigitalPCR, k::Integer) = Concentration(Beta(k + 0.5, m.partitions - k + 0.5), m.volume)
Distributions.quantile(d::Concentration, p::Real) = -log1p(-quantile(d.share, p)) / d.volume
Distributions.cdf(d::Concentration, x::Real) = cdf(d.share, -expm1(-x * d.volume)); Base.rand(rng::AbstractRNG, d::Concentration) = -log1p(-rand(rng, d.share)) / d.volume
Base.minimum(::Concentration) = 0.0; Base.maximum(::Concentration) = Inf; Distributions.logpdf(d::Concentration, x::Real) = logpdf(d.share, -expm1(-x * d.volume)) + log(d.volume) - x * d.volume
Base.broadcastable(m::Union{StandardCurve, DigitalPCR}) = Ref(m)
pooled(amounts) = mean(amounts)
end
