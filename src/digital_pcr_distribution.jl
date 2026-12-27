@doc raw"""
The distribution that [`digital_pcr`](@ref) returns.

It is `Binomial(partitions, 1 - exp(-c))` for ``c`` copies in each partition,
the concentration times the volume, with the log density

```math
\log \binom{n}{k} + k \log(1 - e^{-c}) - (n - k) c.
```

Everything else comes from `Binomial`, in the probability of a positive or of
an empty partition, whichever is smaller and so keeps its accuracy.
"""
struct DigitalPCR{C <: Real, V <: Real} <: DiscreteUnivariateDistribution
    "The copies per microlitre."
    concentration::C
    "The number of partitions."
    partitions::Int
    "The volume of a partition in microlitres."
    volume::V
end

_copies(d::DigitalPCR) = d.concentration * d.volume
_positive(d::DigitalPCR) = Binomial(
    d.partitions, -expm1(-_copies(d)); check_args = false
)
_empty(d::DigitalPCR) = Binomial(
    d.partitions, exp(-_copies(d)); check_args = false
)

# The usual one is positive in under half of the partitions.
_mostly_empty(d::DigitalPCR) = _copies(d) < log(2)

Distributions.params(d::DigitalPCR) = (d.concentration, d.partitions, d.volume)
Distributions.partype(::DigitalPCR{C, V}) where {C, V} = promote_type(C, V)
Base.minimum(::DigitalPCR) = 0
Base.maximum(d::DigitalPCR) = d.partitions

function Distributions.logpdf(d::DigitalPCR, k::Real)
    n, c = d.partitions, _copies(d)
    insupport(d, k) || return oftype(float(c), -Inf)
    # With no positives the second term is 0, and so is its derivative.
    k == 0 && return float(-n * c)
    choose = first(logabsbinomial(n, Int(k)))
    return choose + k * log(-expm1(-c)) - (n - k) * c
end
Distributions.pdf(d::DigitalPCR, k::Real) = exp(logpdf(d, k))

# Above 100 copies `k` positives are so much more likely than `k - 1` that
# the chance of at most `k` is that of `k`, to the last digit. The chance of
# an empty partition is then soon too small to hold.
_full(d::DigitalPCR, k) = _copies(d) > 100 && 0 <= k < d.partitions

# At most `k` positives means at least `n - k` empty.
function _tail(d::DigitalPCR, below, above, k)
    _mostly_empty(d) && return below(_positive(d), k)
    return above(_empty(d), d.partitions - floor(k) - 1)
end
function _cdf(d::DigitalPCR, k)
    _full(d, k) && return exp(logpdf(d, floor(k)))
    return _tail(d, cdf_ad_safe, ccdf_ad_safe, k)
end
function _ccdf(d::DigitalPCR, k)
    _full(d, k) && return -expm1(logpdf(d, floor(k)))
    return _tail(d, ccdf_ad_safe, cdf_ad_safe, k)
end
function _logcdf(d::DigitalPCR, k)
    _full(d, k) && return logpdf(d, floor(k))
    return _tail(d, logcdf_ad_safe, logccdf_ad_safe, k)
end
function _logccdf(d::DigitalPCR, k)
    _full(d, k) && return log1p(-exp(logpdf(d, floor(k))))
    return _tail(d, logccdf_ad_safe, logcdf_ad_safe, k)
end

# These choose by the copies, and a compiled ReverseDiff tape would keep the
# choice made where it was recorded.
Distributions.cdf(d::DigitalPCR, k::Real) = forward_differentiated(_cdf, d, k)
Distributions.ccdf(d::DigitalPCR, k::Real) = forward_differentiated(_ccdf, d, k)
function Distributions.logcdf(d::DigitalPCR, k::Real)
    return forward_differentiated(_logcdf, d, k)
end
function Distributions.logccdf(d::DigitalPCR, k::Real)
    return forward_differentiated(_logccdf, d, k)
end
function EpiAwareADTools.map_params(f, d::DigitalPCR)
    return DigitalPCR(f(d.concentration), d.partitions, f(d.volume))
end

# `truncated` and `censored` ask for the chance of less than `x`. Distributions
# takes the chance of `x` from that of at most `x`, two equal numbers when
# copies are many, which leaves no gradient.
@static if isdefined(Distributions, :_logcdf_noninclusive)
    function Distributions._logcdf_noninclusive(d::DigitalPCR, x::Real)
        return logcdf(d, ceil(x) - 1)
    end
end

Distributions.quantile(d::DigitalPCR, q::Real) = quantile(_positive(d), q)
Base.rand(rng::AbstractRNG, d::DigitalPCR) = rand(rng, _positive(d))
Distributions.mean(d::DigitalPCR) = mean(_positive(d))
Distributions.var(d::DigitalPCR) = var(_positive(d))
Distributions.mode(d::DigitalPCR) = mode(_positive(d))
Distributions.skewness(d::DigitalPCR) = skewness(_positive(d))
Distributions.kurtosis(d::DigitalPCR) = kurtosis(_positive(d))
Distributions.entropy(d::DigitalPCR) = entropy(_positive(d))

function Base.show(io::IO, d::DigitalPCR)
    print(
        io, "digital_pcr(", d.concentration, ", ", d.partitions,
        "; volume = ", d.volume, ")"
    )
    return nothing
end
