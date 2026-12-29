@doc raw"""
The distribution that [`unless_empty`](@ref) returns: `dist`, or its limit
with probability ``e^{-c}`` for ``c`` expected copies.
"""
struct UnlessEmpty{D <: Distributions.Censored, C <: Real} <:
    ContinuousUnivariateDistribution
    "The distribution when there is at least one copy, censored at one end."
    dist::D
    "The expected number of copies."
    copies::C
end

@doc raw"""
Build the distribution of a measurement that fails when no copy is there.

A reaction meant to hold ``c`` copies holds none with probability
``e^{-c}``, however good the machine is.
It is then reported as the limit of `dist`, and otherwise follows `dist`.
`standard_curve` and `measured_concentration` with a `detection` are built
from this, and so can a measurement of your own.

The chance is kept as the number of copies, so a missing signal is scored
correctly when copies are many and it is very unlikely.

# Arguments

- `dist`: the measurement when there is at least one copy, a continuous
  distribution `censored` at one end.
- `copies`: the expected number of copies, 0 or more.

# Keyword Arguments

- `check_args`: whether to throw for a value out of range, `true` by default.
  With `false` the result scores every value as -Inf, so a sampler that tries
  one moves on.
  Use it in a fit.

# Throws

- `ArgumentError` when `dist` is not censored at exactly one end.
- `ArgumentError`, with `check_args = true`, when `copies` is negative or not
  finite.

# Examples

```jldoctest
julia> using Distributions, PolymeraseChainReaction

julia> d = PolymeraseChainReaction.unless_empty(
           censored(Normal(37.0, 0.3); upper = 40.0), 2.0
       );

julia> logpdf(d, 40.0) ≈ -2
true
```
"""
function unless_empty(
        dist::Distributions.Censored, copies; check_args::Bool = true
    )
    _check_one_end(dist)
    check_args && _check_copies(copies)
    used = check_args ? copies : _or_nan(identity, _from_0, copies)
    return UnlessEmpty(dist, used)
end

# Out of line, as Mooncake is far slower over a broadcast with these inside.
@noinline function _check_one_end(dist)
    isnothing(dist.lower) == isnothing(dist.upper) && throw(
        ArgumentError("unless_empty needs a dist censored at one end only")
    )
    return nothing
end
@noinline function _check_copies(copies)
    _from_0(copies) || _throw_outside(
        "the expected number of copies must be 0 or more"
    )
    return nothing
end

_limit(d::UnlessEmpty) = _limit(d.dist)
_limit(d::Distributions.Censored) = something(d.lower, d.upper)

Distributions.params(d::UnlessEmpty) = (params(d.dist)..., d.copies)
function Distributions.partype(d::UnlessEmpty{D, C}) where {D, C}
    return promote_type(partype(d.dist), C)
end
Base.minimum(d::UnlessEmpty) = minimum(d.dist)
Base.maximum(d::UnlessEmpty) = maximum(d.dist)

# Parameters out of range, with `check_args = false`.
_is_invalid(d::UnlessEmpty) = isnan(d.copies)

# The log of the chance of none, or of some and an event of log chance `lp`.
# With few copies it is one less the chance of some and not the event, which
# has a gradient at 0 copies.
function _or_none(d, lp)
    d.copies < 1 && return log1p(-expm1(-d.copies) * expm1(lp))
    return logaddexp(-d.copies, _some(d, lp))
end
_some(d, lp) = log(-expm1(-d.copies)) + lp

function _logpdf(d::UnlessEmpty, x)
    _is_invalid(d) && return _minus_inf(d, x)
    lp = logpdf_ad_safe(d.dist, x)
    x == _limit(d) && return _or_none(d, lp)
    # Nothing is found where no copy is expected, and -Inf has no slope.
    return iszero(primal(d.copies)) ? _minus_inf(d, x) : _some(d, lp)
end
function _logcdf(d::UnlessEmpty, x)
    _is_invalid(d) && return _minus_inf(d, x)
    lp = logcdf_ad_safe(d.dist, x)
    return x >= _limit(d) ? _or_none(d, lp) : _some(d, lp)
end
function _logccdf(d::UnlessEmpty, x)
    _is_invalid(d) && return _minus_inf(d, x)
    lp = logccdf_ad_safe(d.dist, x)
    return x < _limit(d) ? _or_none(d, lp) : _some(d, lp)
end

# `logaddexp` chooses by size, and a compiled ReverseDiff tape would keep the
# choice made where it was recorded.
function Distributions.logpdf(d::UnlessEmpty, x::Real)
    return _on_replay(_logpdf, d, x)
end
function Distributions.logcdf(d::UnlessEmpty, x::Real)
    return _on_replay(_logcdf, d, x)
end
function Distributions.logccdf(d::UnlessEmpty, x::Real)
    return _on_replay(_logccdf, d, x)
end
Distributions.pdf(d::UnlessEmpty, x::Real) = exp(logpdf(d, x))
Distributions.cdf(d::UnlessEmpty, x::Real) = exp(logcdf(d, x))
Distributions.ccdf(d::UnlessEmpty, x::Real) = exp(logccdf(d, x))
function EpiAwareADTools.map_params(f, d::UnlessEmpty)
    return UnlessEmpty(map_params(f, d.dist), f(d.copies))
end

function Base.rand(rng::AbstractRNG, d::UnlessEmpty)
    x = rand(rng, d.dist)
    return rand(rng) < exp(-d.copies) ? oftype(x, _limit(d)) : x
end
function Distributions.quantile(d::UnlessEmpty, q::Real)
    none = exp(-d.copies)
    some = 1 - none
    # The limit takes up `none` of the probability, at one end.
    if isnothing(d.dist.upper)
        q <= none && return float(_limit(d))
        p = (q - none) / some
    else
        q >= some && return float(_limit(d))
        p = q / some
    end
    return float(quantile(d.dist, clamp(p, 0, 1)))
end

# Without these the error is about `iterate`.
Distributions.mean(::UnlessEmpty) = _throw_no_moment("mean")
Distributions.var(::UnlessEmpty) = _throw_no_moment("variance")
@noinline function _throw_no_moment(name)
    throw(
        ArgumentError(
            "the $name of a measurement that can find nothing is not worked " *
                "out here; use quantile(d, 0.5) for its middle, or draws " *
                "from rand(d, 10_000)"
        )
    )
end

function Base.show(io::IO, d::UnlessEmpty)
    print(io, "unless_empty(", d.dist, ", ", d.copies, ")")
    return nothing
end
