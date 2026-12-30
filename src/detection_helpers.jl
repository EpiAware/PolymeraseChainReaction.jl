@doc raw"""
Return the probability of a positive detection for a PCR observation
distribution.

For an `UnlessEmpty` distribution (such as [`standard_curve`](@ref) or
[`measured_concentration`](@ref) with [`detection`](@ref)), this is the chance
that at least one copy enters the reaction and produces a signal before the
censoring limit.
For a `DigitalPCR` distribution, this is the chance of at least one
positive partition.
For a one-sided `Distributions.Censored` distribution (such as
[`measured_concentration`](@ref) with a lower limit), this is the probability
mass beyond the limit.

# Arguments

- `d`: an `UnlessEmpty`, `DigitalPCR`, or one-sided `Distributions.Censored`
  distribution.

# Throws

- `ArgumentError` when a `Distributions.Censored` distribution is censored at
  both ends.

# Examples

```jldoctest
julia> using Distributions

julia> curve = standard_curve(2.0; intercept = 38.0, sd = 0.3);

julia> round(detection_probability(curve); digits = 3)
0.865

julia> round(detection_probability(curve) + pdf(curve, 40.0); digits = 6)
1.0

julia> dpcr = digital_pcr(10.0, 100; volume = 0.001);

julia> round(detection_probability(dpcr); digits = 3)
0.632
```
"""
function detection_probability(d::UnlessEmpty)
    return _on_replay(_detection_probability, d, zero(partype(d)))
end

function detection_probability(d::DigitalPCR)
    return _on_replay(_detection_probability, d, zero(partype(d)))
end

function detection_probability(d::Distributions.Censored)
    if !isnothing(d.upper) && isnothing(d.lower)
        return cdf_ad_safe(d.uncensored, d.upper)
    elseif !isnothing(d.lower) && isnothing(d.upper)
        return ccdf_ad_safe(d.uncensored, d.lower)
    end
    throw(
        ArgumentError(
            "detection_probability needs a distribution censored at " *
                "one end only"
        )
    )
end

function _detection_probability(d::UnlessEmpty, _x)
    _is_invalid(d) && return oftype(float(zero(partype(d))), NaN)
    p_some = -expm1(-d.copies)
    if !isnothing(d.dist.upper)
        return p_some * cdf_ad_safe(d.dist.uncensored, d.dist.upper)
    end
    return p_some * ccdf_ad_safe(d.dist.uncensored, d.dist.lower)
end

function _detection_probability(d::DigitalPCR, _x)
    _is_invalid(d) && return oftype(float(zero(partype(d))), NaN)
    return -expm1(-d.partitions * _copies(d))
end

@doc raw"""
Return the observation distribution conditional on a positive detection.

Calling `truncated(standard_curve(...); upper = 40.0)` does not remove the
point mass from empty reactions.
`when_detected` strips that point mass and truncates the underlying continuous
distribution at the censoring limit so likelihoods condition cleanly on a
positive result.
For `DigitalPCR`, it returns `truncated(d; lower = 1)`.

# Arguments

- `d`: an `UnlessEmpty`, `DigitalPCR`, or one-sided `Distributions.Censored`
  distribution.

# Throws

- `ArgumentError` when a `Distributions.Censored` distribution is censored at
  both ends.

# Examples

```jldoctest
julia> using Distributions

julia> curve = standard_curve(2.0; intercept = 38.0, sd = 0.3);

julia> pos = when_detected(curve);

julia> maximum(pos)
40.0

julia> minimum(when_detected(digital_pcr(10.0, 100; volume = 0.001)))
1.0
```
"""
function when_detected(d::UnlessEmpty)
    return truncated(
        d.dist.uncensored; lower = d.dist.lower, upper = d.dist.upper
    )
end

when_detected(d::DigitalPCR) = truncated(d; lower = 1)

function when_detected(d::Distributions.Censored)
    if isnothing(d.lower) == isnothing(d.upper)
        throw(
            ArgumentError(
                "when_detected needs a distribution censored at one end only"
            )
        )
    end
    return truncated(d.uncensored; lower = d.lower, upper = d.upper)
end
