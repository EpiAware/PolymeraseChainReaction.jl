@doc raw"""
A chance of detection that rises with the concentration; see
[`detection`](@ref).
"""
struct Detection{R <: Real}
    "The expected detectable copies for each unit of concentration."
    rate::R
end

@doc raw"""
Build a limit of detection at which a given share of samples is detected.

    detection(limit; probability = 0.95, check_args = true)
    detection(partitions, volume; check_args = true)

A laboratory often states the lowest concentration that it detects 95% of the
time.
Below it a sample may still be detected, and above it one may be missed.
Here a sample with concentration ``x`` is missed with probability
``e^{-r x}``, the chance that it holds none of the copies that would be
detected, with ``r`` set so that the share `probability` is detected at
`limit`.

Give the result to [`measured_concentration`](@ref) in place of a limit.
That limit is the lowest value that is reported, and this one says how likely
a sample is to be missed.

The model is the one EpiSewer by Adrian Lison and colleagues uses (Lison et
al., 2026,
[doi:10.1038/s41467-026-75380-3](https://doi.org/10.1038/s41467-026-75380-3)).
For digital PCR, ``r`` is the number of partitions times their volume, which
the second form takes.
It is for a laboratory that reports concentrations; when it reports the
positive partitions, score them with [`digital_pcr`](@ref).
Both forms broadcast, so each sample can have its own.

Write `probability` with its name.
`detection(20, 0.5)` is 20 partitions with a volume of 0.5, and not a limit of
20.

# Arguments

- `limit`: the concentration at which `probability` of the samples are
  detected, above 0.
- `partitions`: the number of partitions the machine could read, above 0.
- `volume`: the volume of one partition, above 0.
  Its unit is that of the concentration: microlitres for copies per
  microlitre.

# Keyword Arguments

- `probability`: the share of samples detected at `limit`, 0.95 by default.
- `check_args`: whether to throw for a value out of range, `true` by default.
  With `false` a distribution built with the result scores every value as
  -Inf, so a sampler that tries one moves on.
  Use it in a fit.

# Throws

- `ArgumentError`, with `check_args = true`, when `limit` is not above 0 and
  finite, `probability` is not between 0 and 1, or `partitions` or `volume` is
  not above 0 and finite.

# Examples

```jldoctest
julia> using Distributions

julia> d = measured_concentration(50.0, 0.3, detection(50.0));

julia> round(pdf(d, 0); digits = 4)
0.05

julia> d = measured_concentration(0.1, 0.3, detection(20_000, 0.00085));

julia> pdf(d, 0) ≈ pdf(digital_pcr(0.1, 20_000; volume = 0.00085), 0)
true
```
"""
function detection(limit; probability = 0.95, check_args::Bool = true)
    _refuse_arrays("detection", limit, probability)
    if check_args
        _above_0(limit) || _throw_outside(
            "detection needs a limit above 0, the concentration at which " *
                "most samples are detected"
        )
        0 < probability < 1 || _throw_outside(
            "probability is the share detected at the limit, such as " *
                "probability = 0.95"
        )
        return Detection(_detected_rate(limit, probability))
    end
    return Detection(
        _or_nan(_detected_rate, _valid_detection, limit, probability)
    )
end
_detected_rate(limit, probability) = -log1p(-probability) / limit
_valid_detection(limit, probability) = _above_0(limit) && 0 < probability < 1

function detection(partitions, volume; check_args::Bool = true)
    _refuse_arrays("detection", partitions, volume)
    if check_args
        _above_0(partitions) && _above_0(volume) || _throw_outside(
            "detection needs partitions and their volume above 0, as in " *
                "detection(20_000, 0.00085)"
        )
        return Detection(partitions * volume)
    end
    valid(n, volume) = _above_0(n) && _above_0(volume)
    return Detection(_or_nan(*, valid, partitions, volume))
end

Base.broadcastable(d::Detection) = Ref(d)

function measured_concentration(
        family::Type{<:Distribution}, concentration, cv, detected::Detection;
        check_args::Bool = true, keywords...
    )
    _refuse_keywords(keywords)
    _refuse_arrays("measured_concentration", concentration, cv)
    numbers = (concentration, cv, detected.rate)
    if check_args
        _check_concentration(concentration, cv)
        copies = concentration * detected.rate
        mean = _in_one_step(_mean_if_detected, numbers...)
        sd = cv * mean
    else
        valid(x, cv, rate) = _valid_concentration(x, cv) && _above_0(rate)
        copies = _or_nan((x, cv, rate) -> x * rate, valid, numbers...)
        mean = _or_nan(_mean_if_detected, valid, numbers...)
        sd = _or_nan(valid, numbers...) do x, cv, rate
            return cv * _mean_if_detected(x, cv, rate)
        end
    end
    d = reparameterise(family; mean, sd, check_args)
    return unless_empty(
        censored(d; lower = zero(mean)), copies; check_args
    )
end

# The samples that are detected hold more than the average. The copies in them
# near 1 as the concentration nears 0.
function _mean_if_detected(concentration, cv, rate)
    c = concentration * rate
    copies = c < 1.0e-3 ? 1 + c / 2 + c^2 / 12 - c^4 / 720 : c / -expm1(-c)
    return copies / rate
end

@doc raw"""
Compute the error of a concentration worked out from a digital PCR count.

When a laboratory reports the concentration and not the count of positive
partitions, its coefficient of variation depends on the concentration.
With ``n`` partitions and ``c`` copies in each it is

```math
\sqrt{\text{cv}^2 + \frac{e^c - 1}{n c^2}},
```

where the second term is the chance in the count and `cv` the error from
everything before the machine.
It is large when copies are few, and again when nearly every partition is
positive.
Give the result to [`measured_concentration`](@ref) as its `cv`.
Both broadcast, so each sample can have its own.
The form follows EpiSewer by Adrian Lison and colleagues, which also averages
the second term over the error before the machine.

# Arguments

- `concentration`: the copies per microlitre in the partitions, above 0.
- `partitions`: the number of partitions the machine could read.

# Keyword Arguments

- `volume`: the volume of one partition in microlitres.
- `cv`: the coefficient of variation of everything before the machine, 0 by
  default.

# Examples

```jldoctest
julia> using PolymeraseChainReaction: digital_pcr_cv

julia> round.(digital_pcr_cv.([1, 100], 20_000; volume = 0.00085); digits = 3)
2-element Vector{Float64}:
 0.243
 0.025
```
"""
function digital_pcr_cv(concentration, partitions; volume, cv = 0)
    _refuse_arrays("digital_pcr_cv", concentration, partitions, volume, cv)
    copies = concentration * volume
    return sqrt(cv^2 + expm1(copies) / (partitions * copies^2))
end
