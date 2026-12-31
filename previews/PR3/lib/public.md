# Public API — PolymeraseChainReaction.jl

Work out what a measurement by polymerase chain reaction (PCR) says about the
concentration in a sample, even when nothing is detected.

# Examples

```julia
using PolymeraseChainReaction, Distributions
positives = digital_pcr(100, 20_000; volume = 0.00085)
logpdf(positives, 1_620)
```

## `detection`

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

## `detection_probability`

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

## `digital_pcr`

Build the distribution of the number of positive partitions in digital PCR.

Digital PCR splits a sample into many small partitions and reports how many
turned positive, meaning that they held at least one copy of the target, the
genetic material that the laboratory looks for.
With ``c`` copies per microlitre and partitions of ``v`` microlitres, the
copies in one partition are Poisson with mean ``c v``, so a partition stays
empty with probability ``e^{-c v}``.
The positives are therefore `Binomial(partitions, 1 - exp(-c * v))`.

The result is that distribution, with its density worked out from the copies
in each partition and not from the probability.
The density and its gradient then stay right when a partition almost never
holds a copy, or almost always does, where the probability rounds to 0 or 1.
Every partition has the same volume, and a copy is always detected.

The concentration is that of the liquid in the partitions.
Multiply in any dilution between the sample and that liquid yourself.
Broadcast over a series, as in
`digital_pcr.(concentrations, partitions; volume)`, with one number of
partitions or one for each sample.
A `missing` count has no score, so leave those samples out.

Scoring the positive partitions follows EpiSewer by Adrian Lison and
colleagues (Lison et al., 2026,
[doi:10.1038/s41467-026-75380-3](https://doi.org/10.1038/s41467-026-75380-3)).

# Arguments

- `concentration`: the expected copies per microlitre in the partitions, 0 or
  more.
- `partitions`: the number of partitions the machine could read, a whole
  number.

# Keyword Arguments

- `volume`: the volume of one partition in microlitres, given by the maker of
  the machine, such as 0.00085.
  Makers often state it in nanolitres; 0.85 nanolitres is 0.00085 microlitres.
- `check_args`: whether to throw for a value out of range, `true` by default.
  With `false` the result scores every value as -Inf, so a sampler that tries
  one moves on.
  Use it in a fit.

# Throws

- `ArgumentError`, with `check_args = true`, when `concentration` is negative
  or not finite, or `partitions` or `volume` is not above 0.

# Examples

```jldoctest
julia> using Distributions

julia> positives = digital_pcr(100, 20_000; volume = 0.00085);

julia> round(mean(positives))
1630.0

julia> quantile.(positives, (0.05, 0.95))
(1566, 1694)

julia> logpdf(positives, 1_620) ≈
           logpdf(Binomial(20_000, 1 - exp(-100 * 0.00085)), 1_620)
true
```

## `digital_pcr_cv`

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

## `measured_concentration`

Build the distribution of the concentration a laboratory reports.

    measured_concentration(concentration, cv[, limit])
    measured_concentration(family, concentration, cv[, limit])

Use this when the laboratory reports a concentration and not the counts or
cycles behind it.
The reported concentration has mean `concentration` and standard deviation
`cv * concentration`, so the error is a share of the concentration.
It is a `Gamma` unless you give another `family`.
A sample below `limit` is reported as the limit itself, and scored by the
probability of being at or below it.
Where your data have a 0 or a blank for such a sample, write the limit in its
place, as any value below the limit scores -Inf.
This is

```julia
d = reparameterise(family; mean = concentration, sd = cv * concentration)
censored(d; lower = limit)
```

from ReparameterisedDistributions and Distributions, without the `censored`
when no `limit` is given.
With a limit the result has quantiles but, for a `Gamma`, no `mean`, which
Distributions does not define.

Units are yours: `concentration` and `limit` share one, such as copies per
litre, and the result is in the same unit.
Broadcast over a series, as in
`measured_concentration.(concentrations, 0.3, limits)`, with one `cv` and one
`limit`, or one for each sample.

The measurement with a percentage error follows EpiSewer by Adrian Lison and
colleagues (Lison et al., 2026,
[doi:10.1038/s41467-026-75380-3](https://doi.org/10.1038/s41467-026-75380-3)).

# Arguments

- `family`: a family that `reparameterise` can build from a `mean` and an
  `sd`, such as `Gamma`, the default, or `LogNormal`.
- `concentration`: the concentration in the sample, 0 or more.
  At 0 every measurement is 0, or `limit` when there is one.
- `cv`: the coefficient of variation, the standard deviation of the error as
  a share of `concentration`; 0.3 is an error of 30%.
- `limit`: the lowest concentration the laboratory reports, 0 or more, or a
  [`detection`](@ref) for a chance of detection that rises with the
  concentration.
  A sample that is missed is then reported as 0, and `cv` is the error of the
  samples that are detected.

# Keyword Arguments

- `check_args`: whether to throw for a value out of range, `true` by default.
  With `false` the result scores every value as -Inf, so a sampler that tries
  one moves on.
  Use it in a fit.

# Throws

- `ArgumentError`, with `check_args = true`, when `concentration` or `limit` is
  negative, `cv` is not above 0, or any of them is not finite.
- `ArgumentError` when `cv` is left out or written as a keyword.

# Examples

```jldoctest
julia> using Distributions

julia> d = measured_concentration(5.0e4, 0.3)
reparameterise(Gamma; mean = 50000.0, sd = 15000.0)
  native: Gamma(11.11111111111111, 4500.0)

julia> limited = measured_concentration(5.0e4, 0.3, 4.0e4);

julia> logpdf(limited, 4.0e4) ≈ logcdf(d, 4.0e4)
true

julia> measured_concentration(LogNormal, 5.0e4, 0.3) isa
           ContinuousUnivariateDistribution
true
```

## `standard_curve`

Build the distribution of the Ct value of one reaction.

The Ct value is the cycle at which the signal of a quantitative PCR (qPCR)
appears, and is lower when there was more to start with.
On the standard curve the mean Ct falls in a straight line with the logarithm
of the copies in the reaction,

```math
\text{Ct} \sim \text{Normal}(\text{intercept} + \text{slope} \,
\log_{10} \text{copies}, \text{sd}).
```

A reaction with no signal by the last cycle is reported as that cycle, and
scored by the probability of getting that far.
That covers a Ct past the last cycle, and a reaction that held no copies at
all, which happens with probability ``e^{-\text{copies}}``.
So with 2 expected copies about one reaction in seven gives no signal, however
good the machine.
A reaction with a signal follows the line for the expected copies, however
many it held.

This is

```julia
ct = Normal(intercept + slope * log10(copies), sd)
unless_empty(censored(ct; upper = cycles), copies)
```

Write a reaction with no signal as `cycles`, 40 by default, where the machine
gives a blank or "Undetermined".
Give `missing` samples, which were never tested, no score at all.
Broadcast over a series, as in
`standard_curve.(copies; intercept = 38.0, sd = 0.3)`.
Replicates of a sample are independent here, so a plate on which every Ct is
shifted needs its own `intercept`.

# Arguments

- `copies`: the expected copies in the reaction, 0 or more.
  Multiply in the volumes and losses between the sample and the reaction
  yourself.

# Keyword Arguments

- `intercept`: the mean Ct, in cycles, of a reaction with one copy.
- `sd`: the standard deviation between replicates, in cycles.
- `slope`: the change in mean Ct for ten times as many copies, about -3.32 by
  default, which is a doubling at every cycle.
  For an efficiency `e`, such as 0.95, it is `-1 / log10(1 + e)`.
- `cycles`: the last cycle that the machine runs, 40 by default.
- `check_args`: whether to throw for a value out of range, `true` by default.
  With `false` the result scores every value as -Inf, so a sampler that tries
  one moves on.
  Use it in a fit.

# Throws

- `ArgumentError`, with `check_args = true`, when `copies` is
  negative, `sd` or `cycles` is not above 0, `slope` is not below 0, or any
  of them or `intercept` is not finite.

# Examples

```jldoctest
julia> using Distributions

julia> curve(copies) = standard_curve(copies; intercept = 38.0, sd = 0.3);

julia> round.(quantile.(curve.([1000, 100]), 0.5); digits = 1)
2-element Vector{Float64}:
 28.0
 31.4

julia> round(pdf(curve(2), 40.0); digits = 3)
0.135
```

## `unless_empty`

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

## `when_detected`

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
