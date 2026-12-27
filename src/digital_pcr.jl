@doc raw"""
Build the distribution of the number of positive partitions in digital PCR.

Digital PCR splits a sample into many small partitions and reports how many
turned positive, meaning that they held at least one copy of the target, the
genetic material that the laboratory looks for.
With ``c`` copies per microlitre and partitions of ``v`` microlitres, the
copies in one partition are Poisson with mean ``c v``, so a partition stays
empty with probability ``e^{-c v}``.
The empty partitions are therefore `Binomial(partitions, exp(-c * v))`, and
the positives are the rest,

```julia
-1 * Binomial(partitions, exp(-concentration * volume)) + partitions
```

from Distributions.
This is the same distribution as `Binomial(partitions, 1 - exp(-c * v))`, and
keeps its accuracy when nearly every partition is positive.
Above about 700 copies in each partition the chance of an empty one is too
small for the computer to hold, so it is counted as 0.
Every partition has the same volume, and a copy is always detected.

The concentration is that of the liquid in the partitions.
Multiply in any dilution between the sample and that liquid yourself.
Broadcast over a series, as in `digital_pcr.(concentrations; partitions,
volume)`.
Julia does not broadcast over keywords, so when `partitions` differs between
samples write

```julia
[digital_pcr(c; partitions = n, volume) for (c, n) in zip(concentrations, ns)]
```

Scoring the positive partitions follows EpiSewer by Adrian Lison and
colleagues (Lison et al., 2026,
[doi:10.1038/s41467-026-75380-3](https://doi.org/10.1038/s41467-026-75380-3)).

# Arguments

- `concentration`: the expected copies per microlitre in the partitions, 0 or
  more.

# Keyword Arguments

- `partitions`: the number of partitions the machine could read.
- `volume`: the volume of one partition in microlitres, given by the maker of
  the machine, such as 0.00085.

# Throws

- `ArgumentError` when `concentration` is negative or not finite, or
  `partitions` or `volume` is not above 0.

# Examples

```jldoctest
julia> using Distributions

julia> positives = digital_pcr(100; partitions = 20_000, volume = 0.00085);

julia> round(mean(positives))
1630.0

julia> quantile.(positives, (0.05, 0.95))
(1566, 1694)

julia> empty = 20_000 - 1_620;

julia> logpdf(positives, 1_620) ≈
           logpdf(Binomial(20_000, exp(-100 * 0.00085)), empty)
true
```
"""
function digital_pcr(concentration; partitions, volume)
    _check_digital_pcr(concentration, partitions, volume)
    empty = Binomial(partitions, exp(-concentration * volume))
    return -1 * empty + partitions
end

function _check_digital_pcr(concentration, partitions, volume)
    (concentration >= 0 && isfinite(concentration)) || throw(
        ArgumentError(
            "digital_pcr needs a concentration of 0 or more copies per " *
                "microlitre"
        )
    )
    partitions > 0 || throw(
        ArgumentError(
            "partitions must be above 0, such as partitions = 20_000"
        )
    )
    (volume > 0 && isfinite(volume)) || throw(
        ArgumentError(
            "volume is that of one partition in microlitres and must be " *
                "above 0, such as volume = 0.00085"
        )
    )
    return nothing
end
