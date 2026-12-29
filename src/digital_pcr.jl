@doc raw"""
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
When the concentrations follow a growth rate `r` that is being fitted, write
them as `[c * exp(r * t) for t in 1:n]`.
The form `c .* exp.(r .* (1:n))` gives Enzyme a gradient of 0 for `r`, with no
error.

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
"""
function digital_pcr(concentration, partitions; volume, check_args::Bool = true)
    _refuse_arrays("digital_pcr", concentration, partitions, volume)
    if check_args
        _check_digital_pcr(concentration, partitions, volume)
        return DigitalPCR(concentration, _whole(partitions), volume)
    end
    checked = _or_nan(
        (v, c, n) -> v, _valid_digital_pcr, volume, concentration, partitions
    )
    return DigitalPCR(concentration, _whole(partitions), checked)
end

# A file often gives whole numbers as `Float64`.
_whole(partitions::Integer) = Int(partitions)
function _whole(partitions)
    isinteger(partitions) || throw(
        ArgumentError("partitions must be a whole number, such as 20_000")
    )
    return Int(partitions)
end

function _valid_digital_pcr(volume, concentration, partitions)
    return _above_0(volume) && _from_0(concentration) && partitions > 0
end
function _check_digital_pcr(concentration, partitions, volume)
    _from_0(concentration) || _throw_outside(
        "digital_pcr needs a concentration of 0 or more copies per microlitre"
    )
    partitions > 0 || _throw_outside(
        "partitions must be above 0, as in " *
            "digital_pcr(100, 20_000; volume = 0.00085)"
    )
    _above_0(volume) || _throw_outside(
        "volume is that of one partition in microlitres and must be above 0, " *
            "such as volume = 0.00085"
    )
    return nothing
end
