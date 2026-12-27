@doc raw"""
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
- `cycles`: the last cycle that the machine runs, 40 by default.

# Throws

- `ArgumentError` when `copies` is negative or not finite, `sd` or `cycles` is
  not above 0, or `slope` is not below 0.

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
"""
function standard_curve(
        copies; intercept, sd, slope = -1 / log10(2), cycles = 40.0
    )
    _check_standard_curve(copies, sd, slope, cycles)
    # With no copies the Ct is far past the last cycle, and not infinite, which
    # would leave no gradient.
    ct = Normal(intercept + slope * log10(max(copies, 1.0e-300)), sd)
    return unless_empty(censored(ct; upper = cycles), copies)
end

function _check_standard_curve(copies, sd, slope, cycles)
    (copies >= 0 && isfinite(copies)) || throw(
        ArgumentError("standard_curve needs 0 or more copies in the reaction")
    )
    (sd > 0 && isfinite(sd)) || throw(
        ArgumentError("sd must be above 0, such as sd = 0.3 cycles")
    )
    (slope < 0 && isfinite(slope)) || throw(
        ArgumentError(
            "slope must be below 0, as more copies give an earlier signal; " *
                "a doubling at every cycle is slope = -3.32"
        )
    )
    (cycles > 0 && isfinite(cycles)) || throw(
        ArgumentError("cycles is the last cycle, such as cycles = 40")
    )
    return nothing
end
