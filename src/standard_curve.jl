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
"""
function standard_curve(
        copies; intercept, sd, slope = -1 / log10(2), cycles = 40.0,
        check_args::Bool = true
    )
    _refuse_arrays("standard_curve", copies, intercept, sd, slope, cycles)
    if check_args
        _check_standard_curve(copies, intercept, sd, slope, cycles)
        line, used = _line(copies, intercept, sd, slope), copies
    else
        numbers = (copies, intercept, sd, slope, cycles)
        line = _or_nan(_line, _valid_curve, numbers...)
        used = _or_nan(first ∘ tuple, _valid_curve, numbers...)
    end
    ct = Normal(line, sd; check_args = false)
    return unless_empty(censored(ct; upper = cycles), used; check_args)
end

# With no copies the Ct is far past the last cycle, and not infinite, which
# would leave no gradient.
function _line(copies, intercept, sd, slope, cycles = nothing)
    return intercept + slope * log10(max(copies, 1.0e-300))
end
function _valid_curve(copies, intercept, sd, slope, cycles)
    return _from_0(copies) && isfinite(intercept) && _above_0(sd) &&
        _above_0(-slope) && _above_0(cycles)
end
function _check_standard_curve(copies, intercept, sd, slope, cycles)
    _from_0(copies) || _throw_outside(
        "standard_curve needs 0 or more copies in the reaction"
    )
    isfinite(intercept) || _throw_outside(
        "intercept is the mean Ct of a reaction with one copy, such as " *
            "intercept = 38"
    )
    _above_0(sd) || _throw_outside(
        "sd must be above 0, such as sd = 0.3 cycles"
    )
    _above_0(-slope) || _throw_outside(
        "slope must be below 0, as more copies give an earlier signal; a " *
            "doubling at every cycle is slope = -3.32"
    )
    _above_0(cycles) || _throw_outside(
        "cycles is the last cycle, such as cycles = 40"
    )
    return nothing
end
