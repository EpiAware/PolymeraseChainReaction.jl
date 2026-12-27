@doc raw"""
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
- `concentration`: the concentration in the sample, above 0.
- `cv`: the coefficient of variation, the standard deviation of the error as
  a share of `concentration`; 0.3 is an error of 30%.
- `limit`: the lowest concentration the laboratory reports, 0 or more, or a
  [`detection`](@ref) for a chance of detection that rises with the
  concentration.
  A sample that is missed is then reported as 0, and `cv` is the error of the
  samples that are detected.

# Throws

- `ArgumentError` when `concentration` or `cv` is not above 0 and finite, when
  `limit` is negative or not finite, or when `cv` is left out or written as a
  keyword.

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
"""
function measured_concentration(
        family::Type{<:Distribution}, concentration, cv; keywords...
    )
    _refuse_keywords(keywords)
    _check_concentration(concentration, cv)
    return reparameterise(
        family; mean = concentration, sd = cv * concentration
    )
end
function measured_concentration(
        family::Type{<:Distribution}, concentration, cv, limit; keywords...
    )
    _refuse_keywords(keywords)
    _check_limit(limit)
    d = measured_concentration(family, concentration, cv)
    return censored(d; lower = limit)
end
function measured_concentration(concentration, cv; keywords...)
    _refuse_keywords(keywords)
    return measured_concentration(Gamma, concentration, cv)
end
function measured_concentration(concentration, cv, limit; keywords...)
    _refuse_keywords(keywords)
    return measured_concentration(Gamma, concentration, cv, limit)
end

# Without a `cv`, or with one written as a keyword.
measured_concentration(concentration; keywords...) = _throw_order()
function measured_concentration(
        family::Type{<:Distribution}, concentration; keywords...
    )
    return _throw_order()
end

_refuse_keywords(keywords) = isempty(keywords) ? nothing : _throw_order()
@noinline function _throw_order()
    throw(
        ArgumentError(
            "cv comes right after the concentration and is not a keyword: " *
                "write measured_concentration(concentration, cv), or " *
                "measured_concentration(concentration, cv, limit)"
        )
    )
end

function _check_concentration(concentration, cv)
    (concentration > 0 && isfinite(concentration)) || throw(
        ArgumentError(
            "measured_concentration needs a concentration above 0; leave " *
                "out samples that cannot hold any of the target"
        )
    )
    (cv > 0 && isfinite(cv)) || throw(
        ArgumentError(
            "cv must be above 0, such as 0.3 for an error of 30%"
        )
    )
    return nothing
end

function _check_limit(limit)
    (limit >= 0 && isfinite(limit)) || throw(
        ArgumentError(
            "limit is the lowest concentration the laboratory reports and " *
                "must be 0 or more; leave it out when there is none"
        )
    )
    return nothing
end
