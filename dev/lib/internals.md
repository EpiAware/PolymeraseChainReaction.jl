# Internal Documentation

Documentation for `PolymeraseChainReaction`'s internal interface.

## Contents
- [Internal Documentation](internals#Internal-Documentation)
    - [Contents](internals#contents)
    - [Index](internals#index)
    - [Internal API](internals#Internal-API)

## Index
- [`PolymeraseChainReaction.Detection`](#PolymeraseChainReaction.Detection)
- [`PolymeraseChainReaction.DigitalPCR`](#PolymeraseChainReaction.DigitalPCR)
- [`PolymeraseChainReaction.UnlessEmpty`](#PolymeraseChainReaction.UnlessEmpty)

## Internal API

PolymeraseChainReaction.Detection

```julia
struct Detection{R<:Real}
```

A chance of detection that rises with the concentration; see [`detection`](/lib/public#PolymeraseChainReaction.detection).

---

**Fields**
- `rate::Real`: The expected detectable copies for each unit of concentration.

PolymeraseChainReaction.DigitalPCR

```julia
struct DigitalPCR{C<:Real, V<:Real} <: Distributions.Distribution{Distributions.Univariate, Distributions.Discrete}
```

The distribution that [`digital_pcr`](/lib/public#PolymeraseChainReaction.digital_pcr) returns.

It is `Binomial(partitions, 1 - exp(-c))` for $c$ copies in each partition, the concentration times the volume, with the log density

$$\log \binom{n}{k} + k \log(1 - e^{-c}) - (n - k) c.$$

Everything else comes from `Binomial`, in the probability of a positive or of an empty partition, whichever is smaller and so keeps its accuracy.

---

**Fields**
- `concentration::Real`: The copies per microlitre.

- `partitions::Int64`: The number of partitions.

- `volume::Real`: The volume of a partition in microlitres.

PolymeraseChainReaction.UnlessEmpty

```julia
struct UnlessEmpty{D<:Distributions.Censored, C<:Real} <: Distributions.Distribution{Distributions.Univariate, Distributions.Continuous}
```

The distribution that [`unless_empty`](/lib/public#PolymeraseChainReaction.unless_empty) returns: `dist`, or its limit with probability $e^{-c}$ for $c$ expected copies.

---

**Fields**
- `dist::Distributions.Censored`: The distribution when there is at least one copy, censored at one end.

- `copies::Real`: The expected number of copies.
