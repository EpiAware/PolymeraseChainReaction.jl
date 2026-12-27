# [Tutorials](@id tutorials)

## A first example

`digital_pcr` gives the distribution of the number of positive partitions, from the copies in each microlitre.

```@example first
using PolymeraseChainReaction, Distributions

positives = digital_pcr(100; partitions = 20_000, volume = 0.00085)
quantile.(positives, (0.05, 0.5, 0.95))
```

## Tutorials

- [Digital PCR](@ref digital-pcr) shows what a count says about the amount.

## Learning more

- The full interface is in the [Public API](@ref public-api).
- To report a problem or ask a question, open an issue on the [GitHub repository](https://github.com/EpiAware/PolymeraseChainReaction.jl).
