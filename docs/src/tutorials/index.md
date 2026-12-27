# [Tutorials](@id tutorials)

## A first example

This page is for a first look at the package.
`digital_pcr` gives the distribution of the number of positive partitions, from the concentration in copies per microlitre.

```@example first
using PolymeraseChainReaction, Distributions
using AlgebraOfGraphics, CairoMakie

positives = digital_pcr(100; partitions = 20_000, volume = 0.00085)
count = 1_450:1_810
probability = pdf.(positives, count)
draw(
    data((; count, probability)) * mapping(:count, :probability) *
        visual(Lines);
    axis = (xlabel = "Positive partitions", ylabel = "Probability", height = 250)
)
```

Nine in ten counts fall within about 65 of the expected 1,630, by chance alone.

## Tutorials

- [Digital PCR](@ref digital-pcr) shows what a count says about the concentration.

## Learning more

- The full interface is in the [Public API](@ref public-api).
- To report a problem or ask a question, open an issue on the [GitHub repository](https://github.com/EpiAware/PolymeraseChainReaction.jl).
