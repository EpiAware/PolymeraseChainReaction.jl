# Tutorials

## A first example

This page is for a first look at the package. `digital_pcr` gives the distribution of the number of positive partitions, from the concentration in copies per microlitre. The example below also uses Distributions, AlgebraOfGraphics and CairoMakie.

```julia
using PolymeraseChainReaction, Distributions
using AlgebraOfGraphics, CairoMakie

positives = digital_pcr(100, 20_000; volume = 0.00085)
count = 1_450:1_810
probability = pdf.(positives, count)
draw(
    data((; count, probability)) * mapping(:count, :probability) *
        visual(Lines);
    axis = (xlabel = "Positive partitions", ylabel = "Probability", height = 250)
)
```

![](nhpgxrh.png){width=600px height=325px}

Nine in ten counts fall within about 65 of the expected 1,630, by chance alone.

When the laboratory reports only a concentration, `measured_concentration` gives its distribution.

```julia
concentration = 50:0.5:150
density = pdf.(measured_concentration(100, 0.1), concentration)
draw(
    data((; concentration, density)) * mapping(:concentration, :density) *
        visual(Lines);
    axis = (xlabel = "Reported copies per microlitre", ylabel = "Density", height = 250)
)
```

![](eqbobod.png){width=600px height=325px}

With an error of 10%, a sample at 100 copies per microlitre is mostly reported as between 80 and 120.

## Tutorials
- [Digital PCR](/tutorials/digital-pcr#digital-pcr) shows what a count says about the concentration.

- [Ct values](/tutorials/standard-curve#standard-curve) covers quantitative PCR, and reactions that give no signal.

## Learning more
- The full interface is in the [Public API](/lib/public#public-api).

- To report a problem or ask a question, open an issue on the [GitHub repository](https://github.com/EpiAware/PolymeraseChainReaction.jl).
