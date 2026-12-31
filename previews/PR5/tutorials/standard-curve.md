# Ct values

Quantitative PCR (qPCR) reports the cycle at which a signal appears, the _Ct value_. This page is for anyone with Ct values, and assumes you know what a probability distribution is. The examples below also use Distributions, CairoMakie, AlgebraOfGraphics, DataFramesMeta and StableRNGs.

## More copies give an earlier signal

On the standard curve the mean Ct falls by about 3.3 cycles for ten times as many copies. `standard_curve` gives the distribution of the Ct of one reaction.

```julia
using PolymeraseChainReaction, Distributions
using CairoMakie, AlgebraOfGraphics, DataFramesMeta, StableRNGs

curve(copies) = standard_curve(copies; intercept = 38.0, sd = 0.3)
known = repeat([1, 10, 100, 1_000, 10_000]; inner = 6)
cts = rand.(StableRNG(2), curve.(known))
series = DataFrame(
    copies = known, ct = cts,
    signal = ifelse.(cts .< 40, "Signal", "No signal by cycle 40")
)
draw(
    data(series) * mapping(:copies, :ct, color = :signal => "Reaction") *
        visual(Scatter, markersize = 12);
    axis = (
        xlabel = "Expected copies in the reaction", ylabel = "Ct value",
        xscale = log10,
    ),
    legend = (position = :bottom,)
)
```

![](ecpjkup.png){width=600px height=450px}

The points fall on a line until a reaction is expected to hold about one copy. Some of those hold none, and give no signal by the last cycle.

## A reaction with no signal still counts

A reaction with no signal is written as the last cycle, 40 here. `detection_probability` gives the chance of a signal before that cycle, and `1 - detection_probability(d)` gives the chance of none.

```julia
copies = exp10.(-1.5:0.02:1.5)
missed = DataFrame(
    copies = copies, chance = 1 .- detection_probability.(curve.(copies))
)
draw(
    data(missed) * mapping(:copies, :chance) * visual(Lines, linewidth = 2);
    axis = (
        xlabel = "Expected copies in the reaction",
        ylabel = "Chance of no signal", xscale = log10,
    )
)
```

![](fobujtt.png){width=600px height=450px}

With 2 copies expected about one reaction in seven gives no signal, and with 10 almost none do. When you only observe positive reactions below cycle 40, `when_detected(curve(copies))` strips the non-detect mass so likelihoods condition cleanly on detection.

## Copies in an unknown sample

Scoring replicates at many numbers of copies shows which of them fit. Here one sample gave a signal in all three reactions, and another in one of three.

```julia
function relative_score(cts)
    scores = [sum(logpdf.(curve(c), cts)) for c in copies]
    return exp.(scores .- maximum(scores))
end
fits = vcat(
    DataFrame(
        copies = copies, score = relative_score([35.2, 34.8, 35.0]),
        sample = "Three signals"
    ),
    DataFrame(
        copies = copies, score = relative_score([37.9, 40.0, 40.0]),
        sample = "One signal"
    )
)
draw(
    data(fits) * mapping(:copies, :score, color = :sample => "Sample") *
        visual(Lines, linewidth = 2);
    axis = (
        xlabel = "Expected copies in the reaction",
        ylabel = "Score relative to the best", xscale = log10,
    ),
    legend = (position = :bottom,)
)
```

![](bhvrmpp.png){width=600px height=450px}

Three signals near cycle 35 mean about 8 copies. One signal near cycle 38 means about 1, and the two reactions without a signal are part of the evidence.
