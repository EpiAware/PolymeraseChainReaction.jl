# Digital PCR

Digital PCR splits a sample into thousands of tiny partitions. A partition turns positive when it holds at least one copy of the target, the genetic material that the laboratory looks for. The machine reports how many did. This page is for anyone with such counts, and assumes you know what a probability distribution is. Besides PolymeraseChainReaction it loads Distributions, CairoMakie, AlgebraOfGraphics and DataFramesMeta.

## The count levels off

At low concentrations each copy lands in a partition of its own. At high ones many share a partition, so the count rises more slowly and ends at the number of partitions.

```julia
using PolymeraseChainReaction, Distributions
using CairoMakie, AlgebraOfGraphics, DataFramesMeta

partitions = 20_000
volume = 0.00085      # microlitres in each partition
concentrations = exp10.(0:0.05:4.5)
counts = digital_pcr.(concentrations, partitions; volume)
draw(
    data(DataFrame(copies = concentrations, positives = mean.(counts))) *
        mapping(:copies, :positives) * visual(Lines, linewidth = 2);
    axis = (
        xlabel = "Copies per microlitre", ylabel = "Expected positives",
        xscale = log10,
    )
)
```

![](nijlmxb.png){width=600px height=450px}

Above about 5,000 copies per microlitre almost every partition is positive. The count then says little about the concentration, and the sample should be diluted.

## What one count says

Scoring one count at many concentrations shows which of them fit it. Here three samples gave 20, 1,620 and 15,000 positive partitions.

```julia
fine = exp10.(-1:0.002:4)
function relative_score(count)
    scores = logpdf.(digital_pcr.(fine, partitions; volume), count)
    return exp.(scores .- maximum(scores))
end
score_df = vcat(
    (
        DataFrame(
            copies = fine, score = relative_score(k), count = string(k)
        ) for k in (20, 1_620, 15_000)
    )...
)
draw(
    data(score_df) *
        mapping(
        :copies, :score,
        color = :count => sorter("20", "1620", "15000") => "Positives"
    ) * visual(Lines, linewidth = 2);
    axis = (
        xlabel = "Copies per microlitre", ylabel = "Score relative to the best",
        xscale = log10,
    ),
    legend = (position = :bottom,)
)
```

![](qwitvzt.png){width=600px height=450px}

A count of 20 leaves a wide range of concentrations, because chance decides how many copies were drawn. The two larger counts each fix the concentration closely.

## The concentration in the original sample

The concentration is that of the liquid in the partitions. If the sample was diluted first, multiply that in before calling `digital_pcr`.

```julia
in_sample = 5_000.0     # copies per microlitre
dilution = 1 / 50       # one part of sample in 50
twice = [in_sample, 2 * in_sample]
dilution_df = DataFrame(
    copies = repeat(string.(Int.(twice)), 2),
    sample = repeat(["Undiluted", "Diluted 50 times"], inner = 2),
    positives = mean.(
        digital_pcr.([twice; twice .* dilution], partitions; volume)
    )
)
draw(
    data(dilution_df) *
        mapping(
        :copies => sorter(string.(Int.(twice))), :positives,
        col = :sample => sorter("Undiluted", "Diluted 50 times")
    ) * visual(BarPlot);
    axis = (
        xlabel = "Copies per microlitre of sample",
        ylabel = "Expected positives",
    )
)
```

![](ixzmxtb.png){width=600px height=450px}

Undiluted, twice the concentration adds only about 1% to the count, as almost every partition is already positive. Diluted 50 times it gives nearly twice the count, which tells the two apart.
