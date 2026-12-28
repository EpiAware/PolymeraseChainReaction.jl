# Digital PCR

Digital PCR splits a sample into thousands of tiny partitions. A partition turns positive when it holds at least one copy of the target, the genetic material that the laboratory looks for. The machine reports how many did. This page is for anyone with such counts, and assumes you know what a probability distribution is.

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

![](fpezsnc.png){width=600px height=450px}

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

![](zkqswuf.png){width=600px height=450px}

A count of 20 leaves a wide range of concentrations, because chance decides how many copies were drawn. The two larger counts each fix the concentration closely.

## The concentration in the original sample

The concentration is that of the liquid in the partitions. If the sample was diluted first, multiply that in before calling `digital_pcr`.

```julia
in_sample = 5_000.0     # copies per microlitre
dilution = 1 / 50       # one part of sample in 50
positives = digital_pcr(in_sample * dilution, partitions; volume)
quantile.(positives, (0.05, 0.95))
```

```ansi
(1566, 1694)
```

The sample holds 5,000 copies per microlitre, where the count has almost levelled off. Diluted 50 times it gives about 1,600 positives, where the count still rises with the concentration.
