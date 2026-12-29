# PolymeraseChainReaction <picture><source media="(prefers-color-scheme: dark)" srcset="docs/src/assets/logo-dark.svg"><img src="docs/src/assets/logo.svg" width="150" alt="PolymeraseChainReaction logo" align="right"></picture>

<!-- badges:start -->
| **Documentation** | **Build Status** | **Code Quality** | **License & DOI** | **Downloads** |
|:-----------------:|:----------------:|:----------------:|:-----------------:|:-------------:|
| [![Stable](https://img.shields.io/badge/docs-stable-blue.svg)](https://polymerasechainreaction.epiaware.org/stable/) [![Dev](https://img.shields.io/badge/docs-dev-blue.svg)](https://polymerasechainreaction.epiaware.org/dev/) | [![Test](https://github.com/EpiAware/PolymeraseChainReaction.jl/actions/workflows/test.yaml/badge.svg?branch=main)](https://github.com/EpiAware/PolymeraseChainReaction.jl/actions/workflows/test.yaml) [![codecov](https://codecov.io/gh/EpiAware/PolymeraseChainReaction.jl/graph/badge.svg)](https://codecov.io/gh/EpiAware/PolymeraseChainReaction.jl) [![AD](https://github.com/EpiAware/PolymeraseChainReaction.jl/actions/workflows/ad.yaml/badge.svg?branch=main)](https://github.com/EpiAware/PolymeraseChainReaction.jl/actions/workflows/ad.yaml) | [![code style: runic](https://img.shields.io/badge/code_style-%E1%9A%B1%E1%9A%A2%E1%9A%BE%E1%9B%81%E1%9A%B2-black)](https://github.com/fredrikekre/Runic.jl) [![Aqua QA](https://raw.githubusercontent.com/JuliaTesting/Aqua.jl/master/badge.svg)](https://github.com/JuliaTesting/Aqua.jl) [![JET](https://img.shields.io/badge/%E2%9C%88%EF%B8%8F%20tested%20with%20-%20JET.jl%20-%20red)](https://github.com/aviatesk/JET.jl) | [![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT) | [![Downloads](https://img.shields.io/badge/dynamic/json?url=http%3A%2F%2Fjuliapkgstats.com%2Fapi%2Fv1%2Ftotal_downloads%2FPolymeraseChainReaction&query=total_requests&label=Downloads)](https://juliapkgstats.com/pkg/PolymeraseChainReaction) [![Downloads](https://img.shields.io/badge/dynamic/json?url=http%3A%2F%2Fjuliapkgstats.com%2Fapi%2Fv1%2Fmonthly_downloads%2FPolymeraseChainReaction&query=total_requests&suffix=%2Fmonth&label=Downloads)](https://juliapkgstats.com/pkg/PolymeraseChainReaction) |

| ForwardDiff | ReverseDiff (tape) | ReverseDiff (compiled) | Enzyme forward | Enzyme reverse | Mooncake reverse | Mooncake forward |
|:---:|:---:|:---:|:---:|:---:|:---:|:---:|
| [![cov ForwardDiff](https://codecov.io/gh/EpiAware/PolymeraseChainReaction.jl/graph/badge.svg?flag=ad-forwarddiff)](https://app.codecov.io/gh/EpiAware/PolymeraseChainReaction.jl?flags%5B0%5D=ad-forwarddiff) | [![cov ReverseDiff](https://codecov.io/gh/EpiAware/PolymeraseChainReaction.jl/graph/badge.svg?flag=ad-reversediff)](https://app.codecov.io/gh/EpiAware/PolymeraseChainReaction.jl?flags%5B0%5D=ad-reversediff) | [![cov ReverseDiff compiled](https://codecov.io/gh/EpiAware/PolymeraseChainReaction.jl/graph/badge.svg?flag=ad-reversediff-compiled)](https://app.codecov.io/gh/EpiAware/PolymeraseChainReaction.jl?flags%5B0%5D=ad-reversediff-compiled) | [![cov Enzyme forward](https://codecov.io/gh/EpiAware/PolymeraseChainReaction.jl/graph/badge.svg?flag=ad-enzyme-forward)](https://app.codecov.io/gh/EpiAware/PolymeraseChainReaction.jl?flags%5B0%5D=ad-enzyme-forward) | [![cov Enzyme reverse](https://codecov.io/gh/EpiAware/PolymeraseChainReaction.jl/graph/badge.svg?flag=ad-enzyme-reverse)](https://app.codecov.io/gh/EpiAware/PolymeraseChainReaction.jl?flags%5B0%5D=ad-enzyme-reverse) | [![cov Mooncake reverse](https://codecov.io/gh/EpiAware/PolymeraseChainReaction.jl/graph/badge.svg?flag=ad-mooncake-reverse)](https://app.codecov.io/gh/EpiAware/PolymeraseChainReaction.jl?flags%5B0%5D=ad-mooncake-reverse) | [![cov Mooncake forward](https://codecov.io/gh/EpiAware/PolymeraseChainReaction.jl/graph/badge.svg?flag=ad-mooncake-forward)](https://app.codecov.io/gh/EpiAware/PolymeraseChainReaction.jl?flags%5B0%5D=ad-mooncake-forward) |
<!-- badges:end -->

Work out what a measurement by polymerase chain reaction (PCR) says about the concentration in a sample, even when nothing is detected.

## Why PolymeraseChainReaction?

- Relate the count of positive partitions that a machine reports to the concentration of the target.
- Keep samples with no positive partitions, or with all of them positive, which still say something and are often dropped.
- Treat Ct values, and concentrations with a limit of detection, in the same way as counts.
- Use each one in a model of your own, for sewage, clinical or other samples, as an ordinary Distributions.jl distribution.

## Installation

With Julia 1.13 or later:

```julia
using Pkg
Pkg.add(url = "https://github.com/EpiAware/PolymeraseChainReaction.jl")
```

With Julia 1.12, clone the repository:

```sh
git clone https://github.com/EpiAware/PolymeraseChainReaction.jl
```

Then, from the folder that holds the clone, instantiate its environment:

```julia
using Pkg
Pkg.activate("PolymeraseChainReaction.jl")
Pkg.instantiate()
```

## Getting started

The [tutorial](https://polymerasechainreaction.epiaware.org/dev/tutorials/digital-pcr/) shows what a count says about the concentration.

Digital PCR splits a sample into thousands of tiny partitions, and reports how many held any of the target, the genetic material that the laboratory looks for.
`digital_pcr` gives the distribution of that number, from the concentration in copies per microlitre.
The example also loads Distributions, AlgebraOfGraphics and CairoMakie, so add those too.

```julia
using PolymeraseChainReaction, Distributions
using AlgebraOfGraphics, CairoMakie

# 100 copies per microlitre, in 20,000 partitions of 0.00085 microlitres.
positives = digital_pcr(100, 20_000; volume = 0.00085)
quantile.(positives, (0.05, 0.95))   # 90% of counts are from 1566 to 1694
logpdf(positives, 1_620)             # how well a count of 1,620 fits

concentration = exp10.(0:0.05:4.5)
counts = digital_pcr.(concentration, 20_000; volume = 0.00085)
concentration[argmax(logpdf.(counts, 1_620))]   # 100 fits 1,620 best
expected = mean.(counts)
draw(
    data((; concentration, expected)) * mapping(:concentration, :expected) *
        visual(Lines);
    axis = (
        xlabel = "Copies per microlitre", ylabel = "Expected positives",
        xscale = log10, height = 250,
    )
)
```

![Expected positive partitions](docs/src/assets/readme-positives.png)

The dot after `digital_pcr` gives one distribution for each concentration.
The count rises with the concentration until almost every partition is positive.
Beyond that it says little about the concentration, and the sample should be diluted.
The number of partitions and their volume come from the machine.

The other measurements work in the same way: give what is in the sample, and get the distribution of what is reported.

| The laboratory reports | Use |
|:--|:--|
| Positive partitions | `digital_pcr(concentration, partitions; volume)` |
| Ct values from quantitative PCR (qPCR) | `standard_curve(copies; intercept, sd)` |
| A concentration | `measured_concentration(concentration, cv)` |
| A concentration, or the lowest one reported | `measured_concentration(concentration, cv, limit)` |
| A concentration, or 0 when it is not detected | `measured_concentration(concentration, cv, detection(limit))` |
| The same, from digital PCR with a known number of partitions | `measured_concentration(concentration, cv, detection(partitions, volume))` |

## Related packages

- [EpiSewer](https://github.com/adrian-lison/EpiSewer) by Adrian Lison and colleagues models PCR measurements of wastewater in R, and [EpiSewer.jl](https://github.com/seabbs/EpiSewer.jl) is its Julia port.
- [Wastewater.jl](https://github.com/EpiAware/Wastewater.jl) relates infections to the concentration of a target in sewage.
- [ReparameterisedDistributions.jl](https://reparameteriseddistributions.epiaware.org/stable/) builds the error in a concentration from its mean and spread.
- [CensoredDistributions.jl](https://censoreddistributions.epiaware.org/stable/) handles measurements that were rounded or cut off.

## Where to learn more

- [GitHub Repository](https://github.com/EpiAware/PolymeraseChainReaction.jl)

## Contributors

Thanks to everyone who has contributed.

<!-- ALL-CONTRIBUTORS-LIST:START - Do not remove or modify this section -->
<!-- prettier-ignore-start -->
<!-- markdownlint-disable -->
<table>
  <tbody>
    <tr>
      <td align="center" valign="top" width="14.28%"><a href="https://github.com/seabbs"><img src="https://avatars.githubusercontent.com/u/20317649?v=4" width="100px;" alt="Sam Abbott"/><br /><sub><b>Sam Abbott</b></sub></a><br /><a href="https://github.com/EpiAware/PolymeraseChainReaction.jl/commits?author=seabbs" title="code">💻</a></td>
    </tr>
  </tbody>
</table>
<!-- markdownlint-restore -->
<!-- prettier-ignore-end -->

<!-- ALL-CONTRIBUTORS-LIST:END -->

<!-- standard-sections:start -->
<!-- MANAGED by EpiAwarePackageTools.scaffold — do not edit between the
     markers. These standard sections are re-rendered on every update;
     edit the package-owned sections outside them, or CITATION.cff. -->

## Contributing

We welcome contributions and new contributors!
Please open an issue or pull request on [GitHub](https://github.com/EpiAware/PolymeraseChainReaction.jl).
This package follows [ColPrac](https://github.com/SciML/ColPrac) and is formatted with [Runic](https://github.com/fredrikekre/Runic.jl).

## How to cite

If you use PolymeraseChainReaction in your work, please cite it.
Citation metadata lives in `CITATION.cff` in the repository root, which GitHub renders as a "Cite this repository" button on the [repository page](https://github.com/EpiAware/PolymeraseChainReaction.jl).

## Code of conduct

Please note that the PolymeraseChainReaction project is released with a [Contributor Code of Conduct](https://github.com/EpiAware/.github/blob/main/CODE_OF_CONDUCT.md).
By contributing, you agree to abide by its terms.
<!-- standard-sections:end -->
