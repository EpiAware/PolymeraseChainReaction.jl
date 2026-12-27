@doc raw"""
Laboratory measurements by polymerase chain reaction (PCR), built from
Distributions.jl objects.

# Examples

```julia
using PolymeraseChainReaction, Distributions
positives = digital_pcr(100, 20_000; volume = 0.00085)
logpdf(positives, 1_620)
```
"""
module PolymeraseChainReaction

# Module-scope `using` and `import` statements live here, not in the
# included files.
using Distributions: Distributions, Binomial, DiscreteUnivariateDistribution,
    Distribution, Gamma, censored, entropy, insupport, kurtosis, logcdf,
    logpdf, mean, mode, quantile, skewness, var
using DocStringExtensions: @template, DOCSTRING, EXPORTS, IMPORTS,
    TYPEDEF, TYPEDFIELDS, TYPEDSIGNATURES
using EpiAwareADTools: EpiAwareADTools, ccdf_ad_safe, cdf_ad_safe,
    forward_differentiated, logccdf_ad_safe, logcdf_ad_safe
using PrecompileTools: @compile_workload, @setup_workload
using Random: AbstractRNG
using ReparameterisedDistributions: reparameterise
using SpecialFunctions: logabsbinomial

# Register the standard EpiAware docstring conventions before any
# docstrings are defined (see src/docstrings.jl).
include("docstrings.jl")

export digital_pcr, measured_concentration

include("digital_pcr_distribution.jl")
include("digital_pcr.jl")
include("measured_concentration.jl")
include("precompile.jl")

end # module PolymeraseChainReaction
