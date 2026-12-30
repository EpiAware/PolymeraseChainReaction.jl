@doc raw"""
Work out what a measurement by polymerase chain reaction (PCR) says about the
concentration in a sample, even when nothing is detected.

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
using Distributions: Distributions, Binomial, ContinuousUnivariateDistribution,
    DiscreteUnivariateDistribution, Distribution, Gamma, Normal, Truncated,
    censored,
    entropy, insupport, kurtosis, logccdf, logcdf, logpdf, mean, mode, params,
    partype, quantile, skewness, truncated, var
using DocStringExtensions: @template, DOCSTRING, EXPORTS, IMPORTS,
    TYPEDEF, TYPEDFIELDS, TYPEDSIGNATURES
using EpiAwareADTools: EpiAwareADTools, ccdf_ad_safe, cdf_ad_safe,
    forward_differentiated, logccdf_ad_safe, logcdf_ad_safe, logpdf_ad_safe,
    map_params, primal
using LogExpFunctions: logaddexp
using PrecompileTools: @compile_workload, @setup_workload
using Random: AbstractRNG
using ReparameterisedDistributions: reparameterise
using SpecialFunctions: logabsbinomial

# Register the standard EpiAware docstring conventions before any
# docstrings are defined (see src/docstrings.jl).
include("docstrings.jl")

export detection, detection_probability, digital_pcr, measured_concentration,
    standard_curve, when_detected
public digital_pcr_cv, unless_empty

include("on_replay.jl")
include("check_args.jl")
include("digital_pcr_distribution.jl")
include("digital_pcr.jl")
include("measured_concentration.jl")
include("unless_empty.jl")
include("truncated.jl")
include("standard_curve.jl")
include("detection.jl")
include("detection_helpers.jl")
include("precompile.jl")

end # module PolymeraseChainReaction
