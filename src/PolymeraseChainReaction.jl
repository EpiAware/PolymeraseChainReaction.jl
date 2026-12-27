@doc raw"""
Laboratory measurements by polymerase chain reaction (PCR), built from
Distributions.jl objects.

# Examples

```julia
using PolymeraseChainReaction, Distributions
positives = digital_pcr(100; partitions = 20_000, volume = 0.00085)
logpdf(positives, 1_620)
```
"""
module PolymeraseChainReaction

# Module-scope `using` and `import` statements live here, not in the
# included files.
using Distributions: Binomial, logpdf
using DocStringExtensions: @template, DOCSTRING, EXPORTS, IMPORTS,
    TYPEDEF, TYPEDFIELDS, TYPEDSIGNATURES
using PrecompileTools: @compile_workload, @setup_workload

# Register the standard EpiAware docstring conventions before any
# docstrings are defined (see src/docstrings.jl).
include("docstrings.jl")

export digital_pcr

include("digital_pcr.jl")
include("precompile.jl")

end # module PolymeraseChainReaction
