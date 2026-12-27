@doc raw"""
Laboratory measurements by polymerase chain reaction (PCR), built from
Distributions.jl objects and EpiAware packages.

# Examples

```julia
using PolymeraseChainReaction
```
"""
module PolymeraseChainReaction

# Module-scope `using` and `import` statements live here, not in the
# included files.
using DocStringExtensions: @template, DOCSTRING, EXPORTS, IMPORTS,
    TYPEDEF, TYPEDFIELDS, TYPEDSIGNATURES

# Register the standard EpiAware docstring conventions before any
# docstrings are defined (see src/docstrings.jl).
include("docstrings.jl")

end # module PolymeraseChainReaction
