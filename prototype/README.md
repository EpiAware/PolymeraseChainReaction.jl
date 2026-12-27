# Prototype, for reference only

This is the code behind the examples in [ProjectProposals#27](https://github.com/EpiAware/ProjectProposals/issues/27).
It is not package code, and this branch is not meant to be merged.
It is terse, has no tests or docstrings, and does not follow our style.

It covers the laboratory only: from an amount in a sample to what the machine reports, and back.
It ran on Distributions alone, on 24 December 2026.

The names here are types, such as `StandardCurve`.
The plan since then is lower case functions, such as `standard_curve(copies; ...)`, that return the distribution of a reading.
