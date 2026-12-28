# At invalid parameters nothing lies inside the bounds of `truncated`, and
# Distributions takes -Inf from -Inf. The score is -Inf there too.
function Distributions.logpdf(
        d::Truncated{<:Union{DigitalPCR, UnlessEmpty}}, x::Real
    )
    score = invoke(logpdf, Tuple{Truncated, Real}, d, x)
    return _in_one_step(_nan_to_minus_inf, score)
end
_nan_to_minus_inf(x) = isnan(x) ? oftype(x, -Inf) : x
