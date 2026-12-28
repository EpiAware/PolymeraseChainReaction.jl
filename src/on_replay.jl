# `f(d, x)`, where `f` chooses a formula by the values it is given.
#
# A compiled ReverseDiff tape would keep the choice made where it was recorded,
# so there the call is one node, which chooses again on every replay. A number
# on a tape is not held in plain bits. Every other backend differentiates `f`
# as it is, which is far quicker than the rule for one node.
function _on_replay(f::F, d, x) where {F}
    isbits(d) && isbits(x) && return f(d, x)
    return forward_differentiated(f, d, x)
end

# The same for `f` of plain numbers.
struct _Numbers{V <: Tuple}
    values::V
end
function EpiAwareADTools.map_params(f, d::_Numbers)
    return _Numbers(map(v -> v isa Integer ? v : f(v), d.values))
end
@inline function _in_one_step(f::F, x, others::Vararg{Any, N}) where {F, N}
    isbits(x) && isbits(others) && return f(x, others...)
    return forward_differentiated(
        (d, x) -> f(x, d.values...), _Numbers(others), x
    )
end
