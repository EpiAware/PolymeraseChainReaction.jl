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
