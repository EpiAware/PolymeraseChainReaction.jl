# What each constructor accepts, and what it does with anything else.
_from_0(x) = x >= 0 && isfinite(x)
_above_0(x) = x > 0 && isfinite(x)

# Arrays need a dot after the function's name. The types alone decide this.
_refuse_arrays(name) = nothing
_refuse_arrays(name, number, others...) = _refuse_arrays(name, others...)
@noinline function _refuse_arrays(name, ::AbstractArray, others...)
    throw(
        ArgumentError(
            "$name takes one number for each argument. For several, put a " *
                "dot after its name, as in $name.(...), where arguments " *
                "before the semicolon can be arrays and each keyword is " *
                "one number for all of them"
        )
    )
end

@noinline function _throw_outside(message)
    throw(
        ArgumentError(
            message * ". In a fit, where a sampler can try such a value, " *
                "check_args = false scores it as -Inf"
        )
    )
end

# With `check_args = false`, `f` of the arguments, or `NaN` where `valid` does
# not hold for them. Each distribution scores a `NaN` as -Inf, and has the same
# type either way. The numbers to store are worked out in here, as a `NaN` that
# is multiplied later leaves a `NaN` in the gradient.
function _or_nan(f::F, valid::V, x, others::Vararg{Any, N}) where {F, V, N}
    return _in_one_step(_OrNaN(f, valid), x, others...)
end
struct _OrNaN{F, V} <: Function
    f::F
    valid::V
end
@inline function (g::_OrNaN)(x, others::Vararg{Any, N}) where {N}
    # The sum is there for its type alone.
    T = typeof(float(+(x, others...)))
    g.valid(x, others...) || return convert(T, NaN)
    return convert(T, _apart(g.f, x, others...))
end
# Not inlined, or the compiler works `f` out before the check, and Enzyme then
# gives `NaN` for an infinite argument.
@noinline _apart(f::F, args::Vararg{Any, N}) where {F, N} = f(args...)
