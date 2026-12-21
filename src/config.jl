using Preferences: load_preference

public settings

# SPEC.md, Settings. The default of min_size comes from the benchmark in
# README.md: the smallest measured size at which every replaced element
# type is faster than the standard product.
const MIN_SIZE = Ref(288)
const QUIET = Ref(false)

# The environment variable wins over the preference.
setting(name) = get(ENV, "OZAKISCHEME_" * uppercase(name)) do
    return load_preference(@__MODULE__, name)
end

function setting(::Type{T}, name, default) where {T}
    value = setting(name)
    value === nothing && return default
    parsed = value isa T ? value : tryparse(T, string(value))
    parsed === nothing || return parsed
    @warn "OzakiScheme: $name = $value is not of type $T; using $default."
    return default
end

function configure!()
    MIN_SIZE[] = setting(Int, "min_size", MIN_SIZE[])
    QUIET[] = setting(Bool, "quiet", QUIET[])
    return nothing
end

settings() = (min_size = MIN_SIZE[], quiet = QUIET[])

"""
    OzakiScheme.settings()

Return the settings in effect, which were read when the package loaded:
`(min_size = 288, quiet = false)` with the defaults.

```jldoctest
julia> OzakiScheme.settings() isa @NamedTuple{min_size::Int, quiet::Bool}
true

julia> OzakiScheme.settings().min_size >= 1
true
```
"""
settings
