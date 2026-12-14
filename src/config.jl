using Preferences: load_preference

# SPEC.md, Settings. The default of min_size comes from the benchmark in
# README.md: the smallest measured size at which every replaced element
# type is faster than the standard product.
const MIN_SIZE = Ref(352)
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
