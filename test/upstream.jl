# The tests of other packages and of the standard library, included from
# the installed files, each file in a new module that provides what it
# expects.

using StableRNGs: StableRNG

# A module in which rand and randn draw from StableRNG(seed), not from the
# global RNG, whose streams may change with the version of Julia.
function upstream(seed)
    m, rng = Module(:Upstream), StableRNG(seed)
    Base.eval(m, :(rand(x...) = $(Base.rand)($rng, x...)))
    Base.eval(m, :(randn(x...) = $(Base.randn)($rng, x...)))
    return m
end

# Includes test/<file> of `package` in m, each top-level expression ex as
# edit(ex).
function include_test(m, package, file, edit = identity)
    return Base.include(edit, m, joinpath(pkgdir(package), "test", file))
end

# The definitions of test/runtests.jl of MultiFloats.jl (_MF_TYPES, ...),
# without the test files it includes.
noinclude(ex) =
    Meta.isexpr(ex, :call) && ex.args[1] === :include ? nothing : ex
