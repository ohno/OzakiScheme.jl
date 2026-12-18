using Base.ScopedValues: ScopedValue, with
using LinearAlgebra: LinearAlgebra
using MultiFloats: MultiFloats, MultiFloat

public standard

# SPEC.md, Scope: the element types replaced under `using`.
const Replaced = Union{
    MultiFloat{Float32, 2}, MultiFloat{Float32, 3}, MultiFloat{Float32, 4},
    MultiFloat{Float64, 2}, MultiFloat{Float64, 3}, MultiFloat{Float64, 4},
}

# Whether GEMM passed the exactness check when the package loaded.
const ENABLED = Ref(false)

# SPEC.md, Scope: Matrix and its strided views. StridedMatrix would also
# take the GPU arrays, which are DenseArrays and have methods of their own
# on the same functions.
const MatrixOrView{T} = Union{
    Matrix{T}, SubArray{T, 2, <:Array, <:Tuple{Vararg{Base.RangeIndex}}},
}

# A number the Ozaki scheme takes: shift and truncate! read the magnitude
# of a number from its leading limb, which holds for a normalized number
# only, not for one such as MultiFloat((0.0, 0.5)).
usable(x) = isfinite(x) && MultiFloats.isnormalized(x)

# SPEC.md, Behavior and Scope: the products the Ozaki scheme takes by their
# types and sizes. An element type such as Union{Float64x2, Float64x4} is
# not one of Replaced.
function covers(C, tA, tB, A, B)
    ENABLED[] && isconcretetype(eltype(C)) || return false
    tA in "NTC" && tB in "NTC" || return false
    p, q = size(A, tA == 'N' ? 1 : 2), size(A, tA == 'N' ? 2 : 1)
    r = size(B, tB == 'N' ? 2 : 1)
    return size(C) == (p, r) && size(B, tB == 'N' ? 1 : 2) == q &&
        min(p, q, r) >= max(MIN_SIZE[], 1)
end

# Whether the task runs inside standard(f).
const STANDARD = ScopedValue(false)

standard(f) = with(f, STANDARD => true)

const unusable = "a number that is not finite or not normalized."

# SPEC.md, Scope: why the standard implementation computes a product that
# covers takes, or nothing where the Ozaki scheme computes it. NaN and Inf
# use the standard implementation, and C is a matrix of the product where
# beta is not 0. The tests that read every number come last.
function reason(C, A, B, alpha, beta)
    STANDARD[] && return "inside OzakiScheme.standard."
    iszero(alpha) && return "α = 0."
    isfinite(alpha) && isfinite(beta) || return "α or β is not finite."
    all(usable, A) || return "the first matrix has " * unusable
    all(usable, B) || return "the second matrix has " * unusable
    iszero(beta) || all(isfinite, C) ||
        return "the matrix to update has a number that is not finite."
    return nothing
end

replaces(C, tA, tB, A, B, alpha, beta) =
    covers(C, tA, tB, A, B) && isnothing(reason(C, A, B, alpha, beta))

# The log line of a p x q x r product: what computes it.
function chosen(why, C, tA, A)
    (p, r), q = size(C), size(A, tA == 'N' ? 2 : 1)
    return "OzakiScheme: $p × $q × $r product of $(eltype(C)) by " * (
        isnothing(why) ? "the Ozaki scheme." :
            "the standard implementation: " * why
    )
end

# fallback() is the method of LinearAlgebra that the caller took over.
# With JULIA_DEBUG=OzakiScheme, every product of at least min_size logs
# one line. A smaller product neither logs nor reads STANDARD: the test of
# a log level takes as long as a 2 x 2 product.
function matmul!(fallback, C, tA, tB, A, B, alpha, beta)
    covers(C, tA, tB, A, B) || return fallback()
    why = reason(C, A, B, alpha, beta)
    @debug chosen(why, C, tA, A)
    return isnothing(why) ? ozaki!(C, tA, tB, A, B, alpha, beta) : fallback()
end

# The methods of LinearAlgebra that the methods below take over.
const Generic = Tuple{
    AbstractVecOrMat, Any, Any, AbstractVecOrMat, AbstractVecOrMat,
    Number, Number,
}
const Strided{T, V} = Tuple{
    StridedMatrix{T}, Any, Any, StridedVecOrMat{T}, StridedVecOrMat{T},
    Number, Number, V,
}

# SPEC.md, Replacement: the function that receives the methods.
@static if VERSION >= v"1.13-"
    function LinearAlgebra.mul!(
            C::MatrixOrView{T}, tA, tB, A::MatrixOrView{T},
            B::MatrixOrView{T}, alpha::Real, beta::Real,
        ) where {T <: Replaced}
        return matmul!(C, tA, tB, A, B, alpha, beta) do
            return invoke(
                LinearAlgebra.mul!, Generic, C, tA, tB, A, B, alpha, beta,
            )
        end
    end

    # Julia 1.13 sends strided matrices of one element type from `*` and
    # 3- and 5-argument `mul!` to BLAS-style wrappers, past the method
    # above; this method takes them over, as Metal.jl does for its arrays.
    function LinearAlgebra.generic_matmatmul_wrapper!(
            C::MatrixOrView{T}, tA, tB, A::MatrixOrView{T},
            B::MatrixOrView{T}, alpha::Real, beta::Real,
            val::LinearAlgebra.BlasFlag.SyrkHerkGemm,
        ) where {T <: Replaced}
        return matmul!(C, tA, tB, A, B, alpha, beta) do
            return invoke(
                LinearAlgebra.generic_matmatmul_wrapper!,
                Strided{T, typeof(val)}, C, tA, tB, A, B, alpha, beta, val,
            )
        end
    end
else
    function LinearAlgebra.generic_matmatmul!(
            C::MatrixOrView{T}, tA, tB, A::MatrixOrView{T},
            B::MatrixOrView{T}, alpha::Real, beta::Real,
        ) where {T <: Replaced}
        return matmul!(C, tA, tB, A, B, alpha, beta) do
            return invoke(
                LinearAlgebra.generic_matmatmul!, Generic,
                C, tA, tB, A, B, alpha, beta,
            )
        end
    end
end

# SPEC.md, Behavior: one line on load.
function report()
    ENABLED[] || return @warn "OzakiScheme: GEMM is not exact here; " *
        "products of MultiFloat matrices keep the standard implementation."
    QUIET[] || @info "OzakiScheme: products of Matrix{MultiFloat{T,N}} " *
        "(T = Float32, Float64; N = 2, 3, 4) use the Ozaki scheme " *
        "(mode fast, min_size $(MIN_SIZE[]))."
    return nothing
end

precompiling() = ccall(:jl_generating_output, Cint, ()) == 1

# SPEC.md, Behavior: the exactness check fails as well where GEMM throws.
function checked(check = gemm_is_exact)
    return try
        check()
    catch
        false
    end
end

# While a package that depends on this one is precompiled, nothing is
# printed, and no preference is read: Preferences.jl would record it in
# the cache of that package.
function __init__()
    ENABLED[] = checked()
    precompiling() && return nothing
    configure!()
    return report()
end

"""
    OzakiScheme

Replace dense matrix products with the Ozaki scheme. Loading the package
is all it takes: products of `Matrix{MultiFloat{T,N}}` (`T` is `Float32`
or `Float64`; `N` is 2, 3, or 4) whose smallest dimension is at least
`min_size` are computed with exact `Float64` GEMM calls.
`OzakiScheme.standard` runs code with the standard implementation, and
`OzakiScheme.settings` returns the settings.

```jldoctest
julia> using OzakiScheme, MultiFloats

julia> x = 1 + Float64x4(2)^-80;

julia> A = fill(x, 400, 400);

julia> A * A == fill(400 * x^2, 400, 400)
true
```
"""
OzakiScheme

"""
    OzakiScheme.standard(f)

Call `f()` with the standard implementation for every product and return
its value. This holds in the task that calls `standard` and in the tasks
started inside `f`, not in other tasks, and ends when `f` returns or
throws. With `JULIA_DEBUG=OzakiScheme`, a product of at least `min_size`
inside `f` logs that it is computed by the standard implementation.

```jldoctest
julia> using OzakiScheme, MultiFloats

julia> A = fill(1 + Float64x2(2)^-40, 300, 300);

julia> C0 = OzakiScheme.standard(() -> A * A);

julia> C0 == A * A
true

julia> OzakiScheme.standard() do
           return 1 + 1
       end
2
```
"""
standard
