using LinearAlgebra: LinearAlgebra
using MultiFloats: MultiFloats, MultiFloat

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

# SPEC.md, Behavior and Scope: the products the Ozaki scheme computes. An
# element type such as Union{Float64x2, Float64x4} is not one of Replaced,
# and C is a matrix of the product where beta is not 0.
function replaces(C, tA, tB, A, B, alpha, beta)
    ENABLED[] && isconcretetype(eltype(C)) || return false
    tA in "NTC" && tB in "NTC" || return false
    p, q = size(A, tA == 'N' ? 1 : 2), size(A, tA == 'N' ? 2 : 1)
    r = size(B, tB == 'N' ? 2 : 1)
    return size(C) == (p, r) && size(B, tB == 'N' ? 1 : 2) == q &&
        min(p, q, r) >= max(MIN_SIZE[], 1) &&
        !iszero(alpha) && isfinite(alpha) &&
        (iszero(beta) || isfinite(beta) && all(isfinite, C)) &&
        all(usable, A) && all(usable, B)
end

matmul!(standard, C, tA, tB, A, B, alpha, beta) =
    replaces(C, tA, tB, A, B, alpha, beta) ?
    ozaki!(C, tA, tB, A, B, alpha, beta) : standard()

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
is the whole interface: products of `Matrix{MultiFloat{T,N}}` (`T` is
`Float32` or `Float64`; `N` is 2, 3, or 4) whose smallest dimension is at
least `min_size` are computed with exact `Float64` GEMM calls.

```jldoctest
julia> using OzakiScheme, MultiFloats

julia> x = 1 + Float64x4(2)^-80;

julia> A = fill(x, 400, 400);

julia> A * A == fill(400 * x^2, 400, 400)
true
```
"""
OzakiScheme
