# Reference values, shared with benchmark/matmul.jl: exact products in
# Rational{BigInt}, and the standard product even where OzakiScheme
# replaces it.

using LinearAlgebra: LinearAlgebra, dot
using MultiFloats: MultiFloat

# Every finite float, and so every MultiFloat, is a Rational{BigInt}
# exactly; MultiFloats.jl converts a MultiFloat limb by limb.
const Exact = Rational{BigInt}

# The exact product C = A * B and G = |A| * |B|, by the generic product of
# LinearAlgebra on exact numbers.
function exact(A::AbstractMatrix, B::AbstractMatrix)
    A, B = Exact.(A), Exact.(B)
    return A * B, abs.(A) * abs.(B)
end

# The same for one element: a row of A and a column of B.
function exact(a::AbstractVector, b::AbstractVector)
    a, b = Exact.(a), Exact.(b)
    return dot(a, b), dot(abs.(a), abs.(b))
end

# SPEC.md, Modes: err = max |Chat - C| / (eps(T) * (|A||B|)), where C is
# the exact value and T the output element type, in exact arithmetic. A NaN
# or Inf in Chat gives NaN.
function err(Chat::AbstractArray{T}, C, G) where {T}
    all(isfinite, Chat) || return NaN
    d = abs.(Exact.(Chat) .- C)
    # 0 / 0 = 0 where (|A||B|)ij = 0 and the element is exact.
    e = (iszero(x) ? x : x / (Exact(eps(T)) * g) for (x, g) in zip(d, G))
    return Float64(maximum(e))
end

# The standard product C = op(A) * op(B) * alpha + C * beta of
# LinearAlgebra, whether or not OzakiScheme replaces it.
function standard!(C, tA, tB, A, B, alpha = true, beta = false)
    return invoke(
        LinearAlgebra.generic_matmatmul!,
        Tuple{
            AbstractVecOrMat, Any, Any, AbstractVecOrMat, AbstractVecOrMat,
            Number, Number,
        },
        C, tA, tB, A, B, alpha, beta,
    )
end
standard(A, B) = standard!(similar(A, size(A, 1), size(B, 2)), 'N', 'N', A, B)

# The limbs of C: isequal(bits(C), bits(D)) holds when C and D are bitwise
# identical.
bits(C::AbstractArray{MultiFloat{F, N}}) where {F, N} = reinterpret(F, C)

# The integer with the digits Z in base 2^24.
integer(Z) = evalpoly(big(2)^24, BigInt.(Z))

# 2^g x in exact arithmetic.
shifted(x, g) = Exact(x) * (big(2) // 1)^g

# trunc(2^g a) in exact arithmetic, where a is the value of the limbs of
# one number, their sum: an element of the A' of Algorithm 1 of [2].
truncated(a::Tuple, g) = trunc(BigInt, shifted(sum(Exact, a), g))
