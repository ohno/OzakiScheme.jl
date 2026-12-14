# Reference values, shared with benchmark/matmul.jl: exact products in
# BigFloat, and the standard product even where OzakiScheme replaces it.

using LinearAlgebra: LinearAlgebra
using MultiFloats: MultiFloat

# Exponents of the lowest and the highest bit of x.
function lowbit(x)
    r = Rational{BigInt}(x)
    return isone(denominator(r)) ? trailing_zeros(numerator(r)) :
        -trailing_zeros(denominator(r))
end
highbit(x) = exponent(x)

# The precision that holds every product and partial sum of a * b exactly:
# all are multiples of 2^(low(a) + low(b)) below q * 2^(high(a) + high(b) + 2).
function exact_precision(a, b)
    a, b = filter(!iszero, a), filter(!iszero, b)
    (isempty(a) || isempty(b)) && return 64
    low = minimum(lowbit, a) + minimum(lowbit, b)
    high = maximum(highbit, a) + maximum(highbit, b) + 2
    return high - low + ndigits(length(a), base = 2) + 1
end

# The exact product C = A * B and G = |A| * |B| in BigFloat.
function exact(A::AbstractMatrix, B::AbstractMatrix)
    return setprecision(BigFloat, exact_precision(A, B)) do
        A, B = big.(A), big.(B)
        return A * B, abs.(A) * abs.(B)
    end
end

# The same for one element: a row of A and a column of B.
function exact(a::AbstractVector, b::AbstractVector)
    return setprecision(BigFloat, exact_precision(a, b)) do
        a, b = big.(a), big.(b)
        return sum(a .* b), sum(abs.(a) .* abs.(b))
    end
end

# SPEC.md, Modes: err = max |Chat - C| / (eps(T) * (|A||B|)), where C is
# the exact value and T the output element type.
function err(Chat::AbstractArray{T}, C, G) where {T}
    return setprecision(BigFloat, 4096) do
        d = abs.(big.(Chat) .- C)
        # 0 / 0 = 0 where (|A||B|)ij = 0 and the element is exact; a NaN in
        # Chat stays a NaN.
        e = @. ifelse(iszero(G) & iszero(d), zero(d), d / (big(eps(T)) * G))
        return Float64(maximum(e))
    end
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

# The integer with the digits Z: sum(Z[c] * 2^(w * (c - 1))).
integer(Z, w = 24) = sum(BigInt(Z[c]) << (w * (c - 1)) for c in eachindex(Z))

# trunc(2^g a) limb by limb in exact arithmetic, for the limbs a of one
# number: an element of the A' of Algorithm 1 of [2].
truncated(a::Tuple, g) =
    sum(trunc(BigInt, Rational{BigInt}(limb) * (big(2) // 1)^g) for limb in a)
