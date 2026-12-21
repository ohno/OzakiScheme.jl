using LinearAlgebra: BLAS

# Columns (dims = 2) or rows (dims = 1) K of the residues of modulus t.
inner(X, dims, K, t) = dims == 1 ? view(X, K, :, t) : view(X, :, K, t)

# Line 6 of Algorithm 1: C_t = op(A_t) op(B_t) for every modulus with FP64
# GEMM (section 3.2 of [2]), in blocks K of the inner dimension. By the
# choice of blocklength every product and partial sum fits 53 bits, so
# GEMM is exact, and C_t is reduced mod m_t between blocks.
function gemm(tA, tB, A_t, B_t, moduli::Moduli, b = blocklength)
    (; m, minv) = moduli
    dA, dB = tA == 'N' ? 2 : 1, tB == 'N' ? 1 : 2
    p, q, r = size(A_t, 3 - dA), size(A_t, dA), size(B_t, 3 - dB)
    C_t = Array{Float64}(undef, p, r, length(m))
    iszero(q) && fill!(C_t, 0.0)        # the empty sum
    for t in eachindex(m), k in 1:b:q
        K = k:min(k + b - 1, q)
        C = view(C_t, :, :, t)
        k == 1 || (C .= symmod.(C, m[t], minv[t]))
        BLAS.gemm!(
            tA, tB, 1.0, inner(A_t, dA, K, t), inner(B_t, dB, K, t),
            Float64(k != 1), C,
        )
    end
    return C_t
end

# The exact integer kernel: the same product in Int128.
function gemm_exact(A::AbstractMatrix, B::AbstractMatrix)
    C = zeros(Int128, size(A, 1), size(B, 2))
    for j in axes(B, 2), k in axes(B, 1), i in axes(A, 1)
        C[i, j] += Int128(A[i, k]) * Int128(B[k, j])
    end
    return C
end

# SPEC.md, Behavior: the exactness check of GEMM, on residues at the limit
# of the bit budget: sums of blocklength products of about h^2.
function gemm_is_exact()
    A = [Float64(h - k % 2) for i in 1:2, k in 1:blocklength]
    B = [(-1.0)^j * (h - k % 3) for k in 1:blocklength, j in 1:2]
    return BLAS.gemm('N', 'N', A, B) == gemm_exact(A, B)
end
