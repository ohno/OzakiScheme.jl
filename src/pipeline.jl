using MultiFloats: MultiFloat

# SPEC.md, Modes: the number of moduli of :fast, the smallest that meets
# its row on every accuracy test matrix, of sizes up to 2048
# (test/src/pipeline.jl).
nmoduli(::Type{MultiFloat{Float32, 2}}) = 8
nmoduli(::Type{MultiFloat{Float32, 3}}) = 10
nmoduli(::Type{MultiFloat{Float32, 4}}) = 12
nmoduli(::Type{MultiFloat{Float64, 2}}) = 13
nmoduli(::Type{MultiFloat{Float64, 3}}) = 18
nmoduli(::Type{MultiFloat{Float64, 4}}) = 23

Moduli(::Type{T}) where {T} = MODULI[nmoduli(T)]

# Lines 1-5 of Algorithm 1: the residues of A' = trunc(D op(A)) and
# B' = trunc(op(B) E), and the shifts d and e.
function decompose(tA, tB, A, B, moduli)
    A_t, d = residues(A, moduli, tA == 'N' ? 1 : 2)
    # A' * A and A * A': B' is the transpose of A', with the same shifts.
    A === B && (tA == 'N') != (tB == 'N') && return A_t, A_t, d, d
    B_t, e = residues(B, moduli, tB == 'N' ? 2 : 1)
    return A_t, B_t, d, e
end

# Algorithm 1 of [2] with FP64 GEMM (section 3.2):
# C = op(A) op(B) alpha + C beta.
function ozaki!(C, tA, tB, A, B, alpha, beta, moduli = Moduli(eltype(C)))
    A_t, B_t, d, e = decompose(tA, tB, A, B, moduli)        # lines 1-5
    C_t = gemm(tA, tB, A_t, B_t, moduli)                    # line 6
    return reconstruct!(C, C_t, d, e, alpha, beta, moduli)  # lines 7-11
end
