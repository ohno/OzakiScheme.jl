# Test matrices, shared with benchmark/matmul.jl. Nothing here multiplies
# matrices of the tested element types, so the matrices are the same with
# and without OzakiScheme loaded.

using LinearAlgebra: I, qr
using MultiFloats: MultiFloat
using StableRNGs: StableRNG

const TYPES = [MultiFloat{F, N} for F in (Float32, Float64) for N in 2:4]

# A uniform random number in [0, 1) with random bits in every limb.
uniform(rng, ::Type{T}) where {T} =
    sum(T(rand(rng)) * T(2.0^(-53l)) for l in 0:3)

# The φ-series of [2], section 4.1: (rand - 0.5) * exp(φ * randn).
phi_matrix(rng, ::Type{T}, m, n, phi) where {T} = [
    (uniform(rng, T) - T(0.5)) * T(exp(phi * randn(rng)))
        for _ in 1:m, _ in 1:n
]

# A product with a prescribed condition number: every element of
# [P P] * [Q; R / cond - Q] cancels to about 1 / cond of (|A||B|)ij.
function cancelling(rng, ::Type{T}, n, cond) where {T}
    P = phi_matrix(rng, T, n, n ÷ 2, 0.5)
    Q = phi_matrix(rng, T, n ÷ 2, n, 0.5)
    R = phi_matrix(rng, T, n ÷ 2, n, 0.5)
    return [P P], [Q; R ./ T(cond) .- Q]
end

# An orthogonal matrix to the precision of T, for X'X - I: three
# Newton-Schulz steps in BigFloat from the Q of a Float64 QR.
function orthogonal(rng, ::Type{T}, n) where {T}
    return setprecision(BigFloat, 512) do
        X = big.(Matrix(qr(randn(rng, n, n)).Q))
        for _ in 1:3
            X = X * (3I - X' * X) / 2
        end
        return T.(X)
    end
end

# The accuracy test matrices of SPEC.md, Tests: name => (A, B).
function accuracy_matrices(::Type{T}, n = 64) where {T}
    rng = StableRNG(20261214)
    cases = Pair{String, Any}[]
    for phi in (0.5, 1.0, 2.0, 3.0, 4.0)
        A, B = phi_matrix(rng, T, n, n, phi), phi_matrix(rng, T, n, n, phi)
        push!(cases, "phi = $phi" => (A, B))
    end
    # A long inner dimension, across two block boundaries (2048 and 4096).
    for phi in (0.5, 4.0)
        A = phi_matrix(rng, T, 8, 4100, phi)
        B = phi_matrix(rng, T, 4100, 8, phi)
        push!(cases, "phi = $phi, 8 x 4100 x 8" => (A, B))
    end
    for bits in (precision(T) ÷ 2, precision(T))
        push!(cases, "cond = 2^$bits" => cancelling(rng, T, n, 2.0^bits))
    end
    return cases
end

# The phi-series at sizes that are replaced by default: name => (A, B).
# phi = 4 decides the number of moduli, and its hardest elements vary much
# from one matrix to the next, so it is drawn six times and at larger n.
# Draws 673 at n = 256 and 1107 at n = 352 are the hardest of the first
# 1500: there Float64x4 needs its 23rd modulus.
function large_matrices(::Type{T}) where {T}
    draws = [(256, phi, 1) for phi in (0.5, 1.0, 2.0, 3.0)]
    append!(draws, [(256, 4.0, seed) for seed in (1:6..., 673)])
    append!(draws, [(352, 4.0, 1107), (1024, 4.0, 1), (2048, 4.0, 1)])
    return map(draws) do (n, phi, seed)
        rng = StableRNG(1000 * n + round(Int, 100 * phi) + seed)
        A, B = phi_matrix(rng, T, n, n, phi), phi_matrix(rng, T, n, n, phi)
        return "phi = $phi, n = $n, draw $seed" => (A, B)
    end
end
