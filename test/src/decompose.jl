using OzakiScheme
using Test

using MultiFloats: MultiFloat
using OzakiScheme: Moduli, head, limbs, residues, shift, symmod, truncate!
using StableRNGs: StableRNG

include(joinpath(@__DIR__, "..", "matrices.jl"))
include(joinpath(@__DIR__, "..", "reference.jl"))

# 2^g a in exact arithmetic.
shifted(a, g) = Rational{BigInt}(a) * (big(2) // 1)^g

@testset "limbs, $F x $N" for F in (Float32, Float64), N in 2:4
    x = uniform(StableRNG(1), MultiFloat{F, N})
    @test limbs(x) isa NTuple{N, F}
    @test sum(big, limbs(x)) == big(x)
    @test head(x) === Float64(first(limbs(x)))
end

@testset "shift, $T, dims = $dims" for T in TYPES, dims in 1:2
    rng = StableRNG(2)
    k = Moduli(T).k
    A = phi_matrix(rng, T, 20, 30, 4.0)
    # Rows and columns at the ends of the exponent range, and zero ones.
    far = first(limbs(zero(T))) isa Float32 ? 100 : 900
    A[2, :] .*= T(2.0)^far
    A[:, 3] .*= T(2.0)^-far
    A[5, :] .= 0
    A[:, 7] .= 0
    d = shift(A, k, dims)
    @test d isa Vector{Int} && length(d) == size(A, dims)
    for (l, a) in enumerate(eachslice(A; dims))
        iszero(a) && (@test d[l] == 0; continue)
        # 2^(k - 1) <= ||2^d a||_2 <= 2^k for the leading limbs. The lower
        # limbs change the square of the norm by at most 2^-23 of it, and
        # the rounding of the sum of 30 squares by 2^-47.
        n = sum(x -> shifted(x, d[l])^2, a)
        @test big(2)^(2k - 2) * (1 - 2.0^-22) <= n <= big(2)^2k * (1 + 2.0^-22)
    end
    @test shift(zeros(T, 0, 3), k, dims) == zeros(Int, dims == 1 ? 0 : 3)
end

@testset "truncate!, $T" for T in TYPES
    rng = StableRNG(3)
    (; k, rho) = Moduli(T)
    a_prime = fill(NaN, size(rho, 1))
    for _ in 1:2000
        a = (uniform(rng, T) - T(0.5)) * T(exp(4 * randn(rng)))
        # From |2^g a| < 2^(k + 1), the largest that occurs, down to numbers
        # whose lower limbs, or all limbs, are below 1.
        below = rand(rng, (0, 0, 1, 2, 30, 60, k - 5, k + 5))
        g = k - exponent(head(a)) - below
        @test truncate!(a_prime, limbs(a), g) === a_prime
        # The digits are those of trunc(2^g a), truncated limb by limb,
        # which is within 2 of 2^g a.
        @test integer(a_prime) == truncated(limbs(a), g)
        @test abs(integer(a_prime) - shifted(a, g)) < 2
    end
    # Exactness: nothing is lost when 2^g a is an integer. The decomposed
    # values sum to the input.
    for _ in 1:2000
        a = T(Float64(rand(rng, Int32)))
        g = rand(rng, 0:(k - 31))
        @test integer(truncate!(a_prime, limbs(a), g)) == shifted(a, g)
    end
    @test iszero(truncate!(a_prime, limbs(zero(T)), k))
end

@testset "residues, $T, dims = $dims" for T in TYPES, dims in 1:2
    rng = StableRNG(4)
    moduli = Moduli(T)
    m = BigInt.(moduli.m)
    A = phi_matrix(rng, T, 7, 9, 4.0)
    A[3, 4] = 0
    A_t, d = residues(A, moduli, dims)
    @test size(A_t) == (7, 9, length(m))
    @test d == shift(A, moduli.k, dims)
    # Lines 2-5 of Algorithm 1 in exact arithmetic: A' = trunc(2^d A), and
    # its symmetric residues (1).
    A_prime = [
        truncated(limbs(A[i, j]), d[dims == 1 ? i : j])
            for i in axes(A, 1), j in axes(A, 2)
    ]
    @test all(A_t[:, :, t] == symmod.(A_prime, m[t]) for t in eachindex(m))
    @test all(abs.(A_prime) .< big(2)^(moduli.k + 1))
end
