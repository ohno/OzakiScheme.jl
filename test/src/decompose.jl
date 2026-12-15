using OzakiScheme
using Test

using MultiFloats: MultiFloats, MultiFloat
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
        # The digits are those of trunc(2^g a): within 1 of 2^g a, toward
        # zero.
        @test integer(a_prime) == truncated(limbs(a), g)
        @test abs(integer(a_prime) - shifted(a, g)) < 1
        @test abs(integer(a_prime)) <= abs(shifted(a, g))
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

# Numbers a and shifts g where the limbs truncated one by one miss
# trunc(2^g a) by 1, and the ends of the range of 2^g a.
function adversarial(::Type{T}, k) where {T}
    F = typeof(first(limbs(zero(T))))
    x = T(2)
    values = T[]
    for p in (25, 30, 54, 60, 100, 120), sign in (1, -1)
        # A lower limb of the opposite sign pulls 2^g a just below an
        # integer, below 1 where g = 0, or just below 2^(k + 1).
        push!(values, sign * (1 - x^-p), sign * (3 - x^-p), sign * (2 - x^-p))
        # A lower limb of the same sign: just above an integer.
        push!(values, sign * (3 + x^-p))
        # The second limb, 3.25 for g = 0, straddles the binary point.
        push!(values, sign * (x^60 - T(3.25) + x^-p))
        push!(values, sign * (x^20 + T(0.5) - x^-p))
    end
    # Integers, and the largest 2^g a that shift gives, 2^k (1 + 2^-24).
    for sign in (1, -1)
        push!(values, sign * (x^60 + 3), sign * (x^100 - 1))
        push!(values, sign * (T(prevfloat(F(2))) + T(eps(F)) / 4))
    end
    cases = [
        (a, g) for a in values
            for g in (0, 1, 24, 53, 100, k, k - exponent(head(a)))
    ]
    for a in values
        push!(cases, (a, only(shift(fill(a, 1, 1), k, 1))))
    end
    # 2^g underflows the lower limb: 2^1000 - 2^-1000, in its row.
    if F == Float64
        for sign in (1, -1)
            a = sign * (x^1000 - x^-1000)
            push!(cases, (a, only(shift(fill(a, 1, 1), k, 1))))
        end
    end
    push!(cases, (zero(T), 0), (zero(T), k))
    return filter(cases) do (a, g)
        return abs(shifted(a, g)) < big(2)^(k + 1)
    end
end

@testset "truncate!, adversarial, $T" for T in TYPES
    (; k, rho) = Moduli(T)
    a_prime = fill(NaN, size(rho, 1))
    for (a, g) in adversarial(T, k)
        @test MultiFloats.isnormalized(a)
        truncate!(a_prime, limbs(a), g)
        @test integer(a_prime) == trunc(BigInt, shifted(a, g))
    end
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
