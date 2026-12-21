using OzakiScheme
using Test

using OzakiScheme: MODULI, blocklength, gemm, gemm_exact, gemm_is_exact, h
using StableRNGs: StableRNG

# Residues within |a| <= (m_t - 1) / 2, one matrix per modulus.
random_residues(rng, moduli, p, q) = Float64[
    rand(rng, (-(Int(m) - 1) ÷ 2):((Int(m) - 1) ÷ 2))
        for _ in 1:p, _ in 1:q, m in moduli.m
]

# The exact product of integer matrices, by the generic product of
# LinearAlgebra on BigInt.
exactly(A, B) = BigInt.(A) * BigInt.(B)

# Whether C_t is the exact product of A_t and B_t for every modulus.
exact_products(C_t, A_t, B_t) = all(
    C_t[:, :, t] == exactly(A_t[:, :, t], B_t[:, :, t]) for t in axes(C_t, 3)
)

@testset "exact integer kernel" begin
    rng = StableRNG(1)
    A, B = rand(rng, -9:9, 4, 6), rand(rng, -9:9, 6, 5)
    @test gemm_exact(A, B) == A * B
    @test gemm_exact(Float64.(A), Float64.(B)) == A * B
    @test_throws InexactError gemm_exact([0.5;;], [1.0;;])
end

@testset "GEMM at the limit of the bit budget" begin
    @test gemm_is_exact()
    rng = StableRNG(2)
    moduli = MODULI[3]
    # Every product is h^2 or -h^2: the sums reach blocklength * h^2.
    A_t = fill(Float64(h), 3, blocklength, 3)
    B_t = Float64[(-1)^j * h for _ in 1:blocklength, j in 1:4, _ in 1:3]
    C_t = gemm('N', 'N', A_t, B_t, moduli)
    @test maximum(abs, C_t) == blocklength * h^2 > 2.0^52
    @test exact_products(C_t, A_t, B_t)
    # Two blocks at the limit: the reduced sum of the first block, at most
    # h + 2, and blocklength products of h^2 more.
    A_t = fill(Float64(h), 2, 2 * blocklength, 3)
    B_t = fill(Float64(h), 2 * blocklength, 2, 3)
    C_t = gemm('N', 'N', A_t, B_t, moduli)
    X = 2 * blocklength * big(h)^2
    @test all(
        all(iszero, mod.(big.(C_t[:, :, t]) .- X, big(moduli.m[t])))
            for t in 1:3
    )
    @test 2.0^52 < maximum(abs, C_t) <= blocklength * h^2 + h + 2 < 2^53
    # An empty inner dimension: the empty sum.
    @test gemm('N', 'N', zeros(3, 0, 3), zeros(0, 4, 3), moduli) ==
        zeros(3, 4, 3)
    # Random residues of full size.
    A_t = random_residues(rng, moduli, 5, blocklength)
    B_t = random_residues(rng, moduli, blocklength, 6)
    C_t = gemm('N', 'N', A_t, B_t, moduli)
    @test exact_products(C_t, A_t, B_t)
end

@testset "blocks of the inner dimension, q = $q, b = $b" for (q, b) in (
        (2 * blocklength + 3, blocklength), (blocklength + 1, blocklength),
        (23, 7), (21, 7), (5, 7),
    )
    rng = StableRNG(3)
    moduli = MODULI[4]
    A_t = random_residues(rng, moduli, 3, q)
    B_t = random_residues(rng, moduli, q, 4)
    C_t = gemm('N', 'N', A_t, B_t, moduli, b)
    for t in eachindex(moduli.m)
        m = Int(moduli.m[t])
        C_exact = exactly(A_t[:, :, t], B_t[:, :, t])
        # Reduced between blocks: congruent, and within the budget.
        @test all(mod.(BigInt.(C_t[:, :, t]) .- C_exact, m) .== 0)
        @test maximum(abs, C_t[:, :, t]) <= big(b) * h^2 + h + 2
        q <= b && @test C_t[:, :, t] == C_exact
    end
end

@testset "transposes, tA = $tA, tB = $tB" for tA in "NTC", tB in "NTC"
    rng = StableRNG(4)
    moduli = MODULI[2]
    op(t, X) = t == 'N' ? X : permutedims(X, (2, 1, 3))
    A_t = random_residues(rng, moduli, 3, 9)
    B_t = random_residues(rng, moduli, 9, 4)
    C_t = gemm(tA, tB, op(tA, A_t), op(tB, B_t), moduli, 4)
    @test C_t == gemm('N', 'N', A_t, B_t, moduli, 4)
end
