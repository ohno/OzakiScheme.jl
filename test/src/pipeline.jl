using OzakiScheme
using Test

using LinearAlgebra: I, issymmetric
using MultiFloats: MultiFloats, MultiFloat
using OzakiScheme: MODULI, Moduli, crt!, decompose, gemm, gemm_exact, limbs
using OzakiScheme: nmoduli, ozaki!, symmod
using StableRNGs: StableRNG

include(joinpath(@__DIR__, "..", "matrices.jl"))
include(joinpath(@__DIR__, "..", "reference.jl"))
include(joinpath(@__DIR__, "..", "fresh.jl"))

ozaki(A, B, moduli = Moduli(eltype(A))) = ozaki!(
    similar(A, size(A, 1), size(B, 2)), 'N', 'N', A, B, true, false, moduli,
)

# SPEC.md, Tests, Exactness: Algorithm 1 against exact arithmetic, step by
# step.
@testset "exactness, $T" for T in TYPES
    rng = StableRNG(1)
    moduli = Moduli(T)
    m = BigInt.(moduli.m)
    A, B = phi_matrix(rng, T, 6, 9, 4.0), phi_matrix(rng, T, 9, 5, 4.0)
    A_t, B_t, d, e = decompose('N', 'N', A, B, moduli)
    # Lines 2-5: the residues are those of A' = trunc(DA) and B' = trunc(BE).
    A_prime = [truncated(limbs(A[i, k]), d[i]) for i in 1:6, k in 1:9]
    B_prime = [truncated(limbs(B[k, j]), e[j]) for k in 1:9, j in 1:5]
    @test all(A_t[:, :, t] == symmod.(A_prime, m[t]) for t in eachindex(m))
    @test all(B_t[:, :, t] == symmod.(B_prime, m[t]) for t in eachindex(m))
    # Line 6: the residue products.
    C_t = gemm('N', 'N', A_t, B_t, moduli)
    @test all(
        C_t[:, :, t] == gemm_exact(A_t[:, :, t], B_t[:, :, t])
            for t in eachindex(m)
    )
    # Lines 7-10: the reconstructed integers are X = A'B'.
    X = A_prime * B_prime
    Z = zeros(length(moduli.mu))
    @test all(
        integer(crt!(Z, C_t[i, j, :], moduli)) == X[i, j] for i in 1:6, j in 1:5
    )
    # (14) with the spare bit: |X| <= M / 4.
    @test maximum(abs, X) <= prod(m) ÷ 4
end

@testset "moduli of :fast" begin
    @test nmoduli.(TYPES) == [7, 9, 11, 12, 17, 22]
    @test all(Moduli(T) === MODULI[nmoduli(T)] for T in TYPES)
end

# SPEC.md, Modes, :fast: err <= max(1, err of the standard product) on
# every accuracy test matrix, with the fewest GEMMs.
@testset "accuracy, $T" for T in TYPES
    s = nmoduli(T)
    fewer = Bool[]
    for (name, (A, B)) in accuracy_matrices(T)
        C, G = exact(A, B)
        bound = max(1, err(standard(A, B), C, G))
        Chat = ozaki(A, B)
        @testset "$name" begin
            @test err(Chat, C, G) <= bound
            # SPEC.md, Tests, Normalization.
            @test all(MultiFloats.isnormalized, Chat)
        end
        push!(fewer, err(ozaki(A, B, MODULI[s - 1]), C, G) <= bound)
    end
    # One modulus fewer, one GEMM fewer, does not meet the row.
    @test !all(fewer)
end

# SPEC.md, Tests, Accuracy: cancellation of the form X'X - I.
@testset "X'X - I, $T" for T in TYPES
    n = 64
    X = orthogonal(StableRNG(2), T, n)
    C, G = exact(permutedims(X), X)
    E = setprecision(() -> C - I, BigFloat, 4096)
    one = Matrix{T}(I, n, n)
    bound = max(1, err(standard!(copy(one), 'T', 'N', X, X, true, -1), E, G))
    Chat = ozaki!(copy(one), 'T', 'N', X, X, true, -1)
    @test err(Chat, E, G) <= bound
    @test issymmetric(Chat) && all(MultiFloats.isnormalized, Chat)
    # The cancellation is complete: X is orthogonal to the last place.
    @test maximum(abs, E) < 2 * big(eps(T))
end

# C = op(A) op(B) alpha + C beta for every pair of transposes.
@testset "5 arguments, $T" for T in TYPES
    rng = StableRNG(3)
    op(t, X) = t == 'N' ? X : permutedims(X)
    A, B = phi_matrix(rng, T, 5, 7, 1.0), phi_matrix(rng, T, 7, 6, 1.0)
    C0 = phi_matrix(rng, T, 5, 6, 1.0)
    C, G = exact(A, B)
    worst = 0.0
    for tA in "NTC", tB in "NTC", (alpha, beta) in ((true, false), (3, -2))
        E, S = setprecision(BigFloat, 4096) do
            c = big.(C0)
            return C * alpha + c * beta, G * abs(alpha) + abs.(c) * abs(beta)
        end
        Chat = ozaki!(copy(C0), tA, tB, op(tA, A), op(tB, B), alpha, beta)
        worst = max(worst, err(Chat, E, S))
        @test all(MultiFloats.isnormalized, Chat)
    end
    # In units of eps(T) (|A||B| |alpha| + |C| |beta|). Measured (Julia
    # 1.13.4): at most 0.30, for Float32x2; 1 is the row of :fast.
    @test worst <= 1
end

# SPEC.md, Tests, Edge cases.
@testset "edge cases, $T" for T in TYPES
    rng = StableRNG(4)
    # 1 x 1, and rectangular down to inner and outer products.
    for (p, q, r) in ((1, 1, 1), (1, 9, 1), (9, 1, 9), (2, 7, 11), (11, 7, 2))
        A, B = phi_matrix(rng, T, p, q, 2.0), phi_matrix(rng, T, q, r, 2.0)
        C, G = exact(A, B)
        Chat = ozaki(A, B)
        @test size(Chat) == (p, r)
        @test err(Chat, C, G) <= max(1, err(standard(A, B), C, G))
    end
    # Zero matrices, rows, and columns.
    A, B = phi_matrix(rng, T, 4, 6, 2.0), phi_matrix(rng, T, 6, 5, 2.0)
    @test all(isequal(zero(T)), ozaki(zero(A), B))
    @test all(isequal(zero(T)), ozaki(A, zero(B)))
    A[2, :] .= 0
    B[:, 3] .= 0
    Chat = ozaki(A, B)
    @test all(isequal(zero(T)), Chat[2, :])
    @test all(isequal(zero(T)), Chat[:, 3])
    @test !any(iszero, Chat[[1, 3, 4], [1, 2, 4, 5]])
    # Scaling rows of A and columns of B by powers of 2 scales the product
    # exactly: the shifts absorb it.
    # The exponents keep every limb of the product a normal number.
    far = first(limbs(zero(T))) isa Float32 ? (0:30) : (-300:300)
    A, B = phi_matrix(rng, T, 4, 6, 2.0), phi_matrix(rng, T, 6, 5, 2.0)
    D, E = T.(2.0 .^ rand(rng, far, 4)), T.(2.0 .^ rand(rng, far, 5))
    @test isequal(bits(ozaki(D .* A, B .* E')), bits(D .* ozaki(A, B) .* E'))
    # Products that fit T are exact.
    A, B = rand(rng, -1000:1000, 4, 6), rand(rng, -1000:1000, 6, 5)
    @test ozaki(T.(A), T.(B)) == A * B
end

# SPEC.md, Tests, Edge cases: the inner dimension crosses block boundaries
# (2048 and 4096) in the 8 x 4100 x 8 accuracy matrices above; here the
# result is the same on both sides of a boundary.
@testset "block boundary, $T" for T in TYPES
    rng = StableRNG(5)
    A, B = phi_matrix(rng, T, 3, 2049, 1.0), phi_matrix(rng, T, 2049, 3, 1.0)
    A[:, 2049] .= 0
    B[2049, :] .= 0
    @test isequal(bits(ozaki(A, B)), bits(ozaki(A[:, 1:2048], B[1:2048, :])))
end

# SPEC.md, Tests, Reproducibility: bitwise identical results for different
# numbers of Julia and BLAS threads, each in its own process.
@testset "threads" begin
    product(blas) = """
    using OzakiScheme
    using LinearAlgebra: BLAS
    include($(repr(joinpath(@__DIR__, "..", "matrices.jl"))))
    include($(repr(joinpath(@__DIR__, "..", "reference.jl"))))
    BLAS.set_num_threads($blas)
    print(Threads.nthreads(), ' ', BLAS.get_num_threads())
    for T in TYPES
        rng = StableRNG(6)
        A = phi_matrix(rng, T, 40, 2100, 2.0)
        B = phi_matrix(rng, T, 2100, 50, 2.0)
        C = zeros(T, 40, 50)
        OzakiScheme.ozaki!(C, 'N', 'N', A, B, true, false)
        print(' ', hash(bits(C)))
    end
    """
    counts = [(1, 1), (4, 1), (1, 4), (3, 5)]
    quiet = ["OZAKISCHEME_QUIET" => "true"]
    runs = [
        split(first(julia(product(blas); threads, env = quiet)))
            for (threads, blas) in counts
    ]
    @test [parse.(Int, run[1:2]) for run in runs] == collect.(counts)
    @test all(run[3:end] == runs[1][3:end] for run in runs)
    @test allunique(runs[1][3:end]) && length(runs[1]) == 2 + length(TYPES)
end
