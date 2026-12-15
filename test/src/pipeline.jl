using OzakiScheme
using Test

using LinearAlgebra: I, issymmetric
using MultiFloats: MultiFloats, MultiFloat
using OzakiScheme: MODULI, Moduli, crt!, decompose, gemm, head, limbs
using OzakiScheme: nmoduli, ozaki!, shift
using StableRNGs: StableRNG

@isdefined(phi_matrix) || include(joinpath(@__DIR__, "..", "matrices.jl"))
@isdefined(exact) || include(joinpath(@__DIR__, "..", "reference.jl"))
@isdefined(temporarily) || include(joinpath(@__DIR__, "..", "fresh.jl"))

ozaki(A, B, moduli = Moduli(eltype(A))) = ozaki!(
    similar(A, size(A, 1), size(B, 2)), 'N', 'N', A, B, true, false, moduli,
)

# The 256 elements with the smallest (|A||B|)ij relative to
# ||A[i, :]||_2 ||B[:, j]||_2: there the truncation of lines 2 and 3 of
# Algorithm 1 weighs most in err.
function hardest(A, B, count = 256)
    a, b = abs.(head.(A)), abs.(head.(B))
    R = (a * b) ./ sqrt.(sum(abs2, a; dims = 2) .* sum(abs2, b; dims = 1))
    return Tuple.(CartesianIndices(R)[partialsortperm(vec(R), 1:count)])
end

# The value of a number, rounded to Float64.
value(x) = sum(Float64, limbs(x))

# An upper bound of the part of err that the truncation of lines 2 and 3
# of Algorithm 1 causes, for every element. truncate! moves 2^d a and
# 2^e b toward zero by less than 1, so
# |a'b' - 2^(d + e) ab| <= |a' - 2^d a||2^e b| + |2^d a||b' - 2^e b| and
#     |2^(-d_i - e_j) X_ij - C_ij| < 2^-d_i sum_k |b_kj|
#         + 2^-e_j sum_k |a_ik|.
# In Float64 the sums and the elements of |A||B|, of the values of up to
# 2048 numbers here, are right to a factor of 1 + 2^-41: the result
# includes the factor 1 + 2^-40 of the quotient.
function truncation(A, B, k)
    d, e = exp2.(-shift(A, k, 1)), exp2.(-shift(B, k, 2))'
    a, b = abs.(value.(A)), abs.(value.(B))
    bound = d .* sum(b; dims = 1) .+ sum(a; dims = 2) .* e
    units = value(eps(eltype(A))) .* (a * b)
    return (1 + 2.0^-40) * maximum(bound ./ units)
end

# An upper bound of the err of the standard product S over every element,
# without the exact product. The Ozaki product Chat is within t + 2^-N of
# C in units of eps(T) (|A||B|)ij, t for the truncation and 2^-N for the
# rounding of line 11 (the testset multifloat of
# test/src/reconstruct.jl), so
#     err of S <= max |S - Chat| / (eps(T) (|A||B|)ij) + t + 2^-N.
# The difference is exact, and Float64 gives the quotient as above.
function standard_bound(A, B, Chat, t)
    T = eltype(A)
    a, b = abs.(value.(A)), abs.(value.(B))
    D = Float64.(abs.(Exact.(standard(A, B)) .- Exact.(Chat)))
    units = value(eps(T)) .* (a * b)
    rounding = 2.0^-length(limbs(zero(T)))
    return (1 + 2.0^-40) * maximum(D ./ units) + t + rounding
end

# The exact C and |A||B|, and the standard product: of every element, or
# of the elements ij, each the product of a row and a column.
references(A, B, ::Colon) = (exact(A, B)..., standard(A, B))
function references(A, B, ij)
    C = [exact(A[i, :], B[:, j]) for (i, j) in ij]
    S = [only(standard(A[i:i, :], B[:, j:j])) for (i, j) in ij]
    return first.(C), last.(C), S
end
elements(Chat, ::Colon) = Chat
elements(Chat, ij) = [Chat[i, j] for (i, j) in ij]

# SPEC.md, Tests, Exactness: Algorithm 1 against exact arithmetic, step by
# step.
@testset "exactness, $T" for T in TYPES
    rng = StableRNG(1)
    moduli = Moduli(T)
    m = BigInt.(moduli.m)
    s = length(m)
    A, B = phi_matrix(rng, T, 6, 9, 4.0), phi_matrix(rng, T, 9, 5, 4.0)
    A_t, B_t, d, e = decompose('N', 'N', A, B, moduli)
    # Lines 2-5: the residues are those of A' = trunc(DA) and B' = trunc(BE).
    A_prime = [truncated(limbs(A[i, k]), d[i]) for i in 1:6, k in 1:9]
    B_prime = [truncated(limbs(B[k, j]), e[j]) for k in 1:9, j in 1:5]
    @test all(A_t[:, :, t] == rem.(A_prime, m[t], RoundNearest) for t in 1:s)
    @test all(B_t[:, :, t] == rem.(B_prime, m[t], RoundNearest) for t in 1:s)
    # Line 6: the residue products.
    C_t = gemm('N', 'N', A_t, B_t, moduli)
    @test all(
        C_t[:, :, t] == BigInt.(A_t[:, :, t]) * BigInt.(B_t[:, :, t])
            for t in 1:s
    )
    # Lines 7-10: the reconstructed integers are X = A'B'.
    X = A_prime * B_prime
    Z = zeros(length(moduli.mu))
    @test all(
        integer(crt!(Z, C_t[i, j, :], moduli)) == X[i, j] for i in 1:6, j in 1:5
    )
    # (14): 3 |X| <= M, up to the factor of the comment on shift.
    @test 3 * maximum(abs, X) <= prod(m) + prod(m) >> 11
end

# Line 10 needs |X| < M / 2. |X| is largest where the Cauchy-Schwarz
# inequality is an equality, for equal elements, and where the norm is just
# below a power of 2 or its lower limbs lie above the leading ones.
@testset "bound of X, $T" for T in TYPES
    F = typeof(first(limbs(zero(T))))
    moduli = Moduli(T)
    M = prod(BigInt.(moduli.m))
    Z = zeros(length(moduli.mu))
    values = T[1, 1.5, prevfloat(F(2)), T(prevfloat(F(2))) + T(eps(F)) / 4]
    for q in (1, 4, 5, 255, 256, 257), x in values, sign in (1, -1)
        A, B = fill(x, 1, q), fill(sign * x, q, 1)
        A_t, B_t, d, e = decompose('N', 'N', A, B, moduli)
        X = q * truncated(limbs(x), d[1]) * truncated(limbs(sign * x), e[1])
        @test big(2)^(2 * moduli.k - 3) < abs(X) && 3 * abs(X) <= M + M >> 11
        C_t = gemm('N', 'N', A_t, B_t, moduli)
        @test integer(crt!(Z, C_t[1, 1, :], moduli)) == X
    end
end

@testset "moduli of :fast" begin
    @test nmoduli.(TYPES) == [8, 10, 12, 13, 18, 23]
    @test all(Moduli(T) === MODULI[nmoduli(T)] for T in TYPES)
end

# SPEC.md, Modes, :fast: err <= max(1, err of the standard product) on
# every accuracy test matrix, with the fewest GEMMs. The exact product of
# all elements of the larger matrices would take minutes: they are
# compared on their hardest elements, and the other elements are bounded.
# err is at most the truncation of lines 2 and 3 plus the rounding of
# line 11, which is below 2^-N (the testset multifloat of
# test/src/reconstruct.jl): with truncation <= 1/2, err < 1 everywhere.
@testset "accuracy, $T" for T in TYPES
    s = nmoduli(T)
    cases = Any[(name, A, B, :) for (name, (A, B)) in accuracy_matrices(T)]
    for (name, (A, B)) in large_matrices(T)
        push!(cases, (name, A, B, hardest(A, B)))
    end
    fewer = Bool[]
    worst = 0.0
    for (name, A, B, ij) in cases
        C, G, S = references(A, B, ij)
        bound = max(1, err(S, C, G))
        Chat = ozaki(A, B)
        @testset "$name" begin
            @test err(elements(Chat, ij), C, G) <= bound
            # SPEC.md, Tests, Normalization.
            @test all(MultiFloats.isnormalized, Chat)
        end
        if !(ij isa Colon)
            t = truncation(A, B, Moduli(T).k)
            worst = max(worst, t)
            # The standard product of every element takes seconds up to
            # n = 352 and minutes above.
            size(A, 1) <= 352 || continue
            bound = max(1, standard_bound(A, B, Chat, t))
        end
        Chat = ozaki(A, B, MODULI[s - 1])
        push!(fewer, err(elements(Chat, ij), C, G) <= bound)
    end
    # One modulus fewer, one GEMM fewer, does not meet the row: on one
    # matrix at least, its err on the compared elements is above 1 and
    # above the err of the standard product on every element.
    @test !all(fewer)
    # Every element of the larger matrices. Measured (Julia 1.13.4): at
    # most 0.13, for Float64x2.
    @test worst <= 1 / 2
end

# SPEC.md, Tests, Accuracy: cancellation of the form X'X - I.
@testset "X'X - I, $T" for T in TYPES
    n = 64
    X = orthogonal(StableRNG(2), T, n)
    C, G = exact(permutedims(X), X)
    E = C - I
    one = Matrix{T}(I, n, n)
    bound = max(1, err(standard!(copy(one), 'T', 'N', X, X, true, -1), E, G))
    Chat = ozaki!(copy(one), 'T', 'N', X, X, true, -1)
    @test err(Chat, E, G) <= bound
    @test issymmetric(Chat) && all(MultiFloats.isnormalized, Chat)
    # The cancellation is complete: X is orthogonal to the last place.
    # Measured (Julia 1.13.4): at most 0.041 eps(T).
    @test maximum(abs, E) < 2 * Exact(eps(T))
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
        c = Exact.(C0)
        E, S = C * alpha + c * beta, G * abs(alpha) + abs.(c) * abs(beta)
        Chat = ozaki!(copy(C0), tA, tB, op(tA, A), op(tB, B), alpha, beta)
        worst = max(worst, err(Chat, E, S))
        @test all(MultiFloats.isnormalized, Chat)
    end
    # In units of eps(T) (|A||B| |alpha| + |C| |beta|). Measured (Julia
    # 1.13.4): at most 0.30, for Float32x2; 1 is the row of :fast.
    @test worst <= 1
end

# The power of 2 of alpha joins the scaling of line 11: the result is in
# the range of T although op(A) op(B) alone overflows or falls below
# floatmin, as in the standard product, which multiplies B by alpha first.
@testset "5 arguments, exponent range, $T" for T in TYPES
    F = typeof(first(limbs(zero(T))))
    top = exponent(floatmax(F)) + 1
    power(g) = T(F(2)^g)
    rng = StableRNG(10)
    A, B = phi_matrix(rng, T, 3, 5, 1.0), phi_matrix(rng, T, 5, 4, 1.0)
    C0 = phi_matrix(rng, T, 3, 4, 1.0)
    # A B is about 2^(top + 20) and 2^(-top - 2), the result 2^(top - 20)
    # and 2^-3.
    cases = (
        (top ÷ 2 + 10, F(0.75) * F(2)^-39), (-top ÷ 2 - 1, F(2)^(top - 1)),
    )
    worst = 0.0
    for (g, alpha) in cases, beta in (false, -2)
        A_g, B_g = A .* power(g), B .* power(g)
        c = C0 .* power(2g + exponent(alpha))
        C, G = exact(A_g, B_g)
        a, c_exact = Exact(alpha), Exact.(c)
        E = C * a + c_exact * beta
        S = G * abs(a) + abs.(c_exact) * abs(beta)
        Chat = ozaki!(copy(c), 'N', 'N', A_g, B_g, alpha, beta)
        worst = max(worst, err(Chat, E, S))
        @test all(isfinite, Chat) && all(MultiFloats.isnormalized, Chat)
    end
    # In units of eps(T) (|A||B| |alpha| + |C| |beta|); 1 is the row of
    # :fast.
    @test worst <= 1
end

# A' * A and A * A': decompose takes the residues of A once, and the
# result is the same as for two matrices.
@testset "the same matrix twice, $T" for T in TYPES
    rng = StableRNG(11)
    moduli = Moduli(T)
    A = phi_matrix(rng, T, 7, 9, 2.0)
    for (tA, tB) in (('T', 'N'), ('N', 'T'), ('C', 'N'), ('N', 'C'))
        A_t, B_t, d, e = decompose(tA, tB, A, A, moduli)
        @test A_t === B_t && d === e
        n = tA == 'N' ? 7 : 9
        once = ozaki!(zeros(T, n, n), tA, tB, A, A, true, false)
        twice = ozaki!(zeros(T, n, n), tA, tB, A, copy(A), true, false)
        @test isequal(bits(once), bits(twice)) && issymmetric(once)
    end
    # A * A and A' * A' need the residues of both scalings.
    A = phi_matrix(rng, T, 8, 8, 2.0)
    for t in "NT"
        A_t, B_t, d, e = decompose(t, t, A, A, moduli)
        @test A_t != B_t && d != e
    end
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
    # An empty inner dimension: C beta.
    C = phi_matrix(rng, T, 2, 3, 1.0)
    @test ozaki!(copy(C), 'N', 'N', zeros(T, 2, 0), zeros(T, 0, 3), 2, -3) ==
        -3 .* C
end

# The ends of the exponent range.
@testset "exponent range, $T" for T in TYPES
    F = typeof(first(limbs(zero(T))))
    top = exponent(floatmax(F)) + 1
    power(g) = T(F(2)^g)
    rng = StableRNG(8)
    A, B = phi_matrix(rng, T, 3, 5, 1.0), phi_matrix(rng, T, 5, 4, 1.0)
    # The smallest exponent that leaves every limb a normal number, with 16
    # bits for the range of the elements.
    low = 2 - top + precision(T) + 16
    # Small rows times large columns, and small times small: for Float64
    # the shifts of decompose and of reconstruct pass 1023.
    for (g, h) in ((low, -low), (low ÷ 2, low ÷ 2))
        A_g, B_h = A .* power(g), B .* power(h)
        C, G = exact(A_g, B_h)
        Chat = ozaki(A_g, B_h)
        @test err(Chat, C, G) <= max(1, err(standard(A_g, B_h), C, G))
        @test all(MultiFloats.isnormalized, Chat)
    end
    # Subnormal results, 2^-6 of floatmin: within one unit of the smallest
    # subnormal number.
    A_g, B_h = A .* power(low), B .* power(-4 - top - low)
    C, _ = exact(A_g, B_h)
    Chat = ozaki(A_g, B_h)
    @test all(x -> 0 < abs(x) < floatmin(F), Chat)
    @test maximum(abs, Exact.(Chat) .- C) <= nextfloat(zero(F))
    @test all(MultiFloats.isnormalized, Chat)
    # Finite products in the top binade stay finite, although the leading
    # term of X alone would overflow.
    large = [3 * power(top ÷ 2 - 2), power(top ÷ 2) - power(top ÷ 2 - 23)]
    push!(large, T(sqrt(F(3.8))) * power(top ÷ 2 - 1))
    for x in large, sign in (1, -1)
        C, G = exact(fill(x, 1, 1), fill(sign * x, 1, 1))
        Chat = ozaki(fill(x, 1, 1), fill(sign * x, 1, 1))
        @test all(isfinite, Chat) && exponent(only(Chat)) == top - 1
        @test err(Chat, C, G) <= 1
    end
    # Beyond it the result is infinite.
    Chat = ozaki(fill(power(top ÷ 2), 1, 1), fill(-power(top ÷ 2), 1, 1))
    @test all(==(F(-Inf)), limbs(only(Chat)))
    # The largest numbers of T, less than half a unit in the last place
    # above floatmax(F): x / 2 + x / 2 is x, as in the standard product.
    # In the second one every limb is the largest below its tie.
    p, N = precision(F), length(limbs(zero(T)))
    largest = ntuple(i -> prevfloat(F(2)^(top - (i - 1) * (p + 1))), N)
    for x in (T(ntuple(i -> i > 2 ? zero(F) : largest[i], N)), T(largest))
        A = fill(T(map(limb -> limb / 2, limbs(x))), 1, 2)
        B = fill(one(T), 2, 1)
        @test isfinite(x) && MultiFloats.isnormalized(x)
        @test only(ozaki(A, B)) === x && only(standard(A, B)) === x
    end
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
