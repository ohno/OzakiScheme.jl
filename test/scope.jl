# The operations of SPEC.md, Scope, shared by the tests that compare the
# Ozaki scheme with the standard implementation, also across processes.
# Needs test/matrices.jl.

using LinearAlgebra: mul!, transpose
using StableRNGs: StableRNG

# A (p x q), B (q x r), their transposes X and Y, a C (p x r) to update,
# and a W (2q x 2q) to take views of.
function scope_matrices(::Type{T}, p, q, r) where {T}
    rng = StableRNG(7)
    A, B = phi_matrix(rng, T, p, q, 1.0), phi_matrix(rng, T, q, r, 1.0)
    C, W = phi_matrix(rng, T, p, r, 1.0), phi_matrix(rng, T, 2q, 2q, 1.0)
    return (; A, B, X = permutedims(A), Y = permutedims(B), C, W)
end

# name => (the operation, the arguments (C, tA, tB, A, B, alpha, beta) with
# which it reaches the replaced function).
function scope((; A, B, X, Y, C, W))
    q = size(A, 2)
    S = zeros(eltype(A), q, q)
    U, V = view(W, 1:q, (q + 1):2q), view(W, 1:2:2q, 2:2:2q)
    return [
        "A * B" => (() -> A * B, (C, 'N', 'N', A, B, true, false)),
        "mul!(C, A, B)" =>
            (() -> mul!(copy(C), A, B), (C, 'N', 'N', A, B, true, false)),
        "mul!(C, A, B, 3, -2)" =>
            (() -> mul!(copy(C), A, B, 3, -2), (C, 'N', 'N', A, B, 3, -2)),
        "X' * B" => (() -> X' * B, (C, 'C', 'N', X, B, true, false)),
        "A * Y'" => (() -> A * Y', (C, 'N', 'C', A, Y, true, false)),
        "X' * Y'" => (() -> X' * Y', (C, 'C', 'C', X, Y, true, false)),
        "transpose(X) * B" =>
            (() -> transpose(X) * B, (C, 'T', 'N', X, B, true, false)),
        "A * transpose(Y)" =>
            (() -> A * transpose(Y), (C, 'N', 'T', A, Y, true, false)),
        "transpose(X) * Y'" =>
            (() -> transpose(X) * Y', (C, 'T', 'C', X, Y, true, false)),
        "mul!(C, X', transpose(Y), 3, -2)" => (
            () -> mul!(copy(C), X', transpose(Y), 3, -2),
            (C, 'C', 'T', X, Y, 3, -2),
        ),
        "A' * A" => (() -> A' * A, (S, 'C', 'N', A, A, true, false)),
        "X * X'" => (() -> X * X', (S, 'N', 'C', X, X, true, false)),
        "transpose(A) * A" =>
            (() -> transpose(A) * A, (S, 'T', 'N', A, A, true, false)),
        "X * transpose(X)" =>
            (() -> X * transpose(X), (S, 'N', 'T', X, X, true, false)),
        "views" => (() -> U * V, (S, 'N', 'N', U, V, true, false)),
        "mul!(S, U', V, 3, -2)" =>
            (() -> mul!(copy(S), U', V, 3, -2), (S, 'C', 'N', U, V, 3, -2)),
    ]
end
