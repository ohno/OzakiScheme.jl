# A matrix product inside another package, shared by the tests that compare
# processes. Needs test/matrices.jl.

using GenericLinearAlgebra: GenericLinearAlgebra
using LinearAlgebra: UpperTriangular
using StableRNGs: StableRNG

# A block of 12 Householder reflectors applied to a 40 x 30 matrix. Inside,
# GenericLinearAlgebra.jl calls the 5-argument mul! on views, for products
# of sizes 12 x 28 x 30 and 28 x 12 x 30.
function inside(::Type{T}) where {T}
    rng = StableRNG(8)
    V = phi_matrix(rng, T, 40, 12, 0.5)
    U = UpperTriangular(phi_matrix(rng, T, 12, 12, 0.5))
    H = GenericLinearAlgebra.HouseholderBlock{T, typeof(V), Matrix{T}}(V, U)
    return H * phi_matrix(rng, T, 40, 30, 0.5)
end
