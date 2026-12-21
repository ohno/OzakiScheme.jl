using OzakiScheme
using Aqua
using MultiFloats: MultiFloat
using Test

# AGENTS.md, approved exception: SPEC.md requires replacing the products of
# MultiFloat matrices, which is type piracy on LinearAlgebra functions.
@testset "Aqua.jl" begin
    Aqua.test_all(OzakiScheme; piracies = (treat_as_own = [MultiFloat],))
end
