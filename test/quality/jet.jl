using OzakiScheme
using JET
using Test

@testset "JET.jl" begin
    JET.test_package(OzakiScheme; target_modules = (OzakiScheme,))
end
