using OzakiScheme
using ExplicitImports
using Test

@testset "ExplicitImports.jl" begin
    @test check_no_implicit_imports(OzakiScheme) === nothing
    @test check_no_stale_explicit_imports(OzakiScheme) === nothing
end
