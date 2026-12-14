using OzakiScheme
using Runic
using Test

# Fail the test suite when Julia sources are not formatted with Runic.
# Fix with the Runic command of AGENTS.md, Commands.
@testset "Runic.jl" begin
    root = pkgdir(OzakiScheme)
    options = Sys.which("git") === nothing ? ["--check"] : ["--check", "--diff"]
    directories = joinpath.(root, ["src", "test", "benchmark"])
    @test Runic.main([options..., directories...]) == 0
end
