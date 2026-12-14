using OzakiScheme
using Test

@testset "names" begin
    # SPEC.md, Behavior: nothing is exported, and no macro, wrapper type, or
    # product function is offered. Stage 1 has no public name either.
    @test names(OzakiScheme) == [:OzakiScheme]
end
