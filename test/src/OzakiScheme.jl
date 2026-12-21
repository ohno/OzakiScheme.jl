using OzakiScheme
using Test

@testset "names" begin
    # SPEC.md, Behavior: nothing is exported, and no macro, wrapper type, or
    # product function is offered. The public names are standard and
    # settings.
    @test names(OzakiScheme) == [:OzakiScheme, :settings, :standard]
    exported(name) = Base.isexported(OzakiScheme, name)
    @test filter(exported, names(OzakiScheme)) == [:OzakiScheme]
end
