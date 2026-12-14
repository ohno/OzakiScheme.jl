using OzakiScheme
using Test

using LinearAlgebra: LinearAlgebra, issymmetric, mul!
using MultiFloats: MultiFloats, MultiFloat
using OzakiScheme: ENABLED, MIN_SIZE, QUIET, Replaced, ozaki!
using StableRNGs: StableRNG

include(joinpath(@__DIR__, "..", "matrices.jl"))
include(joinpath(@__DIR__, "..", "reference.jl"))
include(joinpath(@__DIR__, "..", "scope.jl"))
include(joinpath(@__DIR__, "..", "inside.jl"))
include(joinpath(@__DIR__, "..", "fresh.jl"))

# The products of SPEC.md, Scope, on matrices of sizes 12 to 14.
small(T) = scope(scope_matrices(T, 12, 14, 13))

# The same in a process that has not loaded OzakiScheme: hash(bits(C)) of
# every result of the standard implementation, by element type.
function standard_hashes()
    out, _ = julia(
        """
        include($(repr(joinpath(@__DIR__, "..", "matrices.jl"))))
        include($(repr(joinpath(@__DIR__, "..", "reference.jl"))))
        include($(repr(joinpath(@__DIR__, "..", "scope.jl"))))
        include($(repr(joinpath(@__DIR__, "..", "inside.jl"))))
        small(T) = scope(scope_matrices(T, 12, 14, 13))
        loaded = (id.name for id in keys(Base.loaded_modules))
        "OzakiScheme" in loaded && exit(1)
        for T in TYPES
            results = [[f() for (_, (f, _)) in small(T)]; [inside(T)]]
            println(join(hash.(bits.(results)), ' '))
        end
        """
    )
    return [parse.(UInt, split(line)) for line in eachline(IOBuffer(out))]
end
hashes = Dict(TYPES .=> standard_hashes())

# SPEC.md, Replacement: the function that receives the methods, and on
# Julia 1.13 the wrapper that `*` and `mul!` reach first.
receivers() = VERSION >= v"1.13-" ?
    (LinearAlgebra.mul!, LinearAlgebra.generic_matmatmul_wrapper!) :
    (LinearAlgebra.generic_matmatmul!,)
flags() = VERSION >= v"1.13-" ?
    Val.((LinearAlgebra.BlasFlag.GEMM, LinearAlgebra.BlasFlag.SYRK)) : ()
receiving(f, A) = f === LinearAlgebra.generic_matmatmul_wrapper! ?
    [(A, 'N', 'N', A, A, true, false, flag) for flag in flags()] :
    [(A, 'N', 'N', A, A, true, false)]
owner(f, arguments) = parentmodule(which(f, typeof.(arguments)))

@testset "methods" begin
    @test Replaced === Union{TYPES...}
    @test all(length(methods(f, OzakiScheme)) == 1 for f in receivers())
    owners(f, A) = [owner(f, arguments) for arguments in receiving(f, A)]
    for f in receivers(), T in TYPES
        @test all(==(OzakiScheme), owners(f, zeros(T, 2, 2)))
        @test all(==(OzakiScheme), owners(f, view(zeros(T, 4, 4), 1:2:3, :)))
    end
    # Other element types keep the methods of LinearAlgebra.
    others = (Float32, Float64, BigFloat)
    others = (others..., MultiFloat{Float64, 1}, MultiFloat{Float64, 5})
    for f in receivers(), T in others
        @test all(==(LinearAlgebra), owners(f, zeros(T, 2, 2)))
    end
    # SPEC.md, Tests, Replacement: no method is ambiguous.
    for f in receivers(), m in methods(f, OzakiScheme), n in methods(f)
        @test !Base.isambiguous(m, n)
    end
    @test isempty(Test.detect_ambiguities(OzakiScheme))
end

# SPEC.md, Behavior, the `using` column: OS from min_size up.
@testset "replaced from min_size up, $T" for T in TYPES
    temporarily(MIN_SIZE => 12) do
        for ((name, (f, (C, arguments...))), h) in zip(small(T), hashes[T])
            @testset "$name" begin
                Chat = f()
                @test isequal(bits(Chat), bits(ozaki!(copy(C), arguments...)))
                @test hash(bits(Chat)) != h
                @test all(MultiFloats.isnormalized, Chat)
            end
        end
        A = scope_matrices(T, 12, 14, 13).A
        @test issymmetric(A' * A) && issymmetric(A * transpose(A))
    end
end

@testset "standard below min_size, $T" for T in TYPES
    expected = hashes[T][1:(end - 1)]
    results(min_size) = temporarily(MIN_SIZE => min_size) do
        return [hash(bits(f())) for (_, (f, _)) in small(T)]
    end
    # min_size is compared with the smallest of the three dimensions: 12
    # for the first 14 operations and 14 for the 2 on views.
    @test results(13)[1:14] == expected[1:14]
    @test all(results(13)[15:16] .!= expected[15:16])
    @test results(15) == expected
    @test results(MIN_SIZE[]) == expected
    # If the exactness check of GEMM fails, the standard implementation
    # stays.
    @test temporarily(() -> results(0), ENABLED => false) == expected
end

@testset "default min_size" begin
    T = MultiFloat{Float64, 2}
    n = MIN_SIZE[]
    rng = StableRNG(9)
    A, B = phi_matrix(rng, T, n, n, 1.0), phi_matrix(rng, T, n, n, 1.0)
    C = zeros(T, n, n)
    @test isequal(bits(A * B), bits(ozaki!(C, 'N', 'N', A, B, true, false)))
    for (a, b) in ((A[2:n, :], B), (A[:, 2:n], B[2:n, :]), (A, B[:, 2:n]))
        @test isequal(bits(a * b), bits(standard(a, b)))
    end
end

# SPEC.md, Scope and Tests, Edge cases: what keeps the standard
# implementation at every size.
@testset "not replaced, $T" for T in TYPES
    (; A, B, C) = scope_matrices(T, 12, 14, 13)
    # Whether f() is the same with the Ozaki scheme available and without.
    function same(f)
        on = temporarily(f, MIN_SIZE => 0)
        off = temporarily(f, MIN_SIZE => 0, ENABLED => false)
        return isequal(bits(on), bits(off))
    end
    @test !same(() -> A * B)
    # NaN and Inf.
    for x in (NaN, Inf, -Inf), (i, j) in ((1, 1), (12, 14))
        A_x, B_x = copy(A), copy(B)
        A_x[i, j] = B_x[j, i] = x
        @test same(() -> A_x * B) && same(() -> A * B_x)
        @test any(isnan, A_x * B) || any(isinf, A_x * B)
    end
    # alpha = 0: C beta.
    @test same(() -> mul!(copy(C), A, B, 0, -2))
    @test mul!(copy(C), A, B, 0, -2) == -2 .* C
    # Matrix-vector products and empty matrices.
    @test same(() -> A * B[:, 1]) && same(() -> A' * C[:, 1])
    for (p, q, r) in ((0, 0, 0), (3, 0, 4), (0, 3, 0), (0, 3, 4), (3, 4, 0))
        product() = zeros(T, p, q) * zeros(T, q, r)
        @test same(product)
        @test temporarily(product, MIN_SIZE => 0) == zeros(T, p, r)
    end
    # Sizes that do not match are reported as before.
    temporarily(MIN_SIZE => 0) do
        @test_throws DimensionMismatch A * A
        @test_throws DimensionMismatch mul!(zeros(T, 3, 3), A, B)
        @test_throws DimensionMismatch mul!(copy(C), A', B')
    end
end

# SPEC.md, Tests, Replacement: products inside GenericLinearAlgebra.jl.
@testset "inside GenericLinearAlgebra.jl, $T" for T in TYPES
    off = temporarily(() -> inside(T), MIN_SIZE => 12, ENABLED => false)
    @test hash(bits(off)) == last(hashes[T])
    @test hash(bits(inside(T))) == last(hashes[T])
    # With min_size at the block size, 12, its products reach the Ozaki
    # scheme: the result changes, in the last places only.
    on = temporarily(() -> inside(T), MIN_SIZE => 12)
    @test !isequal(bits(on), bits(off))
    # Measured (Julia 1.13.4): at most 0.53 eps(T) of the largest element.
    @test maximum(abs, on - off) <= 4 * eps(T) * maximum(abs, off)
end

# SPEC.md, Behavior: the messages.
@testset "report" begin
    info = "OzakiScheme: products of Matrix{MultiFloat{T,N}} " *
        "(T = Float32, Float64; N = 2, 3, 4) use the Ozaki scheme " *
        "(mode fast, min_size 99)."
    warning = "OzakiScheme: GEMM is not exact here; products of MultiFloat " *
        "matrices keep the standard implementation."
    temporarily(MIN_SIZE => 99, QUIET => false, ENABLED => true) do
        @test_logs (:info, info) OzakiScheme.report()
    end
    temporarily(QUIET => true, ENABLED => true) do
        @test_logs OzakiScheme.report()
    end
    # quiet suppresses @info only.
    for quiet in (false, true)
        temporarily(QUIET => quiet, ENABLED => false) do
            @test_logs (:warn, warning) OzakiScheme.report()
        end
    end
    @test ENABLED[] && OzakiScheme.gemm_is_exact()
end

# SPEC.md, Behavior: nothing is printed during precompilation. A package
# that depends on OzakiScheme is precompiled, which loads OzakiScheme in
# the precompiling process, and then loaded.
@testset "precompilation" begin
    @test !OzakiScheme.precompiling()
    uuid = Base.PkgId(OzakiScheme).uuid
    mktempdir() do dir
        mkpath(joinpath(dir, "Dependent", "src"))
        write(
            joinpath(dir, "Dependent", "Project.toml"),
            """
            name = "Dependent"
            uuid = "5d1b2d2c-3c4b-4f0e-9d53-0f1f6d0a7c11"
            [deps]
            OzakiScheme = "$uuid"
            """,
        )
        write(
            joinpath(dir, "Dependent", "src", "Dependent.jl"),
            "module Dependent\nusing OzakiScheme\nend\n",
        )
        code = """
        pushfirst!(DEPOT_PATH, $(repr(joinpath(dir, "depot"))))
        Base.compilecache(Base.identify_package("Dependent"))
        println(stderr, "precompiled")
        using Dependent
        """
        path = "JULIA_LOAD_PATH" => join([Base.load_path(); dir], ":")
        _, err = julia(code; env = [path])
        lines = split(err, '\n'; keepempty = false)
        @test first(lines) == "precompiled"
        @test count(startswith("[ Info: OzakiScheme:"), lines) == 1
        @test length(lines) == 2
    end
end
