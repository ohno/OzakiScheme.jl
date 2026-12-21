using OzakiScheme
using Test

using JLArrays: JLArray
using LinearAlgebra: Hermitian, LinearAlgebra, Symmetric, issymmetric, mul!
using MultiFloats: MultiFloats, MultiFloat
using OzakiScheme: ENABLED, MIN_SIZE, QUIET, Replaced, ozaki!, replaces
using StableRNGs: StableRNG

@isdefined(phi_matrix) || include(joinpath(@__DIR__, "..", "matrices.jl"))
@isdefined(exact) || include(joinpath(@__DIR__, "..", "reference.jl"))
@isdefined(scope) || include(joinpath(@__DIR__, "..", "scope.jl"))
@isdefined(inside) || include(joinpath(@__DIR__, "..", "inside.jl"))
@isdefined(temporarily) || include(joinpath(@__DIR__, "..", "fresh.jl"))
@isdefined(upstream) || include(joinpath(@__DIR__, "..", "upstream.jl"))

# 1/2 with the limbs (0, 1/2, 0, ...), which MultiFloats does not produce.
unnormalized(::Type{MultiFloat{F, N}}) where {F, N} =
    MultiFloat{F, N}(ntuple(l -> F(l == 2) / 2, N))

# Whether the products of square matrices of T of sizes 1 to 4 are
# replaced, as in the tests of other libraries, which run with
# min_size = 1 and pass with the standard product as well.
reached(T) = all(1:4) do n
    x = ones(T, n, n)
    return replaces(similar(x), 'N', 'N', x, x, true, false)
end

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
    # So do the other strided arrays, and GPU arrays keep the methods of
    # GPUArrays.jl, here through JLArrays.jl.
    for f in receivers(), T in TYPES
        A = zeros(T, 4, 4)
        @test all(==(LinearAlgebra), owners(f, view(A, [1, 3], :)))
        @test all(==(LinearAlgebra), owners(f, reshape(view(A, :, 1:1), 2, 2)))
        @test all(==(:GPUArrays) ∘ nameof, owners(f, JLArray(A)))
    end
    # SPEC.md, Tests, Replacement: no method is ambiguous, with the methods
    # of GPUArrays.jl loaded.
    for f in receivers(), m in methods(f, OzakiScheme), n in methods(f)
        @test !Base.isambiguous(m, n)
    end
    @test isempty(Test.detect_ambiguities(OzakiScheme))
end

# SPEC.md, Behavior, the `using` column: OS from min_size up.
@testset "replaced from min_size up, $T" for T in TYPES
    @test length(hashes[T]) == length(small(T)) + 1
    temporarily(MIN_SIZE => 12) do
        for ((name, (f, (C, arguments...))), h) in zip(small(T), hashes[T])
            @testset "$name" begin
                Chat = f()
                @test isequal(bits(Chat), bits(ozaki!(copy(C), arguments...)))
                @test hash(bits(Chat)) != h
                @test all(MultiFloats.isnormalized, Chat)
            end
        end
        (; A, B, X, C, W) = scope_matrices(T, 12, 14, 13)
        @test issymmetric(A' * A) && issymmetric(A * transpose(A))
        # A product of strided views, with strides of either sign, is that
        # of their copies, as in the testset "matrix x matrix with negative
        # stride" of LinearAlgebra.
        for i in (1:2:28, 28:-2:1), j in (1:14, 28:-1:15)
            U, V = view(W, j, i), view(W, i, j)
            @test isequal(bits(U * V), bits(Matrix(U) * Matrix(V)))
        end
        # The replaced functions, called as LinearAlgebra calls them.
        arguments = ('T', 'N', X, B, 3, -2)
        for f in receivers(), flag in (flags()..., nothing)
            wrapper = f === LinearAlgebra.generic_matmatmul_wrapper!
            wrapper == isnothing(flag) && continue
            Chat = f(copy(C), arguments..., (wrapper ? (flag,) : ())...)
            @test isequal(bits(Chat), bits(ozaki!(copy(C), arguments...)))
        end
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
    # The replaced functions, called as LinearAlgebra calls them, pass a
    # product below min_size on to the methods they took over.
    (; X, B, C) = scope_matrices(T, 12, 14, 13)
    arguments = ('T', 'N', X, B, 3, -2)
    for f in receivers(), flag in (flags()..., nothing)
        wrapper = f === LinearAlgebra.generic_matmatmul_wrapper!
        wrapper == isnothing(flag) && continue
        Chat = f(copy(C), arguments..., (wrapper ? (flag,) : ())...)
        @test isequal(bits(Chat), bits(standard!(copy(C), arguments...)))
    end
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
    # A finite number that is not normalized: its leading limb does not
    # give its magnitude.
    for (i, j) in ((1, 1), (12, 14))
        A_x, B_x = copy(A), copy(B)
        A_x[i, j] = B_x[j, i] = unnormalized(T)
        @test !MultiFloats.isnormalized(A_x[i, j]) && isfinite(A_x[i, j])
        @test same(() -> A_x * B) && same(() -> A * B_x)
        @test same(() -> mul!(copy(C), A_x, B, 3, -2))
    end
    # NaN and Inf in C, which is a matrix of the product unless beta = 0.
    for x in (NaN, Inf), (i, j) in ((1, 1), (12, 12))
        C_x = copy(C)
        C_x[i, j] = x
        @test same(() -> mul!(copy(C_x), A, B, 3, -2))
        @test !same(() -> mul!(copy(C_x), A, B, 3, 0))
        @test !same(() -> mul!(copy(C_x), A, B))
    end
    # alpha = 0: C beta, also where A B overflows.
    @test same(() -> mul!(copy(C), A, B, 0, -2))
    @test mul!(copy(C), A, B, 0, -2) == -2 .* C
    huge = floatmax(T) / 4
    @test same(() -> mul!(copy(C), huge .* A, huge .* B, 0, -2))
    # alpha or beta that is not finite.
    for x in (Inf, -Inf, NaN)
        @test same(() -> mul!(copy(C), A, B, x, 1))
        @test same(() -> mul!(copy(C), A, B, 3, x))
        temporarily(MIN_SIZE => 0) do
            @test replaces(C, 'N', 'N', A, B, 3, -2)
            @test !replaces(C, 'N', 'N', A, B, x, -2)
            @test !replaces(C, 'N', 'N', A, B, 3, x)
        end
    end
    # Matrix-vector products and empty matrices.
    @test same(() -> A * B[:, 1]) && same(() -> A' * C[:, 1])
    for (p, q, r) in ((0, 0, 0), (3, 0, 4), (0, 3, 0), (0, 3, 4), (3, 4, 0))
        product() = zeros(T, p, q) * zeros(T, q, r)
        @test same(product)
        @test temporarily(product, MIN_SIZE => 0) == zeros(T, p, r)
    end
    update() = mul!(C[1:3, 1:4], zeros(T, 3, 0), zeros(T, 0, 4), 2, -3)
    @test same(update)
    @test temporarily(update, MIN_SIZE => 0) == -3 .* C[1:3, 1:4]
    # Symmetric and Hermitian wrappers, whose flags are not N, T, or C.
    S, H, L = Symmetric(A * A'), Hermitian(B' * B, :L), Symmetric(C * C', :L)
    @test same(() -> S * A) && same(() -> B * H) && same(() -> A' * S)
    @test same(() -> S * L) && same(() -> mul!(copy(A), S, A, 3, -2))
    # Arrays outside SPEC.md, Scope: views that are not strided, other
    # strided arrays, GPU arrays, and element types that are not concrete.
    @test same(() -> view(A, [1, 3, 5], :) * B)
    @test same(() -> reshape(view(A, :, 1:13), 13, 12) * A)
    @test same(() -> Array(JLArray(A) * JLArray(B)))
    @test same(() -> Array(mul!(JLArray(C), JLArray(A), JLArray(B), 3, -2)))
    other = T === MultiFloat{Float64, 4} ? MultiFloat{Float64, 2} :
        MultiFloat{Float64, 4}
    union(X) = Matrix{Union{T, other}}(X)
    @test same(() -> T.(union(A) * union(B)))
    @test same(() -> T.(mul!(union(C), union(A), union(B), 3, -2)))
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

# SPEC.md, Tests, Replacement: test/addmul.jl of LinearAlgebra, the tests
# of the 5-argument mul! of the running Julia, with the Ozaki scheme at
# every size. Unchanged but for its lists of types: C, A, and B are
# Matrix{T}, and its random numbers come from the StableRNG of the module
# around it, not from Random. Every pair of transposes and adjoints, alpha
# and beta of the types Bool and T, NaN in C with beta = 0. Its reference
# is `*`, replaced as well, and its tolerance sqrt(eps(T)): it tests that
# the replaced products agree with each other, not their accuracy.
@testset "test/addmul.jl of LinearAlgebra, $T" for T in TYPES
    function edit(file)
        body = file.args[3].args
        random = only(findall(==(:(using Random)), body))
        body[random] = :(import ..rand, ..randn)
        # The file lists its types above the line that samples them.
        at = only(findall(==(:(n_samples = 1.5)), body))
        insert!(body, at, :(mattypes = [Matrix]))
        insert!(body, at, :(celtypes = alleltypes = [$T]))
        return file
    end
    file = temporarily(MIN_SIZE => 1) do
        @test reached(T)
        return include_test(upstream(1), LinearAlgebra, "addmul.jl", edit)
    end
    testdata = invokelatest(getglobal, file, :testdata)
    @test testdata == [(Matrix{T}, Matrix{T}, Matrix{T})]
end

# SPEC.md, Tests, Replacement: test/linalg.jl of MultiFloats.jl, unchanged
# and with its thresholds, with the Ozaki scheme at every size. For N >= 2
# the residuals of LU, QR, and the inverse are the replaced products L * U,
# Q * R, Q' * Q, and inv(A) * A, and Cholesky decomposes the replaced
# A' * A; L * L' (triangular) and the products with a vector are not
# replaced. Its trial counts are 2^(e + SHIFT) with e >= 7: SHIFT = -4 runs
# 1/16 of them. Measured (Julia 1.13.4, all trials): at most 0.51 of each
# threshold, as with the standard product.
@testset "test/linalg.jl of MultiFloats.jl" begin
    shift = -4
    trials(ex) = ex == :(const SHIFT = 0) ? :(const SHIFT = $shift) : ex
    m = upstream(1)
    include_test(m, MultiFloats, "runtests.jl", noinclude)
    temporarily(MIN_SIZE => 1) do
        @test all(reached, TYPES)
        include_test(m, MultiFloats, "linalg.jl", trials)
    end
    @test m.SHIFT == shift
    @test TYPES ⊆ m._MF_TYPES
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
    # A GEMM that throws fails the check as well, and loading goes on.
    @test OzakiScheme.checked() && OzakiScheme.checked(() -> true)
    @test !OzakiScheme.checked(() -> false)
    @test !OzakiScheme.checked(() -> error("no GEMM"))
end

# OzakiScheme.standard: inside it, every operation of SPEC.md, Scope, is
# that of a process that has not loaded OzakiScheme.
@testset "standard, $T" for T in TYPES
    run() = [[f() for (_, (f, _)) in small(T)]; [inside(T)]]
    temporarily(MIN_SIZE => 12) do
        @test hash.(bits.(OzakiScheme.standard(run))) == hashes[T]
        @test all(hash.(bits.(run())) .!= hashes[T])
    end
end

@testset "standard, scope" begin
    T = MultiFloat{Float64, 2}
    (; A, B, C) = scope_matrices(T, 12, 14, 13)
    h = first(hashes[T])
    by(f) = hash(bits(f()))
    product() = A * B
    replaced() = replaces(C, 'N', 'N', A, B, true, false)
    temporarily(MIN_SIZE => 12) do
        # The value of f() is returned, and the replacement is back after f
        # returns and after it throws.
        @test OzakiScheme.standard(() -> 42) === 42
        @test OzakiScheme.standard() do
            return !replaced()
        end
        @test replaced() && by(product) != h
        @test_throws ErrorException OzakiScheme.standard(() -> error("f"))
        @test replaced() && by(product) != h
        # Tasks started inside f use the standard implementation.
        spawned() = fetch(Threads.@spawn A * B)
        @test by(() -> OzakiScheme.standard(spawned)) == h
        @test by(() -> OzakiScheme.standard(() -> fetch(@async A * B))) == h
        # A task started outside keeps the replacement, also while another
        # task is inside standard.
        go = Channel{Nothing}(1)
        outside = Threads.@spawn (take!(go); A * B)
        inner, other = OzakiScheme.standard() do
            put!(go, nothing)
            return A * B, fetch(outside)
        end
        @test hash(bits(inner)) == h && hash(bits(other)) != h
        Chat = ozaki!(copy(C), 'N', 'N', A, B, true, false)
        @test isequal(bits(other), bits(Chat))
        # Nesting: the inner standard ends where it returns, not the outer.
        nested = OzakiScheme.standard() do
            OzakiScheme.standard(() -> nothing)
            return A * B
        end
        @test hash(bits(nested)) == h
        twice() = OzakiScheme.standard(() -> OzakiScheme.standard(product))
        @test by(twice) == h
    end
end

# Which implementation computes a product: one debug line for each product
# of at least min_size, with its sizes p × q × r, and none below.
@testset "debug, $T" for T in TYPES
    (; A, B, C) = scope_matrices(T, 12, 14, 13)
    line(sizes, by) = (:debug, "OzakiScheme: $sizes product of $T by $by")
    ozaki(sizes) = line(sizes, "the Ozaki scheme.")
    standard(why) =
        line("12 × 14 × 13", "the standard implementation: " * why)
    unusable = "a number that is not finite or not normalized."
    A_x, B_x, C_x = copy(A), copy(B), copy(C)
    A_x[12, 14] = NaN
    B_x[1, 1] = unnormalized(T)
    C_x[12, 13] = Inf
    debug = Base.CoreLogging.Debug
    temporarily(MIN_SIZE => 12) do
        @test_logs ozaki("12 × 14 × 13") min_level = debug A * B
        @test_logs ozaki("13 × 14 × 12") min_level = debug B' * A'
        @test_logs ozaki("14 × 12 × 14") min_level = debug A' * A
        @test_logs ozaki("12 × 14 × 13") min_level = debug mul!(
            copy(C), A, B, 3, -2,
        )
        # The first reason that holds, in the order of the README.
        first = standard("the first matrix has " * unusable)
        second = standard("the second matrix has " * unusable)
        update = "the matrix to update has a number that is not finite."
        @test_logs first min_level = debug A_x * B
        @test_logs first min_level = debug A_x * B_x
        @test_logs second min_level = debug A * B_x
        @test_logs standard(update) min_level = debug mul!(C_x, A, B, 3, -2)
        @test_logs ozaki("12 × 14 × 13") min_level = debug mul!(C_x, A, B)
        @test_logs standard("α = 0.") min_level = debug mul!(
            copy(C), A_x, B, 0, -2,
        )
        for (alpha, beta) in ((Inf, -2), (3, NaN), (NaN, Inf))
            @test_logs standard("α or β is not finite.") min_level = debug mul!(
                copy(C), A_x, B, alpha, beta,
            )
        end
        inside = standard("inside OzakiScheme.standard.")
        @test_logs inside min_level = debug OzakiScheme.standard(() -> A * B)
        @test_logs inside min_level = debug OzakiScheme.standard() do
            return A_x * B
        end
    end
    temporarily(MIN_SIZE => 13) do
        @test_logs min_level = debug A * B
        @test_logs min_level = debug OzakiScheme.standard(() -> A * B)
    end
end

# The debug lines are those of JULIA_DEBUG=OzakiScheme, and they are not
# shown without it.
@testset "JULIA_DEBUG" begin
    code = "using MultiFloats, OzakiScheme; A = ones(Float64x2, 3, 3); A * A"
    settings = ["OZAKISCHEME_MIN_SIZE" => "3", "OZAKISCHEME_QUIET" => "true"]
    @test julia(code; env = settings) == ("", "")
    _, err = julia(code; env = [settings; "JULIA_DEBUG" => "OzakiScheme"])
    lines = split(err, '\n'; keepempty = false)
    @test first(lines) == "┌ Debug: OzakiScheme: 3 × 3 × 3 product of " *
        "MultiFloat{Float64, 2} by the Ozaki scheme."
    @test length(lines) == 2 && startswith(last(lines), "└ @ OzakiScheme ")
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
        # A setting that is not valid is reported on load only.
        rm(joinpath(dir, "depot"); recursive = true)
        large = "OZAKISCHEME_MIN_SIZE" => "large"
        _, err = julia(code; env = [path, large])
        lines = split(err, '\n'; keepempty = false)
        @test first(lines) == "precompiled"
        warning = "┌ Warning: OzakiScheme: min_size"
        @test count(startswith(warning), lines) == 1
        @test count(startswith("[ Info: OzakiScheme:"), lines) == 1
    end
end
