# The benchmark of SPEC.md: the product of two N x N matrices of the
# phi-series (phi = 1) with the standard implementation and with
# OzakiScheme.jl, on OpenBLAS and on AppleAccelerate.jl.
#
#     julia --project=benchmark --startup-file=no benchmark/matmul.jl [N...]
#
# N defaults to 64, 128, 256, 288, 512, and 1024. Each implementation is
# measured in its own process, so that the standard one runs where
# OzakiScheme has not been loaded (AGENTS.md, Benchmarks). The output is the
# benchmark section of README.md, under its own headings.

using BenchmarkTools: BenchmarkTools, @benchmarkable, median
using LinearAlgebra: BLAS
using MultiFloats: MultiFloats, MultiFloat
using StableRNGs: StableRNGs

include(joinpath(@__DIR__, "..", "test", "matrices.jl"))
include(joinpath(@__DIR__, "..", "test", "reference.jl"))

# What a process measures: every kind in its own process, or the tables.
const KINDS = Sys.isapple() ? ["standard", "openblas", "accelerate"] :
    ["standard", "openblas"]
const kind = get(ARGS, 1, "") in KINDS ? ARGS[1] : "tables"
const arguments = ARGS[(kind == "tables" ? 1 : 2):end]
const sizes = isempty(arguments) ? [64, 128, 256, 288, 512, 1024] :
    parse.(Int, arguments)

if kind == "accelerate"
    using AppleAccelerate: AppleAccelerate
end
if kind in ("openblas", "accelerate")
    using OzakiScheme: OzakiScheme
end

name(::Type{MultiFloat{F, N}}) where {F, N} = "$(F)x$N"

################################################################ MEASUREMENT

# The median time in milliseconds of up to 100 runs within 3 seconds. Every
# measured call has run before on 8 x 8 matrices of the same element type,
# so it is compiled, and BenchmarkTools need not warm up: a product that
# takes minutes runs once.
function ms(benchmark)
    trial = BenchmarkTools.run(
        benchmark; evals = 1, samples = 100, seconds = 3, warmup = false,
    )
    return median(trial).time / 1.0e6
end

# SPEC.md, Benchmark: err on 256 sampled elements.
function sampled_err(rng, Chat, A, B)
    ij = [(rand(rng, axes(A, 1)), rand(rng, axes(B, 2))) for _ in 1:256]
    C = [exact(A[i, :], B[:, j]) for (i, j) in ij]
    return err([Chat[i, j] for (i, j) in ij], first.(C), last.(C))
end

# The time of each step of Algorithm 1 of [2]. Each step takes the result
# that the timed run of the step before it left in `out`.
function steps(A::Matrix{T}, B::Matrix{T}) where {T}
    moduli, out, C = OzakiScheme.Moduli(T), Ref{Any}(), similar(A)
    decompose = ms(
        @benchmarkable $out[] =
            OzakiScheme.decompose('N', 'N', $A, $B, $moduli)
    )
    A_t, B_t, d, e = out[]
    gemm = ms(
        @benchmarkable $out[] =
            OzakiScheme.gemm('N', 'N', $A_t, $B_t, $moduli)
    )
    C_t = out[]
    reconstruct = ms(
        @benchmarkable OzakiScheme.reconstruct!(
            $C, $C_t, $d, $e, true, false, $moduli,
        )
    )
    return [
        "decompose" => decompose, "gemm" => gemm,
        "reconstruct" => reconstruct,
    ]
end

# The time of the product, and err of the product that the last timed run
# left in C.
function measure(::Type{T}, N) where {T}
    rng = StableRNG(N)
    A, B = phi_matrix(rng, T, N, N, 1.0), phi_matrix(rng, T, N, N, 1.0)
    C = Ref{Matrix{T}}()
    results = ["time" => ms(@benchmarkable $C[] = $A * $B)]
    push!(results, "err" => sampled_err(rng, C[], A, B))
    kind == "standard" || append!(results, steps(A, B))
    return results
end

# Accelerate keeps its own number of threads, which BLAS.get_num_threads
# does not report.
blas_threads() = kind == "accelerate" ? AppleAccelerate.get_num_threads() :
    BLAS.get_num_threads()

function environment()
    loaded_libs = BLAS.get_config().loaded_libs
    libraries = unique(basename(l.libname) for l in loaded_libs)
    packages = Module[MultiFloats, BenchmarkTools, StableRNGs]
    kind == "standard" || push!(packages, OzakiScheme)
    kind == "accelerate" && push!(packages, AppleAccelerate)
    loaded = any(id -> id.name == "OzakiScheme", keys(Base.loaded_modules))
    return "Julia $VERSION with $(Threads.nthreads()) thread(s); BLAS " *
        "$(join(libraries, ", ")) with $(blas_threads()) " *
        "thread(s); OzakiScheme $(loaded ? "" : "not ")loaded; " *
        join(("$p $(pkgversion(p))" for p in packages), ", ")
end

# One line per value: element type, N, name, value.
function measure()
    println(join(("environment", environment()), '\t'))
    kind == "standard" || OzakiScheme.gemm_is_exact() ||
        error("GEMM is not exact")
    # Products of every size are replaced, also when this kind is run by
    # hand, without the settings of `lines`.
    kind == "standard" || (OzakiScheme.MIN_SIZE[] = 1)
    for T in TYPES
        measure(T, 8)
        for N in sizes, (key, value) in measure(T, N)
            println(join((name(T), N, key, value), '\t'))
            flush(stdout)
        end
    end
    return nothing
end

##################################################################### TABLES

# The lines of benchmark/matmul.jl <kind> in its own process, in which
# OzakiScheme, if loaded, replaces products of every size.
function lines(kind)
    cmd = `$(Base.julia_cmd()) --startup-file=no --project=$(@__DIR__)
        --threads=$(Threads.nthreads()) $(@__FILE__) $kind $sizes`
    settings = ("OZAKISCHEME_MIN_SIZE" => "1", "OZAKISCHEME_QUIET" => "true")
    return readlines(addenv(cmd, settings...))
end

# (element type, N, name) => value, and the environment.
function results(kind)
    values = Dict{Tuple{String, Int, String}, Float64}()
    environment = ""
    for line in lines(kind)
        fields = split(line, '\t')
        if first(fields) == "environment"
            environment = last(fields)
        else
            T, N, key, value = fields
            values[(T, parse(Int, N), key)] = parse(Float64, value)
        end
    end
    return values, environment
end

digits(x, n) = string(round(x; sigdigits = n))
thousands(n) = replace(string(n), r"(?<=\d)(?=(\d{3})+$)" => ",")
bold(x, best) = x == best ? "**$(digits(x, 3))**" : digits(x, 3)

function table(T, standard, ozaki)
    println("\n`Matrix{$T}`\n")
    println(
        "| N | Standard (ms) | OzakiScheme.jl (ms) | Ratio | Decompose (ms) ",
        "| GEMM (ms) | Reconstruct (ms) | err, standard ",
        "| err, OzakiScheme.jl |",
    )
    println("| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |")
    for N in sizes
        s, o = standard[(T, N, "time")], ozaki[(T, N, "time")]
        row = [
            thousands(N), bold(s, min(s, o)), bold(o, min(s, o)),
            digits(s / o, 3), digits(ozaki[(T, N, "decompose")], 3),
            digits(ozaki[(T, N, "gemm")], 3),
            digits(ozaki[(T, N, "reconstruct")], 3),
            digits(standard[(T, N, "err")], 2), digits(ozaki[(T, N, "err")], 2),
        ]
        println("| ", join(row, " | "), " |")
    end
    return nothing
end

function machine()
    os = Sys.isapple() ? "macOS " * readchomp(`sw_vers -productVersion`) :
        string(Sys.KERNEL)
    load = join(round.(Sys.loadavg(); digits = 2), ", ")
    return "$(Sys.cpu_info()[1].model), $(Sys.CPU_THREADS) CPU threads, " *
        "$os, load average $load before the run"
end

function tables()
    println("- Machine: ", machine())
    standard, environment = results("standard")
    println("- Standard: ", environment)
    for blas in KINDS[2:end]
        ozaki, environment = results(blas)
        println("\nOzakiScheme.jl, ", blas, ": ", environment)
        foreach(T -> table(name(T), standard, ozaki), TYPES)
    end
    return nothing
end

kind == "tables" ? tables() : measure()
