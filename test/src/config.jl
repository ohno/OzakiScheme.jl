using OzakiScheme
using Test

using OzakiScheme: MIN_SIZE, QUIET, configure!, setting

@isdefined(temporarily) || include(joinpath(@__DIR__, "..", "fresh.jl"))

@testset "setting" begin
    withenv("OZAKISCHEME_MIN_SIZE" => "17", "OZAKISCHEME_QUIET" => "true") do
        @test setting("min_size") == "17"
        @test setting(Int, "min_size", 5) === 17
        @test setting(Bool, "quiet", false) === true
    end
    # Neither the environment variable nor a preference: the default.
    withenv("OZAKISCHEME_MIN_SIZE" => nothing) do
        @test setting("min_size") === nothing
        @test setting(Int, "min_size", 5) === 5
    end
    withenv("OZAKISCHEME_MIN_SIZE" => "large") do
        message = "OzakiScheme: min_size = large is not of type Int64; using 5."
        warning = (:warn, message)
        @test (@test_logs warning setting(Int, "min_size", 5)) === 5
    end
end

@testset "configure!" begin
    variables = ("OZAKISCHEME_MIN_SIZE" => "17", "OZAKISCHEME_QUIET" => "true")
    temporarily(MIN_SIZE => 5, QUIET => false) do
        withenv(configure!, variables...)
        @test (MIN_SIZE[], QUIET[]) === (17, true)
        # A setting that is not given keeps its value.
        withenv(configure!, "OZAKISCHEME_MIN_SIZE" => nothing, variables[2])
        @test (MIN_SIZE[], QUIET[]) === (17, true)
    end
end

@testset "settings" begin
    @test OzakiScheme.settings() === (min_size = MIN_SIZE[], quiet = QUIET[])
    temporarily(MIN_SIZE => 17, QUIET => true) do
        @test OzakiScheme.settings() === (min_size = 17, quiet = true)
    end
end

# SPEC.md, Tests, Settings: environment variables and Preferences switch
# the settings and the messages, each checked in a separate process.
@testset "settings on load" begin
    load = "using OzakiScheme: MIN_SIZE, QUIET; print(MIN_SIZE[], ' ', QUIET[])"
    info(min_size) = "[ Info: OzakiScheme: products of " *
        "Matrix{MultiFloat{T,N}} (T = Float32, Float64; N = 2, 3, 4) use " *
        "the Ozaki scheme (mode fast, min_size $min_size).\n"
    # SPEC.md, Behavior: one @info line on load.
    @test julia(load) == ("288 false", info(288))
    @test julia(replace(load, "using" => "import")) ==
        ("288 false", info(288))
    @test julia(load; env = ["OZAKISCHEME_QUIET" => "true"]) == ("288 true", "")
    @test julia(load; env = ["OZAKISCHEME_MIN_SIZE" => "7"]) ==
        ("7 false", info(7))
    settings = "using OzakiScheme; print(OzakiScheme.settings())"
    @test julia(settings; env = ["OZAKISCHEME_QUIET" => "true"]) ==
        ("(min_size = 288, quiet = true)", "")
    @test julia(settings; env = ["OZAKISCHEME_MIN_SIZE" => "7"]) ==
        ("(min_size = 7, quiet = false)", info(7))
    out, err = julia(load; env = ["OZAKISCHEME_MIN_SIZE" => "large"])
    @test out == "288 false"
    @test occursin("min_size = large is not of type Int64; using 288.", err)

    # Preferences: an environment that depends on OzakiScheme, at the end
    # of the load path.
    uuid = Base.PkgId(OzakiScheme).uuid
    mktempdir() do dir
        project = "[deps]\nOzakiScheme = \"$uuid\"\n"
        write(joinpath(dir, "Project.toml"), project)
        write(
            joinpath(dir, "LocalPreferences.toml"),
            "[OzakiScheme]\nmin_size = 9\nquiet = true\n",
        )
        path = "JULIA_LOAD_PATH" => join([Base.load_path(); dir], ":")
        @test julia(load; env = [path]) == ("9 true", "")
        # The environment variable wins over the preference.
        variables = ("MIN_SIZE" => "11", "QUIET" => "false")
        variables = ["OZAKISCHEME_" * k => v for (k, v) in variables]
        @test julia(load; env = [path; variables]) == ("11 false", info(11))
    end
end
