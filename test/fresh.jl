# Fresh state, for tests that must not leak into later tests: other Julia
# processes (settings read on load, thread counts, the standard product
# without OzakiScheme), and global settings that are restored.

# What `code` writes to stdout and to stderr in a fresh Julia process with
# the load path of this one. The OZAKISCHEME_* variables of the caller are
# removed; `env` sets new ones. `--color=no` keeps the log lines plain:
# `Base.julia_cmd()` copies the `--color=yes` that CI starts Julia with.
function julia(code; threads = 1, env = Pair{String, String}[])
    options = `--startup-file=no --color=no --threads=$threads`
    cmd = `$(Base.julia_cmd()) $options -e $code`
    clean = [k => nothing for k in keys(ENV) if startswith(k, "OZAKISCHEME_")]
    load_path = "JULIA_LOAD_PATH" => join(Base.load_path(), ":")
    cmd = addenv(cmd, Dict{String, Any}(clean..., load_path, env...))
    out, err = IOBuffer(), IOBuffer()
    process = run(pipeline(ignorestatus(cmd); stdout = out, stderr = err))
    out, err = String(take!(out)), String(take!(err))
    success(process) || error("the Julia process failed:\n" * err)
    return out, err
end

# f() with the given values in the given Refs, which are restored.
function temporarily(f, settings::Pair...)
    saved = [ref[] for (ref, _) in settings]
    try
        for (ref, value) in settings
            ref[] = value
        end
        return f()
    finally
        for ((ref, _), value) in zip(settings, saved)
            ref[] = value
        end
    end
end
