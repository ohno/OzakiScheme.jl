# AGENTS.md

OzakiScheme.jl replaces matrix products with the Ozaki scheme (a high-precision product built from exact standard-precision GEMM calls) through multiple dispatch. Loading the package is the whole interface. [`SPEC.md`](SPEC.md) is the specification; read it before any task.

A wrong product here is silent, so correctness comes before speed.

## Layout

| Path | Content | Runs |
|---|---|---|
| `src/`, `ext/` | Package code; `ext/` holds the GPU backends (CUDA, Metal, JACC) | - |
| `test/src/` | Tests, mirroring `src/` | Full suite, CI |
| `test/quality/` | Doctests, Aqua, ExplicitImports, Runic, JET | Full suite, CI |
| `test/metal/`, `test/cuda/` | GPU tests, each with its own `Project.toml` | By hand, on a machine with that GPU |
| `benchmark/` | Benchmark script with its own `Project.toml` | By hand, when the task asks |
| `refs/` | Papers the code follows; ignored by git | - |

## Commands

Requires [Julia](https://julialang.org/install/) 1.12 or later. Run every command from the repository root.

```sh
# Install the test dependencies (once).
julia --project=test --startup-file=no -e 'using Pkg; Pkg.instantiate()'

# Format, then check formatting.
julia --project=test --startup-file=no -m Runic --inplace src test benchmark
julia --project=test --startup-file=no -m Runic --check --diff src test benchmark

# Run one test file.
julia --project=test --startup-file=no test/src/<feature>.jl

# Run the full suite (tests, doctests, Aqua, ExplicitImports, Runic, JET).
julia --project=. --startup-file=no -e 'using Pkg; Pkg.test()'

# List source lines the tests never run.
rm -f src/*.cov
julia --project=. --startup-file=no -e 'using Pkg; Pkg.test(coverage=true)'
grep -n "^ *0 " src/*.cov

# Add a dependency, then always resolve the shared workspace manifest.
julia --project=. --startup-file=no -e 'using Pkg; Pkg.add("Name")'
julia --project=test --startup-file=no -e 'using Pkg; Pkg.resolve()'
```

The full suite takes a few minutes; do not interrupt it. Redirect its output to a file and read the `Test Summary:` and `Error` lines. `JET_TEST=false` skips JET.

## Rules

- Stop and ask when `SPEC.md` and the code disagree, when `SPEC.md` does not cover a case, or when a rule here blocks the task. Begin the question with `BLOCKED:`. Do not guess, and do not edit `SPEC.md`.
- Claim only what you ran in this session. Report an estimate as an estimate, and a test you could not run (no GPU, another Julia version) as not run.
- Do not weaken a check, loosen a tolerance, or change a reference value to make a test pass. Fix the code, or explain why the failure is a false positive. The approved exceptions are in the table below.
- Do not fix unrelated problems; report them.
- Do not edit `.github/workflows/`, `LICENSE`, `SPEC.md`, or `version` in `Project.toml` unless a maintainer asks.
- Do not open a pull request unless asked.
- Add only the dependencies listed in `SPEC.md`; ask before adding any other. Do not run `Pkg.update()`, `Pkg.gc()`, or registry operations.
- Other sessions may share this checkout and this machine. Keep changes you did not make, and stop only processes you started.
- If a command in this file fails, report it instead of working around it.

| Check | Approved exception | Reason |
|---|---|---|
| Aqua piracy | `treat_as_own = [MultiFloat]` | `SPEC.md` requires replacing products of `MultiFloat` matrices. |

## Style

The model is MultiFloats.jl (`src/mfmul.jl`, `src/MultiFloats.jl`): simple code that reads like the mathematics.

- Follow the paper: one statement per step of its algorithm, in its order, with its symbols as names (in ASCII, `A_prime` for A′).
- Prefer short functions and one-line definitions; dispatch instead of branching on types.
- Keep lines within 80 columns.
- Write a comment only for what the code cannot say: the equation or algorithm line it implements, or why a bound holds.
- Write docstrings only for public names, and keep them out of the code: put them at the bottom of the file, after all code, each attached by name.

```julia
"""
    pirate!()

Replace the products of `Float32` and `Float64` matrices as well.
"""
pirate!
```

## Conventions

- Use explicit imports: `using Foo: bar` or `import Foo`.
- Put the tests for `src/<feature>.jl` in `test/src/<feature>.jl`, each starting with `using OzakiScheme` and `using Test`.
- A test that needs a fresh process (it calls `OzakiScheme.pirate!()`, or it compares thread counts) starts one with `Base.julia_cmd()`; otherwise the replacement leaks into later tests and checks. A doctest that calls `pirate!()` ends with `unpirate!()`.
- Compute reference values in `BigFloat`, state each tolerance in units of `eps(T)`, and justify it with a comment based on the measured error.
- Generate random test data with `StableRNG` and a fixed seed.
- The function that receives the methods differs between Julia 1.12 and 1.13. Change both branches together and say which version you ran; CI runs both.
- When you add a directory of Julia code, add it to the Runic commands above and to `test/quality/runic.jl`.
- Work on a descriptive branch and make small commits with imperative messages.

## Benchmarks

- Run benchmarks only when the task asks for them.
- Time the standard implementation in a process that has not loaded OzakiScheme; loading replaces the products of `MultiFloat` matrices in that process.
- Before timing, check that no other heavy process is running. Record the machine, OS, Julia version, thread counts (Julia and BLAS), and package versions with every result.
- Put results in the README table; do not commit logs.

## Definition of done

Report a task as done only when all of these hold; otherwise report what failed.

1. The full suite passes.
2. Every new feature or bug fix has a test that fails without it.
3. New code has no untested lines, or you explain why.
4. Every public name has a docstring with a `jldoctest` example.
5. `README.md` shows the main usage of the current public API.
6. The behavior matches `SPEC.md`.

## Report

End every task with three lists: the files you changed; the commands you ran, each with its result line; what you did not run or could not verify, and why.

## Releasing

Only when a maintainer asks: choose the version by [Semantic Versioning](https://semver.org/), set it in `Project.toml` and `CITATION.cff` (`version`, `date-released`), commit, and draft [release notes](https://github.com/JuliaRegistries/Registrator.jl#release-notes). Give the maintainer the commit URL and the notes to post with `@JuliaRegistrator register`. Do not post that comment or create tags yourself; TagBot creates the tag.
