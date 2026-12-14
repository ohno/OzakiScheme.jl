# OzakiScheme.jl

[![Julia 1.12+](https://badgen.net/static/Julia/1.12%2B/007ec6?icon=https%3A%2F%2Fraw.githubusercontent.com%2FJuliaLang%2Fjulia-logo-graphics%2Fmaster%2Fimages%2Fjulia-dots.svg)](https://julialang.org/downloads/)
[![Citation](https://img.shields.io/badge/citation-CFF-7A8288)](CITATION.cff)
[![license](https://img.shields.io/github/license/ohno/OzakiScheme.jl?label=license)](LICENSE)
[![code style: runic](https://img.shields.io/badge/code_style-%E1%9A%B1%E1%9A%A2%E1%9A%BE%E1%9B%81%E1%9A%B2-black)](https://github.com/fredrikekre/Runic.jl)
[![contributer's guide: ColPrac](https://img.shields.io/badge/contributer%27s%20guide-ColPrac-blueviolet)](https://github.com/SciML/ColPrac)
[![CI](https://github.com/ohno/OzakiScheme.jl/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/ohno/OzakiScheme.jl/actions/workflows/CI.yml?query=branch%3Amain)
[![Aqua](https://img.shields.io/github/actions/workflow/status/ohno/OzakiScheme.jl/Aqua.yml?branch=main&event=push&label=Aqua&logo=data%3Aimage%2Fsvg%2Bxml%3Bbase64%2CPHN2ZyB4bWxucz0iaHR0cDovL3d3dy53My5vcmcvMjAwMC9zdmciIHZpZXdCb3g9IjAgMCA3OS4zNzUgNTguNjc0Ij48ZyBzdHJva2U9IiNmNWY1ZjUiIHN0cm9rZS13aWR0aD0iNC44ODciPjxjaXJjbGUgZmlsbD0iIzM4OTgyNiIgY3g9IjM5LjY4OCIgY3k9IjIzLjk5MiIgcj0iMjEuNTQ5Ii8%2BPGNpcmNsZSBmaWxsPSIjY2IzYzMzIiBjeD0iMTcuNDQzIiBjeT0iNDEuMjMxIiByPSIxNSIvPjxjaXJjbGUgZmlsbD0iIzk1NThiMiIgY3g9IjYxLjkzMiIgY3k9IjQxLjIzMSIgcj0iMTUiLz48L2c%2BPC9zdmc%2B)](https://github.com/ohno/OzakiScheme.jl/actions/workflows/Aqua.yml?query=branch%3Amain)
[![JET](https://img.shields.io/github/actions/workflow/status/ohno/OzakiScheme.jl/JET.yml?branch=main&event=push&label=%F0%9F%9B%A9%EF%B8%8F%20JET)](https://github.com/ohno/OzakiScheme.jl/actions/workflows/JET.yml?query=branch%3Amain)

OzakiScheme.jl replaces dense matrix products in Julia with the Ozaki scheme, a high-precision product built from exact `Float64` GEMM calls, without any change to user code. Loading the package is the whole interface.

| Unit | Matrix type            | `using OzakiScheme` | `OzakiScheme.pirate!()` |
| :--- | :--------------------- | :------------------ | :---------------------- |
| CPU  | `Matrix{Float32}`      | BLAS                | OS                      |
| CPU  | `Matrix{Float64}`      | BLAS                | OS                      |
| CPU  | `Matrix{Float32xN}`    | OS                  | OS                      |
| CPU  | `Matrix{Float64xN}`    | OS                  | OS                      |
| GPU  | `CuMatrix{Float32}`    | cuBLAS              | OS                      |
| GPU  | `CuMatrix{Float64}`    | cuBLAS              | OS                      |
| GPU  | `CuMatrix{Float32xN}`  | OS                  | OS                      |
| GPU  | `CuMatrix{Float64xN}`  | OS                  | OS                      |
| GPU  | `MtlMatrix{Float32}`   | Metal               | OS                      |
| GPU  | `MtlMatrix{Float64}`   | -                   | -                       |
| GPU  | `MtlMatrix{Float32xN}` | OS                  | OS                      |
| GPU  | `MtlMatrix{Float64xN}` | -                   | -                       |

- OS means OzakiScheme.jl computes the product. `-` means the matrix type cannot exist (Metal has no `Float64`). `Float32xN` and `Float64xN` are the `MultiFloat` types of [MultiFloats.jl](https://github.com/dzhang314/MultiFloats.jl) with N = 2, 3, 4.
- In the `using` column, OS applies from `min_size` up; smaller products use the standard implementation.
- **Loading the package replaces the products of `MultiFloat` matrices** in the whole session, also inside other packages: it adds methods to LinearAlgebra functions for matrices of a type that MultiFloats.jl owns.
- **`OzakiScheme.pirate!()` commits type piracy**: it replaces the products of `Float32` and `Float64` matrices, which belong to Julia itself.
- This version (Stage 1 of [SPEC.md](SPEC.md)) implements the two CPU rows of `MultiFloat` matrices in the `using` column. `pirate!()` and the GPU rows are specified in SPEC.md and not implemented yet.

## Usage

Requires [Julia](https://julialang.org/install/) 1.12 or later.

```julia
import Pkg; Pkg.add(url="https://github.com/ohno/OzakiScheme.jl.git")
```

```julia
using MultiFloats, OzakiScheme
A = Float64x4.(rand(1024, 1024))
B = Float64x4.(rand(1024, 1024))
C = A * B  # computed by the Ozaki scheme
```

Nothing is exported, and no code has to change. To use the package in a program without editing it, load it before the program:

```sh
echo 'using OzakiScheme' > ozaki.jl
julia -L ozaki.jl program.jl
```

or add `using OzakiScheme` to `~/.julia/config/startup.jl`. On load, one line names what is replaced:

```text
[ Info: OzakiScheme: products of Matrix{MultiFloat{T,N}} (T = Float32, Float64; N = 2, 3, 4) use the Ozaki scheme (mode fast, min_size 288).
```

| Kind          | Covered                                                                         |
| :------------ | :------------------------------------------------------------------------------ |
| Operations    | `A * B`, 3- and 5-argument `mul!`, products with transpose or adjoint, `A' * A` |
| Element types | `MultiFloat{Float32,N}`, `MultiFloat{Float64,N}` (N = 2, 3, 4)                  |
| Array types   | `Matrix` and its strided views                                                  |

- A product is replaced when the smallest of its three dimensions is at least `min_size`. A matrix that contains NaN or Inf uses the standard implementation.
- The result satisfies `err ≤ max(1, err of the standard product)` on every accuracy test matrix, where `err = max |Ĉᵢⱼ − Cᵢⱼ| / (eps(T) · (|A||B|)ᵢⱼ)` and `C` is the exact product (mode `fast` of SPEC.md).
- The result is bitwise identical for every number of Julia and BLAS threads, and it satisfies `MultiFloats.isnormalized`.
- Not covered: matrix-vector products and dot products; complex, sparse, and structured matrices such as `Symmetric`.

The algorithm is Ozaki scheme II (Algorithm 1 of [arXiv:2504.08009](https://arxiv.org/abs/2504.08009)): scale and truncate both matrices to integers, multiply their residues for 7 to 22 moduli below 2²² with one `Float64` GEMM each, and recover the product by the Chinese remainder theorem.

## Settings

Settings are read when the package loads, from environment variables and from [Preferences.jl](https://github.com/JuliaPackaging/Preferences.jl); the environment variable wins.

| Setting    | Environment variable   | Meaning                                    | Default |
| :--------- | :--------------------- | :----------------------------------------- | :------ |
| `min_size` | `OZAKISCHEME_MIN_SIZE` | Smallest size replaced under `using` alone | `288`   |
| `quiet`    | `OZAKISCHEME_QUIET`    | `true` suppresses `@info`                  | `false` |

```sh
OZAKISCHEME_MIN_SIZE=128 OZAKISCHEME_QUIET=true julia program.jl
```

```toml
# LocalPreferences.toml, next to the Project.toml that lists OzakiScheme
[OzakiScheme]
min_size = 128
quiet = true
```

## Benchmark

The product of two N × N matrices of the φ-series `(rand − 0.5)·exp(φ·randn)` with φ = 1: the median time in milliseconds, the ratio of the standard time to the time of OzakiScheme.jl, the time of each step of OzakiScheme.jl, and `err` on 256 sampled elements. The faster time is in bold.

- The standard implementation is the generic product of LinearAlgebra, measured in a process that has not loaded OzakiScheme.
- OzakiScheme.jl is measured with `min_size = 1`, so that it computes the product at every size.
- With OpenBLAS, the BLAS that Julia ships, OzakiScheme.jl is faster than the standard product for every element type from N = 288 up; at N = 256 it is slower for `Float32x2`. This is why the default `min_size` is 288. Types with 3 and 4 limbs gain from smaller sizes on; lower `min_size` for them.
- N = 4096 was not measured.

- Machine: Apple M6, 12 CPU threads, macOS 27.2, load average 1.69, 2.2, 2.07 before the run
- Standard: Julia 1.13.4 with 1 thread(s); BLAS libopenblas64_.0.3.30.dylib with 6 thread(s); OzakiScheme not loaded; MultiFloats 3.3.2, BenchmarkTools 1.8.0, StableRNGs 1.1.0
- OzakiScheme.jl with OpenBLAS: Julia 1.13.4 with 1 thread(s); BLAS libopenblas64_.0.3.30.dylib with 6 thread(s); OzakiScheme loaded; MultiFloats 3.3.2, BenchmarkTools 1.8.0, StableRNGs 1.1.0, OzakiScheme 0.0.1
- OzakiScheme.jl with AppleAccelerate.jl: Julia 1.13.4 with 1 thread(s); BLAS libopenblas64_.0.3.30.dylib, Accelerate, Accelerate with 6 thread(s); OzakiScheme loaded; MultiFloats 3.3.2, BenchmarkTools 1.8.0, StableRNGs 1.1.0, OzakiScheme 0.0.1, AppleAccelerate 0.8.2

### OpenBLAS

`Matrix{Float32x2}`

| N | Standard (ms) | OzakiScheme.jl (ms) | Ratio | Decompose (ms) | GEMM (ms) | Reconstruct (ms) | err, standard | err, OzakiScheme.jl |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 64 | **0.134** | 0.496 | 0.271 | 0.251 | 0.0666 | 0.17 | 0.83 | 0.064 |
| 128 | **1.07** | 2.15 | 0.498 | 0.99 | 0.159 | 0.959 | 0.79 | 0.044 |
| 256 | **8.51** | 8.91 | 0.954 | 3.85 | 0.973 | 3.91 | 0.65 | 0.026 |
| 288 | 12.1 | **11.1** | 1.09 | 4.83 | 1.23 | 4.86 | 0.6 | 0.033 |
| 512 | 68.1 | **38.8** | 1.76 | 14.5 | 7.35 | 12.0 | 0.81 | 0.03 |
| 1,024 | 547.0 | **186.0** | 2.95 | 59.9 | 54.0 | 48.7 | 1.3 | 0.018 |
| 2,048 | 4380.0 | **949.0** | 4.62 | 259.0 | 420.0 | 203.0 | 0.71 | 0.014 |

`Matrix{Float32x3}`

| N | Standard (ms) | OzakiScheme.jl (ms) | Ratio | Decompose (ms) | GEMM (ms) | Reconstruct (ms) | err, standard | err, OzakiScheme.jl |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 64 | **0.553** | 0.639 | 0.865 | 0.281 | 0.0841 | 0.24 | 0.17 | 0.013 |
| 128 | 4.43 | **2.98** | 1.49 | 1.52 | 0.214 | 1.23 | 0.15 | 0.012 |
| 256 | 35.2 | **12.4** | 2.84 | 4.26 | 1.29 | 4.53 | 0.14 | 0.0052 |
| 288 | 50.0 | **15.3** | 3.27 | 5.19 | 1.59 | 4.4 | 0.13 | 0.008 |
| 512 | 282.0 | **52.0** | 5.42 | 16.8 | 9.61 | 13.9 | 0.21 | 0.012 |
| 1,024 | 2280.0 | **241.0** | 9.46 | 68.0 | 71.7 | 57.2 | 0.18 | 0.005 |
| 2,048 | 18100.0 | **1140.0** | 15.8 | 278.0 | 562.0 | 225.0 | 0.18 | 0.0027 |

`Matrix{Float32x4}`

| N | Standard (ms) | OzakiScheme.jl (ms) | Ratio | Decompose (ms) | GEMM (ms) | Reconstruct (ms) | err, standard | err, OzakiScheme.jl |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 64 | 1.36 | **0.743** | 1.84 | 0.351 | 0.103 | 0.289 | 0.021 | 0.0019 |
| 128 | 10.8 | **3.62** | 2.97 | 1.78 | 0.265 | 1.54 | 0.024 | 0.0028 |
| 256 | 86.2 | **15.2** | 5.67 | 5.04 | 1.58 | 4.49 | 0.026 | 0.001 |
| 288 | 123.0 | **18.6** | 6.6 | 6.23 | 1.97 | 5.48 | 0.02 | 0.0014 |
| 512 | 689.0 | **63.2** | 10.9 | 19.7 | 11.9 | 17.6 | 0.02 | 0.0013 |
| 1,024 | 5510.0 | **289.0** | 19.0 | 79.4 | 89.5 | 71.9 | 0.026 | 0.00081 |
| 2,048 | 44000.0 | **1400.0** | 31.3 | 320.0 | 692.0 | 286.0 | 0.03 | 0.00068 |

`Matrix{Float64x2}`

| N | Standard (ms) | OzakiScheme.jl (ms) | Ratio | Decompose (ms) | GEMM (ms) | Reconstruct (ms) | err, standard | err, OzakiScheme.jl |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 64 | **0.266** | 0.752 | 0.354 | 0.361 | 0.112 | 0.263 | 0.52 | 0.051 |
| 128 | **2.13** | 3.4 | 0.626 | 1.74 | 0.287 | 1.35 | 0.66 | 0.041 |
| 256 | 17.0 | **14.3** | 1.19 | 5.48 | 1.73 | 4.25 | 0.98 | 0.036 |
| 288 | 24.3 | **17.6** | 1.38 | 6.84 | 2.21 | 5.0 | 0.8 | 0.035 |
| 512 | 137.0 | **61.5** | 2.22 | 21.2 | 13.1 | 16.4 | 0.74 | 0.032 |
| 1,024 | 1090.0 | **299.0** | 3.65 | 85.2 | 99.0 | 68.0 | 0.89 | 0.021 |
| 2,048 | 8760.0 | **1460.0** | 5.99 | 347.0 | 760.0 | 273.0 | 0.92 | 0.016 |

`Matrix{Float64x3}`

| N | Standard (ms) | OzakiScheme.jl (ms) | Ratio | Decompose (ms) | GEMM (ms) | Reconstruct (ms) | err, standard | err, OzakiScheme.jl |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 64 | 3.27 | **0.983** | 3.33 | 0.372 | 0.159 | 0.391 | 0.13 | 0.008 |
| 128 | 26.7 | **4.48** | 5.97 | 1.88 | 0.411 | 2.03 | 0.16 | 0.009 |
| 256 | 215.0 | **18.8** | 11.4 | 6.01 | 2.54 | 6.23 | 0.16 | 0.0076 |
| 288 | 307.0 | **22.8** | 13.5 | 7.37 | 3.2 | 7.65 | 0.16 | 0.0055 |
| 512 | 1730.0 | **82.0** | 21.1 | 23.2 | 19.0 | 25.4 | 0.19 | 0.013 |
| 1,024 | 13900.0 | **414.0** | 33.6 | 98.5 | 142.0 | 104.0 | 0.17 | 0.0051 |
| 2,048 | 112000.0 | **2000.0** | 56.1 | 397.0 | 1080.0 | 415.0 | 0.2 | 0.0038 |

`Matrix{Float64x4}`

| N | Standard (ms) | OzakiScheme.jl (ms) | Ratio | Decompose (ms) | GEMM (ms) | Reconstruct (ms) | err, standard | err, OzakiScheme.jl |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 64 | 5.09 | **1.37** | 3.7 | 0.563 | 0.206 | 0.604 | 0.022 | 0.0022 |
| 128 | 41.0 | **7.0** | 5.85 | 2.81 | 0.53 | 3.29 | 0.021 | 0.0024 |
| 256 | 324.0 | **28.8** | 11.3 | 9.19 | 3.34 | 9.6 | 0.034 | 0.0031 |
| 288 | 461.0 | **34.7** | 13.3 | 11.5 | 4.2 | 12.0 | 0.028 | 0.0014 |
| 512 | 2600.0 | **125.0** | 20.9 | 36.1 | 24.7 | 40.1 | 0.054 | 0.002 |
| 1,024 | 20900.0 | **564.0** | 37.1 | 146.0 | 184.0 | 158.0 | 0.037 | 0.00092 |
| 2,048 | 168000.0 | **2740.0** | 61.3 | 591.0 | 1400.0 | 635.0 | 0.02 | 0.00081 |

### AppleAccelerate.jl

`Matrix{Float32x2}`

| N | Standard (ms) | OzakiScheme.jl (ms) | Ratio | Decompose (ms) | GEMM (ms) | Reconstruct (ms) | err, standard | err, OzakiScheme.jl |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 64 | **0.134** | 0.436 | 0.307 | 0.252 | 0.0109 | 0.167 | 0.83 | 0.064 |
| 128 | **1.07** | 1.68 | 0.638 | 0.924 | 0.0632 | 0.638 | 0.79 | 0.044 |
| 256 | 8.51 | **6.91** | 1.23 | 3.68 | 0.495 | 2.68 | 0.65 | 0.026 |
| 288 | 12.1 | **8.64** | 1.4 | 4.53 | 0.64 | 3.32 | 0.6 | 0.033 |
| 512 | 68.1 | **31.3** | 2.18 | 14.6 | 4.13 | 11.8 | 0.81 | 0.03 |
| 1,024 | 547.0 | **134.0** | 4.09 | 58.2 | 26.3 | 48.0 | 1.3 | 0.018 |
| 2,048 | 4380.0 | **700.0** | 6.26 | 259.0 | 223.0 | 202.0 | 0.71 | 0.014 |

`Matrix{Float32x3}`

| N | Standard (ms) | OzakiScheme.jl (ms) | Ratio | Decompose (ms) | GEMM (ms) | Reconstruct (ms) | err, standard | err, OzakiScheme.jl |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 64 | **0.553** | 0.573 | 0.965 | 0.281 | 0.0135 | 0.241 | 0.17 | 0.013 |
| 128 | 4.43 | **2.04** | 2.17 | 1.04 | 0.0806 | 0.894 | 0.15 | 0.012 |
| 256 | 35.2 | **8.51** | 4.13 | 4.13 | 0.647 | 3.53 | 0.14 | 0.0052 |
| 288 | 50.0 | **10.5** | 4.78 | 5.11 | 0.794 | 4.29 | 0.13 | 0.008 |
| 512 | 282.0 | **36.2** | 7.78 | 16.7 | 5.33 | 13.9 | 0.21 | 0.012 |
| 1,024 | 2280.0 | **161.0** | 14.2 | 68.7 | 33.9 | 57.3 | 0.18 | 0.005 |
| 2,048 | 18100.0 | **811.0** | 22.3 | 274.0 | 285.0 | 226.0 | 0.18 | 0.0027 |

`Matrix{Float32x4}`

| N | Standard (ms) | OzakiScheme.jl (ms) | Ratio | Decompose (ms) | GEMM (ms) | Reconstruct (ms) | err, standard | err, OzakiScheme.jl |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 64 | 1.36 | **0.67** | 2.04 | 0.354 | 0.0167 | 0.289 | 0.021 | 0.0019 |
| 128 | 10.8 | **2.49** | 4.33 | 1.25 | 0.0982 | 1.1 | 0.024 | 0.0028 |
| 256 | 86.2 | **10.4** | 8.29 | 4.93 | 0.792 | 4.41 | 0.026 | 0.001 |
| 288 | 123.0 | **12.9** | 9.54 | 6.16 | 0.975 | 5.46 | 0.02 | 0.0014 |
| 512 | 689.0 | **44.4** | 15.5 | 19.7 | 6.54 | 17.8 | 0.02 | 0.0013 |
| 1,024 | 5510.0 | **195.0** | 28.2 | 79.5 | 61.4 | 71.9 | 0.026 | 0.00081 |
| 2,048 | 44000.0 | **977.0** | 45.1 | 320.0 | 349.0 | 286.0 | 0.03 | 0.00068 |

`Matrix{Float64x2}`

| N | Standard (ms) | OzakiScheme.jl (ms) | Ratio | Decompose (ms) | GEMM (ms) | Reconstruct (ms) | err, standard | err, OzakiScheme.jl |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 64 | **0.266** | 0.667 | 0.399 | 0.364 | 0.0176 | 0.262 | 0.52 | 0.051 |
| 128 | **2.13** | 2.43 | 0.875 | 1.29 | 0.107 | 1.0 | 0.66 | 0.041 |
| 256 | 17.0 | **10.4** | 1.64 | 5.14 | 0.863 | 4.11 | 0.98 | 0.036 |
| 288 | 24.3 | **12.8** | 1.9 | 6.46 | 1.07 | 4.94 | 0.8 | 0.035 |
| 512 | 137.0 | **44.5** | 3.07 | 20.7 | 7.09 | 16.5 | 0.74 | 0.032 |
| 1,024 | 1090.0 | **203.0** | 5.38 | 83.5 | 47.6 | 68.2 | 0.89 | 0.021 |
| 2,048 | 8760.0 | **1030.0** | 8.5 | 340.0 | 382.0 | 273.0 | 0.92 | 0.016 |

`Matrix{Float64x3}`

| N | Standard (ms) | OzakiScheme.jl (ms) | Ratio | Decompose (ms) | GEMM (ms) | Reconstruct (ms) | err, standard | err, OzakiScheme.jl |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 64 | 3.27 | **0.861** | 3.8 | 0.371 | 0.0244 | 0.39 | 0.13 | 0.008 |
| 128 | 26.7 | **3.34** | 8.0 | 1.41 | 0.152 | 1.56 | 0.16 | 0.009 |
| 256 | 215.0 | **13.4** | 16.0 | 5.5 | 1.25 | 6.41 | 0.16 | 0.0076 |
| 288 | 307.0 | **16.2** | 19.0 | 6.7 | 1.73 | 7.57 | 0.16 | 0.0055 |
| 512 | 1730.0 | **57.6** | 30.1 | 22.2 | 10.1 | 25.0 | 0.19 | 0.013 |
| 1,024 | 13900.0 | **274.0** | 50.8 | 94.5 | 66.6 | 103.0 | 0.17 | 0.0051 |
| 2,048 | 112000.0 | **1350.0** | 82.8 | 387.0 | 542.0 | 415.0 | 0.2 | 0.0038 |

`Matrix{Float64x4}`

| N | Standard (ms) | OzakiScheme.jl (ms) | Ratio | Decompose (ms) | GEMM (ms) | Reconstruct (ms) | err, standard | err, OzakiScheme.jl |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 64 | 5.09 | **1.27** | 4.02 | 0.543 | 0.0311 | 0.6 | 0.022 | 0.0022 |
| 128 | 41.0 | **4.82** | 8.49 | 2.15 | 0.195 | 2.37 | 0.021 | 0.0024 |
| 256 | 324.0 | **20.2** | 16.0 | 8.58 | 1.85 | 9.43 | 0.034 | 0.0031 |
| 288 | 461.0 | **24.9** | 18.5 | 10.7 | 2.29 | 11.9 | 0.028 | 0.0014 |
| 512 | 2600.0 | **87.1** | 29.9 | 34.1 | 13.1 | 38.8 | 0.054 | 0.002 |
| 1,024 | 20900.0 | **385.0** | 54.3 | 139.0 | 82.8 | 157.0 | 0.037 | 0.00092 |
| 2,048 | 168000.0 | **1930.0** | 87.2 | 561.0 | 706.0 | 631.0 | 0.02 | 0.00081 |

Reproduce the tables with:

```sh
julia --project=benchmark --startup-file=no -e 'using Pkg; Pkg.instantiate()'
julia --project=benchmark --startup-file=no benchmark/matmul.jl 64 128 256 288 512 1024 2048
```

## Development

Please open an [issue](https://github.com/ohno/OzakiScheme.jl/issues) to discuss significant changes before you start on them. For collaboration, we follow the [ColPrac](https://github.com/SciML/ColPrac) guidelines. Both human developers and AI coding agents must follow [AGENTS.md](AGENTS.md).

## Citation

If you use this package in your work, please cite it using [CITATION.cff](CITATION.cff).

## Acknowledgments

This package is built on an initial project template generated using [Julia Package Factory](https://github.com/JuliaPackageFactory).
