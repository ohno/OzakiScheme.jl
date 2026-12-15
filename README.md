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
[ Info: OzakiScheme: products of Matrix{MultiFloat{T,N}} (T = Float32, Float64; N = 2, 3, 4) use the Ozaki scheme (mode fast, min_size 352).
```

| Kind          | Covered                                                                         |
| :------------ | :------------------------------------------------------------------------------ |
| Operations    | `A * B`, 3- and 5-argument `mul!`, products with transpose or adjoint, `A' * A` |
| Element types | `MultiFloat{Float32,N}`, `MultiFloat{Float64,N}` (N = 2, 3, 4)                  |
| Array types   | `Matrix` and its strided views                                                  |

- A product is replaced when the smallest of its three dimensions is at least `min_size`. A matrix that contains NaN or Inf uses the standard implementation: `A` and `B`, and for `mul!(C, A, B, α, β)` with β ≠ 0 also `C`. So does an α or β that is NaN or Inf. So does a matrix with a number that is not normalized (`MultiFloats.isnormalized`), such as one built from its limbs.
- The result satisfies `err ≤ max(1, err of the standard product)` on every accuracy test matrix, where `err = max |Ĉᵢⱼ − Cᵢⱼ| / (eps(T) · (|A||B|)ᵢⱼ)` and `C` is the exact product (mode `fast` of SPEC.md). The test matrices are the φ-series `(rand − 0.5)·exp(φ·randn)` with φ = 0.5 to 4 at N = 64 and 256 and with φ = 4 at N = 352, 1024, and 2048, an 8 × 4100 × 8 product, and matrices with condition numbers up to 2^precision at N = 64. From N = 256 up, `err` is compared with the exact product on the 256 elements with the smallest `(|A||B|)ᵢⱼ / (‖A(i,:)‖₂ ‖B(:,j)‖₂)`, where the truncation weighs most, and a bound on the truncation error covers every other element.
- The result is bitwise identical for every number of Julia and BLAS threads, and it satisfies `MultiFloats.isnormalized`.
- Not covered, and left to the standard implementation: matrix-vector products and dot products; `mul!` with a complex α or β; complex, sparse, and structured matrices such as `Symmetric`; other strided arrays such as a reshaped view; element types that are not concrete.

The algorithm is Ozaki scheme II (Algorithm 1 of [arXiv:2504.08009](https://arxiv.org/abs/2504.08009)): scale and truncate both matrices to integers, multiply their residues for s moduli below 2²² with `Float64` GEMM, one call per modulus and per 2048 of the inner dimension, and recover the product by the Chinese remainder theorem.

| Element type          | `Float32x2` | `Float32x3` | `Float32x4` | `Float64x2` | `Float64x3` | `Float64x4` |
| :-------------------- | ----------: | ----------: | ----------: | ----------: | ----------: | ----------: |
| Moduli s              |           8 |          10 |          12 |          13 |          18 |          23 |
| Bits k kept per norm  |          87 |         109 |         131 |         142 |         197 |         252 |

Two limits follow from the algorithm:

- **Accuracy is relative to the norms of the rows of `A` and the columns of `B`.** Each row of `A` and each column of `B` is truncated k bits below its 2-norm, so the error of `Ĉᵢⱼ` is bounded relative to `‖A(i,:)‖₂ ‖B(:,j)‖₂`, not to `(|A||B|)ᵢⱼ`. An element far smaller than the norm of its row or column keeps fewer digits than in the standard product, and one more than k bits below it is dropped. For example, for the 400 × 400 `Float64x2` matrix `A` with `1 + x` on the diagonal and `x` elsewhere, the off-diagonal elements of the product of `A` with the identity matrix `Matrix{Float64x2}(I, 400, 400)` are correct to about 13 digits for `x = 1e-30` and are zero for `x = 1e-80`; the standard product returns `A`. Random matrices reach this limit beyond the tested range of the φ-series: at N = 512, the result still meets `err ≤ max(1, err of the standard product)` for φ = 5, for φ = 6 `err` is 1.8 to 23 for four of the six element types (the standard product: 0.07 to 3.6), and for φ = 8 it is above 10⁴ for all.
- **Memory**: a p × q by q × r product allocates about `8·s·(pq + qr + pr)` bytes, which is 9.3 GB for `Float64x4` at N = 4096.

## Settings

Settings are read when the package loads, from environment variables and from [Preferences.jl](https://github.com/JuliaPackaging/Preferences.jl); the environment variable wins.

| Setting    | Environment variable   | Meaning                                    | Default |
| :--------- | :--------------------- | :----------------------------------------- | :------ |
| `min_size` | `OZAKISCHEME_MIN_SIZE` | Smallest size replaced under `using` alone | `352`   |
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

- The standard implementation is the generic product of LinearAlgebra, measured in a process that has not loaded OzakiScheme. It runs on one thread; in OzakiScheme.jl the GEMM calls use the threads of the BLAS, and the other steps the Julia threads, one here.
- OzakiScheme.jl is measured with `min_size = 1`, so that it computes the product at every size.
- A time is the median of up to 100 runs within 3 seconds; a product that takes longer is timed once. The steps are timed one after another, apart from the product: memory allocation and garbage collection fall differently, so their times do not add up to the time of the product.
- With OpenBLAS, the BLAS that Julia ships, OzakiScheme.jl is faster than the standard product for every element type from N = 352 up. `Float32x2` is the last type to gain: it is slower at N = 288 and level at N = 320 (last table). This is why the default `min_size` is 352. The other types gain from smaller sizes on, `Float64x2` from 256, `Float32x3` from 128, and the rest from 64; lower `min_size` for them.

- Machine: Apple M6, 12 CPU threads, macOS 27.2, load average 1.6, 1.86, 1.98 before the run
- Standard: Julia 1.13.4 with 1 thread(s); BLAS libopenblas64_.0.3.30.dylib with 6 thread(s); OzakiScheme not loaded; MultiFloats 3.3.2, BenchmarkTools 1.8.0, StableRNGs 1.1.0
- OzakiScheme.jl with OpenBLAS: Julia 1.13.4 with 1 thread(s); BLAS libopenblas64_.0.3.30.dylib with 6 thread(s); OzakiScheme loaded; MultiFloats 3.3.2, BenchmarkTools 1.8.0, StableRNGs 1.1.0, OzakiScheme 0.0.1
- OzakiScheme.jl with AppleAccelerate.jl: Julia 1.13.4 with 1 thread(s); BLAS libopenblas64_.0.3.30.dylib, Accelerate, Accelerate with 6 thread(s); OzakiScheme loaded; MultiFloats 3.3.2, BenchmarkTools 1.8.0, StableRNGs 1.1.0, OzakiScheme 0.0.1, AppleAccelerate 0.8.2

### OpenBLAS

`Matrix{Float32x2}`

| N | Standard (ms) | OzakiScheme.jl (ms) | Ratio | Decompose (ms) | GEMM (ms) | Reconstruct (ms) | err, standard | err, OzakiScheme.jl |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 64 | **0.129** | 0.526 | 0.245 | 0.266 | 0.0736 | 0.183 | 0.83 | 0.064 |
| 128 | **1.03** | 2.5 | 0.413 | 1.21 | 0.181 | 1.08 | 0.79 | 0.044 |
| 256 | **8.35** | 10.5 | 0.794 | 3.93 | 1.12 | 4.5 | 0.65 | 0.026 |
| 288 | **11.9** | 13.0 | 0.917 | 4.86 | 1.42 | 4.59 | 0.6 | 0.033 |
| 512 | 67.1 | **45.7** | 1.47 | 15.5 | 8.37 | 13.2 | 0.81 | 0.03 |
| 1,024 | 539.0 | **232.0** | 2.33 | 71.7 | 60.9 | 56.4 | 1.3 | 0.018 |
| 2,048 | 4330.0 | **1040.0** | 4.16 | 273.0 | 467.0 | 234.0 | 0.71 | 0.014 |
| 4,096 | 34800.0 | **5900.0** | 5.9 | 1210.0 | 3620.0 | 985.0 | 1.4 | 0.01 |

`Matrix{Float32x3}`

| N | Standard (ms) | OzakiScheme.jl (ms) | Ratio | Decompose (ms) | GEMM (ms) | Reconstruct (ms) | err, standard | err, OzakiScheme.jl |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 64 | **0.556** | 0.695 | 0.8 | 0.299 | 0.0934 | 0.26 | 0.17 | 0.013 |
| 128 | 4.38 | **3.25** | 1.35 | 1.63 | 0.233 | 1.37 | 0.15 | 0.012 |
| 256 | 35.0 | **13.7** | 2.55 | 4.45 | 1.43 | 3.85 | 0.14 | 0.0052 |
| 288 | 49.6 | **16.9** | 2.94 | 5.49 | 1.77 | 4.68 | 0.13 | 0.008 |
| 512 | 279.0 | **56.9** | 4.91 | 17.8 | 10.4 | 15.1 | 0.21 | 0.012 |
| 1,024 | 2240.0 | **263.0** | 8.49 | 72.2 | 78.1 | 62.3 | 0.18 | 0.005 |
| 2,048 | 17800.0 | **1250.0** | 14.3 | 305.0 | 600.0 | 245.0 | 0.18 | 0.0027 |
| 4,096 | 141000.0 | **7040.0** | 20.1 | 1190.0 | 4670.0 | 983.0 | 0.14 | 0.0026 |

`Matrix{Float32x4}`

| N | Standard (ms) | OzakiScheme.jl (ms) | Ratio | Decompose (ms) | GEMM (ms) | Reconstruct (ms) | err, standard | err, OzakiScheme.jl |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 64 | 1.31 | **0.906** | 1.45 | 0.438 | 0.122 | 0.338 | 0.021 | 0.0019 |
| 128 | 10.5 | **3.98** | 2.64 | 1.96 | 0.283 | 1.73 | 0.024 | 0.0028 |
| 256 | 84.2 | **16.8** | 5.02 | 6.25 | 1.72 | 5.26 | 0.026 | 0.001 |
| 288 | 120.0 | **20.6** | 5.81 | 7.89 | 2.13 | 6.39 | 0.02 | 0.0014 |
| 512 | 675.0 | **69.5** | 9.7 | 24.9 | 12.8 | 21.0 | 0.02 | 0.0013 |
| 1,024 | 5410.0 | **334.0** | 16.2 | 102.0 | 95.3 | 87.1 | 0.026 | 0.00081 |
| 2,048 | 43100.0 | **1560.0** | 27.6 | 408.0 | 738.0 | 348.0 | 0.03 | 0.00068 |
| 4,096 | 344000.0 | **8850.0** | 38.9 | 1600.0 | 5820.0 | 1390.0 | 0.018 | 0.00023 |

`Matrix{Float64x2}`

| N | Standard (ms) | OzakiScheme.jl (ms) | Ratio | Decompose (ms) | GEMM (ms) | Reconstruct (ms) | err, standard | err, OzakiScheme.jl |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 64 | **0.268** | 0.823 | 0.325 | 0.403 | 0.136 | 0.278 | 0.52 | 0.051 |
| 128 | **2.12** | 3.7 | 0.573 | 1.86 | 0.309 | 1.52 | 0.66 | 0.041 |
| 256 | 16.9 | **15.6** | 1.09 | 5.69 | 1.87 | 4.34 | 0.98 | 0.036 |
| 288 | 24.1 | **19.1** | 1.26 | 7.15 | 2.31 | 5.24 | 0.8 | 0.035 |
| 512 | 135.0 | **65.7** | 2.06 | 22.9 | 13.9 | 17.4 | 0.74 | 0.032 |
| 1,024 | 1080.0 | **322.0** | 3.37 | 94.8 | 104.0 | 72.4 | 0.89 | 0.021 |
| 2,048 | 8690.0 | **1580.0** | 5.49 | 389.0 | 809.0 | 291.0 | 0.92 | 0.016 |
| 4,096 | 69600.0 | **9040.0** | 7.7 | 1510.0 | 6230.0 | 1170.0 | 1.8 | 0.011 |

`Matrix{Float64x3}`

| N | Standard (ms) | OzakiScheme.jl (ms) | Ratio | Decompose (ms) | GEMM (ms) | Reconstruct (ms) | err, standard | err, OzakiScheme.jl |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 64 | 3.27 | **1.07** | 3.04 | 0.438 | 0.168 | 0.446 | 0.13 | 0.008 |
| 128 | 26.6 | **5.39** | 4.93 | 2.17 | 0.433 | 2.44 | 0.16 | 0.009 |
| 256 | 214.0 | **21.6** | 9.9 | 6.55 | 2.61 | 7.16 | 0.16 | 0.0076 |
| 288 | 305.0 | **26.4** | 11.6 | 8.22 | 3.29 | 8.86 | 0.16 | 0.0055 |
| 512 | 1720.0 | **93.8** | 18.4 | 25.5 | 19.5 | 29.8 | 0.19 | 0.013 |
| 1,024 | 13800.0 | **444.0** | 31.1 | 107.0 | 147.0 | 126.0 | 0.17 | 0.0051 |
| 2,048 | 111000.0 | **2220.0** | 49.9 | 455.0 | 1150.0 | 548.0 | 0.2 | 0.0038 |
| 4,096 | 889000.0 | **12700.0** | 69.9 | 1790.0 | 9090.0 | 2230.0 | 0.15 | 0.0025 |

`Matrix{Float64x4}`

| N | Standard (ms) | OzakiScheme.jl (ms) | Ratio | Decompose (ms) | GEMM (ms) | Reconstruct (ms) | err, standard | err, OzakiScheme.jl |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 64 | 5.08 | **1.45** | 3.5 | 0.596 | 0.229 | 0.606 | 0.022 | 0.0022 |
| 128 | 40.7 | **7.18** | 5.67 | 2.55 | 0.524 | 3.33 | 0.021 | 0.0024 |
| 256 | 323.0 | **28.8** | 11.2 | 9.03 | 3.22 | 9.59 | 0.034 | 0.0031 |
| 288 | 459.0 | **34.9** | 13.2 | 11.4 | 4.07 | 11.8 | 0.028 | 0.0014 |
| 512 | 2590.0 | **122.0** | 21.2 | 35.2 | 24.0 | 39.7 | 0.054 | 0.002 |
| 1,024 | 20900.0 | **559.0** | 37.4 | 144.0 | 180.0 | 161.0 | 0.037 | 0.00092 |
| 2,048 | 167000.0 | **2730.0** | 61.1 | 602.0 | 1380.0 | 641.0 | 0.02 | 0.00081 |
| 4,096 | 1.36e6 | **15700.0** | 86.2 | 2340.0 | 11300.0 | 2680.0 | 0.02 | 0.00042 |

### AppleAccelerate.jl

`Matrix{Float32x2}`

| N | Standard (ms) | OzakiScheme.jl (ms) | Ratio | Decompose (ms) | GEMM (ms) | Reconstruct (ms) | err, standard | err, OzakiScheme.jl |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 64 | **0.129** | 0.478 | 0.269 | 0.267 | 0.0122 | 0.191 | 0.83 | 0.064 |
| 128 | **1.03** | 1.83 | 0.565 | 0.996 | 0.0718 | 0.732 | 0.79 | 0.044 |
| 256 | 8.35 | **7.84** | 1.07 | 4.08 | 0.57 | 3.1 | 0.65 | 0.026 |
| 288 | 11.9 | **9.38** | 1.27 | 4.86 | 0.717 | 3.73 | 0.6 | 0.033 |
| 512 | 67.1 | **35.4** | 1.89 | 16.1 | 6.75 | 13.3 | 0.81 | 0.03 |
| 1,024 | 539.0 | **224.0** | 2.41 | 71.5 | 30.1 | 56.3 | 1.3 | 0.018 |
| 2,048 | 4330.0 | **783.0** | 5.52 | 286.0 | 251.0 | 234.0 | 0.71 | 0.014 |
| 4,096 | 34800.0 | **4310.0** | 8.07 | 1200.0 | 2100.0 | 986.0 | 1.4 | 0.01 |

`Matrix{Float32x3}`

| N | Standard (ms) | OzakiScheme.jl (ms) | Ratio | Decompose (ms) | GEMM (ms) | Reconstruct (ms) | err, standard | err, OzakiScheme.jl |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 64 | **0.556** | 0.62 | 0.897 | 0.303 | 0.0249 | 0.262 | 0.17 | 0.013 |
| 128 | 4.38 | **2.23** | 1.97 | 1.12 | 0.0897 | 0.974 | 0.15 | 0.012 |
| 256 | 35.0 | **9.13** | 3.83 | 4.44 | 0.714 | 3.84 | 0.14 | 0.0052 |
| 288 | 49.6 | **11.2** | 4.42 | 5.49 | 0.882 | 4.67 | 0.13 | 0.008 |
| 512 | 279.0 | **39.5** | 7.06 | 17.9 | 5.91 | 15.1 | 0.21 | 0.012 |
| 1,024 | 2240.0 | **173.0** | 12.9 | 72.4 | 37.5 | 62.3 | 0.18 | 0.005 |
| 2,048 | 17800.0 | **880.0** | 20.3 | 306.0 | 317.0 | 245.0 | 0.18 | 0.0027 |
| 4,096 | 141000.0 | **4860.0** | 29.1 | 1190.0 | 2610.0 | 986.0 | 0.14 | 0.0026 |

`Matrix{Float32x4}`

| N | Standard (ms) | OzakiScheme.jl (ms) | Ratio | Decompose (ms) | GEMM (ms) | Reconstruct (ms) | err, standard | err, OzakiScheme.jl |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 64 | 1.31 | **0.816** | 1.61 | 0.418 | 0.0176 | 0.336 | 0.021 | 0.0019 |
| 128 | 10.5 | **3.05** | 3.44 | 1.58 | 0.107 | 1.29 | 0.024 | 0.0028 |
| 256 | 84.2 | **12.6** | 6.68 | 6.26 | 0.997 | 5.23 | 0.026 | 0.001 |
| 288 | 120.0 | **15.5** | 7.71 | 7.83 | 1.06 | 6.37 | 0.02 | 0.0014 |
| 512 | 675.0 | **54.0** | 12.5 | 24.8 | 7.09 | 21.6 | 0.02 | 0.0013 |
| 1,024 | 5410.0 | **234.0** | 23.1 | 100.0 | 53.7 | 86.9 | 0.026 | 0.00081 |
| 2,048 | 43100.0 | **1150.0** | 37.5 | 411.0 | 382.0 | 347.0 | 0.03 | 0.00068 |
| 4,096 | 344000.0 | **6220.0** | 55.4 | 1580.0 | 3140.0 | 1390.0 | 0.018 | 0.00023 |

`Matrix{Float64x2}`

| N | Standard (ms) | OzakiScheme.jl (ms) | Ratio | Decompose (ms) | GEMM (ms) | Reconstruct (ms) | err, standard | err, OzakiScheme.jl |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 64 | **0.268** | 0.73 | 0.367 | 0.398 | 0.0329 | 0.277 | 0.52 | 0.051 |
| 128 | **2.12** | 2.64 | 0.801 | 1.43 | 0.116 | 1.1 | 0.66 | 0.041 |
| 256 | 16.9 | **11.1** | 1.53 | 5.68 | 0.935 | 4.34 | 0.98 | 0.036 |
| 288 | 24.1 | **13.7** | 1.76 | 7.09 | 1.16 | 5.23 | 0.8 | 0.035 |
| 512 | 135.0 | **48.1** | 2.81 | 22.8 | 7.68 | 17.4 | 0.74 | 0.032 |
| 1,024 | 1080.0 | **220.0** | 4.92 | 92.4 | 49.8 | 72.5 | 0.89 | 0.021 |
| 2,048 | 8690.0 | **1110.0** | 7.86 | 395.0 | 413.0 | 290.0 | 0.92 | 0.016 |
| 4,096 | 69600.0 | **6160.0** | 11.3 | 1540.0 | 3460.0 | 1170.0 | 1.8 | 0.011 |

`Matrix{Float64x3}`

| N | Standard (ms) | OzakiScheme.jl (ms) | Ratio | Decompose (ms) | GEMM (ms) | Reconstruct (ms) | err, standard | err, OzakiScheme.jl |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 64 | 3.27 | **0.947** | 3.45 | 0.431 | 0.0257 | 0.45 | 0.13 | 0.008 |
| 128 | 26.6 | **3.77** | 7.05 | 1.56 | 0.16 | 1.81 | 0.16 | 0.009 |
| 256 | 214.0 | **14.8** | 14.5 | 6.06 | 1.38 | 7.18 | 0.16 | 0.0076 |
| 288 | 305.0 | **18.3** | 16.7 | 7.49 | 1.86 | 8.95 | 0.16 | 0.0055 |
| 512 | 1720.0 | **65.0** | 26.5 | 24.0 | 10.6 | 29.8 | 0.19 | 0.013 |
| 1,024 | 13800.0 | **317.0** | 43.7 | 102.0 | 67.4 | 126.0 | 0.17 | 0.0051 |
| 2,048 | 111000.0 | **1570.0** | 70.5 | 428.0 | 571.0 | 546.0 | 0.2 | 0.0038 |
| 4,096 | 889000.0 | **8740.0** | 102.0 | 1710.0 | 4930.0 | 2170.0 | 0.15 | 0.0025 |

`Matrix{Float64x4}`

| N | Standard (ms) | OzakiScheme.jl (ms) | Ratio | Decompose (ms) | GEMM (ms) | Reconstruct (ms) | err, standard | err, OzakiScheme.jl |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 64 | 5.08 | **1.29** | 3.94 | 0.59 | 0.0778 | 0.616 | 0.022 | 0.0022 |
| 128 | 40.7 | **5.2** | 7.84 | 2.29 | 0.197 | 2.41 | 0.021 | 0.0024 |
| 256 | 323.0 | **20.7** | 15.6 | 8.48 | 1.84 | 9.7 | 0.034 | 0.0031 |
| 288 | 459.0 | **24.7** | 18.6 | 10.5 | 2.31 | 11.8 | 0.028 | 0.0014 |
| 512 | 2590.0 | **87.7** | 29.6 | 33.6 | 13.0 | 39.7 | 0.054 | 0.002 |
| 1,024 | 20900.0 | **388.0** | 53.8 | 137.0 | 86.8 | 161.0 | 0.037 | 0.00092 |
| 2,048 | 167000.0 | **1970.0** | 84.5 | 570.0 | 710.0 | 648.0 | 0.02 | 0.00081 |
| 4,096 | 1.36e6 | **10800.0** | 125.0 | 2390.0 | 6770.0 | 2670.0 | 0.02 | 0.00042 |

### Around `min_size`

A second run of the same benchmark for `Matrix{Float32x2}`, the last type to gain, between N = 288 and 448.

- Machine: Apple M6, 12 CPU threads, macOS 27.2, load average 1.31, 1.97, 2.12 before the run

| N | Standard (ms) | OzakiScheme.jl, OpenBLAS (ms) | Ratio | OzakiScheme.jl, AppleAccelerate.jl (ms) | Ratio |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 288 | 12.1 | 13.0 | 0.93 | **9.47** | 1.28 |
| 320 | 16.6 | 16.6 | 0.999 | **12.0** | 1.38 |
| 352 | 22.1 | 20.1 | 1.1 | **14.4** | 1.54 |
| 384 | 28.7 | 23.9 | 1.2 | **17.6** | 1.63 |
| 416 | 36.5 | 28.8 | 1.27 | **20.6** | 1.77 |
| 448 | 45.6 | 33.6 | 1.36 | **24.6** | 1.86 |

Reproduce the tables with:

```sh
julia --project=benchmark --startup-file=no -e 'using Pkg; Pkg.instantiate()'
julia --project=benchmark --startup-file=no benchmark/matmul.jl 64 128 256 288 512 1024 2048 4096
julia --project=benchmark --startup-file=no benchmark/matmul.jl 288 320 352 384 416 448
```

## Development

Please open an [issue](https://github.com/ohno/OzakiScheme.jl/issues) to discuss significant changes before you start on them. For collaboration, we follow the [ColPrac](https://github.com/SciML/ColPrac) guidelines. Both human developers and AI coding agents must follow [AGENTS.md](AGENTS.md).

## Citation

If you use this package in your work, please cite it using [CITATION.cff](CITATION.cff).

## Acknowledgments

This package is built on an initial project template generated using [Julia Package Factory](https://github.com/JuliaPackageFactory).
