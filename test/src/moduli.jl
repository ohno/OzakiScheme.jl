using OzakiScheme
using Test

using OzakiScheme: MODULI, blocklength, h, primes, radix, scale, symmod, w
using StableRNGs: StableRNG

include(joinpath(@__DIR__, "..", "reference.jl"))

@testset "moduli" begin
    # The first 16 are the moduli (22) of [2].
    @test primes[1:16] == [
        4194301, 4194287, 4194277, 4194271, 4194247, 4194217, 4194199,
        4194191, 4194187, 4194181, 4194173, 4194167, 4194143, 4194137,
        4194131, 4194107,
    ]
    @test issorted(primes, rev = true) && first(primes) < 2^22
    @test all(gcd(a, b) == 1 for a in primes, b in primes if a != b)
    @test h == (first(primes) - 1) ÷ 2
end

@testset "block length" begin
    # Bit budget of FP64 GEMM: a reduced sum (h + 2), one block of products
    # of residues, and the headroom of symmod (2 m) fit 53 bits; a longer
    # block does not.
    budget(b) = big(b) * h^2 + (h + 2) + 2 * first(primes)
    @test blocklength == 2048
    @test budget(blocklength) <= big(2)^53 < budget(blocklength + 1)
end

@testset "tables, s = $s" for s in (1, 2, 7, 9, 11, 12, 17, 22, 32)
    (; m, minv, y, rho, omega, mu, k) = MODULI[s]
    b = big.(Int.(m))
    M = prod(b)
    @test Int.(m) == primes[1:s] && minv == 1 ./ m
    # (9): (M / m_t) y_t = 1 mod m_t, with symmetric y_t.
    @test all(mod((M ÷ b[t]) * Int(y[t]), b[t]) == 1 for t in 1:s)
    @test all(abs.(y) .<= (m .- 1) ./ 2)
    # The digits of M and M / m_t.
    @test integer(mu) == M && iseven(length(mu))
    @test all(integer(omega[:, t]) == M ÷ b[t] for t in 1:s)
    @test all(0 .<= omega .< radix) && all(0 .<= mu .< radix)
    # rho[c, t] = radix^(c - 1) mod m_t, symmetric.
    @test all(
        mod(big(2)^(w * (c - 1)) - Int(rho[c, t]), b[t]) == 0
            for c in axes(rho, 1), t in 1:s
    )
    @test all(abs.(rho) .<= (m' .- 1) ./ 2)
    # (14) with room to spare: k is the largest with 3 * 2^(2k) <= M.
    @test 3 * big(2)^(2k) <= M < 3 * big(2)^(2k + 2)
    # Bit budget of decompose: the digits hold |a'| < 2^(k + 1), and the
    # sum of residue() for 4 limbs and the sign(a) of truncate! stays below
    # 2^51.
    @test w * size(rho, 1) >= k + 1
    @test all(
        (4 * (radix - 1) + 1) * sum(abs, rho[:, t]) < 2.0^51 for t in 1:s
    )
    # Bit budget of crt!: its sums stay below 2^53.
    @test all(
        h * sum(omega[c, :]) + (s / 2 + 1) * mu[c] < 2.0^53
            for c in eachindex(mu)
    )
end

@testset "symmod" begin
    rng = StableRNG(1)
    m = first(primes)
    for bound in (2.0^51, 2.0^53 - 2m), _ in 1:(10^4)
        a = trunc(bound * (2 * rand(rng) - 1))
        r = symmod(a, Float64(m), 1 / m)
        @test mod(big(a) - big(r), m) == 0
        # Canonical below 2^51, at most 2 off up to the limit.
        @test abs(r) <= (m - 1) ÷ 2 + (bound > 2.0^51 ? 2 : 0)
    end
    # Next to the ties of round, for every modulus: a = n m + (m ± 1) / 2 +
    # delta, with n at the two limits of the comment in src/moduli.jl.
    for m in primes, limit in (2^51 - 1, 2^53 - 2m), n in (0, limit ÷ m - 1)
        for half in ((m - 1) ÷ 2, (m + 1) ÷ 2), delta in -3:3, sign in (1, -1)
            a = sign * (n * m + half + delta)
            r = symmod(Float64(a), Float64(m), 1 / m)
            @test mod(a - Int(r), m) == 0
            @test abs(r) <= (m - 1) ÷ 2 + (abs(a) < 2^51 ? 0 : 2)
        end
    end
    @test [symmod(a, 7) for a in -7:7] ==
        [0, 1, 2, 3, -3, -2, -1, 0, 1, 2, 3, -3, -2, -1, 0]
    @test symmod(big(10)^30, big(m)) == mod(big(10)^30 + m ÷ 2, m) - m ÷ 2
end

@testset "scale" begin
    rng = StableRNG(2)
    for g in (-1200, -1075, -1074, -1023, -1022, -1, 0, 1, 1023, 1024, 1200)
        for x in (0.0, 1.0, -1.5, 2.0^-60, 2.0^60, randn(rng), 2.0^52 + 1)
            @test scale(x, g) === ldexp(x, g)
        end
    end
end
