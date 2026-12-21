# Integers beyond 53 bits are sums of digits: sum(digit[c] * radix^(c - 1)).
const w = 24
const radix = 2.0^w
const radices = ntuple(c -> radix^(c - 1), 16)

# x * 2^g, rounded as ldexp(x, g) rounds it: one product while 2^g is a
# normal number.
scale(x::Float64, g::Int) = -1022 <= g <= 1023 ?
    x * reinterpret(Float64, (g + 1023) << 52) : ldexp(x, g)

isprime(n) = all(!iszero(n % i) for i in 2:isqrt(n))

# The moduli m_t, pairwise coprime: the largest primes below 2^22, as in
# (22) of [2]. A product of two residues then has at most 42 bits.
const primes =
    collect(Iterators.take(Iterators.filter(isprime, (2^22 - 1):-1:2), 32))

# Residues satisfy |a_t| <= h.                                          (12)
const h = (first(primes) - 1) ÷ 2

# Block length of the inner dimension, the q of (21): a reduced sum is at
# most h + 2, each block adds at most blocklength * h^2, and symmod is
# exact up to 2^53 - 2 m.
const blocklength = (2^53 - 2 * first(primes) - (h + 2)) ÷ h^2

# a mod m of (1). round(a / m) * m is an integer below 2^53, so the result
# is exact: |r| <= (m - 1) / 2 for |a| < 2^51, where a / m is rounded as in
# exact arithmetic, and |r| <= (m - 1) / 2 + 2 for |a| <= 2^53 - 2 m.
symmod(a, m, minv) = a - round(a * minv) * m
symmod(a::Integer, m::Integer) = mod(a + m ÷ 2, m) - m ÷ 2

digit(x::Integer, c) = (x >> (w * (c - 1))) % 2^w

struct Moduli
    m::Vector{Float64}      # m_t
    minv::Vector{Float64}   # 1 / m_t
    y::Vector{Float64}      # y_t with (M / m_t) y_t = 1 mod m_t         (9)
    rho::Matrix{Float64}    # rho[c, t] = radix^(c - 1) mod m_t
    omega::Matrix{Float64}  # M / m_t = sum(omega[c, t] * radix^(c - 1))
    mu::Vector{Float64}     # M = sum(mu[c] * radix^(c - 1))             (8)
    k::Int                  # kA = kB                                   (18)
end

function Moduli(s::Int)
    m = big.(primes[1:s])
    M = prod(m)                                                       # (8)
    # (14) with room to spare, 3 * 2^(kA + kB) <= M, and without the q of
    # (17): shift bounds |A'||B'| by the Cauchy-Schwarz inequality.
    k = (ndigits(M ÷ 3, base = 2) - 1) ÷ 2
    n = cld(k + 1, w)                       # digits of A': |a'| < 2^(k + 1)
    l = 2 * cld(ndigits(M, base = 2), 2w)   # digits of M, an even number
    y = [symmod(invmod(M ÷ m_t, m_t), m_t) for m_t in m]
    rho = [symmod(big(2)^(w * (c - 1)), m_t) for c in 1:n, m_t in m]
    omega = [digit(M ÷ m_t, c) for c in 1:l, m_t in m]
    mu = [digit(M, c) for c in 1:l]
    return Moduli(m, inv.(Float64.(m)), y, rho, omega, mu, k)
end

const MODULI = [Moduli(s) for s in eachindex(primes)]
