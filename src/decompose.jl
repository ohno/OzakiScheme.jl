using MultiFloats: MultiFloat

# The only access to the internal field of MultiFloats.jl.
limbs(x::MultiFloat) = x._limbs

head(x) = Float64(first(limbs(x)))

# Rows (dims = 1) or columns (dims = 2).
along(dims, i, j) = dims == 1 ? i : j

# Line 1 of Algorithm 1: shifts d with ||2^d[i] A[i, :]||_2 <= 2^k for the
# rows (dims = 1) or the columns (dims = 2) of A, measured on the leading
# limbs. By the Cauchy-Schwarz inequality (section 4.1 of [2]) this gives
# |A'||B'| <= 2^(kA + kB) up to a factor below 1 + 2^-11 for q < 2^40:
# the lower limbs add 2^-24 of a norm and the rounding of the sums q 2^-53;
# the truncation toward zero (truncate!) adds nothing. With
# 3 * 2^(kA + kB) <= M, |X| < M / 2 as line 10 needs.
function shift(A::AbstractMatrix, k::Int, dims::Int)
    a = zeros(size(A, dims))            # max |a_ij| of each row
    for j in axes(A, 2), i in axes(A, 1)
        l = along(dims, i, j)
        a[l] = max(a[l], abs(head(A[i, j])))
    end
    e = [iszero(x) ? 0 : exponent(x) for x in a]
    n = zeros(size(A, dims))            # ||2^-e[i] A[i, :]||_2^2 < 4q
    for j in axes(A, 2), i in axes(A, 1)
        l = along(dims, i, j)
        n[l] += ldexp(head(A[i, j]), -e[l])^2
    end
    # sqrt(n) < 2^cld(exponent(n) + 1, 2); a zero row needs no shift.
    return [
        iszero(n[l]) ? 0 : k - e[l] - cld(exponent(n[l]) + 1, 2)
            for l in eachindex(n)
    ]
end

# Lines 2 and 3: the digits of a' = trunc(2^g a). The limbs truncated one
# by one sum to t, and 2^g a - t has the sign of f, the fraction of the
# first limb that 2^g does not make an integer: the limbs of a normalized
# number below it sum to less than a unit in its last place. So a' = t,
# or t - sign(a) where f and a have opposite signs; |a' - 2^g a| < 1 and
# |a'| <= |2^g a| < 2^(k + 1) <= radix^length(a_prime). The 53 bits of a
# limb lie in the digit of its leading bit and the three below.
function truncate!(a_prime, a::NTuple, g)
    fill!(a_prime, 0.0)
    f = 0.0
    for limb in a
        r = scale(Float64(limb), g)
        # Below 1, the fraction is the limb: its sign survives underflow.
        iszero(f) && (f = abs(r) < 1 ? Float64(limb) : r - trunc(r))
        abs(r) < 1 && continue
        top = min(exponent(r) ÷ w + 1, length(a_prime))
        @inbounds for c in top:-1:max(top - 3, 1)
            q = trunc(r / radices[c])
            a_prime[c] += q
            r -= q * radices[c]
        end
    end
    s = sign(Float64(first(a)))
    f * s < 0 && (a_prime[1] -= s)
    return a_prime
end

# Lines 4 and 5: a' mod m_t. A digit of a' is the sum of one digit of
# each of the N <= 4 limbs, at most radix - 1 each, and the lowest also
# holds the sign(a) of truncate!: every digit is below 4 radix. With at
# most 15 digits the sum is below 4 * 15 * 2^24 * 2^21 < 2^51: it is exact
# in any order, and symmod returns |a'_t| <= (m_t - 1) / 2.
function residue(a_prime, rho, m, minv)
    a = 0.0
    @inbounds @simd for c in eachindex(a_prime)
        a = muladd(a_prime[c], rho[c], a)
    end
    return symmod(a, m, minv)
end

# The columns of A, one part for each thread.
parts(A) = Iterators.partition(
    axes(A, 2), max(cld(size(A, 2), Threads.nthreads()), 1),
)

# Lines 1-5 for A' = trunc(DA) (dims = 1) or B' = trunc(BE) (dims = 2):
# the residues, one matrix per modulus, and the shifts. The digits of a
# column are kept in a_prime: the residues of one modulus are then written
# in the order of memory, where the next modulus is a whole matrix away.
function residues(A::AbstractMatrix{<:MultiFloat}, moduli::Moduli, dims::Int)
    (; m, minv, rho) = moduli
    d = shift(A, moduli.k, dims)
    A_t = Array{Float64}(undef, size(A)..., length(m))
    Threads.@threads for columns in collect(parts(A))
        a_prime = Matrix{Float64}(undef, size(rho, 1), size(A, 1))
        @inbounds for j in columns
            for i in axes(A, 1)
                g = d[along(dims, i, j)]
                truncate!(view(a_prime, :, i), limbs(A[i, j]), g)
            end
            for t in eachindex(m), i in axes(A, 1)
                A_t[i, j, t] = residue(
                    view(a_prime, :, i), view(rho, :, t), m[t], minv[t],
                )
            end
        end
    end
    return A_t, d
end
