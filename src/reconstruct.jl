using MultiFloats: MultiFloat, renormalize

# Lines 7-10 of Algorithm 1: the digits Z of X = A'B' from its residues
# r[t] = C_t, by the Chinese remainder theorem (9). Every sum is below
# 32 * 2^21 * 2^24 < 2^53, so the digits are exact integers.
function crt!(Z, r, moduli::Moduli)
    (; m, minv, y, omega, mu) = moduli
    kappa = 0.0
    @inbounds for t in eachindex(r)
        # Line 7 and the y_t of (9): r_t = C_t y_t mod m_t, |r_t| < m_t / 2.
        r[t] = symmod(symmod(r[t], m[t], minv[t]) * y[t], m[t], minv[t])
        kappa += r[t] * minv[t]
    end
    # Line 10: X = Y mod M = Y - kappa M for Y = sum(r_t M / m_t). The
    # spare bit of k keeps |X| / M near 1 / 4 at most, far from 1 / 2, so
    # rounding Y / M finds kappa.
    kappa = round(kappa)
    @inbounds for c in eachindex(Z)
        Z[c] = -kappa * mu[c]
    end
    # Line 9: Y = sum(r_t M / m_t), digit by digit.
    @inbounds for t in eachindex(r)
        @simd for c in eachindex(Z)
            Z[c] = muladd(r[t], omega[c, t], Z[c])
        end
    end
    # Carry, so that |Z[c]| <= radix / 2 below the leading digit.
    @inbounds for c in 1:(length(Z) - 1)
        carry = round(Z[c] / radix)
        Z[c] -= carry * radix
        Z[c + 1] += carry
    end
    return Z
end

# Term j of X = sum(term(T, Z, j) * 2^(width(T) * (j - 1))) fits a limb
# of type T: two digits for Float64, one for Float32.
width(::Type{Float64}) = 2w
width(::Type{Float32}) = w
term(::Type{Float64}, Z, j) = @inbounds Z[2j] * radix + Z[2j - 1]
term(::Type{Float32}, Z, j) = @inbounds Z[j]

function leading(::Type{T}, Z) where {T}
    j = length(Z) * w ÷ width(T)
    while j > 1 && iszero(term(T, Z, j))
        j -= 1
    end
    return j
end

# Line 11: x = 2^g X rounded to N limbs. The N + 2 leading terms hold
# width(T) * (N + 1) bits below the leading one, more than the N limbs.
function multifloat(::Type{MultiFloat{T, N}}, Z, g) where {T, N}
    j = leading(T, Z)
    x = renormalize(
        ntuple(Val(N + 2)) do i
            return i > j ? zero(T) :
                T(scale(term(T, Z, j - i + 1), width(T) * (j - i) + g))
        end
    )
    return MultiFloat{T, N}(ntuple(i -> x[i], Val(N)))
end

# C = A B alpha + C beta, as LinearAlgebra.mul! defines it.
axpby(x, alpha, c, beta) = iszero(beta) ? x * alpha : x * alpha + c * beta

# Lines 7-11: C = D^-1 X E^-1, with the 5-argument form of mul!.
function reconstruct!(
        C::AbstractMatrix{T}, C_t, d, e, alpha, beta, moduli::Moduli,
    ) where {T}
    Threads.@threads for j in axes(C, 2)
        r = Vector{Float64}(undef, length(moduli.m))
        Z = Vector{Float64}(undef, length(moduli.mu))
        @inbounds for i in axes(C, 1)
            for t in eachindex(r)
                r[t] = C_t[i, j, t]
            end
            x = multifloat(T, crt!(Z, r, moduli), -d[i] - e[j])
            C[i, j] = axpby(x, alpha, C[i, j], beta)
        end
    end
    return C
end
