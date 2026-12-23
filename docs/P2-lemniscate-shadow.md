# P2. The "one number" shadow of the announced proof, with objects from Gauss's time

**Status.** Numerical illustration, reproducing Appendix A.1–A.2 of M. O. Rubinstein's outline
of the shortened Alpöge–Claude proof (v1.5.15, 11 December 2026; I read A.1, A.2, A.7 and §5).
**It proves nothing about the Riemann Hypothesis and does not check the announced proof.**
The observation is Rubinstein's; the code and the check are mine. Code: `src/lemniscate_shadow.py`.

## P2.1 The idea

Chebyshev (1850): an integer divisible by many primes but not too large bounds a sum over those
primes from above. He used binomial coefficients; rounding in the exponents limits him to the
right order of magnitude.

Replace the binomial coefficient by A_n = sl⁽ⁿ⁾(0), the n-th derivative at 0 of the lemniscate
sine (sl″ = −2 sl³, sl(z) = z − z⁵/10 + …). These are integers, non-zero only for n ≡ 1 (mod 4).
Because sl has complex multiplication by ℤ[i]:

- A_n is divisible by p^⌊np/(p²−1)⌋ for every prime p ≡ 3 (mod 4) (the primes inert in ℚ(i)),
- and not by the small primes p ≡ 1 (mod 4).

Put λ(k) = Λ(k)(1 − χ₄(k)) (2 log p at odd powers of primes p ≡ 3 mod 4, log 2 at powers of 2) and

    size(n) = log(A_n² / n!),       ramp(n) = Σ_k λ(k) (n/k − 1)₊ .

Rubinstein's two classical facts: both are n log n + n(L′/L(1, χ₄) − γ − 1) + lower order, the
constant in size(n) coming from the lemniscate period ϖ = 2.62205… through Lerch's formula; they
differ by 2n log(2/π) + o(n).

## P2.2 Check

| n | size(n) | ramp(n) | 2n log(2/π) | left over |
|---|---|---|---|---|
| 101 | 245.18 | 333.26 | −91.22 | 3.14 |
| 201 | 621.88 | 798.85 | −181.54 | 4.57 |

These agree with Rubinstein's table to the digits he prints. Exponents of p in A_n against
⌊np/(p²−1)⌋: for n = 101, p = 3, 7, 11, 19, 23: 37, 14, 9, 5, 4 — equal in every case; for
n = 201: 75, 29, 18, 10, 8 — equal. The primes 5, 13, 17, 29 do not divide A₁₀₁ or A₂₀₁.

The 8×8 determinant of (A_{5+4i+4j}) factors completely as
2²¹⁶·3¹⁰⁹·5⁵¹·7³¹·11¹⁷·13¹⁴·17⁸·19⁷·23⁵·29²·31, exactly as printed in his (A.10).

## P2.3 What it shows and where it stops

- The "left over" is small against terms of size hundreds, and it is, up to ½ log n and a
  constant, the error term of a prime sum over p ≡ 3 (mod 4). A one-sided bound for it is the
  shape of inequality that the one-sided criterion of P1.2 needs.
- It is **not** an inequality between divisibility and size. A_n² splits into the part made of
  2 and the inert primes and a cofactor of large primes carrying about half of the logarithm.
  "The cofactor is at least 1" loses a factor of nearly 2. Rubinstein: taking a determinant
  "does not change the share".
- In the proof this gap is closed by a lower bound (his Theorem C) relative to a main term that
  cancels, using Hecke L-values, Galois representations and Euler systems, and the exponent ½
  comes from repeating the gain about √x times with theta lifts. None of that is reproduced here.
- Everything in this file was available by about 1850 (Gauss, Abel, Eisenstein, Chebyshev,
  Dirichlet), except Hurwitz's systematic study of these coefficients (1899). Riemann could have
  seen the phenomenon; this file gives no reason to think he could have finished.
