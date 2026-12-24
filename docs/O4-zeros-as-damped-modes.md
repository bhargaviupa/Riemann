# O4. Zeros as damped oscillations: an operator estimated from the primes alone

**Status.** EXPLORATORY numerical experiment. Nothing here is a proof or progress toward one. The
mathematics behind it is classical (Euler–Maclaurin and the explicit formula); what is done here is
to arrange it as a concrete "quantum system" test and run it. Code: `src/prime_resonance_experiment.py`.

**The question.** The Hilbert–Pólya idea asks for an operator whose eigenvalues are the heights of
the zeros. A side idea pursued in this project: the ½ in Re s = ½ might be read as a limit, seen only
"at infinity", of finite approximations. This file makes one precise version of that and tests it.

## O4.1 The spiral (Part A)

Let f_N(s) = Σ_{n≤N} n^{−s} + N^{1−s}/(s−1). By Euler–Maclaurin (file L0-1),
ζ(s) − f_N(s) = −½N^{−s} + O(|s|N^{−σ−1}). So near a simple zero ρ of ζ, f_N has a zero ρ_N with

  ρ_N − ρ ≈ N^{−ρ} / (2ζ′(ρ)),

to first order. In the variable τ = log N this is e^{−τ·Re ρ}·e^{−iτ·Im ρ}: a rotation at angular
speed Im ρ, shrinking at rate Re ρ. The zero of the truncated function spirals into the true zero,
and the zero itself is the complex frequency of the spiral.

*Computed* (first zero): offsets in real part +0.019, +0.055, −0.047, +0.040 at N = 20, 40, 80, 160,
changing sign as predicted; |ρ_N − ρ|·√N stays between 0.52 and 0.77, against the first-order value
1/(2|ζ′(ρ₁)|) ≈ 0.63 (ζ′(ρ₁) quoted from memory). The first-order law is only rough at these N.
Without the tail term N^{1−s}/(s−1) the zeros of the bare partial sums do not converge at all.

*Reading.* A mode e^{−τ/2}e^{−itτ} is a state of energy t leaking at rate ½. If every mode leaks at
the same rate, multiplying by e^{τ/2} = √N removes the leak and leaves pure oscillation. So:
**RH ⇔ all modes are damped at the common rate ½ ⇔ after the √N rescaling the evolution in
τ = log N neither grows nor decays.** This is the dilation picture of Berry and Keating (file Q3),
where ½ is the factor that makes x ↦ λx norm-preserving on L²(dx).

## O4.2 An operator from the primes (Part B)

Part A uses the zeros. Part B does not. Let ψ₁(x) = Σ_{n≤x} Λ(n)(x − n). The explicit formula
(file 05, integrated once) gives

  ψ₁(x) = x²/2 − Σ_ρ x^{ρ+1}/(ρ(ρ+1)) − x·log 2π + (bounded terms),

so the signal, built from primes only,

  g(τ) = (ψ₁(x) − x²/2 + x log 2π) / x^{3/2},  x = e^τ,

is −Σ_ρ e^{(ρ−½)τ}/(ρ(ρ+1)) up to terms O(e^{−3τ/2}). The shift g(τ) ↦ g(τ + Δ) is linear, and on
the span of the modes it is the diagonal operator with entries e^{(ρ−½)Δ}. Its eigenvalues lie on the
unit circle exactly when Re ρ = ½. The experiment estimates this shift as a finite matrix A from
samples of g (the ESPRIT method: singular value decomposition of the matrix of delayed samples), and
reads off (ρ − ½) = log(eigenvalue)/Δ.

*Computed* (Δ = 0.02, x from 50 to X, 60 modes kept; estimated Re ρ / Im ρ):

| X | zero 1 | zero 2 | zero 3 | zero 4 | zero 5 | zero 6 |
|---|---|---|---|---|---|---|
| 10⁴ | 0.499 / 14.135 | 0.503 / 21.022 | 0.501 / 25.007 | 0.516 / 30.429 | 0.490 / 32.931 | 0.488 / 37.572 |
| 10⁵ | 0.501 / 14.135 | 0.500 / 21.023 | 0.498 / 25.009 | 0.500 / 30.430 | 0.490 / 32.933 | 0.509 / 37.580 |
| 10⁶ | 0.501 / 14.134 | 0.498 / 21.022 | 0.500 / 25.010 | 0.498 / 30.427 | 0.500 / 32.940 | 0.504 / 37.584 |
| 10⁷ | 0.500 / 14.135 | 0.499 / 21.023 | 0.500 / 25.011 | 0.497 / 30.424 | 0.502 / 32.938 | 0.501 / 37.585 |

True heights: 14.135, 21.022, 25.011, 30.425, 32.935, 37.586. The largest error in the real part
over these six falls from 0.016 (X = 10⁴) to 0.003 (X = 10⁷). In this sense the ½ does appear as a
limit of finite data: the estimate from primes up to X tightens around ½ as X grows.

*Control.* A fake mode with real part 0.7 at height 27, added to the signal with a small amplitude,
is reported as 0.700 / 27.001. So the method is able to see a zero off the line; it is not built to
return ½.

*The matrix.* At X = 10⁶ the 60×60 matrix A has 44 eigenvalues within 0.001 of the unit circle; the
rest are spurious modes of the fit (largest deviation 0.30) and carry no information.

## O4.3 What this is and is not

* It is a finite matrix, built from primes with no zero as input, whose leading eigenvalues encode
  the first zeros, real part included. That is a working, checkable instance of "an operator from
  the primes".
* It is **not** a Hilbert–Pólya operator. A is fitted to data; it is not given by a formula, it is
  not exactly unitary, and nothing forces its eigenvalues onto the circle. "A has eigenvalues on the
  circle for every X" is a restatement of ψ(x) − x = O(x^{½+ε}), which is equivalent to RH (file E1).
  The experiment observes this; it cannot explain it.
* Recovering zeros from primes by Fourier-type analysis is well known. The parts that may be of
  interest are the framing as a shift operator with a measurable damping rate, and the control.
* What a real construction would need: a norm on a space of functions of τ, defined without
  reference to the zeros, that the shift provably preserves. See O4.4.

## O4.4 The search for the norm (Part C)

**Which norms can exist.** Let V be the span of the modes e^{μ_k τ}, μ_k = ρ_k − ½. A Hermitian form
Q on V is preserved by every shift exactly when Q(e_j, e_k)·(e^{(μ_j + \bar μ_k)Δ} − 1) = 0 for all
j, k and Δ. If all μ_k are purely imaginary and distinct, this forces Q to be diagonal in the modes:
Q(Σ a_k e_k) = Σ w_k|a_k|² with arbitrary weights w_k > 0. If some μ_k has non-zero real part, then
Q(e_k, e_k) = 0 and no positive-definite invariant form exists. So (elementary linear algebra):
**a shift-invariant norm on the modes exists if and only if RH holds, and then it is a weighted sum
of squared mode amplitudes.** There is no other kind to look for.

**A candidate defined without the zeros.** The weights w_k = 1 give the mean square

  ‖g‖² = lim_{T→∞} (1/T) ∫₀ᵀ |g(τ)|² dτ,

which mentions no zero and is shift-invariant whenever the limit exists. If RH holds and the zeros
are simple, g is an absolutely convergent sum of pure oscillations, the limit exists, and
‖g‖² = Σ_ρ 1/|ρ(ρ+1)|². The shift is then unitary on the closure of the translates of g, and its
generator is a self-adjoint operator whose spectrum is the set of heights of the zeros (the standard
construction of Wiener and Besicovitch for almost-periodic functions). If RH fails, g grows
exponentially along some sequence and the mean square is infinite (standard, not proved here).
Mean squares of this kind go back to Cramér (1922, from memory).

*Computed.*
* Mean square of g over successive windows of length 2 in τ, primes up to 10⁷:
  8.30, 6.87, 7.58, 7.18, 7.66, 7.62 (×10⁻⁵): stationary, no trend.
* Predicted value Σ_ρ 1/|ρ(ρ+1)|² from the first 80 zeros: 7.358×10⁻⁵. Measured from primes over
  the whole range: 7.420×10⁻⁵ (0.8% apart).
* Normalising by x^{1+σ} in place of x^{3/2}, the exponent σ at which the window means neither grow
  nor decay, fitted by least squares: 0.4989.
* Gram matrix of 41 delayed copies of g in this inner product: smallest eigenvalue 2.6×10⁻⁷ > 0;
  relative failure of the shift to preserve it 0.6%, a boundary effect of the finite range.

**What the search found.** The norm exists, is classical, and is unique up to the choice of
weights; in it the shift is unitary and its generator has the zeros as spectrum. But it is a
*conditional* Hilbert–Pólya operator: the norm is finite only if RH holds, so it restates the
problem as "the mean square of the prime remainder, scaled by x^{3/2}, is finite". The unconditional
form of the same statement is Weil's positivity criterion (file O1), where the quadratic form is
written out from the primes and the Gamma factor, and positivity is what nobody can prove. The
search therefore ends where the Connes programme starts; it does not produce a new route.

**The one thing that is specific to this framing.** RH becomes a statement about a single number:
the growth rate of the window mean squares, measured above as 2·(0.4989 − ½) ≈ −0.002 per unit of
τ, consistent with 0. An off-line zero at real part β would make it 2β − 1 > 0 eventually, but
"eventually" can be far beyond any computation, because its amplitude 1/|ρ(ρ+1)| is tiny for a high
zero. The numerics cannot exclude that.
