# L0.2 Euler product, von Mangoldt, Möbius

## Theorem E1 (fundamental theorem of arithmetic)
Every integer n≥2 is a product of primes, uniquely up to order.
*Proof.* Existence: strong induction (n prime or n=ab, 1<a,b<n). Uniqueness: Euclid's lemma
(p|ab ⇒ p|a or p|b): if p∤a, the least positive element d of {px+ay} divides p and a
(division with remainder stays in the set), so d=1, 1=px+ay, b=pbx+aby, p|b. Induct on n. ∎

## Theorem E2 (Euler product; non-vanishing)
For σ>1, Σn^{-s}=∏_p(1−p^{-s})^{-1}, absolutely convergent, and ζ(s)≠0.
*Proof.* For N≥2, ∏_{p≤N}(1−p^{-s})^{-1}=∏_{p≤N}Σ_{k≥0}p^{-ks}=Σ_{n:P⁺(n)≤N}n^{-s}
(multiply out absolutely convergent series; E1 gives each such n exactly once). Hence
|ζ(s)−∏_{p≤N}|≤Σ_{n>N}n^{-σ}→0. Non-vanishing: |p^{-s}|≤2^{-σ}<½, and |log(1−u)|≤2|u|
for |u|≤½, so Σ_p log(1−p^{-s}) converges absolutely; the product equals exp(−that sum)≠0. ∎

Hence log ζ(s):=Σ_pΣ_{k≥1}p^{-ks}/k (a holomorphic branch on σ>1) and ζ=exp(log ζ).

## Theorem E3 (logarithmic derivative; Möbius)
For σ>1: −ζ'/ζ(s)=Σ_nΛ(n)n^{-s}, Λ(p^k)=log p, Λ=0 otherwise; and 1/ζ(s)=Σμ(n)n^{-s}.
*Proof.* Differentiate log ζ termwise (locally uniformly convergent holomorphic series,
Weierstrass): ζ'/ζ=−Σ_pΣ_k(log p)p^{-ks}. For μ: ∏_p(1−p^{-s}) expands (finite products,
absolute convergence) to Σ over squarefree n of (−1)^{ω(n)}n^{-s}. ∎
Also by E1: log n=Σ_{d|n}Λ(d), i.e. ζ'-identity Λ*1=log.

## Corollary E4 (Σ1/p diverges)
*Proof.* For real σ>1: ζ(σ)≥∫_1^∞t^{-σ}dt=1/(σ−1), so log ζ(σ)→∞ as σ→1⁺. But
log ζ(σ)=Σ_pp^{-σ}+Σ_pΣ_{k≥2}p^{-kσ}/k, and the second sum ≤Σ_p1/(p(p−1))<∞. So
Σ_pp^{-σ}→∞ ⇒ Σ_p1/p=∞ (in particular there are infinitely many primes). ∎

## Corollary E5
Σ_nΛ(n)n^{-σ}~1/(σ−1) as σ→1⁺ — from A3/A4 (ζ'/ζ has a simple pole, residue −1, at 1: since
ζ=1/(s−1)+γ_E+…, −ζ'/ζ=1/(s−1)+O(1)).
