# E3. The de Bruijn–Newman constant (E.dbn)

Status: de Bruijn's theorem, Λ≤½ and RH ⇔ Λ≤0 are **proved below** (section "de Bruijn's theorem"; not
independently reviewed). Newman's Λ>−∞, Rodgers–Tao's Λ≥0 and the numerical upper bounds are **cited**.

Ξ_τ(x)=2∫_0^∞e^{τu²}Φ(u)cos(xu)du, Φ as in file H2 (so Ξ_0=Ξ). Polymath normalisation:
H_t(z)=Ξ_{t/4}(z/2)/8.

## Derived here
* **Backward heat equation**: ∂_τΞ_τ=−∂_x²Ξ_τ (differentiate under the integral).
* **Zero dynamics**: at a simple zero, ẋ_j=Ξ''/Ξ'(x_j)=2Σ'_{k≠j}1/(x_j−x_k) (Hadamard product in x,
  symmetric summation). For the j-th positive zero: ẋ_j=1/x_j+4x_jΣ_{k≠j}1/(x_j²−x_k²).
  Zeros *repel* as τ increases and attract as τ decreases.
* **Test** (`src/debruijn_newman.py`): finite-difference velocities of the first three zeros at τ=0
  are −1.15926, −1.50999, −1.17167; the repulsion law with our 1000 zeros (+tail) gives
  −1.15928, −1.51001, −1.17169.

## Cited theorems (constants checked against sources, see SOURCES.md)
* de Bruijn (1950): now proved below.
* Newman (1976): there is Λ with real-rootedness ⇔ t≥Λ; conjectured Λ≥0 ("RH, if true, is barely true").
* RH ⇔ Λ≤0: proved below. Rodgers–Tao (2018): Λ≥0. Polymath 15 (2019): Λ≤0.22; Platt–Trudgian (2021): Λ≤0.2.
  So RH ⇔ Λ=0.

## de Bruijn's theorem (proved here)
Class 𝓚: functions F(x)=∫_ℝK(u)e^{ixu}du with K real, even, continuous, |K(u)|≤C exp(cu²−e^{|u|}).
Every Ξ_τ is in 𝓚 (K=e^{τu²}Φ, H2). A function in 𝓚 is entire, even, real on ℝ, and of order ≤1:
|F(x+iy)|≤∫|K|e^{|y||u|}du≤exp(C′|y|log(2+|y|)). By Hadamard (L0-8) and evenness,
 F(z)=c·z^{2m}Π_k(1−z²/ρ_k²), Σ|ρ_k|^{-2}<∞, and the zero set is symmetric under z↦−z and z↦z̄.
**Lemma dB (strip shrinking).** Let F∈𝓚, F≢0, have all zeros in |Im z|≤Δ, and λ>0. Then all zeros of
 F_λ(z):=½[F(z+iλ)+F(z−iλ)] lie in |Im z|≤√(max(Δ²−λ²,0)).
*Proof.* Let z=x+iy with y>0 and y²>Δ²−λ². For a pair of zeros a±ib (0≤b≤Δ), with X=x−a:
 |z+iλ−a−ib|²|z+iλ−a+ib|²−|z−iλ−a−ib|²|z−iλ−a+ib|²=4yλ·[2X²+2y²+2λ²−2b²]>0
(expand (X²+(A−b)²)(X²+(A+b)²)=X⁴+2X²(A²+b²)+(A²−b²)² with A=y±λ); for a real zero, |z+iλ−a|>|z−iλ−a|.
Every factor of the product thus has larger modulus at z+iλ than at z−iλ (the normalising constants
ρ_k^{-2} are the same), and the product converges, so |F(z+iλ)|>|F(z−iλ)| and F_λ(z)≠0. For y<0 use
symmetry. ∎
(Checked on 200 random real polynomials with zeros in a strip: the largest violation of the bound is
6·10⁻¹⁰, rounding at double zeros.)
**Lemma (the operator).** F_λ has kernel K(u)cosh(λu); so F_λ∈𝓚, and applying the step n times with
nλ²/2=s gives kernel K(u)cosh(λu)^n, which increases to K(u)e^{su²} (cosh x≤e^{x²/2}, n log cosh(λu)→su²).
Hence the n-fold iterate of Ξ_τ converges to Ξ_{τ+s} uniformly on compact sets (dominated convergence).
**Theorem dB (de Bruijn 1950).** If the zeros of Ξ_τ lie in |Im x|≤Δ, then for s>0 the zeros of Ξ_{τ+s} lie
in |Im x|≤√(max(Δ²−2s,0)).
*Proof.* n steps of size λ=√(2s/n) shrink Δ² by nλ²=2s (Lemma dB); the limit function Ξ_{τ+s}≢0 inherits
the zero-free region by Hurwitz' theorem. ∎
**Corollaries.** (i) The zeros of Ξ₀=Ξ lie in |Im x|≤½ (critical strip), so Ξ_τ has only real zeros for
τ≥1/8 (Polymath t≥½): **Λ≤½**. (ii) If Ξ_τ has only real zeros, so has Ξ_{τ′} for τ′>τ. (iii) The set of τ
with only real zeros is closed (Hurwitz), hence equals [Λ/4,∞) for a unique Λ∈[−∞,½]. (iv) **RH ⇔ Ξ₀ has
only real zeros ⇔ Λ≤0.** ∎
Not proved here: Λ>−∞ (Newman), Λ≥0 (Rodgers–Tao), Λ≤0.2 (Polymath 15, Platt–Trudgian).

## Why it matters for the programme
The flow is the Dyson-Brownian-motion-like deterministic dynamics of the zeros. RH says the zeros
at τ=0 are *already* real, but any backward evolution, however small, pushes some pair together
into the complex plane (Rodgers–Tao). So no proof of RH can be "robust" under this deformation: an
argument that would also apply to Ξ_τ for small τ<0 must fail. This is a useful filter for
proposed proof strategies (including operator constructions).
