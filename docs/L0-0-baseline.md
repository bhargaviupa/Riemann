# L0.0 Baseline: what is assumed, and notation

"From scratch" needs a floor. We assume, without proof, an undergraduate course in:

* **Real analysis**: sup/inf, uniform convergence, differentiation/integration under the
  integral sign (dominated convergence, Fubini–Tonelli), integration by parts, Taylor.
* **Complex analysis**: holomorphic = complex differentiable; Cauchy's theorem and formula,
  Cauchy estimates, power series, identity theorem, maximum modulus, Schwarz lemma,
  Liouville, residue theorem, mean-value property of harmonic functions, Weierstrass
  theorem (locally uniform limits of holomorphic functions are holomorphic), argument
  principle / Rouché.
* **Fourier analysis**: (F) a continuous 1-periodic function whose Fourier coefficients are
  absolutely summable equals its Fourier series everywhere (Fejér/uniqueness).
  (F2) Fourier inversion for g∈L¹ continuous with ĝ∈L¹.
* Elementary number theory: division with remainder, Bézout.

Everything else (Γ, ζ, Poisson summation, Perron, Jensen, Hadamard, …) is proved in the
files below, in this order: abel → euler → poisson → gamma → mellin → phragmen → jensen → hadamard.

## Notation (global)
s=σ+it; p prime; {t}=t−⌊t⌋; B1(t)={t}−½; P2(t)=({t}²−{t})/2 (|P2|≤1/8, P2'=B1 off Z).
γ_E Euler's constant. Λ von Mangoldt, μ Möbius.
**ψ(x)=Σ_{n≥1}e^{-πn²x}** (theta tail, files 01–02); **Ψ(x)=Σ_{n≤x}Λ(n)** (Chebyshev);
**dig(s)=Γ'(s)/Γ(s)** (digamma). Never confuse these three.
