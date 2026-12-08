# E1. Equivalent forms of RH (what the Hypothesis actually says)

*Historical context.* von Koch (1901): RH ⇔ Ψ(x)=x+O(√x log²x); Mertens/Titchmarsh: RH ⇔
M(x)=O(x^{1/2+ε}); Li (1997), refined by Bombieri–Lagarias (1999): RH ⇔ λ_n≥0 for all n.
Here we prove: the "error bound ⇒ RH" halves of the first two (short), and Li's criterion in
both directions. ("RH ⇒ error bound" needs truncated explicit formulas / bounds for 1/ζ near the
line and is tracked as E.psi, E.mert.)

## Theorem E1.1 (prime error ⇒ RH)
If Ψ(x)=x+O(x^{θ}) for some θ<1, then ζ(s)≠0 for σ>θ; in particular
Ψ(x)−x=O(x^{1/2+ε}) for every ε>0 ⇒ RH.
*Proof.* For σ>1, −ζ'/ζ(s)=ΣΛ(n)n^{-s}=s∫_1^∞Ψ(x)x^{-s-1}dx (A1). Hence
 −ζ'/ζ(s)−s/(s−1)=s∫_1^∞(Ψ(x)−x)x^{-s-1}dx (using s∫_1^∞x·x^{-s-1}dx=s/(s−1)).
The right side converges absolutely and is holomorphic for σ>θ. So −ζ'/ζ has no pole in σ>θ
except s=1 (accounted for by s/(s−1)): ζ has no zero there (a zero would be a pole of ζ'/ζ). ∎

## Theorem E1.2 (Mertens ⇒ RH)
If M(x)=Σ_{n≤x}μ(n)=O(x^{θ}), θ<1, then ζ(s)≠0 for σ>θ.
*Proof.* 1/ζ(s)=Σμ(n)n^{-s}=s∫_1^∞M(x)x^{-s-1}dx (σ>1; E3, A1) is holomorphic for σ>θ; a zero
of ζ there would be a pole of 1/ζ. ∎

## Li's criterion
Zeros ρ of ξ, w_ρ=1−1/ρ. Define λ_n=lim_{T→∞}Σ_{|γ|<T}[1−w_ρ^n] (symmetric sum).

**Lemma E1.3 (absolutely convergent form).** λ_n=nλ₁+Σ_ρ[1−w_ρ^n−n(1−w_ρ)], the last sum
absolutely convergent, and λ₁=Σ_ρRe(1/ρ)=1+γ_E/2−½log4π>0 (file 02).
*Proof.* 1−w=1/ρ, so Σ_{|γ|<T}[1−w^n]=nΣ_{|γ|<T}1/ρ+Σ_{|γ|<T}[1−w^n−n(1−w)]. For |ρ|≥2,
|1−w|≤½ and with u=1−w=1/ρ one has w=1−u and 1−w^n−nu=−Σ_{k≥2}C(n,k)(−u)^k, so
|1−w^n−n(1−w)|≤Σ_{k≥2}C(n,k)|u|^k≤½n²|u|²(1+|u|)^{n−2}≤½n²|ρ|^{-2}max(1,|w|)^{n}·e^{n/|ρ|}-type
bound; for |ρ|≥n this is ≤n²|ρ|^{-2}, and the finitely many |ρ|<n are finite terms. So the series converges absolutely, and Σ|ρ|^{-2}<∞ (file 02). ∎

**Theorem E1.4 (Li).** RH ⇔ λ_n≥0 for all n≥1.
*Proof.* |w_ρ|²=|ρ−1|²/|ρ|²=1+(1−2β)/|ρ|². So |w_ρ|=1 ⇔ β=½, and |w_ρ|→1 as |γ|→∞.
(⇒) Under RH all |w|=1, w=e^{iφ}, and zeros come in conjugate pairs: each pair contributes
2(1−cos nφ)≥0, so λ_n≥0 (limit of nonnegative partial sums over symmetric sets).
(⇐) Suppose RH fails. Zeros pair as ρ,1−ρ (β<½ and β>½); |w_{1−ρ}|=1/|w_ρ|<1 when |w_ρ|>1. Let
r=max|w_ρ|>1 (the maximum exists: |w|→1), attained by finitely many zeros w_j=re^{iφ_j}, j≤m, and
choose r'<r such that every other zero has |w|≤r' (possible: only finitely many zeros have
|w|>1+ε for each ε>0, and if r' would have to exceed 1 anyway we may take r'=max of the remaining
finitely many values >1 together with 1+ε). By E1.3,
 λ_n=nλ₁+Σ_j[1−w_j^n−n(1−w_j)]+Σ_{other}[1−w^n−n(1−w)].
Third sum: |·|≤½n²r'^nΣ|ρ|^{-2}=O(n²r'^n). Second sum: =−r^nΣ_jcos(nφ_j)+O(n). By Dirichlet's
simultaneous approximation, there are infinitely many n with all |nφ_j mod 2π|<π/3, i.e.
cos(nφ_j)>½. For such n: λ_n≤−½m r^n+O(n²r'^n)+O(n)<0 for n large. ∎

## Numerics (src/riemann_checks.py): λ_1,…,λ_5 from 200 zeros (+ tail) against an independent
formula, positivity (as RH predicts: all λ_n>0 and growing like (n/2)log n).

## Remarks / directions
* λ₁ = Σ Re(1/ρ) is exactly the constant of Proposition 5 (file 02): Li's first coefficient is
  Hadamard's constant B up to sign.
* Under RH, λ_n=(n/2)(log n−1−log2π+γ_E)+O(√n log n); if RH fails λ_n oscillates with exponentially
  growing amplitude r^n. Positivity of the *computed* λ_n for n≤10^4 therefore gives no evidence
  *for* RH unless n is large compared with log of the height: a real, unexplored quantitative
  question (how large an n detects a zero of given distance from the line).
