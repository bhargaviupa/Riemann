# 02. ξ has order 1; the Hadamard product (R5)

Riemann wrote (§1 of the memoir) that ξ(t)=ξ(0)∏(1−t²/α²) "very probably", with
the product over the roots α of ξ(½+iα)=0. Hadamard proved it in 1893 (for this
reason). Here we give the full argument, citing only the general factorization
theorem.

**Lean.** Lemma 3 and Theorem 2 are machine-checked in `lean/RiemannLean/File02.lean`. The rest is not
repeated there: Hadamard's factorisation and the product for ξ are already formalised in the public
TauCeti library. See `docs/LEAN.md` and `docs/LEAN-MAP.md`.

Notation as in file 01: s=σ+it, Λ(s)=π^{-s/2}Γ(s/2)ζ(s), ξ(s)=½s(s−1)Λ(s).
Let ρ=β+iγ run over the zeros of ξ (= nontrivial zeros of ζ), with multiplicity.

## Lemma 3 (zeros lie in the closed strip)
All zeros of ξ satisfy 0≤β≤1.
*Proof.* For σ>1 the Euler product converges absolutely and is a nonzero value
(a convergent product of nonzero factors with Σ|p^{-s}|<∞), so ζ(s)≠0; Λ is
then nonzero since 1/Γ is entire and Γ(s/2) has no zeros, so ξ(s)≠0
(s(s−1)≠0 for σ>1). By ξ(s)=ξ(1−s) there are no zeros with σ<0. ∎
(That β≠0,1 — i.e. ζ(1+it)≠0 — is R4, treated in file 03.  It is not needed here.)

## Theorem 2 (growth)
There is an absolute constant A with |ξ(s)| ≤ A·exp(4|s|log|s|) for |s|≥2.
In particular ξ is entire of order ≤1.

*Proof.* Take σ≥½. By (2) of file 01,
  ξ(s)=½+½s(s−1)I(s),  I(s)=∫_1^∞ψ(x)(x^{s/2−1}+x^{−(s+1)/2})dx.
For x≥1, |x^{s/2−1}|=x^{σ/2−1}, and |x^{−(s+1)/2}|=x^{−(σ+1)/2}≤x^{σ/2−1}
precisely because σ≥½. Also ψ(x)=Σe^{-πn²x}≤Σe^{-πnx}≤e^{-πx}/(1−e^{-π}) for x≥1. Hence
  |I(s)| ≤ (2/(1−e^{-π}))∫_0^∞e^{-πx}x^{σ/2−1}dx ≤ 3π^{-σ/2}Γ(σ/2).
Put a=σ/2≥¼. If a≤1, Γ(a)≤Γ(¼)<4 (Γ decreases on (0,1]). If a>1, use
t^{a−1}e^{-t/2}≤(2(a−1)/e)^{a−1}≤(2a)^{a} to get Γ(a)≤2(2a)^a=2σ^{σ/2}. So for
σ≥½ and |s|≥2, |ξ(s)|≤½+(3/2)|s|²·(4+2|s|^{|s|/2})≤A exp(|s|log|s|).
For σ<½ use ξ(s)=ξ(1−s) with Re(1−s)>½ and |1−s|≤|s|+1≤(3/2)|s|: by the case already proved,
|ξ(s)|≤A exp((3/2)|s|·log((3/2)|s|))≤A exp(3|s|log|s|), because log((3/2)|s|)≤2log|s| for |s|≥2.
So the bound holds in all cases with exponent 4|s|log|s|. ∎

## Lemma 4 (infinitely many zeros)
ξ has infinitely many zeros, and has order exactly 1.
*Proof.* For real σ→+∞, ξ(σ)≥ c σ²π^{-σ/2}Γ(σ/2)·(1-o(1)) since ζ(σ)→1, so
log ξ(σ) ~ (σ/2)logσ. If ξ had finitely many zeros, Hadamard (below) would give
ξ=P(s)e^{A+Bs}, with log|ξ(σ)|=O(σ), a contradiction. Order exactly 1 follows
from log log ξ(σ)/logσ → 1. ∎

## Theorem H (Hadamard's factorization; proved in L0.8)
An entire function f of order ≤1 with f(0)≠0 has
 f(s)=e^{A+Bs}∏_ρ(1−s/ρ)e^{s/ρ}, and Σ|ρ|^{-1-ε}<∞ for every ε>0,
the product converging absolutely and locally uniformly. [Ahlfors, *Complex
Analysis* §5.3; Titchmarsh §8.24; Davenport ch. 12.] Here "order ≤1" means log M(r)≤C_ε r^{1+ε} for every ε>0, which Theorem 2 gives.

Apply to ξ (ξ(0)=½≠0): ξ(s)=½e^{Bs}∏_ρ(1−s/ρ)e^{s/ρ}. (3)
Because zeros lie in 0≤β≤1: 1/|ρ|² ≤ C|ρ|^{-1-ε} (no zero at 0), so Σ|ρ|^{-2}<∞.

## Proposition 5 (evaluating B)
B = −Σ_ρ Re(1/ρ) = −Σ_ρ β/|ρ|²  (absolutely convergent, nonnegative terms), and
 Σ_ρ Re(1/ρ) = 1+γ_E/2−½log(4π) = 0.0230957089…

*Proof.* Logarithmic derivative of (3): ξ'/ξ(s)=B+Σ_ρ[1/(s−ρ)+1/ρ]. At s=0
the bracket vanishes: ξ'/ξ(0)=B. At s=1: ξ'/ξ(1)=B+Σ[1/(1−ρ)+1/ρ]=B+Σ1/(ρ(1−ρ)),
absolutely convergent (terms O(|ρ|^{-2})). Differentiating ξ(s)=ξ(1−s) gives
ξ'/ξ(1)=−ξ'/ξ(0)=−B. Hence −2B=Σ_ρ 1/(ρ(1−ρ)).
Let F_T={ρ: |γ|≤T}: finite, and closed under ρ↦ρ̄ and ρ↦1−ρ (both preserve |γ|
and the multiplicities). On F_T, Σ1/(1−ρ)=Σ1/ρ=ΣRe(1/ρ) (imaginary parts cancel
in conjugate pairs), so Σ_{F_T}1/(ρ(1−ρ))=2Σ_{F_T}Re(1/ρ). Let T→∞ (absolute
convergence lets us use this exhaustion): −2B=2ΣRe(1/ρ). Re(1/ρ)=β/|ρ|²≥0 .
Value: near s=1, ξ(s)=½s·π^{-s/2}Γ(s/2)·[(s−1)ζ(s)] with (s−1)ζ(s)=1+γ_E(s−1)+…, so
 ξ'/ξ(1)=1−½logπ+½dig(½)+γ_E, dig(½)=−γ_E−2log2 (L0.4 G4),
giving 1+γ_E/2−½logπ−log2=1+γ_E/2−½log4π. And ξ'/ξ(1)=−B=ΣRe(1/ρ). ∎

## Theorem 3 (Riemann's product formula, R5)
 ξ(s)=ξ(0)·lim_{T→∞}∏_{|γ|≤T}(1−s/ρ)  (ξ(0)=½),
and, with ρ=½+iα (α complex a priori; real iff RH holds for that zero),
 ξ(½+it)=ξ(½)∏_{α>0-pairs}(1−t²/α²),
the product over zeros paired as ±α (equivalently ρ,1−ρ), converging absolutely
since Σ|α|^{-2}<∞.

*Proof.* In (3) take partial products over F_T. Then e^{Bs}∏_{F_T}e^{s/ρ}=
exp(s(B+Σ_{F_T}Re 1/ρ))→1 by Prop. 5, and the partial products converge, which
yields the first formula. For the second, pair ρ and 1−ρ=½−iα, s=½+it:
(1−s/ρ)(1−s/(1−ρ))=(α²−t²)/(α²+¼). Hence ξ(½+it)/ξ(½)=
∏(α²−t²)/α² = ∏(1−t²/α²), a ratio of two convergent products. ∎

## What this does and doesn't give
- Closes Riemann's unproved assertion R5. 
- Gives the exact constant Σ1/ρ=1+γ_E/2−½log4π, a useful zero-free-region/density input.
- Says nothing about β=½: the α are complex numbers a priori. **RH ⇔ every α is real.**
- Convergence order: Σ_ρ 1/ρ converges only in the symmetric order (|γ|≤T);
  this is the seed of gap R10.
