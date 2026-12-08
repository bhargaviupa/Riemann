# 03. ζ has no zeros on Re s=1; none on the real segment (R4)

*Historical context.* Riemann's memoir leaves open whether zeros approach Re s=1. Hadamard and
de la Vallée Poussin (1896) independently proved ζ(1+it)≠0, which gives the prime number
theorem. The short argument below (3+4cos+cos2 ≥ 0) is Mertens' 1898 simplification.

## Theorem 4
ζ(1+it)≠0 for every real t≠0 (and ζ has the pole at s=1).
*Proof.* For σ>1, by E2/E3 log ζ(s)=Σ_pΣ_{k≥1}p^{-ks}/k, so
 log|ζ(σ+it)|=Σ_{p,k}(p^{-kσ}/k)cos(kt log p).
With φ=kt log p, 3+4cosφ+cos2φ=2(1+cosφ)²≥0. Hence for σ>1
 3log|ζ(σ)|+4log|ζ(σ+it)|+log|ζ(σ+2it)|=Σ_{p,k}(p^{-kσ}/k)(3+4cosφ+cos2φ)≥0,
i.e. |ζ(σ)|³|ζ(σ+it)|⁴|ζ(σ+2it)|≥1.  (⋆)
Suppose ζ(1+it₀)=0, t₀≠0. Near s=1+it₀, ζ is holomorphic (A3), so |ζ(σ+it₀)|≤C(σ−1) for
σ→1⁺; ζ(σ+2it₀) stays bounded (1+2it₀≠1 is a regular point); and |ζ(σ)|≤2/(σ−1). Then
the left side of (⋆) is O((σ−1)^{-3+4})→0, contradicting (⋆). ∎

## Theorem 5 (no real zeros in the strip)
ζ(σ)<0 for 0<σ<1; in particular ξ has no real zeros, and ξ(σ)>0 on all of R.
*Proof.* η(s)=Σ(−1)^{n-1}n^{-s} converges for σ>0 and is holomorphic there (Abel summation A1
with bounded partial sums of (−1)^{n−1}, locally uniform in σ>0). For σ>1,
η(s)=(1−2^{1−s})ζ(s); by the identity theorem it holds for σ>0. For real 0<σ<1,
η(σ)>0 (alternating series with decreasing terms) and 1−2^{1−σ}<0, so ζ(σ)<0. At σ=0,1 use
ξ(0)=ξ(1)=½; for σ∉[0,1], Lemma 3 of file 02. ξ is real, nonvanishing on R and ξ(½)>0 ⇒ ξ>0
on R. ∎

## Corollary 6
Every nontrivial zero ρ=β+iγ has 0<β<1 and γ≠0 (Lemma 3 + Thm 4 + symmetry ρ↦1−ρ + Thm 5).

## What this does *not* give
A zero-free region of the form β<1−c/log(|γ|+2) needs an upper bound for ζ'/ζ near the line:
that is H.zfree (de la Vallée Poussin), next after the explicit formula.
