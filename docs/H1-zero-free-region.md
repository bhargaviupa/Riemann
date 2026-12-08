# H1. The de la Vallée Poussin zero-free region (H.zfree)

*Historical context.* The same 3-4-1 positivity (file 03) applied quantitatively gives
ζ(σ+it)≠0 for σ≥1−c/log(|t|+2) (de la Vallée Poussin 1899); Vinogradov–Korobov (1958) improved
the exponent to log^{2/3}. The input is a one-sided bound on ζ'/ζ obtained from the Hadamard
product (file 02).

## Lemma H1.1 (Re ξ'/ξ is a sum of positive terms)
For σ>1: Re ξ'/ξ(s)=Σ_ρ Re 1/(s−ρ)=Σ_ρ(σ−β)/|s−ρ|²>0 (all terms >0 since β<1).
*Proof.* ξ'/ξ=B+Σ[1/(s−ρ)+1/ρ], B=−ΣRe1/ρ (Prop. 5, file 02), both series absolutely
convergent; take real parts. ∎

## Lemma H1.2
For 1<σ≤2, |t|≥2: −Re ζ'/ζ(s)<A log|t|−Σ_ρRe 1/(s−ρ) (A absolute); and
−ζ'/ζ(σ)<1/(σ−1)+A for 1<σ≤2.
*Proof.* ζ'/ζ=ξ'/ξ−1/s−1/(s−1)+½logπ−½dig(s/2), |1/s|,|1/(s−1)|≤1 and dig(s/2)=O(log|t|)
(8.1 with the shift dig(z)=dig(z+1)−1/z). Take real parts and use H1.1. For the second: ζ'/ζ has a
simple pole of residue −1 at 1, so −ζ'/ζ(σ)−1/(σ−1) is bounded on (1,2]. ∎

## Theorem H1 (zero-free region)
There is c>0 such that ζ(σ+it)≠0 whenever σ≥1−c/log(|t|+2).
*Proof.* **Inequality.** For σ>1, Re(−ζ'/ζ(σ+it))=Σ_nΛ(n)n^{-σ}cos(t log n), so with
3+4cosφ+cos2φ≥0:
 3(−ζ'/ζ(σ))+4(−Re ζ'/ζ(σ+it))+(−Re ζ'/ζ(σ+2it))≥0.  (⋆)
Let ρ₀=β+iγ be a zero, γ≥2 (γ<−2 by conjugation; |γ|≤2 handled below). Put t=γ in (⋆).
Using H1.2 for the first and third terms with their Σ_ρ-terms dropped (they are ≤0 contributions,
so the bound only gets weaker), and for the middle term keeping only ρ₀:
 −Re ζ'/ζ(σ+iγ)<A log γ−1/(σ−β),  −Re ζ'/ζ(σ+2iγ)<A log(2γ).
Hence 0<3/(σ−1)+4A log γ−4/(σ−β)+A' log γ, i.e. 4/(σ−β)<3/(σ−1)+A''log γ.
Take σ=1+δ/log γ: 4/(σ−β)<(3/δ+A'')log γ ⇒ σ−β>4δ/((3+A''δ)log γ), so
 β<1+δ/log γ−4δ/((3+A''δ)log γ)=1−δ(4/(3+A''δ)−1)/log γ.
Choose δ=1/(4A'') small enough that 4/(3+A''δ)>1; this gives β<1−c₁/log γ for γ≥γ₀. For
|γ|≤γ₀: finitely many zeros in the strip (file 04) and none on Re s=1 (Theorem 4), so
max β<1 there, which is absorbed into c. ∎

## Corollaries / next
* No zero at height γ has 1−β<c/log γ; combined with the explicit formula (file 05) and a
  truncation at T=exp(√log x) this yields Ψ(x)=x+O(x exp(−c'√log x)) (R.06b).
* Under RH the region is the whole half-plane σ>½. The gap between "½" and "1−c/log γ" is
  exactly the unproved part. The Vinogradov–Korobov region 1−c/(log γ)^{2/3}(loglog γ)^{1/3}
  needs exponential-sum estimates for ζ(1+it) (not yet developed here).
