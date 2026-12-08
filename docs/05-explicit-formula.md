# 05. The explicit formula for Ψ(x) (R7 in Chebyshev form; closes R10)

*Historical context.* Riemann (1859) wrote an exact formula for J(x)=Σπ(x^{1/n})/n as a sum over
zeros; his argument was heuristic. Von Mangoldt (1895) proved the version for Ψ(x)=Σ_{n≤x}Λ(n)
below. The statement must specify the order of summation: the series Σx^ρ/ρ converges only
conditionally (Σ1/|ρ| diverges, file 04 Cor. 2).

Ψ0(x)=Ψ(x)−½Λ(x) (i.e. average of the two one-sided values at prime powers).

## Theorem 8 (von Mangoldt)
For x>1:  Ψ0(x)=x−lim_{T→∞}Σ_{|γ|<T}x^ρ/ρ−log2π−½log(1−x^{-2}),
the sum over nontrivial zeros ρ=β+iγ with multiplicity.

## Lemma 8.0 (asymmetric functional equation; ζ'/ζ(0))
ζ(1−s)=2(2π)^{-s}cos(πs/2)Γ(s)ζ(s), and ζ'(0)/ζ(0)=log 2π (so ζ(0)=−½, ζ'(0)=−½log2π).
*Proof.* Λ(s)=Λ(1−s) gives ζ(1−s)=π^{½−s}[Γ(s/2)/Γ((1−s)/2)]ζ(s). By reflection (G6)
Γ((1−s)/2)Γ((1+s)/2)=π/cos(πs/2), and duplication (G5) Γ(s)=2^{s−1}π^{-1/2}Γ(s/2)Γ((s+1)/2);
so Γ(s/2)/Γ((1−s)/2)=π^{-1/2}2^{1−s}cos(πs/2)Γ(s). Insert. Taking log-derivatives,
 −ζ'/ζ(1−s)=−log2π−(π/2)tan(πs/2)+dig(s)+ζ'/ζ(s).
Put s=1+u, u→0: −(π/2)tan(πs/2)=1/u+O(u), ζ'/ζ(s)=−1/u+γ_E+O(u) (A4), dig(1)=−γ_E.
So the right side →−log2π, i.e. −ζ'/ζ(0)=−log2π. ∎
Log-derivative of the equation written as ζ(s)=2(2π)^{s−1}sin(πs/2)Γ(1−s)ζ(1−s):
 ζ'/ζ(s)=log2π+(π/2)cot(πs/2)−dig(1−s)−ζ'/ζ(1−s).  (FE')

## Lemma 8.1 (digamma growth)
For Re z≥1: |dig(z)|≤C log(|z|+2).
*Proof.* G4: dig(z)=−γ_E+Σ_{n≥1}(z−1)/(n(n+z−1)). For Re(z−1)≥0, |n+z−1|≥(n+|z−1|)/√2, so
the sum is ≤√2Σ_n|z−1|/(n(n+|z−1|))=√2Σ_n(1/n−1/(n+|z−1|))=√2(dig(1+|z−1|)+γ_E)=O(log(|z|+2))
(for a≥0 the sum Σ(1/n−1/(n+a)) increases with a and equals H_a≤1+log a at integers, so it is
≤1+log(a+2)). ∎

## Lemma 8.2 (partial fractions for ζ'/ζ)
Uniformly for −1≤σ≤2, |t|≥2:  ζ'/ζ(s)=Σ_{|t−γ|<1}1/(s−ρ)+O(log|t|).
*Proof.* By file 02, ξ'/ξ(s)=B+Σ_ρ[1/(s−ρ)+1/ρ]. With s₀=2+it subtract:
 ξ'/ξ(s)−ξ'/ξ(s₀)=Σ_ρ[1/(s−ρ)−1/(s₀−ρ)] (absolutely convergent).
Also ξ'/ξ(s)=1/s+1/(s−1)−½logπ+½dig(s/2)+ζ'/ζ(s). Hence
 ζ'/ζ(s)=Σ_ρ[1/(s−ρ)−1/(s₀−ρ)]−½dig(s/2)+½dig(s₀/2)−(1/s+1/(s−1))+(1/s₀+1/(s₀−1))+ζ'/ζ(s₀).
Here ζ'/ζ(s₀)=O(1) (σ=2), 1/s-terms are O(1), and dig(s/2),dig(s₀/2)=O(log|t|) (Re(s/2)≥−½:
use dig(z)=dig(z+2)−1/z−1/(z+1), then 8.1 with Re(z+2)≥1). For |t−γ|≥1: |1/(s−ρ)−1/(s₀−ρ)|≤3/(t−γ)², and by file 04
Cor. 1 the zeros with k≤|t−γ|<k+1 number O(log(|t|+k)); so Σ≤CΣ_k log(|t|+k)/k²=O(log|t|).
For |t−γ|<1: |s₀−ρ|≥1, those terms total O(#)=O(log|t|). ∎

## Lemma 8.3 (good heights)
For each n≥3 there is T_n∈[n,n+1] with |T_n−γ|≥1/(8C log n) for all zeros γ (C from file 04
Cor. 1 : at most C log n ordinates in [n−1,n+2]). *Proof.* The excluded set has measure ≤
2·(1/(8C log n))·C log n=¼<1. ∎
For such T=T_n: sup_{−1≤σ≤2}|ζ'/ζ(σ±iT)|≤C'log²T (each of ≤C log T terms in 8.2 is ≤8C log T).
For σ≤−1, |t|≥1: by (FE') with |cot(πs/2)|≤3 for |t|≥1, Re(1−s)≥2 (so |ζ'/ζ(1−s)|≤−ζ'/ζ(2)),
and Lemma 8.1: |ζ'/ζ(s)|≤C log(|s|+2).

## Proof of Theorem 8
**1. Perron.** x>1 fixed, c=1+1/log x. M3 with a_n=Λ(n), A=−ζ'/ζ:
 Ψ0(x)=(1/2πi)∫_{c−iT}^{c+iT}(−ζ'/ζ(s))x^s/s ds+E(T),
|E(T)|≤Σ_{n≠x}Λ(n)(x/n)^c min(1,1/(πT|log x/n|))+Λ(x)c/(πT)→0 as T→∞ by dominated
convergence (Σ_nΛ(n)(x/n)^c=x^c(−ζ'/ζ(c))<∞). So Ψ0(x)=lim_T of the integral; in particular
along T=T_n.
**2. Shift.** Fix T=T_n and U=2M+½. The rectangle [−U,c]×[−T,T] has no zero or pole on its
boundary. Residues of (−ζ'/ζ)(s)x^s/s inside:
 s=1: x;  s=ρ (|γ|<T): −x^ρ/ρ;  s=−2k (1≤k≤M): x^{-2k}/(2k)  (ζ has a simple zero);
 s=0: x^s/s has a simple pole and ζ(0)≠0, ζ'/ζ(0)=log2π (8.0): residue −log2π.
**3. Estimates.** Left side σ=−U: |ζ'/ζ|≤C log(U+|t|+2) there (distance ½ from the trivial
zeros keeps cot bounded), so |∫|≤x^{-U}C∫_{-T}^{T}log(U+|t|+2)/(U+|t|)dt≤Cx^{-U}log²(U+T)→0 as
M→∞ (x>1). Horizontal sides (for 2≤σ≤c, if c>2, use |ζ'/ζ(s)|≤−ζ'/ζ(2)): ≤(1/2π)(1/T)[∫_{−1}^{c}C'log²T·x^σdσ+∫_{−∞}^{−1}C log(|σ|+T+2)x^σdσ]
=O(x log²T/(T log x)+log T/(Tx log x)) → 0 as n→∞.
Letting M→∞ then n→∞:
 Ψ0(x)=x−lim_nΣ_{|γ|<T_n}x^ρ/ρ−log2π+Σ_{k≥1}x^{-2k}/(2k), and Σ_kx^{-2k}/(2k)=−½log(1−x^{-2}).
**4. All T.** Between T_n and T_{n+1}≤T_n+2 there are O(log T_n) zeros with |x^ρ/ρ|≤x/T_n, so the
difference of partial sums →0; the limit exists over all T→∞. ∎

## Remarks
* **R10 settled**: the correct statement is the symmetric limit lim_TΣ_{|γ|<T}; pairing ρ,ρ̄:
  Σ_{|γ|<T}x^ρ/ρ=2ReΣ_{0<γ<T}x^ρ/ρ.
* **Reading under RH.** Under RH x^ρ=x^{1/2}e^{iγ log x}, so Ψ(x)−x=−x^{1/2}Σ_γ2Re(e^{iγ log x}/ρ)+…:
  oscillations in log x with "frequencies" γ. This is a *trace formula*: primes powers p^k are
  periodic orbits of length k log p (weights log p), zeros γ are spectral values. See S.gutz, Q.bk.
* Not yet: Riemann's J(x) and π(x) forms (R.05b), which need Li(x^ρ) via analytic continuation.
