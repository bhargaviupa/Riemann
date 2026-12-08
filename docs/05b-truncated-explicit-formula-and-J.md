# 05b. Truncated explicit formula, its corollaries, and Riemann's J(x), π(x) formulas

Notation: ⟨x⟩ = distance from x to the nearest prime power other than x itself.

## Theorem 8′ (truncated explicit formula with remainder)
For x≥2, T≥2:
 Ψ0(x)=x−Σ_{|γ|<T}x^ρ/ρ+R(x,T),
 |R(x,T)|≤C[ x log²(xT)/T + log x·min(1,x/(T⟨x⟩)) + log x ].
*Proof.* Repeat the proof of Theorem 8 (file 05) keeping T finite.
**(i) Perron error.** c=1+1/log x≤2.5. By M3, |E|≤Σ_{n≠x}Λ(n)(x/n)^cmin(1,1/(πT|log(x/n)|))+Λ(x)c/(πT).
 • n≤x/2 or n≥2x: |log(x/n)|≥log2, so the part is ≤(x^c/(πT log2))Σ_nΛ(n)n^{-c}=
 (x^c/(πT log2))(−ζ'/ζ(c))≤C x log x/T (x^c=ex, −ζ'/ζ(c)≤1/(c−1)+C=log x+C).
 • x/2<n<2x, n≠x: (x/n)^c≤6, |log(x/n)|≥|x−n|/(2x), Λ(n)≤log2x. Put n₀ the prime power nearest
 to x (n₀≠x): its term is ≤6log(2x)·min(1,2x/(πT⟨x⟩)). For all other n, with A=2x/(πT),
 Σ_{d=1}^{2x}2·min(1,A/d)≤2A(1+log 2x); times 6log2x gives O(x log²x/T).
**(ii) Contour.** Take the good height T′∈[T,T+1] of Lemma 8.3 (file 05). Residues as before: x −Σ_{|γ|<T′}x^ρ/ρ
−log2π−½log(1−x^{-2}); horizontal sides O(x log²T′/(T′ log x)+log T′/(T′ x log x)); left side →0
(M→∞). **(iii) Change T′→T**: zeros with T≤|γ|<T′ number O(log T) with |x^ρ/ρ|≤x/T:
O(x log T/T). Collect: the constants log2π, ½log(1−x^{-2}) are O(1)≤C log x. ∎

## Corollary A (E.psi: RH ⇒ von Koch)
Under RH: Ψ(x)=x+O(x^{1/2}log²x). Together with Theorem E1.1 (file E1):
 **RH ⇔ Ψ(x)−x=O(x^{1/2+ε}) ∀ε ⇔ Ψ(x)−x=O(x^{1/2}log²x).**
*Proof.* Take T=x. Under RH |x^ρ/ρ|≤x^{1/2}/|ρ|, and Σ_{|γ|<T}1/|ρ|≤Σ_{k<T}C log(k+2)/max(k,1)=O(log²T)
(file 04, Cor. 1). The remainder terms are O(log²x). Ψ and Ψ0 differ by ≤½log x. ∎

## Corollary B (R.06b: PNT with error term)
There is c>0 with Ψ(x)=x+O(x exp(−c√log x)), and π(x)=Li(x)+O(x exp(−c√log x)).
*Proof.* Zero-free region (file H1): β≤1−c₁/log(|γ|+2). Take T=exp(√log x), so log(T+2)≈√log x:
|Σ_{|γ|<T}x^ρ/ρ|≤x·exp(−c₁log x/log(T+2))·Σ1/|ρ|≤C x e^{−c₁√log x}log²T=C x log x e^{−c₁√log x}.
Remainder: x log²(xT)/T=O(x log²x e^{−√log x}). So Ψ(x)=x+O(x e^{−c√log x}); ϑ(x)=Ψ(x)+O(√x log x).
Abel: π(x)=ϑ(x)/log x+∫_2^xϑ(t)/(t log²t)dt, Li(x)=x/log x+∫_2^xdt/log²t+const; subtract;
split ∫ at √x. ∎

## Theorem 11 (Riemann's J(x) formula, with the constant isolated)
Let J(x)=Σ_{n≤x}Λ(n)/log n=Σ_{k≥1}π(x^{1/k})/k (½ at jumps). For x>1,
 J(x)=li(x)−Σ_ρEi(ρ log x)+C₀−∫_2^x dt/(t(t²−1)log t),  (Σ_ρ symmetric limit)
 C₀=−li(2)+(2−log2π−½log(3/4))/log2+Σ_ρ[Ei(ρlog2)−2^ρ/(ρ log2)] (absolutely convergent).
*Proof.* Abel (A1) with f=1/log t, Ψ(3/2)=0: J(x)=Ψ(x)/log x+∫_2^xΨ(t)/(t log²t)dt. Insert
Theorem 8 for Ψ0:
 • term t: x/log x+∫_2^xdt/log²t=li(x)−li(2)+2/log2.
 • zero ρ: from d/dt(t^ρ/log t)=ρt^{ρ−1}/log t−t^{ρ−1}/log²t one gets
 −x^ρ/(ρ log x)−(1/ρ)∫_2^xt^{ρ−1}/log²t dt=−∫_2^xt^{ρ−1}/log t dt−2^ρ/(ρlog2), and
 ∫_2^xt^{ρ−1}/log t dt=Ei(ρ log x)−Ei(ρ log 2) (substitute s=log t).
 • constant −log2π: −log2π/log x−log2π(1/log2−1/log x)=−log2π/log2.
 • trivial zeros −½log(1−t^{-2}): integrate by parts; get −½log(3/4)/log2−∫_2^xdt/(t(t²−1)log t).
 **Interchange of Σ_ρ and ∫:** by Theorem 8′ the partial sums Σ_{|γ|<T}t^ρ/ρ=t−Ψ0(t)+O(t log²t·(1+log²T)/T+log t)
 are bounded on [2,x] uniformly in T≥2, so dominated convergence applies on [2,x] against the integrable
 weight 1/(t log²t). ∎
**Remaining (marked PARTIAL):** Riemann's closed form says C₀−∫_2^∞dt/(t(t²−1)log t)=−log 2, giving
 J(x)=li(x)−Σ_ρli(x^ρ)−log2+∫_x^∞dt/(t(t²−1)log t).
We verify this numerically (src/riemann_checks.py) but do not yet prove the identification of the
constant (Edwards §1.16 evaluates it as x→1⁺ via log ξ(0); to be re-derived here).

## Corollary C (Riemann's formula for π(x))
π(x)=Σ_{n=1}^{⌊log₂x⌋}(μ(n)/n)J(x^{1/n}) (finite Möbius inversion of J=Σπ(x^{1/k})/k), i.e.
 π(x)=R(x)−Σ_ρR(x^ρ)+… with R(x)=Σμ(n)li(x^{1/n})/n.
The first term R(x) is already a far better approximation than li(x) (numerics below).
