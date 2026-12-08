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
## Theorem 11′ (the constant: C₀−∫_2^∞dt/(t(t²−1)log t)=−log 2=log ξ(0))
Write L=log 2, T(x)=∫_x^∞dt/(t(t²−1)log t), K=C₀−T(2). Theorem 11 reads, for x≥2,
 J(x)=li(x)−Σ_ρEi(ρ log x)+K+T(x).  Claim: **K=−log 2**, i.e.
 J(x)=li(x)−Σ_ρli(x^ρ)−log 2+∫_x^∞dt/(t(t²−1)log t)  (Riemann's formula).
Conventions: Ei(z)=γ+Log z+Ein*(z), Ein*(z)=Σ_{k≥1}z^k/(k·k!) entire, Log principal (so li(x)=Ei(log x));
E₁(z)=∫_z^∞e^{-w}dw/w=−γ−Log z−Ein*(−z) for z∉(−∞,0]. Sums over ρ are symmetric limits |γ|<T; conjugate
zeros are always taken together.

**Step 1 (transform lemma).** For real s>1 and Re β≤1: s∫_2^∞Ei(β log x)x^{-s-1}dx=2^{-s}Ei(βL)+E₁((s−β)L).
Proof: integrate by parts with d/dx Ei(β log x)=x^{β−1}/log x; the boundary term at ∞ vanishes since
Ei(β log x)=O(x^{Re β}); the remaining integral is ∫_L^∞e^{-(s−β)u}du/u=E₁((s−β)L) (Re(s−β)>0). ∎
Likewise, since T(x)=Σ_{n≥1}E₁(2n log x): s∫_2^∞T(x)x^{-s-1}dx=Σ_n[2^{-s}E₁(2nL)−E₁((s+2n)L)].

**Step 2 (transform of Theorem 11).** For s>1, log ζ(s)=Σ_pΣ_kp^{-ks}/k=s∫_2^∞J(x)x^{-s-1}dx (E2, A1). Insert
Theorem 11. The sum over ρ may be integrated termwise: by the proof of Theorem 11,
 Σ_{|γ|<T}[Ei(ρ log x)−Ei(ρL)+2^ρ/(ρL)]=S_T(x)/log x+∫_2^xS_T(t)dt/(t log²t), S_T(t)=Σ_{|γ|<T}t^ρ/ρ,
and Theorem 8′ gives |S_T(t)|≤C t log²t uniformly in T≥2, t≥2; so the partial sums are O(x log x) uniformly
in T, dominated against s·x^{-s-1} (s>1). Hence
 log ζ(s)=[2^{-s}li(2)+E₁((s−1)L)]−Σ_ρ[2^{-s}Ei(ρL)+E₁((s−ρ)L)]+K·2^{-s}+Σ_n[2^{-s}E₁(2nL)−E₁((s+2n)L)]. (I)

**Step 3 (Hadamard side).** ξ(s)=(s−1)π^{-s/2}Γ(1+s/2)ζ(s) and Theorem 3 (ξ(s)=½∏(1−s/ρ)) give, for s>1,
 log ζ(s)=−log 2+Σ_ρLog(1−s/ρ)−log(s−1)+(s/2)log π−log Γ(1+s/2), (H)
and (G-file, Weierstrass product) −log Γ(1+s/2)=γs/2+Σ_n[log(1+s/2n)−s/2n].

**Step 4 (subtract; everything becomes entire).** Replace each E₁ by −γ−Log−Ein*:
 E₁((s−1)L)+log(s−1)=−γ−log L−Ein*((1−s)L);
 −E₁((s−ρ)L)−Log(1−s/ρ)=γ+log L+κ_ρ+Ein*((ρ−s)L), κ_ρ:=Log(s−ρ)−Log(1−s/ρ) — continuous in s>1 with
 e^{κ_ρ}=−ρ, hence a constant; and κ_ρ̄=conj κ_ρ;
 −E₁((s+2n)L)−[log(1+s/2n)−s/2n]=γ+log L+log 2n+s/2n+Ein*(−(s+2n)L).
So (I)−(H) is, for s>1,
 0=K·2^{-s}+log 2−(s/2)(log π+γ)+Φ₁(s)−Σ_ρΦ_ρ(s)+Σ_nΦ_n(s),  (D)
 Φ₁(s)=2^{-s}li(2)−γ−log L−Ein*((1−s)L),
 Φ_ρ(s)=2^{-s}Ei(ρL)−γ−log L−κ_ρ−Ein*((ρ−s)L),
 Φ_n(s)=2^{-s}E₁(2nL)+γ+log L+log 2n+s/2n+Ein*(−(s+2n)L),
each an **entire** function of s.

**Step 5 (the sums converge locally uniformly on ℂ).** Fix R>1, |s|≤R.
 • n>R: Φ_n(s)=2^{-s}E₁(2nL)−E₁((s+2n)L)−Log(1+s/2n)+s/2n=O(2^R4^{-n})+O(R²/n²).
 • |γ|>2R+2, pair ρ,ρ̄: there Φ_ρ(s)=2^{-s}Ei(ρL)+E₁((s−ρ)L)+Log(1−s/ρ) (both sides analytic in |s|≤R, equal
 on (1,R]). Σ_ρLog(1−s/ρ) converges uniformly (file 02). For the rest use Ei(z)=−E₁(−z)±iπ (±=sign Im z;
 the ±iπ cancel in the pair) and E₁(z)=e^{-z}/z+O(e^{-Re z}/|z|²) for |Im z|≥1 (one integration by parts):
 −2^{-s}E₁(−ρL)+E₁((s−ρ)L)=(2^{ρ−s}/L)[1/ρ+1/(s−ρ)]+O_R(γ^{-2})=2^{ρ−s}s/(Lρ(s−ρ))+O_R(γ^{-2})=O_R(γ^{-2}),
 and Σγ^{-2}<∞.
So the right side of (D) is entire, vanishes on (1,∞), hence vanishes identically.

**Step 6 (evaluate at s=0).** Φ₁(0)=li(2)−γ−log L−Ein*(L)=0. Φ_n(0)=E₁(2nL)+γ+log(2nL)+Ein*(−2nL)=0.
Φ_ρ(0)=Ei(ρL)−γ−log L−Ein*(ρL)−κ_ρ=Log ρ−κ_ρ, and Φ_ρ(0)+Φ_ρ̄(0)=2Re(Log ρ−κ_ρ)=log|ρ|²−log|−ρ|²=0.
Therefore 0=K+log 2. ∎

Remark. The proof shows where each term of Riemann's formula comes from: li(x)↔the pole (−log(s−1)),
−li(x^ρ)↔Log(1−s/ρ), T(x)↔the Γ-factor, and the constant −log 2 is log ξ(0). This is the route sketched by
Riemann and in Edwards §1.13–1.16, organised so that the only analytic inputs are Theorems 3, 8′ and 11.
Numerical check of (I) with K=−log 2 and 1000 zeros (`check_J_constant`): s=2: 0.49759 vs log ζ(2)=0.49770;
s=5: 0.036228 vs 0.036262 (differences are the tail of the sum over zeros); the transform lemma to 10⁻²¹.
(Not independently reviewed.)

## Corollary C (Riemann's formula for π(x))
π(x)=Σ_{n=1}^{⌊log₂x⌋}(μ(n)/n)J(x^{1/n}) (finite Möbius inversion of J=Σπ(x^{1/k})/k), i.e.
 π(x)=R(x)−Σ_ρR(x^ρ)+… with R(x)=Σμ(n)li(x^{1/n})/n.
The first term R(x) is already a far better approximation than li(x) (numerics below).
