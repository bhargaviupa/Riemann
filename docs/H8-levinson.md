# H8. Levinson's theorem: more than a third of the zeros are on the line, and simple

Status: written out in full below, from the files of this project. **Not independently reviewed.**
Route: the *mean-value* side follows M. Young's short proof (arXiv:1002.4403, read in source; see
SOURCES.md), with two changes: (i) the inequality that turns a mean value into a count of zeros, which
Young cites, is proved here in a direct form (no Speiser / Levinson–Montgomery theorem is needed);
(ii) the arithmetic sum is evaluated by elementary Möbius sums (from the prime number theorem with
error, file 05b) instead of a contour integral using a bound for 1/ζ. Choice of functions throughout:
P(x)=x, Q(x)=1−x (Levinson's original choice).

Notation: L=log T; θ(t), Z(t) as in H2 (ζ(½+it)=e^{-iθ(t)}Z(t)); χ(s)=π^{s−½}Γ((1−s)/2)/Γ(s/2), so
ζ(s)=χ(s)ζ(1−s) and χ(½+it)=e^{-2iθ(t)}; N(T) counts zeros with 0<γ≤T; N₀ˢ(T₁,T₂) counts **simple**
zeros of Z in (T₁,T₂). "dig" is the digamma function Γ′/Γ. C, C′ are constants that may change from
line to line; they never depend on T.

## Theorem H8 (Levinson 1974)
For 0<θ<½ and R>0 put
 c(R,θ)=1+(1/θ)∫₀¹∫₀¹e^{2Rv}[(1−v)(1+Rθu)−θu]²du dv.
Then liminf_{T→∞} N₀ˢ(T,2T)/(N(2T)−N(T)) ≥ 1−(1/R)·log c(R,θ).
With R=1.3 and θ→½: c→2.35007, so the right side tends to 0.3427. Hence **more than 34% of the zeros
of ζ in 0<γ≤T are simple and on the critical line**, for all large T.
(The bracket is d/dx[e^{Rθx}P(x+u)Q(v+θx)]_{x=0}, Young's formula, for P=x, Q=1−x.)

The proof has four parts: H8.1 (zeros on the line ≥ all zeros − 2·zeros of G to the right),
H8.2 (zeros of G ≤ a mean value), H8.3 (the mean value, analytic part), H8.4 (the arithmetic sum).

---
## H8.0 Two tools

**Lemma A (χ′/χ).** f(s):=χ′(s)/χ(s)=log π−½dig((1−s)/2)−½dig(s/2). For −1≤σ≤3, t≥t₀:
 f(s)=−log(t/2π)+O(1/t), f^{(j)}(s)=O_j(t^{-j}) (j≥1); f(s̄)=conj f(s).
On the line f(½+it)=−2θ′(t) (real, negative).
*Proof.* Logarithmic derivative of the product for χ. By H5.1(b), dig(z)=log z+O(1/|z|) for Re z≥1/8;
for the other values use dig(z)=dig(z+2)−1/z−1/(z+1) (G1). So dig(s/2)=log(t/2)+iπ/2+O(1/t) and
dig((1−s)/2)=log(t/2)−iπ/2+O(1/t). Derivatives: Cauchy's estimate on discs of radius t/2 (in t) —
equivalently dig^{(j)}(z)≪|z|^{-j} as in H7′.1. Differentiating χ(½+it)=e^{-2iθ(t)} in t gives
i·f=−2iθ′. ∎

**Lemma B (Littlewood's lemma).** Let F be analytic on a neighbourhood of the rectangle
𝓡={a≤σ≤b, T₁≤t≤T₂}, with no zeros on the top, bottom and right sides. Let ν(σ) be the number of zeros (with multiplicity)
in 𝓡 with real part >σ. Then
 2π∫_a^bν(σ)dσ = 2πΣ_{ρ∈𝓡}(Re ρ−a) = ∫_{T₁}^{T₂}log|F(a+it)|dt−∫_{T₁}^{T₂}log|F(b+it)|dt+∫_a^bΘ(σ)dσ,
where Θ(σ) is the change of a continuous branch of arg F along the path σ+iT₁→b+iT₁→b+iT₂→σ+iT₂.
*Proof.* For σ not the real part of a zero, the argument principle on [σ,b]×[T₁,T₂] gives
2πν(σ)=Im∮F′/F ds. Along a horizontal piece ds=dx and Im(F′/F)=∂_x arg F; along a vertical piece ds=i dt
and Im(iF′/F)=Re(F′/F), which equals ∂_t arg F and also ∂_σ log|F|. Use the first reading on the right
side and the second on the left side (traversed downwards):
 2πν(σ)=Θ(σ)−∫_{T₁}^{T₂}∂_σlog|F(σ+it)|dt.
Integrate over a≤σ≤b. Re(F′/F) has singularities of type 1/|s−ρ|, which are integrable over the plane
region, so Fubini applies; for every t that is not the ordinate of a zero,
∫_a^b∂_σlog|F(σ+it)|dσ=log|F(b+it)|−log|F(a+it)|. Finally ∫_a^bν(σ)dσ=Σ_ρ(Re ρ−a).
(If F has zeros on the left side, apply this with a−η and let η→0⁺: both sides are continuous in a,
because t↦log|a+it−ρ| is integrable uniformly in a.) ∎

**Lemma C (argument on a horizontal segment).** Let F be analytic in |s−s₀|≤r₂, s₀=b+iT′, with
|F|≤K there and Re F(s₀)≥m>0. Then for a continuous branch along the segment from s₀ to a+iT′
(b−a≤r₁<r₂, F≠0 on it): |Δ arg F|≤π(1+log(K/m)/log(r₂/r₁)).
*Proof.* This is the argument of file 04(c). If Re F vanishes n times on the segment, |Δarg F|≤(n+1)π.
The function g(z)=½[F(z+iT′)+conj F(z̄+iT′)] is analytic in |z−b|≤r₂, equals Re F on the real axis,
|g|≤K, g(b)≥m. By Jensen (L0-7, J2) its number of zeros in |z−b|≤r₁ is ≤log(K/m)/log(r₂/r₁). ∎

---
## H8.1 Zeros on the line ≥ all zeros − 2·(zeros of G in σ≥½)

**Definition.** G(s)=ζ(s)−ζ′(s)/f(s), analytic for −1≤σ≤3, t≥t₀ (Lemma A: f≠0 there).

**Line identity.** For t≥t₀: W(t):=e^{iθ(t)}G(½+it)=½Z(t)−i·Z′(t)/(2θ′(t)).
*Proof.* Differentiate ζ(½+it)=e^{-iθ}Z in t: iζ′(½+it)=e^{-iθ}(−iθ′Z+Z′), so ζ′(½+it)=e^{-iθ}(−θ′Z−iZ′).
With f=−2θ′: G=e^{-iθ}[Z+(−θ′Z−iZ′)/(2θ′)]. ∎
So Re W=Z/2 and Im W=−Z′/(2θ′): **Z(t)=0 exactly when W(t)=0 or arg W(t)≡π/2 (mod π)**; in the second
case Z′(t)≠0, so the zero is simple. (Checked numerically: at t=100.3, Re W=1.28188991=Z/2,
Im W=0.38493883=−Z′/2θ′.)

**Proposition 1.** For T₀≤T₁<T₂≤3T₁, neither the ordinate of a zero of G in ½≤σ≤3:
 N₀ˢ(T₁,T₂) ≥ N(T₂)−N(T₁) − 2N_G(T₁,T₂) − C log T₂,
where N_G(T₁,T₂) is the number of zeros of G (with multiplicity) in ½≤σ≤3, T₁<t<T₂.
*Proof.* Let t₁<…<t_J be the zeros of W in (T₁,T₂), of multiplicities m_j (as zeros of G(s) at ½+it_j);
they cut (T₁,T₂) into J+1 open intervals, on each of which arg W has a continuous branch with total
change Δ_i. On such an interval arg W takes a value ≡π/2 (mod π) at least |Δ_i|/π−1 times (intermediate
value theorem), each a simple zero of Z. Hence
 N₀ˢ(T₁,T₂) ≥ Σ_i(|Δ_i|/π−1) ≥ |Σ_iΔ_i|/π − (J+1).  (1)
Now Σ_iΔ_i=θ(T₂)−θ(T₁)+Σ_iΔ_i arg G(½+it). Apply the argument principle to G on the rectangle
½≤σ≤3, T₁≤t≤T₂, with the left side indented by small semicircles into the rectangle around each
½+it_j. With N^{>} the number of zeros in σ>½ and counter-clockwise orientation,
 2πN^{>}=Δ_bottom+Δ_right+Δ_top−Δ_up, Δ_up=Σ_iΔ_i arg G+πΣ_jm_j+o(1)
(going up and passing ½+it_j on its right turns arg(s−½−it_j) from −π/2 to π/2).
*Right side.* At σ=3: |ζ−1|≤ζ(3)−1<0.21, |ζ′|≤Σlog n/n³<0.2, |f|≥1, so |G−1|<½ and |Δ_right|<π.
*Top and bottom.* Lemma C with s₀=3+iT_j, r₁=2.5, r₂=2.7: in the disc σ≥0.3, where ζ≪t (H4), ζ′≪t
(Cauchy), so K≤CT₂, m=½: |Δ|≤C log T₂.
Therefore Σ_iΔ_i arg G=−2πN^{>}−πΣm_j+O(log T₂), and with θ(T₂)−θ(T₁)=π(N(T₂)−N(T₁))+O(log T₂)
(file 04, Theorem 7 with S(T)≪log T):
 |Σ_iΔ_i|/π ≥ N(T₂)−N(T₁)−2N^{>}−Σm_j−C log T₂.
Insert in (1) and use J≤Σm_j: the loss is 2N^{>}+2Σm_j=2N_G. ∎

Remark. This is the step for which the literature quotes that ζ′ and ζ have the same number of zeros
in the left half of the strip (Speiser; Levinson–Montgomery). The direct argument above avoids it: the
line identity shows that G itself carries the sign changes of Z.

---
## H8.2 Zeros of G ≤ a mean value (Levinson's inequality)

Fix R>0, 0<θ<½. For T large put σ₀=½−R/L, M=T^θ, ℓ=log M=θL,
 ψ(s)=Σ_{h≤M}μ(h)P[h]h^{-(s+½−σ₀)}, P[h]=log(M/h)/ℓ; so ψ(σ₀+it)=Σ_{h≤M}μ(h)P[h]h^{-½−it}.
Let w be a smooth function with 1_{[T−1,2T+1]}≤w≤1_{[T−Δ,2T+Δ]}, Δ=T/L, |w^{(j)}|≤C_jΔ^{-j}; ŵ(0)=∫w=T+O(T/L).

**Proposition 2.** N_G(T,2T) ≤ (LT/(4πR))·log((1/T)∫w(t)|Gψ(σ₀+it)|²dt)+O(T).
*Proof.* Choose T₁∈[T−1,T], T₂∈[2T,2T+1] that are not ordinates of zeros of F:=Gψ (analytic in
σ₀≤σ≤3). Each zero of G with σ≥½ is a zero of F with Re ρ−σ₀≥R/L. Lemma B on [σ₀,3]×[T₁,T₂]:
 2π(R/L)N_G(T,2T) ≤ ∫_{T₁}^{T₂}log|F(σ₀+it)|dt−∫_{T₁}^{T₂}log|F(3+it)|dt+∫_{σ₀}^3Θ(σ)dσ.
*Third term.* At σ=3: |G−1|<0.41 as above and |ψ−1|≤Σ_{h≥2}h^{-3.4}<0.13, so Re F>¼ and the change
of arg F on the right side is <π. On the horizontal sides use Lemma C (r₁=2.6, r₂=2.8; in the disc
ζ,ζ′≪T and |ψ|≤M): O(log T). So the third term is O(log T).
*Second term.* G=ζ·(1−(ζ′/ζ)/f) and at σ=3: log G=log ζ+O(1/L). Now log ζ(3+it)=Σ_{n≥2}Λ(n)n^{-3-it}/log n
and |∫_{T₁}^{T₂}n^{-it}dt|≤2/log 2, so ∫log|ζ(3+it)|dt=O(1). For ψ=1+u, |u|≤0.13: log ψ=Σ_k(−1)^{k+1}u^k/k,
where u^k is a Dirichlet polynomial without constant term whose coefficients have absolute sum ≤0.13^k;
again each n^{-it} integrates to O(1). So the second term is O(T/L).
*First term.* By Jensen's inequality for the concave function log,
 ∫_{T₁}^{T₂}log|F|dt=½∫log|F|²dt ≤ ((T₂−T₁)/2)·log((1/(T₂−T₁))∫_{T₁}^{T₂}|F|²dt),
and ∫_{T₁}^{T₂}|F|²≤∫w|F|², T≤T₂−T₁≤T+2. Divide by 2πR/L. ∎

**From G to V.** Put V(s)=ζ(s)+ζ′(s)/L (=Q(−L⁻¹d/ds)ζ with Q=1−x). By Lemma A, for t∈[T/2,3T] in the
strip, 1/f+1/L=(L+f)/(fL)=O(L^{-2}), so G−V=−ζ′(1/f+1/L)=O(L^{-1})·|ζ′/L|=O(L^{-1})(|V|+|ζ|). With the
norm ‖F‖²=∫w(t)|F(σ₀+it)|²dt:
 ‖Gψ‖ ≤ ‖Vψ‖+CL^{-1}(‖Vψ‖+‖ζψ‖).  (2)

**Assembly (given Theorem 3 below).** Theorem 3 gives ‖Vψ‖²=(c(R,θ)+o(1))T and ‖ζψ‖²=O(T). By (2),
‖Gψ‖²≤(c+o(1))T; by Proposition 2, N_G(T,2T)≤(LT/(4πR))(log c+o(1)); and N(2T)−N(T)=(T/2π)L(1+o(1)).
Proposition 1 (with T₁∈[T,T+1], T₂∈[2T−1,2T] avoiding the ordinates of zeros of G; this changes the
counts by O(log T)) gives
 N₀ˢ(T,2T)/(N(2T)−N(T)) ≥ 1−(1/R)log c(R,θ)−o(1).
This is Theorem H8. (For the statement about (0,T]: sum over T/2, T/4, … down to T/L.) ∎

---
## H8.3 The mean value: analytic part

Throughout: ε>0 small and fixed, M=T^θ with θ≤½−3ε; C₀=4R; α, β complex with |α|,|β|≤C₀/L;
s₁=½+α+it, s₂=½+β−it; t in the support of w. Define
 I(α,β)=∫w(t)ζ(½+α+it)ζ(½+β−it)|ψ(σ₀+it)|²dt,
 𝒮(α,β)=Σ_{h,k≤M}μ(h)μ(k)P[h]P[k]·(h,k)^{1+α+β}h^{-1−β}k^{-1−α}.
Since V(σ₀+it)=(1+L⁻¹∂_α)ζ(½+α+it) at α=−R/L, and the conjugate is (1+L⁻¹∂_β)ζ(½+β−it) at β=−R/L:
 ‖Vψ‖²=(1+L⁻¹∂_α)(1+L⁻¹∂_β)I(α,β)|_{α=β=−R/L}, ‖ζψ‖²=I(−R/L,−R/L).  (3)

**Changes to H5/H7 for complex shifts.**
(i) *Smoothed functional equation.* The proof of H5.2 uses only Λ(s)=Λ(1−s) and gives, for any s₁,s₂,
 ζ(s₁)ζ(s₂)=Σm^{-s₁}n^{-s₂}V(mn;t)+X(t)Σm^{-(1−s₁)}n^{-(1−s₂)}V*(mn;t)+O(e^{-t²/4}),
with V as before, V* the same with g*(w,t)=Γ((1−s₁+w)/2)Γ((1−s₂+w)/2)/(Γ((1−s₁)/2)Γ((1−s₂)/2)), and
X(t)=χ(s₁)χ(s₂) (the quotient of the two Γ-prefactors).
(ii) *Size of X.* X=1 at α=β=0, ∂_αlog X=f(s₁), ∂_βlog X=f(s₂), so by Lemma A (integrate from (0,0)):
 X(t)=(t/2π)^{-α−β}(1+O(1/t)); and ∂_tlog X=i(f(s₁)−f(s₂))=O(1/t), so ∂_t^jX≪_jt^{-j}.
(iii) *Bounds for g, g*, V, V*.* The real parts of the Γ-arguments are ¼+c/2+O(1/L)≥ε/4 for c≥−½+ε, and
the imaginary parts are those of H5.1(d) up to O(1/L). So the proofs of H5.1(d) and H7′.1 apply
unchanged (H5.1(a) on ε/4≤x≤A): |∂_t^jg|≤C_jt^{c−j}(1+|v|)^{C_j}, |∂_t^jV(x;t)|≤C_jt^{-j}min(1,(t/x)^A),
the same for g*, V*.

**Lemma 3.1 (twisted moment, complex shifts).** For hk≤T^{1−5ε}, h′=h/(h,k), k′=k/(h,k), α+β≠0:
 ∫w(t)(h/k)^{-it}ζ(s₁)ζ(s₂)dt=(h′k′)^{-½}∫w(t)[ζ(1+α+β)k′^{-α}h′^{-β}+X(t)ζ(1−α−β)h′^{α}k′^{β}]dt
  +O(T^{½+ε})+O_B(T^{-B}).
*Proof.* Insert (i). *Diagonal of the first sum* (mh=nk, m=k′j, n=h′j):
 (h′k′)^{-½}k′^{-α}h′^{-β}·(1/2πi)∫_{(1)}g(w,t)(πh′k′)^{-w}ζ(1+α+β+2w)e^{w²}dw/w.
Move the line to Re w=−½+ε. Poles: w=0, residue ζ(1+α+β); and w=−(α+β)/2 (from ζ, residue ½ in w),
 residue −g(−(α+β)/2,t)(πh′k′)^{(α+β)/2}e^{(α+β)²/4}/(α+β).
*Diagonal of the dual sum* (mk=nh, m=h′j, n=k′j): X(t)(h′k′)^{-½}h′^{α}k′^{β}·(1/2πi)∫g*(w,t)(πh′k′)^{-w}
ζ(1−α−β+2w)e^{w²}dw/w; poles w=0, residue ζ(1−α−β); and w=(α+β)/2,
 residue +g*((α+β)/2,t)(πh′k′)^{-(α+β)/2}e^{(α+β)²/4}/(α+β).
*The two extra residues cancel exactly.* With u₁=½+(α−β)/2+it, u₂=½+(β−α)/2−it:
g(−(α+β)/2,t)=Γ(u₁/2)Γ(u₂/2)/(Γ(s₁/2)Γ(s₂/2)), g*((α+β)/2,t)=Γ(u₂/2)Γ(u₁/2)/(Γ((1−s₁)/2)Γ((1−s₂)/2)), and
X=π^{α+β}Γ((1−s₁)/2)Γ((1−s₂)/2)/(Γ(s₁/2)Γ(s₂/2)). So X·π^{-(α+β)/2}g*((α+β)/2,t)=π^{(α+β)/2}g(−(α+β)/2,t),
and both extra terms carry the same factor (h′k′)^{-½}h′^{(α−β)/2}k′^{(β−α)/2}e^{(α+β)²/4}/(α+β) with
opposite signs.
*Remaining integrals* on Re w=−½+ε: |g|≤Ct^{-½+ε}(1+|v|)^C, |(πh′k′)^{-w}|≤C(h′k′)^{½−ε},
ζ(2ε+α+β+2iv)≪(1+|v|)^{½}, |k′^{-α}h′^{-β}|≤e^{C₀}: total O(t^{-½+ε}), which integrates to O(T^{½+ε}).
*Off-diagonal terms*: as in Theorem H7′, with the smooth amplitudes w(t)V(mn;t) and w(t)X(t)V*(mn;t)
(derivative bounds from (ii),(iii); Δ=T/L≥T^{1−ε}) and the extra bounded factors |m^{-α}n^{-β}|≤(mn)^{C₀/L}:
O_B(T^{-B}). ∎

**Proposition 3.2.** For |α|,|β|≤C₀/L, α+β≠0:
 I(α,β)=ζ(1+α+β)𝒮(α,β)ŵ(0)+ζ(1−α−β)𝒮(−β,−α)∫w(t)X(t)dt+O(T^{1−2ε}).
*Proof.* |ψ|²=Σ_{h,k}μ(h)μ(k)P[h]P[k](hk)^{-½}(h/k)^{-it}; apply Lemma 3.1 (hk≤M²≤T^{1−6ε}). With
g=(h,k): (hk)^{-½}(h′k′)^{-½}=g/(hk), k′^{-α}h′^{-β}=g^{α+β}k^{-α}h^{-β}, h′^{α}k′^{β}=g^{-α−β}h^{α}k^{β}. Errors:
T^{½+ε}Σ_{h,k}(hk)^{-½}≤4T^{½+ε}M≤4T^{1−2ε}. ∎

---
## H8.4 The arithmetic sum

**Lemma Mö1.** For every a≥0: M(x):=Σ_{n≤x}μ(n)≪_ax/log^a(2x) (x≥1).
*Proof.* Induction in steps of ½; a=0 is trivial. Let Δ(y)=Ψ(y)−⌊y⌋=Σ_{b≤y}(Λ(b)−1); by file 05b,
Corollary B, Δ(y)≪_By/log^B(2y) for every B. From (1/ζ)′=(−ζ′/ζ)(1/ζ): μ(n)log n=−Σ_{ab=n}μ(a)Λ(b); and
Σ_{ab≤x}μ(a)=1. Hence Σ_{n≤x}μ(n)log n=−1−Σ_{ab≤x}μ(a)(Λ(b)−1). Split by the hyperbola method with
V=exp(√log x), U=x/V (x≥e⁴, so log U≥½log x):
 Σ_{ab≤x}μ(a)(Λ(b)−1)=Σ_{a≤U}μ(a)Δ(x/a)+Σ_{b≤V}(Λ(b)−1)M(x/b)−M(U)Δ(V).
First sum: ≤Σ_{a≤U}(x/a)·C_B/log^B V≪x log^{1−B/2}x. Third: ≤U·C_BV/log^BV. Second, by the induction
hypothesis: ≤C_aΣ_{b≤V}(Λ(b)+1)(x/b)/log^a U≪x log^{-a}x·log V=x log^{½−a}x (Σ_{b≤V}Λ(b)/b≪log V by
Chebyshev, file 06 Lemma 9.1, and partial summation). With B=2a+2: Σ_{n≤x}μ(n)log n≪x log^{½−a}x.
Finally M(x)log x−Σ_{n≤x}μ(n)log n=Σ_{n≤x}μ(n)log(x/n)=∫₁^xM(y)dy/y≪x/log^a(2x) by the hypothesis. So
M(x)≪x/log^{a+½}x. ∎

**Lemma Mö2.** m(y):=Σ_{n≤y}μ(n)/n≪_a1/log^a(2y), and ∫₁^∞m(y)dy/y=1.
*Proof.* By partial summation and Mö1, Σ_{y<n≤z}μ(n)/n=M(z)/z−M(y)/y+∫_y^zM(u)u^{-2}du≪1/log^a(2y). So
m(y) tends to a limit m_∞ with m(y)−m_∞≪1/log^a(2y). For δ>0 partial summation gives
1/ζ(1+δ)=δ∫₁^∞m(y)y^{-1−δ}dy, which tends to m_∞ as δ→0⁺; the left side tends to 0 (pole of ζ). So m_∞=0.
Then ∫₁^∞m(y)y^{-1−δ}dy=1/(δζ(1+δ))→1, and the left side tends to ∫₁^∞m(y)dy/y by dominated convergence
(|m(y)|/y≪1/(y log²(2y))). ∎

**Lemma 4.1.** For 1≤z≤T and |β|≤C₀/L: G₁(z;β):=Σ_{m≤z}μ(m)m^{-1−β}log(z/m)=1+β log z+O(1/L)+O(1/log²(2z)).
*Proof.* Partial summation with φ(y)=y^{-β}log(z/y), φ(z)=0, φ′(y)=−y^{-1−β}(1+β log(z/y)):
G₁=∫₁^zm(y)y^{-1−β}(1+β log(z/y))dy. For 1≤y≤z≤T: y^{-β}(1+β log(z/y))=1+β log z+O(log y/L). By Mö2
(a=3): ∫₁^z|m(y)|log y dy/y=O(1) and ∫₁^zm(y)dy/y=1+O(1/log²(2z)). ∎

**Lemma 4.2 (coprimality).** For squarefree d, 1≤x≤T, |β|≤C₀/L, with κ(d)=Π_{p|d}(1−p^{-½})^{-1}:
 G_d(x;β):=Σ_{m≤x,(m,d)=1}μ(m)m^{-1−β}log(x/m)=(d/φ(d))(1+β log x)+O(κ(d)[1/L+1/log²(2x)]).
*Proof.* Σ_{(m,d)=1}μ(m)m^{-s}=ζ(s)^{-1}Π_{p|d}(1−p^{-s})^{-1}, i.e. μ(m)1_{(m,d)=1}=Σ_{nm′=m, n|d^∞}μ(m′). So
G_d(x;β)=Σ_{n|d^∞,n≤x}n^{-1−β}G₁(x/n;β). Insert Lemma 4.1. Main term Σ_{n|d^∞}n^{-1}=d/φ(d). Errors, using
Σ_{n|d^∞}n^{-½}=κ(d): replacing n^{-β} by 1 and log(x/n) by log x costs O(L^{-1}Σn^{-1}log n)=O(κ(d)/L); the
tail n>x is ≤x^{-½}κ(d); and Σ_{n≤x}n^{-1}log^{-2}(2x/n)≤4κ(d)/log²(2x)+x^{-¼}κ(d) (split at n=√x). ∎

**Lemma 4.3 (three sums over d).**
(a) Σ_{d≤y}μ²(d)/φ(d)=log y+O(1) (y≥1).
(b) Σ_{y<d≤2y}μ²(d)κ(d)²/φ(d)≤C, hence Σ_{d≤y}μ²(d)κ(d)²/φ(d)≤C(1+log y).
(c) For d≤T: Σ_{p|d}log p/p≤C log L.
*Proof.* (a) μ²(d)d/φ(d)=Σ_{e|d}h(e) with h multiplicative, h(p)=1/(p−1), h(p²)=−p/(p−1), h(p^k)=0 (k≥3).
Σ_e|h(e)|e^{-3/4}=Π_p(1+p^{-3/4}/(p−1)+p^{-½}/(p−1))<∞ and Σ_eh(e)/e=Π_p(1+1/(p(p−1))−1/(p(p−1)))=1. So
Σ_{d≤y}μ²(d)/φ(d)=Σ_{e≤y}(h(e)/e)Σ_{m≤y/e}1/m=Σ_{e≤y}(h(e)/e)(log(y/e)+O(1))=log y+O(1).
(b) d↦Π_{p|d}c_p with c_p=κ(p)²p/(p−1)=1+O(p^{-½}) equals Σ_{e|d}t(e), t(e)=μ²(e)Π_{p|e}(c_p−1)≥0, and
Σ_et(e)/e<∞; so Σ_{d≤2y}μ²(d)κ(d)²d/φ(d)≤2yΣ_et(e)/e≤Cy; divide by y.
(c) Primes p≤L: Σ_{p≤L}log p/p≤C log L (Chebyshev). Primes p>L dividing d: at most L/log L of them, each
contributing ≤log L/L. ∎

**Proposition 4.4.** For |α|,|β|≤C₀/L (complex), with A(α,β):=∫₀¹(1+αℓu)(1+βℓu)du=1+(α+β)ℓ/2+αβℓ²/3:
 𝒮(α,β)=A(α,β)/ℓ+O(log L/L²).
*Proof.* (h,k)^{1+α+β}=Σ_{d|h,d|k}J(d), J(d)=Σ_{e|d}μ(d/e)e^{1+α+β}; for squarefree d,
J(d)=d^{1+α+β}Π_{p|d}(1−p^{-1−α−β}). So 𝒮=Σ_{d≤M}J(d)U_d(β)U_d(α), where, writing h=dm,
 U_d(β)=Σ_{d|h≤M}μ(h)P[h]h^{-1−β}=μ(d)d^{-1−β}ℓ^{-1}G_d(M/d;β).
By Lemma 4.3(c), Π_{p|d}(1−p^{-1−α−β})=(φ(d)/d)(1+O(log L/L)). With Lemma 4.2 and λ_d=log(M/d),
ε_d=1/L+1/log²(2M/d):
 𝒮=ℓ^{-2}Σ_{d≤M}μ²(d)(φ(d)/d²)(1+O(log L/L))[(d/φ(d))(1+βλ_d)+O(κ(d)ε_d)][(d/φ(d))(1+αλ_d)+O(κ(d)ε_d)].
*Main term*: ℓ^{-2}Σ_{d≤M}(μ²(d)/φ(d))(1+βλ_d)(1+αλ_d). By Lemma 4.3(a) and partial summation (the weight
has y-derivative O(1/(Ly))) this is ℓ^{-2}[∫₁^M(1+β log(M/y))(1+α log(M/y))dy/y+O(1)]=A(α,β)/ℓ+O(L^{-2}).
*Errors*: the factor 1+O(log L/L) costs O(log L/L)·O(1/ℓ). The cross terms are
≪ℓ^{-2}Σ_{d≤M}μ²(d)κ(d)²ε_d/φ(d) (using d/φ(d)≤κ(d), φ(d)/d²≤1/φ(d), ε_d≤2), and by Lemma 4.3(b), summing
over the blocks M/2^{j+1}<d≤M/2^j where ε_d≤1/L+C/(j+1)²: Σ≤C(log M)/L+CΣ_j(j+1)^{-2}=O(1). ∎
Numerical check (`S_sum` vs `S_pred`): ℓ𝒮(0,0)=0.873, 0.913, 0.924 at M=100, 1000, 3000 (limit 1,
difference ≈0.6/ℓ, the O(1) inside the bracket); the same pattern at other (α,β).

**Corollary (Claim H7.C of file H7 is now proved).** S(y,𝓛)=𝓛·𝒮(0,0)+∂_δ𝒮(δ,δ)|_{δ=0} (M=y). By Proposition
4.4 and Cauchy's estimate on |δ|=1/L: S(y,𝓛)=𝓛/log y+1+O(𝓛 log L/L²+log L/L). So the mollified mean square
(1/T)∫w|ζM_y(½+it)|²dt→1+1/θ for y=T^θ, θ<½ (Theorem H7′).

---
## Theorem 3 (the mollified mean value)
For 0<θ<½, R>0: ‖Vψ‖²=∫w(t)|Vψ(σ₀+it)|²dt=(c(R,θ)+O(log L/L))·T, and ‖ζψ‖²=O(T).
*Proof.* Work on the polydisc 𝔇: |α+R/L|≤R/(2L), |β+R/L|≤R/(2L). There |α|,|β|≤C₀/L and
Re(α+β)≤−R/L, so |α+β|≍1/L, ζ(1±(α+β))=±1/(α+β)+O(1), and by H8.3(ii) ∫wX=ŵ(0)T^{-α−β}(1+O(1/L))
(t/T∈[½,3]). Insert Proposition 4.4 in Proposition 3.2 (the errors O(log L/L²) are multiplied by O(L)):
 I(α,β)/ŵ(0)=[A(α,β)−T^{-α−β}A(−β,−α)]/((α+β)ℓ)+O(log L/L)=:c(α,β)+O(log L/L).
Since A(α,β)−A(−β,−α)=(α+β)ℓ and (1−T^{-s})/(sL)=∫₀¹T^{-vs}dv, ℓ=θL:
 c(α,β)=1+(1/θ)·∫₀¹T^{-v(α+β)}dv·∫₀¹(1−αℓu)(1−βℓu)du,
an entire function of (α,β). The difference E=I/ŵ(0)−c is analytic on 𝔇 and O(log L/L) there; by
Cauchy's formula on the two circles (radius R/(2L)), L^{-1}∂_αE, L^{-1}∂_βE, L^{-2}∂_α∂_βE are O(log L/L) at
the centre. So by (3), ‖Vψ‖²/ŵ(0)=(1+L⁻¹∂_α)(1+L⁻¹∂_β)c(α,β)|_{α=β=−R/L}+O(log L/L) and ‖ζψ‖²/ŵ(0)=
c(−R/L,−R/L)+O(log L/L)=O(1).
*Evaluation.* Write α=−a/L, β=−b/L: c=1+(1/θ)∫₀¹∫₀¹e^{v(a+b)}(1+aθu)(1+bθu)du dv, and 1+L⁻¹∂_α=1−∂_a.
Since (1−∂_a)[e^{va}(1+aθu)]=e^{va}[(1−v)(1+aθu)−θu], the integrand factorises, and at a=b=R:
 (1−∂_a)(1−∂_b)c=1+(1/θ)∫₀¹∫₀¹e^{2Rv}[(1−v)(1+Rθu)−θu]²du dv=c(R,θ). ∎

---
## Numerical checks (`src/levinson.py`, tests in `tests/test_checks.py`)
| check | values |
|---|---|
| line identity at t=1000.7 | Re W=1.22098732, Z/2=1.22098732; Im W=0.33026848, −Z′/(2θ′)=0.33026848 |
| c(R,θ), R=1.3, θ=½: double integral / operators on c(α,β) | 2.35007 / 2.35007; κ≥0.34274 |
| R=1.2, 1.4 (θ=½) | κ≥0.34151, 0.34092 (R=1.3 is near the optimum for these P, Q) |
| θ=0.49, R=1.3 | c=2.37269, κ≥0.33537 |
| finite T: (1/T)∫_T^{2T}|Vψ(σ₀+it)|²dt, T=500, M=3, R=1.3 | direct 3.732; main term with exact finite sums 3.756 |
The last line tests Proposition 3.2 with the operators applied (sharp cut-off, so agreement only to
O(T^{-½+ε})); it does not test the asymptotic c(R,θ), which needs M large.

## What is and is not claimed
* Proved here (subject to review): Theorem H8, i.e. κ>0.34 with simple zeros, for P=x, Q=1−x, θ<½.
* Not attempted: better P, Q (Conrey's 0.3658 with θ=½; literature value, not checked here), longer mollifiers (θ=4/7 needs Kloosterman-sum
  estimates; Conrey 1989, κ>0.4088), two-piece mollifiers (0.4105; 5/12 by Pratt–Robles–Zaharescu–Zeindler).
* Selberg's 1942 theorem (N₀(T)≥cT log T) is a consequence of Theorem H8. Selberg's own method is
  different and is still only outlined in H3.
* The error terms are not explicit: "for all large T" has no numerical threshold here.
