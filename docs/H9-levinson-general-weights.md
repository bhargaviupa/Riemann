# H9. Levinson's method with general weights: more than 36.5% of the zeros on the line (θ<½)

Status: extension of H8, written out in full relative to H8. **Not independently reviewed.**
It reproduces two published constants (Levinson's refined 0.3474, Conrey's 1983 value 0.3658), which
is a check on the formulas. Conrey's 2/5 (1989) needs mollifiers of length T^{4/7} and estimates for
sums of Kloosterman sums; that is **not** built and stays cited. Numerics: `python3 src/levinson.py`.

Notation as in H8. New data: a real polynomial P with P(0)=0, P(1)=1; odd J≥1 and real g₁,g₃,…,g_J with
 Q̃(x)=1+Σ_{j odd≤J}g_j(½−x)^j, Q̃(0)≠0, Q(x)=Q̃(x)/Q̃(0).
So Q(0)=1 and Q(x)+Q(1−x) is constant — the admissible class found by Conrey. The mollifier is
ψ(s)=Σ_{h≤M}μ(h)P[h]h^{-(s+½−σ₀)}, P[h]=P(log(M/h)/log M). D denotes −L^{-1}d/ds.

## Theorem H9
For 0<θ<½, R>0 and P, Q as above, with
 c(P,Q,R,θ)=1+(1/θ)∫₀¹∫₀¹e^{2Rv}[RθP(u)Q(v)+P′(u)Q(v)+θP(u)Q′(v)]²du dv
(the bracket is d/dx[e^{Rθx}P(x+u)Q(v+θx)]_{x=0}):
 liminf N₀(T,2T)/(N(2T)−N(T)) ≥ 1−(1/R)log c(P,Q,R,θ),
N₀ counting distinct zeros on the line. If J=1 (Q linear) the zeros counted are simple.
**Corollary.** (i) More than 36.5% of the zeros are on the critical line. (ii) More than 35.6% of the
zeros are on the line and simple.
The parameters used are in `PARAMS` of `src/levinson.py`; as θ→½ the bounds are 0.36580 (degree-5 Q,
degree-5 P), 0.35627 (linear Q, degree-4 P), and 0.34744 for P=x with linear Q (Levinson's own
refinement). At θ=0.4999 the first two are 0.36573 and 0.35620.
Caution on (ii): the value 0.3562 was computed here; I have not found it in the sources read
(the published simple-zero figures I know of at θ=½ are slightly lower), so treat it as unverified
against the literature until checked.

## H9.1 The inequality for admissible Q
h(s)=π^{-s/2}Γ(s/2), η(s)=h(s)ζ(s); η(s)=η(1−s) (file 01), η real on the critical line, and
h(½+it)=|h|e^{iθ(t)} (H2.1), so η(½+it)=|h(½+it)|·Z(t). Since d/ds=−i d/dt on the line, η^{(j)}(½+it) is
purely imaginary for odd j. Put
 𝒢(s)=η(s)+Σ_{j odd≤J}g_jL^{-j}η^{(j)}(s), F(s)=𝒢(s)/(Q̃(0)h(s)), W(t)=𝒢(½+it)/|h(½+it)|=Q̃(0)e^{iθ(t)}F(½+it).
**Line identity.** Re W(t)=Z(t). (Check at t=100.3 with g₁=2, g₃=0.7: Re W=2.56377983=Z.)
So Z(t)=0 ⇔ W(t)=0 or arg W(t)≡π/2 (mod π), exactly as in H8.1 with G replaced by F.
**F in terms of ζ.** h′/h=½dig(s/2)−½log π=L/2+O(1) for |σ|≤3, t∈[T/2,3T] (H5.1(b)), and its derivatives
are O(1/t); so h^{(m)}/h=(L/2)^m(1+O(1/L)) and, by Leibniz,
 F(s)=Q(D)ζ(s)+O(L^{-1})Σ_{i≤J}L^{-i}|ζ^{(i)}(s)|,
because Σ_ig_jbinom(j,i)(½)^{j−i}(−D)^i=g_j(½−D)^j. Put V=Q(D)ζ.
**Proposition 1′.** N₀(T₁,T₂)≥N(T₂)−N(T₁)−2N_F(T₁,T₂)−C log T₂ (zeros of F in ½≤σ≤3), for T large.
*Proof.* As Proposition 1 of H8: F is analytic in the strip for t≥t₀ (h has no zeros or poles there);
at σ=3, F=ζ+O(1/L), so |F−1|<½; Lemma C applies with the same bounds. If J=1, a crossing has Z=0 and
η′≠0, i.e. Z′≠0. ∎
**Proposition 2′.** N_F(T,2T)≤(LT/(4πR))log((1/T)∫w|Fψ(σ₀+it)|²dt)+O(T), and
‖Fψ‖≤‖Vψ‖+CL^{-1}Σ_{i≤J}‖L^{-i}ζ^{(i)}ψ‖. *Proof.* As Proposition 2 of H8. ∎

## H9.2 The arithmetic sum for general P
**Lemma 4.1′.** For j≥1, 1≤z≤M, |β|≤C₀/L:
 Σ_{m≤z}μ(m)m^{-1−β}log^j(z/m)=j log^{j−1}z+β log^jz+O(log^{j−1}(2z)/L)+O(log^{j−2}(2z)) (j≥2),
and for j=1 as in Lemma 4.1.
*Proof.* Partial summation: the sum is ∫₁^zm(y)y^{-1−β}[j log^{j−1}(z/y)+β log^j(z/y)]dy; the bracket times
y^{-β} differs from its value at y=1 by O(log y·[log^{j−2}(2z)+log^{j−1}(2z)/L]); use Lemma Mö2. ∎
Consequently, with λ=log z/ℓ and P=Σ_{j≥1}a_jx^j:
 Σ_{m≤z}μ(m)m^{-1−β}P(log(z/m)/ℓ)=ℓ^{-1}[P′(λ)+βℓP(λ)]+O(ℓ^{-1}(1/L+1/log²(2z))),
and (as Lemma 4.2, using that P′ and P are Lipschitz) for squarefree d≤M, λ_d=log(M/d)/ℓ:
 U_d(β)=μ(d)d^{-1−β}ℓ^{-1}[(d/φ(d))(P′(λ_d)+βℓP(λ_d))+O(κ(d)(1/L+1/log²(2M/d)))].
**Proposition 4.4′.** 𝒮(α,β)=ℓ^{-1}∫₀¹(P′(u)+αℓP(u))(P′(u)+βℓP(u))du+O(log L/L²).
*Proof.* As Proposition 4.4; in the partial summation the weight now has y-derivative O(1/(ℓy)), which
still gives an O(1) error inside the bracket. ∎
Check: ℓ𝒮(0,0) for the degree-4 P is 0.933, 0.958 at M=300, 3000, limit ∫P′²=1.018.

## H9.3 The mean value and the constant
Proposition 3.2 of H8 does not involve P or Q. With A(α,β)=∫₀¹(P′+αℓP)(P′+βℓP)du one has
A(α,β)−A(−β,−α)=(α+β)ℓ·P(1)², so as in Theorem 3,
 I(α,β)/ŵ(0)=c(α,β)+O(log L/L), c(α,β)=1+(1/θ)∫₀¹T^{-v(α+β)}dv·∫₀¹(P′−αℓP)(P′−βℓP)du
on the polydisc 𝔇. Cauchy's formula gives the same for all operators L^{-i}∂_α^i L^{-i′}∂_β^{i′}: so
‖L^{-i}ζ^{(i)}ψ‖²=O(T) and ‖Vψ‖²/ŵ(0)=Q(−L^{-1}∂_α)Q(−L^{-1}∂_β)c(α,β)|_{α=β=−R/L}+O(log L/L).
*Evaluation.* With α=−a/L, β=−b/L: c=1+(1/θ)∫∫e^{v(a+b)}(P′+aθP)(P′+bθP), and −L^{-1}∂_α=∂_a. Since
e^{va}(P′(u)+aθP(u))=∂_x[e^{a(v+θx)}P(x+u)]_{x=0} and Q(∂_a)e^{ay}=Q(y)e^{ay},
 Q(∂_a)[e^{va}(P′+aθP)]=e^{av}∂_x[e^{aθx}Q(v+θx)P(x+u)]_{x=0};
at a=b=R this gives c(P,Q,R,θ). With H9.1 and the assembly of H8.2 this proves Theorem H9. ∎
