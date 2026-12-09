# H7. Twisted second moment and the mollified mean square (first stage toward Selberg and Levinson)

Status: Lemma TM and Theorem H7 are proved in full from H5. The arithmetic evaluation (Claim H7.C) is
**stated and tested numerically, not yet proved here**. Selberg's theorem itself is still not built.
Not independently reviewed. Numerics: `python3 src/mollifier.py`.

Why. Hardy–Littlewood (H5) lose a factor log T because |ζ(½+it)| is occasionally large: its mean square
is log T. Selberg's idea (1942): multiply ζ by a short Dirichlet polynomial M(s)≈1/ζ(s) (a *mollifier*).
If ∫|ζM|² is O(T) instead of T log T, the sign-change argument can be run on intervals of length
≍1/log T, the true spacing of zeros. Levinson (1974) and Conrey (1989) use the same device with sharper
bookkeeping. Everything rests on one computation: the second moment of ζ twisted by (h/k)^{-it}.

Notation as in H5 with a=b=0: V(x;t) real, |ζ(½+it)|²=2Σ_{m,n}(mn)^{-½}(m/n)^{-it}V(mn;t)+O(e^{-t²/4})
(H5.2: at a=b=0, X=1 and the two sums coincide after m↔n). For integers h,k≥1: g=(h,k), h=gh′, k=gk′.

## Lemma TM (twisted second moment). For T≥T₀ and 1≤h,k≤T:
 ∫_T^{2T}(h/k)^{-it}|ζ(½+it)|²dt=(h′k′)^{-½}∫_T^{2T}[log(t/(2πh′k′))+2γ_E]dt+O(T^{3/4})+O(hk·T^{½}log T).
*Proof.* Multiply the formula for |ζ|² by (h/k)^{-it}: the phase of the (m,n) term is (mh/nk)^{-it}.
*Diagonal mh=nk*, i.e. m=k′j, n=h′j (j≥1):
 2(h′k′)^{-½}Σ_jj^{-1}V(h′k′j²;t)=2(h′k′)^{-½}(1/2πi)∫_{(1)}g(w,t)(πh′k′)^{-w}ζ(1+2w)e^{w²}dw/w.
Move to Re w=−¼. At w=0 there is a double pole; with f(w)=g(w,t)(πh′k′)^{-w}e^{w²}=1+f′(0)w+… and
ζ(1+2w)/w=1/(2w²)+γ_E/w+…, the residue is f′(0)/2+γ_E, and f′(0)=∂_wg(0,t)−log(πh′k′)=Re dig(¼+it/2)
−log(πh′k′)=2θ′(t)+log π−log(πh′k′) (H5.1(c)). So twice the residue is log(t/2π)−log(h′k′)+2γ_E+O(1/t).
On the new line |g|≤Ct^{-¼}(1+|v|)^6 (H5.1(d)), |(πh′k′)^{-w}|=(πh′k′)^{¼}, ζ(½+2iv)≪(1+|v|)^{½}: the
integral is O(t^{-¼}(h′k′)^{¼}), so the diagonal error is O(t^{-¼}) and integrates to O(T^{3/4}).
*Off-diagonal mh≠nk.* As in H5.3, one integration by parts and the bounds for V, ∂_tV give
|∫_T^{2T}(mh/nk)^{-it}V(mn;t)dt|≤C min(1,(2T/mn)²)/|log(mh/nk)|. Put M=mh, N=nk (an injective map of
pairs); (mn)^{-½}=(hk)^{½}(MN)^{-½} and mn=MN/hk. By the Lemma in H5.3 with Y≍Thk,
 Σ_{M≠N}(MN)^{-½}min(1,(2Thk/MN)²)/|log(M/N)|≤C(Thk)^{½}log(Thk),
so the off-diagonal total is O(hk·T^{½}log T). ∎
Check at T=100: (h,k)=(2,3): 114.8−11.4i vs main 102.7; (2,4): 268.4+7.8i vs 255.6; (1,5): 140.9+0.4i vs
120.7; (6,10): 56.0+6.9i vs 41.3 — differences of size √T·O(1), inside the bound.

## Theorem H7 (mean square of ζ times a Dirichlet polynomial)
Let A(s)=Σ_{h≤y}a_hh^{-s} with real |a_h|≤1, 1≤y≤T. Then
 ∫_T^{2T}|ζA(½+it)|²dt=T·Σ_{h,k≤y}a_ha_k·(g/(hk))·[𝓛_T−log(hk/g²)]+O(yT^{3/4}+y³T^{½}log T),
 𝓛_T:=(1/T)∫_T^{2T}(log(t/2π)+2γ_E)dt=log(T/2π)+2log 2−1+2γ_E.
In particular the error is o(T) for y≤T^{θ}, θ<1/6.
*Proof.* |A(½+it)|²=Σa_ha_k(hk)^{-½}(h/k)^{-it}; apply Lemma TM termwise; (hk)^{-½}(h′k′)^{-½}=g/(hk) and
log(h′k′)=log(hk/g²). Errors: T^{3/4}(Σ_{h≤y}h^{-½})²+T^{½}log T(Σ_{h≤y}h^{½})². ∎
(The exponent 1/6 is what this simple treatment of the off-diagonal gives. Levinson reaches θ<1/2 by
evaluating the off-diagonal terms instead of bounding them; Conrey reaches 4/7 with Kloosterman sums.)

## The mollifier M(s)=Σ_{h≤y}μ(h)(1−log h/log y)h^{-s}
Let S(y,𝓛):=Σ_{h,k≤y}μ(h)μ(k)P[h]P[k](g/(hk))[𝓛−log(hk/g²)], P[h]=1−log h/log y. By Theorem H7,
(1/T)∫_T^{2T}|ζM|²dt=S(y,𝓛_T)+o(1) for y=T^θ, θ<1/6.

**Claim H7.C (classical; not yet proved in this repository).** S(y,𝓛)=𝓛/log y+1+O((1+𝓛/log y)/log y).
Consequently, with y=T^θ: (1/T)∫_T^{2T}|ζM(½+it)|²dt→1+1/θ — **bounded**, against log T without M.
Heuristic for the claim: g=Σ_{d|g}φ(d) diagonalises the quadratic form, Σμ(h)μ(k)P[h]P[k]g/(hk)=
Σ_dφ(d)u_d² with u_d=Σ_{d|h}μ(h)P[h]/h≈μ(d)/(φ(d)log y), and Σ_{d≤y}μ²(d)/φ(d)≈log y. Making "≈"
rigorous needs Σ_{m≤x,(m,d)=1}μ(m)log(x/m)/m=d/φ(d)+(small, uniformly in d), i.e. the prime number
theorem for μ with an error term; that lemma is the next thing to build.

Numerical evidence for the claim (direct double sums):

| y | S(y,2log y) (claim: 3) | S(y,6log y) (claim: 7) |
|---|---|---|
| 30 | 2.430 | 5.771 |
| 100 | 2.555 | 6.045 |
| 300 | 2.629 | 6.209 |
| 1000 | 2.687 | 6.338 |
| 3000 | 2.726 | 6.424 |

The deficit shrinks like 1/log y, as the error term predicts. And Theorem H7 itself, tested directly
(Riemann–Siegel evaluation of |ζ|, grid step 0.05):

| T | y | (1/T)∫_T^{2T}\|ζM\|² | S(y,𝓛_T) | unmollified mean 𝓛_T |
|---|---|---|---|---|
| 2000 | 3 | 5.382 | 5.361 | 7.30 |
| 20000 | 5 | 5.081 | 5.082 | 9.61 |
| 200000 | 7 | 5.340 | 5.340 | 11.91 |

Even a mollifier of length 7 removes more than half of the mean square at T=2·10⁵.

## What remains for Selberg's theorem (N₀(T)≥cT log T)
1. Prove Claim H7.C (needs M(x)=Σ_{n≤x}μ(n)≪x·exp(−c√log x) from the zero-free region H1).
2. Shifted version: replace |ζ(½+it)|² by ζ(½+i(t+a))ζ(½−i(t+b)) with |a|,|b|≤C/log T in Lemma TM — the
proof above goes through with the 𝓜 of H5.3, giving twisted main terms ζ(1+iα)(h′k′)-dependent.
3. Run the H5.4 argument with Z replaced by Z·|M|² (Selberg uses coefficients of ζ^{-½}, so that
|M|²≈1/|ζ|) and H≍1/log T; the fourth power of the mollifier makes the arithmetic sums longer but of
the same type as in step 1.

---

# H7b. A shorter route (added after looking at recent literature)

Selberg's 1942 proof is long because it runs the sign-change argument on intervals of length 1/log T
with |M|² built from ζ^{-½}, which needs a fourth-power mollifier computation. Two later developments
make a positive proportion much cheaper. (Both papers below were read in source form; see SOURCES.md.)

1. **Levinson's method** (1974; Conrey–Ghosh 1985; M. Young, "A short proof of Levinson's theorem",
arXiv:1002.4403). No sign changes. By Speiser and Levinson–Montgomery, zeros of ζ off the line
correspond to zeros of ζ′ left of the line, equivalently zeros of ζ+ζ′/L to the right of it; these
are bounded by Littlewood's lemma and Jensen. With L=log T, σ₀=½−R/L, V(s)=Q(−(1/L)d/ds)ζ(s) (Q real,
Q(0)=1) and ψ(s)=Σ_{h≤M}μ(h)h^{-(s+½−σ₀)}P(log(M/h)/log M) (M=T^θ, P(0)=0, P(1)=1), the conclusion is
 **κ≥1−(1/R)·log((1/T)∫_1^T|Vψ(σ₀+it)|²dt)+o(1)**  (Young, eq. (1.1); proof in Levinson/Conrey, not in Young).
Young's Theorem 1: for θ<½ the mean value tends to
 c(P,Q,R,θ)=1+(1/θ)∫_0^1∫_0^1e^{2Rv}(d/dx[e^{Rθx}P(x+u)Q(v+θx)]_{x=0})²du dv.
With P(x)=x, Q(x)=1−x, R=1.3, θ=½: c=2.35, κ≥0.34 (we recomputed: c=2.3501, κ≥0.3427).
Only a **second** moment of ζ times a Dirichlet polynomial, with shifts α,β≪1/L, is needed.
Consistency check with our Claim H7.C: Q≡1, R=0, P(x)=x gives c=1+1/θ, exactly the claim.
2. **Smooth weights.** Young integrates against a smooth w(t) (w^{(j)}≪(T/L)^{-j}); then for hk≤T^{2θ},
θ<½, the off-diagonal terms are O(T^{-A}) by repeated integration by parts, using
|log(hm/kn)|≥1/(2√(hkmn)). This is his Lemma 4; Theorem H7′ below is the same statement proved with
our tools (we found it independently, for α=β=0). His approximate functional equation is our H5.2 with
an extra factor p(s)=((α+β)²−4s²)/(α+β)² in the kernel, which removes the pole of ζ(1+α+β+2s) — the
pole whose residues we showed cancel exactly in H5.3.
3. **Arithmetic.** Young evaluates the main term by Mellin integrals: Σ_{hm=kn}μ(h)μ(k)h^{-½−v}k^{-½−u}
m^{-½−α−s}n^{-½−β−s}=ζ(1+u+v)ζ(1+α+β+2s)A/(ζ(1+α+u+s)ζ(1+β+v+s)), A an Euler product with
A_{0,0}(0,0,0)=1; the contours are moved using the classical zero-free region and the bound for 1/ζ
there. That bound (Titchmarsh 3.11.8) is the one analytic input we have not built yet.
4. **Short mollifiers.** Conrey, Farmer, Kwan, Lin, Turnage-Butterbaugh, "Short mollifiers of the
Riemann zeta-function" (arXiv:2508.11108, 2025): with P(x)=x and a suitable C¹ function Q=Q_θ, Levinson's
method gives κ>2θ/3 for all small θ>0 (Theorem 1), contrary to the old belief (Farmer 1994) that
Levinson's method needs a long mollifier. With the classical Q(x)=1−x it does fail for short
mollifiers: at θ=1/6 we compute the best bound over 0.5≤R≤3.9 to be negative (−0.046, at R≈2.7).
So for our purposes: θ<½ from Theorem H7′ and Q(x)=1−x already give 34%; and even the sharp-interval
range θ<1/6 of Theorem H7 would give a positive proportion with their Q.

## H7′.1 Higher derivatives of g and V
Fix A≥3 and 0<δ≤¼. For −½+δ≤c≤A, t≥T₀, j≥0 (a=b=0):
 |∂_t^jg(w,t)|≤C_jt^{c−j}(1+|v|)^{C_j},  hence |∂_t^jV(x;t)|≤C_jt^{-j}min(1,(t/x)^A).
*Proof.* H5.1(a) holds for δ/2≤x≤A (same proof). g=exp(E), E=logΓ(z+w/2)+logΓ(z̄+w/2)−logΓ(z)−logΓ(z̄),
z=¼+it/2, and ∂_tE=(i/2)[dig(z+w/2)−dig(z)−dig(z̄+w/2)+dig(z̄)]. For j≥1, dig^{(j)}(u)=(−1)^{j+1}j!Σ_n(n+u)^{-j-1}
≪_j|u|^{-j} for Re u≥δ/2 (as in H5.1(b)). So ∂_t^{j+1}E≪_j(1+|v|)^{j+2}t^{-j-1} (for |v|≤t/2 integrate
dig^{(j+1)} along the segment of length |w|/2; for |v|>t/2 use the crude bound and t<2|v|). By the
chain rule ∂_t^jg is g times a polynomial in ∂_tE,…,∂_t^jE of total weight j. For V move the line to
Re w=A, or to Re w=−¼ (residue 1, whose t-derivatives vanish). ∎

## Theorem H7′ (smooth weight: mollifier length up to T^{½−ε})
Fix 0<ε<1/8. Let w be smooth, supported in [T,2T], with |w^{(j)}|≤C_jΔ^{-j}, Δ=T^{1−ε}. Then for
1≤h,k with hk≤T^{1−5ε}:
 ∫w(t)(h/k)^{-it}|ζ(½+it)|²dt=(h′k′)^{-½}∫w(t)[log(t/(2πh′k′))+2γ_E]dt+O(T^{½+ε}(h′k′)^{-ε})+O_B(T^{-B}),
and for A(s)=Σ_{h≤y}a_hh^{-s}, |a_h|≤1, y≤T^{½−3ε}:
 ∫w(t)|ζA(½+it)|²dt=Σ_{h,k≤y}a_ha_k(g/(hk))∫w(t)[log(t/2π)+2γ_E−log(hk/g²)]dt+O(T^{1−2ε}).
*Proof.* Diagonal: as in Lemma TM but move the line to Re w=−½+ε (still Re(s+w)/2>0, no new poles);
the remainder is O(t^{-½+ε}(h′k′)^{-ε}). Off-diagonal: F(t)=w(t)V(mn;t) has |F^{(j)}|≤C_jΔ^{-j}min(1,(2T/mn)^A)
by H7′.1, so j integrations by parts give
 |∫(M/N)^{-it}F(t)dt|≤C_jT·min(1,(2T/mn)^A)·(Δ|log(M/N)|)^{-j}, M=mh≠N=nk.
If M/N∉[½,2] the factor is ≤(Δlog 2)^{-j}. Otherwise |log(M/N)|≥1/(2max(M,N))≥1/(4√(MN)), and
MN=mn·hk; for mn≤T^{1+ε}: Δ|log(M/N)|≥T^{1−ε}/(4T^{(1+ε)/2}(hk)^{½})≥¼T^{ε}; for mn>T^{1+ε} the factor
(2T/mn)^A with A large takes over. Taking j, A large in terms of B and ε, the total off-diagonal is
O(T^{-B}). Sum over h,k≤y with (hk)^{-½}: T^{½+ε}·y≤T^{1−2ε}. ∎
So the reduction of the mollified mean square to the arithmetic sum S(y,𝓛) holds for **θ<½** (in
smoothed form), not only θ<1/6. Numerical evidence is the same table as above.

## What is now needed for Levinson's theorem (κ≥0.34, which supersedes Selberg's theorem) by this route
(a) Levinson's inequality above: argument principle + Littlewood's lemma (file L0-7) + Speiser /
Levinson–Montgomery. Not in Young's paper; to be written from Levinson/Conrey.
(b) H5.2–H5.3 and Theorem H7′ with complex shifts α,β≪1/L (same proofs; g-bounds for complex shifts).
(c) The bound 1/ζ(s)≪log^C t in the zero-free region (extends H1), then Young's Mellin evaluation.
Each is short; (a) is the conceptual step.
