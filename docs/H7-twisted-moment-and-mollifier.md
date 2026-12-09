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
