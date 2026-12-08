# 06. The prime number theorem (R9) — Newman's route

*Historical context.* π(x)~x/log x: conjectured by Gauss/Legendre; Riemann's memoir points to
it; proved by Hadamard and de la Vallée Poussin (1896) from ζ(1+it)≠0 (file 03). Selberg and
Erdős (1949) gave elementary proofs. The proof below is D. J. Newman's (1980) analytic proof in
Zagier's presentation; it needs only Theorem 4 (file 03) and Cauchy's formula. The sharp error
term exp(−c√log x) needs the zero-free region and the explicit formula (file H1, then R.06b).

ϑ(x)=Σ_{p≤x}log p.  Φ(s)=Σ_p(log p)p^{-s}.

## Lemma 9.1 (Chebyshev): ϑ(x)<2x·log4 for x≥1.
*Proof.* Every prime p∈(n,2n] divides C(2n,n)≤4^n, so ϑ(2n)−ϑ(n)≤n log4 for integers n≥1.
Telescoping over n=2^{j−1}: ϑ(2^k)=Σ_{j=1}^k[ϑ(2^j)−ϑ(2^{j−1})]≤Σ_j2^{j−1}log4<2^k log4.
For real x≥1 take k with 2^{k−1}<x≤2^k: ϑ(x)≤ϑ(2^k)<2^klog4<2x log4. ∎

## Lemma 9.2 (analytic input)
(i) Φ(s)=s∫_1^∞ϑ(x)x^{-s-1}dx for σ>1 (Abel, A1 with c_n=log p·1_{n=p}).
(ii) Φ(s)=−ζ'/ζ(s)−Σ_pΣ_{k≥2}(log p)p^{-ks}, the double sum holomorphic for σ>½.
(iii) Φ(s)−1/(s−1) extends holomorphically to an open set containing σ≥1.
*Proof.* (ii) E3. (iii) Near s=1, ζ=1/(s−1)+γ_E+…, so −ζ'/ζ=1/(s−1)+hol. On σ=1, s≠1, ζ is
holomorphic and ≠0 (Theorem 4), so ζ'/ζ is holomorphic in a neighbourhood. ∎

## Theorem N (Newman's analytic theorem)
Let f be bounded and locally integrable on [0,∞) and g(z)=∫_0^∞f(t)e^{-zt}dt (Re z>0). If g
extends holomorphically to a neighbourhood of Re z≥0, then ∫_0^∞f(t)dt converges and equals g(0).
*Proof.* g_T(z)=∫_0^Tf e^{-zt}dt is entire. Fix R, δ=δ(R)>0 so that g is holomorphic on and
inside the contour C: boundary of {|z|≤R, Re z≥−δ}. Cauchy:
 g(0)−g_T(0)=(1/2πi)∮_C(g−g_T)(z)e^{zT}(1+z²/R²)dz/z.
Let B=sup|f|. On |z|=R, Re z=x>0: |g−g_T|=|∫_T^∞fe^{-zt}|≤Be^{-xT}/x, and
|e^{zT}(1+z²/R²)/z|=e^{xT}·2x/R² (since |1+z²/R²|=2x/R on |z|=R), so that arc contributes ≤B/R.
On the left arc (x<0) treat g and g_T separately. g_T: |g_T|≤Be^{|x|T}/|x| and the same factor
2|x|/R² bound gives ≤B/R after deforming that part to the full semicircle |z|=R, x<0. The
g-part: the integrand is bounded by const·e^{xT}→0 pointwise on the compact piece of C with x<0
(dominated convergence), so it →0 as T→∞. Hence limsup|g(0)−g_T(0)|≤2B/R; R is arbitrary. ∎

## Theorem 9 (PNT) ϑ(x)~x, hence π(x)~x/log x and Ψ(x)~x.
*Proof.* **(1)** f(t)=ϑ(e^t)e^{-t}−1 is bounded (9.1). **(2)** For Re z>0, by 9.2(i)
 g(z)=∫_0^∞f(t)e^{-zt}dt=∫_1^∞ϑ(x)x^{-z-2}dx−1/z=Φ(z+1)/(z+1)−1/z
 =[Φ(z+1)−1/z]/(z+1)−1/(z+1),
holomorphic near Re z≥0 by 9.2(iii). **(3)** Newman: ∫_0^∞f(t)dt converges, i.e.
 ∫_1^∞(ϑ(x)−x)/x² dx converges (and equals −1−γ_E−Σ_p(log p)/(p(p−1))).
**(4)** Suppose ϑ(x_j)≥(1+ε)x_j along x_j→∞. ϑ is nondecreasing, so
∫_{x_j}^{(1+ε)x_j}(ϑ(t)−t)/t²dt≥∫_1^{1+ε}((1+ε)−u)/u² du=c₁>0, contradicting the Cauchy
criterion. Similarly ϑ(x_j)≤(1−ε)x_j gives ∫_{(1−ε)x_j}^{x_j}(ϑ(t)−t)/t²dt≤−c₂<0. So ϑ(x)~x.
**(5)** ϑ(x)≤π(x)log x, and for 0<ε<1, ϑ(x)≥(π(x)−x^{1−ε})(1−ε)log x; so π(x)log x/x→1.
Ψ(x)−ϑ(x)=O(√x log x) (prime powers p^k, k≥2, up to x). ∎

## What this proves, what it leaves
Equivalent forms: p_n~n log n; Σ_{n≤x}μ(n)=o(x). Not obtained: any error term. Under RH the
sharp error is O(√x log²x) (file E.psi).
