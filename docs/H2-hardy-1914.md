# H2. The Hardy Z-function and Hardy's theorem (1914)

*Historical context.* Hardy (1914) proved infinitely many zeros on Re s=½, the first
unconditional evidence for the line; Hardy–Littlewood (1921) and Selberg (1942) quantified it.
The proof below follows Hardy's original idea (Titchmarsh §10.1): analytic continuation of
Riemann's integral Φ up to the edge |Im u|=π/4, where the theta function is exponentially small.

## H2.1 The Z-function
χ(s)=π^{s−½}Γ((1−s)/2)/Γ(s/2) satisfies ζ(s)=χ(s)ζ(1−s) (Λ(s)=Λ(1−s)), |χ(½+it)|=1.
θ(t):=Im logΓ(¼+it/2)−(t/2)logπ, so χ(½+it)=e^{-2iθ(t)}. Z(t):=e^{iθ(t)}ζ(½+it).
**Claim.** Z(t) is real and |Z(t)|=|ζ(½+it)|.
*Proof.* ζ(½+it)=χ(½+it)ζ(½−it)=e^{-2iθ}conj ζ(½+it)(since ζ(s̄)=conj ζ(s)). So
e^{iθ}ζ(½+it)=e^{-iθ}conj ζ(½+it)=conj(e^{iθ}ζ(½+it)). ∎
 Hence zeros of ζ on the line ⇔ real zeros of Z; sign changes of Z ⇒ zeros. By G8,
θ(t)=(t/2)log(t/2π)−t/2−π/8+O(1/t), so N(T)=θ(T)/π+1+S(T) (file 04 (b)).

## H2.2 Riemann's integral for Ξ
Ξ(t):=ξ(½+it) is real, even, Ξ(0)>0. With y=e^{2u}:
 Ξ(t)=2∫_0^∞Φ(u)cos(tu)du, Φ(u)=Σ_{n≥1}(4π²n⁴e^{9u/2}−6πn²e^{5u/2})e^{-πn²e^{2u}}.
*Proof.* From (2) of file 01 with s=½+it: ξ=½−½(t²+¼)I, I=∫_1^∞ψ(x)2x^{-3/4}cos(½t log x)dx
=4∫_0^∞g(u)cos(tu)du with g(u)=e^{u/2}ψ(e^{2u}). Since t²cos(tu)=−∂²_ucos(tu), integrate by
parts twice: (t²+¼)∫_0^∞g cos=−g'(0)+∫(¼g−g'')cos(tu)du. Differentiating θ(1/x)=√xθ(x) at x=1
gives ψ'(1)=−⅛−¼ψ(1), hence g'(0)=2ψ'(1)+½ψ(1)=−¼ and the constants cancel (½+2g'(0)=0):
Ξ(t)=2∫_0^∞(g''−¼g)cos(tu)du. With h=ψ(e^{2u}): g''−¼g=e^{u/2}(h'+h'')=e^{u/2}(6yψ'+4y²ψ'')
(y=e^{2u}); insert ψ'=−πΣn²e^{-πn²y}, ψ''=π²Σn⁴e^{-πn²y}. ∎
Φ is even (θ-relation), smooth, and Φ(x+iy) for |y|<π/4 is analytic with double-exponential
decay in x (Re e^{2u}=e^{2x}cos2y>0). Cosine inversion: Φ(u)=(1/π)∫_0^∞Ξ(t)cos(tu)dt for real u.
Shifting the contour in Ξ(t)=∫_RΦ(u)e^{itu}du to Im u=y gives |Ξ(t)|≤C_ye^{-yt} (y<π/4), so the
right side converges and is analytic in |Im u|<π/4; by the identity theorem
 Φ(iα)=(1/π)∫_0^∞Ξ(t)cosh(αt)dt, and d^{2n}Φ(iα)/dα^{2n}=(1/π)∫_0^∞Ξ(t)t^{2n}cosh(αt)dt,  |α|<π/4.

## H2.3 The boundary α→π/4
With x=e^{2iα}: Φ(iα)=4x^{9/4}ψ''(x)+6x^{5/4}ψ'(x). Near x=i write x=i+η. Since e^{-πn²i}=(−1)^n,
 θ(i+η)=Σ_n(−1)^ne^{-πn²η}=η^{-1/2}Σ_{k∈Z}e^{-π(k+½)²/η}  (Poisson, f̂(k+½); Re η>0).
For α↑π/4, η=e^{2iα}−i=2δ(1+O(δ)) with δ=π/4−α, so Re(1/η)=1/(2δ)(1+O(δ))→+∞ within a sector
|arg η|<π/2−ε; each derivative of the right side is a polynomial in η^{-1}, η^{-1/2} times the same
exponentials, hence →0. By the chain rule through x(α)=e^{2iα}: **every** derivative
d^{m}Φ(iα)/dα^{m}→0 as α↑π/4.

## Theorem 10 (Hardy). Ξ(t) changes sign infinitely often on (0,∞): infinitely many zeros ρ=½+it.
*Proof.* Suppose Ξ has finitely many sign changes τ₁<…<τ_m in (0,∞). Let Q(t)=±∏(t²−τ_k²), a
polynomial in t² with ΞQ≥0 on [0,∞). Q(t)=Σq_nt^{2n}, so (1/π)∫_0^∞Ξ(t)Q(t)cosh(αt)dt=Σ_nq_n·d^{2n}Φ(iα)/dα^{2n}→0 as α↑π/4 (H2.3). The
integrand is ≥0 and increases with α, so by monotone convergence
∫_0^∞Ξ(t)Q(t)cosh(πt/4)dt=lim=0, forcing ΞQ≡0, hence Ξ≡0 — but Ξ(0)=ξ(½)=½. ∎

## Remarks
* The proof gives infinitely many zeros but no density; counting needs mean values (H.afe).
* The mechanism "θ(x) is exponentially small at x=i" is the vanishing of the odd theta null
  at the cusp i — a symmetry statement, not an RH-type input.
