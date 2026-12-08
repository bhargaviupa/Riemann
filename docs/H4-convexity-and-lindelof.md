# H4. The convexity bound and the Lindelöf hypothesis (H.lind)

*Historical context.* Lindelöf (1908) introduced μ(σ)=inf{k: ζ(σ+it)≪t^k} and proved it convex;
the "convexity bound" μ(½)≤¼ follows from the functional equation alone. The Lindelöf hypothesis
(LH) is μ(½)=0. Subconvexity records: Hardy–Littlewood/Weyl 1/6, …, Bourgain (2017) 13/84. RH ⇒ LH
(proved in file E2); LH does not obviously imply RH.

## Lemma H4.1 (size of χ)
For σ in a compact set and t≥1: |χ(σ+it)|≍t^{½−σ}, where ζ(s)=χ(s)ζ(1−s),
χ(s)=π^{s−½}Γ((1−s)/2)/Γ(s/2).
*Proof.* G8: |Γ(σ'+iτ)|=√(2π)|τ|^{σ'−½}e^{-π|τ|/2}(1+O(1/|τ|)). Numerator: σ'=(1−σ)/2, τ=−t/2;
denominator: σ'=σ/2, τ=t/2. The exponentials cancel and the powers give (t/2)^{(1−σ)/2−σ/2}. ∎

## Theorem H4 (convexity bound)
For 0≤σ≤1, t≥2 and every ε>0: ζ(σ+it)≪_ε t^{(1−σ)/2+ε}. In particular ζ(½+it)≪t^{1/4+ε}.
*Proof.* Apply PL3 (L0.6) to f=ζ on a=−ε, b=1+ε, t≥1 (no pole there).
 • σ=1+ε: |ζ|≤ζ(1+ε), so k₂=0.
 • σ=−ε: |ζ(s)|=|χ(s)||ζ(1−s)|≤C t^{½+ε}ζ(1+ε) (H4.1), so k₁=½+ε.
 • polynomial growth inside: for σ≥½, A3 gives |ζ(s)|≤|s|/|s−1|+|s|/σ≤Ct; for σ≤½ use
 ζ(s)=χ(s)ζ(1−s) and H4.1.
PL3: |ζ(σ+it)|≤C't^{k(σ)} with k(σ)=(½+ε)(1+ε−σ)/(1+2ε)=(1+ε−σ)/2. ∎

## Lindelöf hypothesis
LH: ζ(½+it)≪_ε t^ε. By PL3 it is equivalent to μ(σ)=max(0,½−σ) for all σ. Status: open;
implied by RH (file E2, Cor. E2.3). Numerics (`check_convexity`): sup over [T/2,T] of |ζ(½+it)|t^{-1/4}
is 1.40, 1.65, 1.81, 1.87 for T=50, 200, 800, 3000 — bounded, as the theorem says, but still slowly
*increasing*: at these heights the data cannot distinguish convexity from Lindelöf (the decay LH
predicts sets in only at much larger t). No conclusion should be drawn from it.
