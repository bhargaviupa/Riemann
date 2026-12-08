# E2. What RH implies near the critical line: log ζ=o(log t), Mertens bound, Lindelöf

*Historical context.* Littlewood (1912) showed that under RH log ζ(s) is small to the right of the
line; the consequence M(x)=O(x^{1/2+ε}) makes "RH ⇔ M(x)=O(x^{1/2+ε})" a full equivalence. (The
stronger Mertens conjecture |M(x)|<√x was disproved by Odlyzko–te Riele in 1985.) We follow
Titchmarsh §14.2: Borel–Carathéodory plus three circles.

Assume RH throughout. Then ζ≠0 on the simply connected region D={σ>½}\(½,1], so log ζ (the branch
real for s>1) is holomorphic on D.

## Lemma E2.1 (Borel–Carathéodory step)
For 0<δ<¼ and t≥3: |log ζ(σ+it)|≤(A/δ)log(t+2) whenever σ≥½+δ.
*Proof.* If σ≥3: |log ζ(s)|≤log ζ(3). Otherwise apply J3 to f(z)=log ζ(2+it+z) on |z|≤R=3/2−δ/2,
r=3/2−δ (the disc lies in D for t≥3). Re f=log|ζ|≤log(C(t+4)) by A3 (σ≥½), |f(0)|≤log ζ(2).
J3: max_{|z|=r}|f|≤(2r/(R−r))log(C(t+4))+((R+r)/(R−r))log ζ(2)≤(A/δ)log(t+2). ∎

## Theorem E2.2 (log ζ is o(log t) to the right of the line)
For every 0<δ<⅛ there is C_δ with |log ζ(σ+it)|≤C_δ(log t)^{1−δ}log log t for σ≥½+2δ, t≥t₀(δ).
Hence ζ(s)^{±1}≪_{ε,δ}t^ε uniformly for σ≥½+2δ.
*Proof.* Let σ₁=log log t, η=1/σ₁. If σ≥1+η: |log ζ(s)|≤log ζ(1+η)≤log(1+σ₁). Let ½+2δ≤σ≤1+η and use
PL4 for f(z)=log ζ(σ₁+it+z) on the circles of radii
 r₁=σ₁−1−η, r₂=σ₁−σ, r₃=σ₁−½−δ
(the disc |z|≤r₃ lies in D for t large).
 M₁: on |z|=r₁ the real part is ≥1+η, so |f|≤log ζ(1+η)≤σ₁.
 M₃: on |z|=r₃ the real part is ≥½+δ and heights are within σ₁ of t: E2.1 gives |f|≤(A/δ)log(2t).
 Exponent: a=log(r₂/r₁)/log(r₃/r₁)≤log(1+X/r₁)/log(1+Y/r₁), X=½+η−2δ, Y=½+η−δ; using
 log(1+x)≤x and log(1+y)≥y(1−y/2): a≤(X/Y)/(1−Y/2r₁)→(½−2δ)/(½−δ)<1−2δ. So a≤1−δ for t≥t₀(δ).
PL4: |log ζ(s)|≤M₁^{1−a}M₃^{a}≤σ₁·((A/δ)log 2t)^{1−δ}. ∎

## Corollary E2.3 (RH ⇒ Lindelöf)
ζ(½+it)≪t^ε. *Proof.* PL3 on [½−2δ,½+2δ]: on the right line ζ≪t^ε (E2.2); on the left line
|ζ(s)|=|χ(s)||ζ(1−s)|≪t^{2δ}·t^ε (H4.1); polynomial growth holds. Interpolating at σ=½: exponent
≤δ+ε. δ,ε are arbitrary. ∎

## Theorem E2.4 (RH ⇒ Mertens-type bound; full equivalence)
Under RH, M(x)=Σ_{n≤x}μ(n)=O_ε(x^{1/2+ε}). With Theorem E1.2: **RH ⇔ M(x)=O(x^{1/2+ε}) ∀ε.**
*Proof.* Take x=N+½, c=1+1/log x, T=x. Perron (M3) with a_n=μ(n) (|a_n|≤1, A=1/ζ):
M(x)=(1/2πi)∫_{c−iT}^{c+iT}x^s/(sζ(s))ds+O(x log x/T) (as in Thm 8′(i), with |n−x|≥½).
Move the segment to σ=½+2δ: under RH the integrand is holomorphic in between (1/ζ vanishes at s=1,
and s=0 is outside). By E2.2 (and continuity for |t|≤t₀), |1/ζ|≤C(|t|+2)^ε on and between the
lines. Vertical part: ≤Cx^{½+2δ}T^ε log T. Horizontal parts: ≤C x^cT^{ε−1}. With T=x:
M(x)≪x^{½+2δ+ε}log x. ∎

## Remarks
* The same contour argument with 1/ζ replaced by −ζ'/ζ is Corollary A of file 05b.
* **What blocks an unconditional proof:** every step above is unconditional except holomorphy of
  log ζ on D. A single zero β₀+iγ₀ with β₀>½ forces M(x)=Ω(x^{β₀−ε}) (Theorem E1.2 read backwards).
