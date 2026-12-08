# L0.6 Phragmén–Lindelöf and the three-lines theorem

## PL1 (strip version)
Let f be holomorphic in a<σ<b, continuous on a≤σ≤b, with |f(s)|≤M on σ=a and σ=b, and
|f(σ+it)|≤A exp(e^{α|t|}) in the strip for some α<π/(b−a). Then |f|≤M throughout.
*Proof.* Let w=b−a, c=(a+b)/2, pick α<β<π/w, κ=cos(βw/2)>0. For ε>0 put
F_ε(s)=f(s)exp(−ε cos(β(s−c))). With s−c=x+it, |x|≤w/2: Re cos(β(x+it))=cos(βx)cosh(βt)
≥κ cosh(βt)>0. So |F_ε|≤|f|e^{-εκcosh βt}≤A exp(e^{α|t|}−εκ cosh βt)→0 uniformly in σ as
|t|→∞ (β>α), and |F_ε|≤M on the two lines. Maximum modulus on rectangles |t|≤T, T large:
|F_ε|≤M in the strip. Let ε→0. ∎

## PL2 (three lines)
Let f be bounded and continuous on a≤σ≤b, holomorphic inside, M(σ)=sup_t|f(σ+it)|. Then
log M(σ) is convex: M(σ)≤M(a)^{(b−σ)/(b−a)}M(b)^{(σ−a)/(b−a)}.
*Proof.* (M(a),M(b)>0; else trivial.) Put g(s)=f(s)M(a)^{-(b−s)/(b−a)}M(b)^{-(s−a)/(b−a)}:
|g|=|f|M(a)^{-(b−σ)/(b−a)}M(b)^{-(σ−a)/(b−a)}, so |g|≤1 on both lines and g is bounded;
PL1 gives |g|≤1. ∎

## PL3 (consequence used for ζ; made precise in H.lind)
If |f|≤C₁|t|^{k₁} on σ=a and ≤C₂|t|^{k₂} on σ=b (|t|≥1), f of finite order in the strip,
then |f(σ+it)|≪|t|^{k₁(b−σ)/(b−a)+k₂(σ−a)/(b−a)} (apply PL2 to f(s)(s−c₀)^{-k(s)}-type
linear interpolation of exponents; details when used).
