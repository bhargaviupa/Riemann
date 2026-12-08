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

## PL3 (half-strip, polynomial growth: interpolation of exponents)
Let f be holomorphic in a<σ<b, t>1, continuous on the closure, with |f(s)|≤At^K there, and
|f(a+it)|≤Ct^{k₁}, |f(b+it)|≤Ct^{k₂} for t≥1. Then |f(σ+it)|≤C't^{k(σ)} for t≥1, where
k(σ)=k₁(b−σ)/(b−a)+k₂(σ−a)/(b−a).
*Proof.* Let k(s)=k₁+(k₂−k₁)(s−a)/(b−a) (complex-linear) and F(s)=f(s)exp(−k(s)log(−is)), principal
log (for t≥1, −is=t−iσ lies in the right half-plane). Then
Re[k(s)log(−is)]=k(σ)log|s|+((k₂−k₁)/(b−a))·t·arctan(σ/t), and |t arctan(σ/t)|≤|σ|. Hence
c₀|f||s|^{-k(σ)}≤|F|≤c₀^{-1}|f||s|^{-k(σ)} with c₀>0 depending only on a,b,k₁,k₂, and t≤|s|≤(1+|a|+|b|)t.
So F is bounded by some M on the three boundary pieces (σ=a, σ=b, t=1) and |F|≤A't^{K'} inside. For
ε>0 put F_ε=F·e^{iεs}: |e^{iεs}|=e^{−εt}≤1, and F_ε→0 as t→∞. Maximum modulus on [a,b]×[1,T], T
large: |F_ε|≤M; let ε→0: |F|≤M. ∎

## PL4 (Hadamard's three circles)
Let f be holomorphic on r₁≤|z|≤r₃, M(r)=max_{|z|=r}|f|. For r₁<r₂<r₃:
 M(r₂)≤M(r₁)^{1−a}M(r₃)^{a}, a=log(r₂/r₁)/log(r₃/r₁).
*Proof.* g(w)=f(e^w) is bounded, continuous on log r₁≤Re w≤log r₃ and holomorphic inside, with
sup_{Re w=log r}|g|=M(r). Apply PL2. ∎
