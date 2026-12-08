# L0.4 The Gamma function

## G1 Definition and continuation
Γ(s)=∫_0^∞t^{s-1}e^{-t}dt, σ>0: holomorphic (locally uniform convergence + Weierstrass).
Integration by parts: Γ(s+1)=sΓ(s); Γ(1)=1, so Γ(n+1)=n!. Define for any n with σ>−n:
Γ(s)=Γ(s+n)/(s(s+1)⋯(s+n−1)). This is meromorphic on C with simple poles at 0,−1,−2,…
of residue (−1)^n/n!, and satisfies Γ(s+1)=sΓ(s) everywhere.

## G2 Gauss's limit
For s∉{0,−1,−2,…}: Γ(s)=lim_{n→∞}P_n(s), P_n(s)=n!n^s/(s(s+1)⋯(s+n)).
*Proof.* σ>0: Γ_n(s)=∫_0^n(1−t/n)^nt^{s−1}dt→Γ(s) by dominated convergence
(0≤(1−t/n)^n≤e^{-t}). Put t=nu: Γ_n=n^s∫_0^1(1−u)^nu^{s−1}du, and integration by parts
gives ∫_0^1(1−u)^nu^{s−1}du=(n/s)∫_0^1(1−u)^{n−1}u^{s}du=…=n!/(s(s+1)⋯(s+n)). So Γ_n=P_n.
General s: sP_n(s)=P_n(s+1)(s+n+1)/n and (s+n+1)/n→1, so lim P_n(s) exists iff lim P_n(s+1)
does, and P(s)=P(s+1)/s — the same recursion as Γ; induct from σ>0. ∎

## G3 Weierstrass product; Γ has no zeros
1/Γ(s)=s e^{γ_Es}∏_{n≥1}(1+s/n)e^{-s/n}, an entire function; hence Γ(s)≠0 for all s.
*Proof.* 1/P_n(s)=s·n^{-s}∏_{k=1}^n(1+s/k)=s e^{(H_n−log n)s}∏_{k≤n}(1+s/k)e^{-s/k}.
Let n→∞ using H_n−log n→γ_E (A4); the product converges locally uniformly since
|(1+u)e^{-u}−1|≤|u|² for |u|≤½. ∎

## G4 Digamma
dig(s)=Γ'/Γ(s)=−γ_E−1/s+Σ_{n≥1}(1/n−1/(n+s)); dig(s+1)=dig(s)+1/s; dig(1)=−γ_E;
 dig(½)=−γ_E−2log2.
*Proof.* Log-differentiate G3. dig(½)+γ_E=Σ_{n≥0}(1/(n+1)−1/(n+½))=2Σ_{n≥0}(1/(2n+2)−1/(2n+1))
=−2log2 (alternating harmonic series). ∎

## G5 Beta function; Γ(½)=√π; duplication
For σ(x),σ(y)>0: B(x,y):=∫_0^1t^{x-1}(1−t)^{y-1}dt=Γ(x)Γ(y)/Γ(x+y).
*Proof.* Γ(x)Γ(y)=∬u^{x-1}v^{y-1}e^{-u-v}du dv; substitute u=rt, v=r(1−t) (Jacobian r),
Tonelli/Fubini: =∫_0^∞r^{x+y-1}e^{-r}dr·B(x,y). ∎
Γ(½)²=B(½,½)=∫_0^1dt/√(t(1−t))=π, Γ(½)>0 ⇒ Γ(½)=√π.
Duplication: Γ(s)Γ(s+½)=2^{1−2s}√π Γ(2s).
*Proof.* t=(1+u)/2: B(s,s)=2^{1−2s}∫_{-1}^1(1−u²)^{s-1}du=2^{1−2s}B(s,½) (w=u²).
Insert G5 and cancel Γ(s): Γ(s)/Γ(2s)=2^{1−2s}Γ(½)/Γ(s+½). Continue analytically. ∎

## G6 Reflection and the sine product
Γ(s)Γ(1−s)=π/sin(πs); and sin(πs)=πs∏_{n≥1}(1−s²/n²).
*Proof.* For 0<σ<1: Γ(s)Γ(1−s)=B(s,1−s)=∫_0^1t^{s-1}(1−t)^{-s}dt=∫_0^∞u^{s-1}/(1+u)du (u=t/(1−t)).
Keyhole contour for z^{s-1}/(1+z) (arcs vanish since 0<σ<1), residue at z=−1: 
(1−e^{2πi(s−1)})J=2πie^{iπ(s−1)} ⇒ J=2πi/(e^{iπs}−e^{-iπs})=π/sin πs. Continue analytically.
Sine product: from G3, 1/(Γ(s)Γ(−s))=−s²∏(1−s²/n²) (the e^{±γs} and e^{∓s/n} cancel), and
reflection with Γ(1−s)=−sΓ(−s) gives sin πs/π=−1/(sΓ(s)Γ(−s))=s∏(1−s²/n²). ∎

## G7 Stirling's formula with explicit error
For s=|s|e^{iθ}, |θ|<π: logΓ(s)=(s−½)log s−s+½log2π+R(s), |R(s)|≤1/(8cos²(θ/2)|s|),
principal logs, logΓ the branch real on (0,∞).
*Proof.* (i) For t≥0: |s+t|≥cos(θ/2)(|s|+t), because |s+t|²−cos²(θ/2)(|s|+t)²=
½(1−cosθ)(|s|−t)²≥0.
(ii) By G2, logΓ(s)=lim_N[log N!+s log N−Σ_{k=0}^Nlog(s+k)]. Apply A2.2 to f(t)=log(s+t) on
(0,N] (the path s+t stays in the slit plane): since B1(N)=B1(0)=−½, P2(N)=P2(0)=0,
Σ_{k=0}^Nlog(s+k)=(s+N+½)log(s+N)−N−(s−½)log s+∫_0^NP2(t)(s+t)^{-2}dt.
(iii) (s+N+½)log(s+N)=(s+N+½)log N+s+o(1). Hence
logΓ(s)=C−s+(s−½)log s−∫_0^∞P2(t)(s+t)^{-2}dt,  C:=lim_N[log N!−(N+½)log N+N]
(the limit exists: take s=1 in the same identity, where logΓ(1)=0).
(iv) By (i) and |P2|≤1/8: |∫|≤(8cos²(θ/2))^{-1}∫_0^∞(|s|+t)^{-2}dt=1/(8cos²(θ/2)|s|).
(v) C=½log2π: put (iii) into duplication G5 for real s→∞. logΓ(s+½)=s log s−s+C+o(1)
(since s log(1+1/2s)→½), logΓ(2s)=(2s−½)log2s−2s+C+o(1), so duplication reads
(2s−½)log s+(2s−½)log2−2s+C=(2s−½)log s−2s+2C+(2s−1)log2−½logπ+o(1); thus C=½log2+½logπ. ∎

## Corollary G8 (vertical lines)
For σ in a compact set and |t|→∞:
 |Γ(σ+it)|=√(2π)|t|^{σ−½}e^{-π|t|/2}(1+O(1/|t|)),
 arg Γ(σ+it)=t log|t|−t+sgn(t)(σ−½)π/2+O(1/|t|)  (mod 2π).
*Proof.* Take real and imaginary parts of G7 with s=σ+it. For t>0, arg s=π/2−arctan(σ/t)
=π/2−σ/t+O(t^{-3}), log|s|=log t+O(t^{-2}). Then
Re[(s−½)log s−s]=(σ−½)log|s|−t arg s−σ=(σ−½)log t−πt/2+O(1/t),
Im[(s−½)log s−s]=t log|s|+(σ−½)arg s−t=t log t−t+(σ−½)π/2+O(1/t).
The remainder R(s)=O(1/|s|) because cos(θ/2)≥cos(π/4) when |θ|≤π/2. ∎
(The imaginary part is what file 04, N(T), needs.)
