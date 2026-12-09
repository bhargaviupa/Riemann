# H5. Mean square of ζ on the critical line (with shifts) and the Hardy–Littlewood theorem N₀(T)≫T

Status: proofs written out in full from the Level-0/1 files (G7, G8, G4, Λ(s)=Λ(1−s), H4, H2.1).
Not independently reviewed. Numerics: `python3 src/mean_square.py`.

Historical note. Hardy–Littlewood (1918) proved ∫_0^T|ζ(½+it)|²dt~T log T and (1921) N₀(T)≫T using
their approximate functional equation. We reach the same theorems by a different, now standard, route:
an *exact smoothed* functional equation for the product ζ(s₁)ζ(s₂) (a weight e^{w²} in a contour
integral). The logical structure — "∫|∫Z| is small, ∫∫|Z| is large, so Z changes sign" — is theirs.

Notation. A≥1 fixed; a,b real with |a|,|b|≤A; α=a−b; t≥T₀(A) large. s₁=½+i(t+a), s₂=½−i(t+b)
(so s₁+s₂=1+iα, 1−s₁=s̄₁, 1−s₂=s̄₂). Λ(s)=π^{-s/2}Γ(s/2)ζ(s)=Λ(1−s), poles at s=1 (residue 1), s=0
(residue −1). χ(s)=π^{s−½}Γ((1−s)/2)/Γ(s/2). Constants C, and those implied by ≪, depend only on A
unless indicated. w=c+iv.

## H5.1 Gamma lemmas
**(a) Uniform Stirling bound.** For 1/8≤x≤2 and all real y:
 C⁻¹(1+|y|)^{x−½}e^{-π|y|/2}≤|Γ(x+iy)|≤C(1+|y|)^{x−½}e^{-π|y|/2}.
*Proof.* |y|≥1: G7 with |arg s|≤π/2, |s|≥1 gives log|Γ(s)|=Re[(s−½)log s−s]+O(1), and the computation
in G8 gives Re[…]=(x−½)log|y|−π|y|/2+O(1). |y|≤1: Γ is continuous and zero-free (G3) on a compact set. ∎

**(b) Digamma.** For Re z≥1/8: |dig′(z)|≤C/|z| and |dig(z)|≤C log(2+|z|); and dig(z)=log z+O(1/|z|).
*Proof.* G4 differentiated: dig′(z)=Σ_{n≥0}(n+z)^{-2}. For Re z>0, |n+z|²=n²+2n Re z+|z|²≥n²+|z|²≥(n+|z|)²/2.
So |dig′(z)|≤2Σ_{n≥0}(n+|z|)^{-2}≤2/|z|²+2/|z|≤C/|z|
(|z|≥1/8). Integrating dig′ from 1 gives |dig(z)|≤C log(2+|z|). G7's remainder R is analytic in
|arg s|<π with |R|≤1/(2|s|) for |arg s|≤2π/3; Cauchy's estimate on the disc |ζ−z|≤|z|/2 (inside
|arg|≤2π/3 when Re z>0) gives R′(z)=O(|z|^{-2}), so dig(z)=log z−1/(2z)+R′(z). ∎

**(c) θ.** θ(u)=Im logΓ(¼+iu/2)−(u/2)log π (H2.1). θ′(u)=½Re dig(¼+iu/2)−½log π=½log(u/2π)+O(1/u),
θ″(u)=O(1/u) (by (b)). Hence for t≥2A+2: θ(t+a)−θ(t+b)=α·λ with
 λ=λ(t,a,b)=θ′(t)+O(A/t)=½log(t/2π)+O(A/t).

**(d) The ratio g.** Put z₁=s₁/2, z₂=s₂/2 and
 g(w,t)=Γ(z₁+w/2)Γ(z₂+w/2)/(Γ(z₁)Γ(z₂)).
For −¼≤c≤3, all v, t≥4A+4:
 |g(w,t)|≤C t^{c}(1+|v|)^{6},  |∂_t g(w,t)|≤C t^{c−1}(1+|v|)^{8},  g(0,t)=1.
*Proof.* Real parts of z_j+w/2 are x=¼+c/2∈[1/8,7/4]; imaginary parts y₁=(t+a+v)/2, y₂=(v−t−b)/2. By (a),
 |g|≤C(1+|y₁|)^{x−½}(1+|y₂|)^{x−½}·t^{½}·exp(−(π/4)(|t+a+v|+|t+b−v|−(2t+a+b))),
and the exponent is ≤0 by the triangle inequality. If |v|≤t/2 then 1+|y_j|≍t and the powers give
t^{2x−1+½}=t^{c}. If |v|>t/2: (1+|y_j|)^{x−½}≤(1+t+|v|)^{5/4}≤C(1+|v|)^{5/4}, so
|g|≤C(1+|v|)^{5/2}t^{½}≤C(1+|v|)^{3}≤C t^{c}·t^{¼}(1+|v|)^{3}≤C t^{c}(1+|v|)^{4}.
Derivative: ∂_t g=(i/2)g·[dig(z₁+w/2)−dig(z₁)−dig(z₂+w/2)+dig(z₂)]. If |v|≤t/2 the segments from z_j to
z_j+w/2 stay in Re≥1/8, |z|≍t, so by (b) each difference is O(|w|/t). If |v|>t/2, by (b) the bracket is
O(log(2+t+|v|))=O(1+|v|)=O((1+|v|)²/t). ∎

## H5.2 Exact smoothed functional equation for the product
For x>0 define
 V(x;t)=(1/2πi)∫_{(1)}g(w,t)(πx)^{-w}e^{w²}dw/w,  Ṽ(x;t)=conj V(x;t) (i.e. g̃(w,t)=conj g(w̄,t)),
 X(t)=χ(s₁)χ(s₂)=e^{-2i(θ(t+a)−θ(t+b))}=e^{-2iαλ}  (|X|=1).
**Proposition.** ζ(s₁)ζ(s₂)=Σ_{m,n≥1}m^{-s₁}n^{-s₂}V(mn;t)+X(t)Σ_{m,n≥1}m^{-s̄₁}n^{-s̄₂}Ṽ(mn;t)+O(e^{-t²/4}).
*Proof.* Let I(s₁,s₂)=(1/2πi)∫_{(1)}Λ(s₁+w)Λ(s₂+w)e^{w²}dw/w. On vertical strips Λ(s₁+w)Λ(s₂+w) grows at
most polynomially in v (H4 and (a)), and |e^{w²}|=e^{c²−v²}, so we may move the line to Re w=−1. Poles
crossed: w=0 with residue Λ(s₁)Λ(s₂); and w=1−s₁, −s₁, 1−s₂, −s₂ from the poles of Λ. At each of the
latter |Im w|≥t−A, so the residue is ≪e^{−(t−A)²}·t^{C}: call their sum R, |R|≤Ce^{−t²/2}. On Re w=−1
substitute w→−w and use Λ(s_j−w)=Λ(1−s_j+w): the integral equals −I(1−s₁,1−s₂). Hence
 Λ(s₁)Λ(s₂)=I(s₁,s₂)+I(1−s₁,1−s₂)−R.
On Re w=1 expand ζ(s₁+w)ζ(s₂+w)=Σm^{-s₁−w}n^{-s₂−w} (absolutely convergent) and integrate termwise:
I(s₁,s₂)=π^{-(s₁+s₂)/2}Γ(z₁)Γ(z₂)Σm^{-s₁}n^{-s₂}V(mn;t). The same for (1−s₁,1−s₂)=(s̄₁,s̄₂), whose
Γ-ratio is g̃. Divide by G₀=π^{-(s₁+s₂)/2}Γ(z₁)Γ(z₂); the quotient of the two prefactors is
π^{s₁+s₂−1}Γ(z̄₁)Γ(z̄₂)/(Γ(z₁)Γ(z₂))=χ(s₁)χ(s₂)=X, and |G₀|⁻¹≤Ct^{½}e^{πt/2} by (a). ∎

**Bounds for V.** For x>0, t≥4A+4:
 |V(x;t)|≤C min(1,(t/x)²),  |∂_tV(x;t)|≤(C/t)min(1,(t/x)²).
*Proof.* Move the line to Re w=2 (no poles): by (d), |V|≤C(t/x)²∫(1+|v|)^6e^{4−v²}dv. Move it to Re w=−¼
(pole at w=0, residue g(0,t)=1): V=1+O((x/t)^{¼}). Same for ∂_tV with ∂_tg, whose residue at 0 is
∂_t g(0,t)=0. ∎

## H5.3 Theorem MS (shifted mean square with a weight)
Let φ be C¹ on [T,2T] with |φ|≤1 and ∫_T^{2T}|φ′|≤M. Then, uniformly for |a|,|b|≤A, T≥T₀(A),
 ∫_T^{2T}φ(t)ζ(½+i(t+a))ζ(½−i(t+b))dt=∫_T^{2T}φ(t)𝓜(t;a,b)dt+O_A((1+M)T^{3/4}),
 𝓜(t;a,b)=ζ(1+iα)+X(t)ζ(1−iα)  (α≠0),  𝓜(t;a,a)=2θ′(t+a)+2γ_E=log(t/2π)+2γ_E+O(1/t)
(𝓜 is continuous in (a,b): 𝓜=(1−X)/(iα)+h(α)+X·h(−α) with h(α)=ζ(1+iα)−1/(iα) entire and
(1−e^{-2iαλ})/(iα)→2λ).
*Proof.* Insert the Proposition and integrate against φ. All double sums converge absolutely by the
V-bound, so sums and integral may be interchanged.

*Diagonal m=n.* Σ_nn^{-1−iα}V(n²;t)=(1/2πi)∫_{(1)}g(w,t)π^{-w}ζ(1+iα+2w)e^{w²}dw/w. Take α≠0 and move to
Re w=−¼. Poles: w=0, residue ζ(1+iα); w=−iα/2, residue ρ₁:=g(−iα/2,t)π^{iα/2}e^{-α²/4}/(−iα). On the
new line ζ(½+i(α+2v))≪(1+|v|)^{½} (H4), so by (d) the integral is O(t^{-¼}). For the dual sum,
Σ_nn^{-1+iα}Ṽ(n²;t) has residues ζ(1−iα) at 0 and ρ₂:=g̃(iα/2,t)π^{-iα/2}e^{-α²/4}/(iα) at w=iα/2.
**The extra residues cancel exactly:** with τ=t+(a+b)/2 one has s₁−iα/2=½+iτ=1−s₂+iα/2 and
s₂−iα/2=½−iτ=1−s₁+iα/2, hence
 X·g̃(iα/2,t)π^{-iα/2}=π^{iα/2}Γ((½+iτ)/2)Γ((½−iτ)/2)/(Γ(z₁)Γ(z₂))=g(−iα/2,t)π^{iα/2},
i.e. Xρ₂=−ρ₁. So diagonal total =𝓜(t;a,b)+O(t^{-¼}), contributing ∫φ𝓜+O(T^{3/4}). The case α=0 follows
by continuity in (a,b) (both sides are continuous and the error is uniform).

*Off-diagonal m≠n.* The term is m^{-½−ia}n^{-½+ib}∫_T^{2T}(m/n)^{-it}F(t)dt with F=φ·V(mn;·). One
integration by parts gives |∫|≤(2sup|F|+∫|F′|)/|log(m/n)|≤C(1+M)min(1,(2T/mn)²)/|log(m/n)|. For the dual
sum the amplitude is φ·X·Ṽ and |X′|=2|θ′(t+a)−θ′(t+b)|≤C/t by (c), so the same bound holds.
*Lemma.* Σ_{m≠n, mn≤Y}(mn)^{-½}/|log(m/n)|≤CY^{½}log Y. (Take m<n. If n≥2m the log is ≥log 2 and
Σ_{mn≤Y}(mn)^{-½}≤CY^{½}log Y. If n=m+r, 1≤r<m, then log(n/m)≥r/2m and the sum is
≤Σ_{m≤√Y}Σ_{r<m}(1/m)(2m/r)≤C√Y log Y.)
Splitting mn into dyadic ranges (Y,2Y] with the factor min(1,(2T/Y)²): off-diagonal total ≤C(1+M)T^{½}log T. ∎

**Corollary 1 (Hardy–Littlewood 1918, with a power saving).**
 ∫_0^T|ζ(½+it)|²dt=T log(T/2π)+(2γ_E−1)T+O(T^{3/4}).
*Proof.* a=b=0, φ=1 on dyadic intervals [T/2^{k+1},T/2^k] down to T₀, and ∫(log(t/2π)+2γ_E)dt. ∎
(Known: the error is O(T^{1/2}log T) (Ingham) and smaller; our contour at Re w=−¼ gives T^{3/4}.)

## H5.4 Two consequences for short averages
Fix H≥1 and take A=H, a,b∈[0,H]. L:=θ′(t)=½log(t/2π)+O(1/t). Z(u)=e^{iθ(u)}ζ(½+iu) (H2.1).
 I(t):=∫_0^HZ(t+a)da,  D(t):=∫_0^Hζ(½+i(t+a))da−H.

**(A) ∫_T^{2T}|I(t)|²dt≤8HT+O_H(T/log T).**
*Proof.* Z is real, so Z(t+a)Z(t+b)=E(t)ζ(s₁)ζ(s₂) with E=e^{i(θ(t+a)−θ(t+b))}=e^{iαλ}, |E′|≤C/t.
Theorem MS with φ=E (M≤C), and EX=Ē:
 ∫_T^{2T}Z(t+a)Z(t+b)dt=∫_T^{2T}2Re[E(t)ζ(1+iα)]dt+O_H(T^{3/4}),
 2Re[Eζ(1+iα)]=2sin(αλ)/α+2Re[e^{iαλ}h(α)].
Replace λ by L: by (c) the change is O_H(1/t). Integrate over (a,b)∈[0,H]², i.e. against (H−|α|)dα on
[−H,H]:
 ∫_{-H}^{H}(H−|α|)·2sin(αL)/α dα=4H·Si(HL)−(4/L)(1−cos HL)≤4H·Si(π)<8H  (Si(x)=∫_0^x sin u/u du≤Si(π)<1.86),
 ∫_{-H}^{H}(H−|α|)h(α)e^{iαL}dα=O_H(1/L) (one integration by parts; h is C¹). ∎

**(B) ∫_T^{2T}|D(t)|²dt≤C₃T+O_H(T/log T), C₃:=Σ_{n≥2}4/(n log²n)<∞ — independent of H.**
*Proof.* ∫|D|²=∫|∫_0^Hζ|²−2H Re∫∫_0^Hζ+H²T.
(i) First moment: ∫_T^{2T}ζ(½+i(t+a))dt=T+O(T^{1/3}). (Cauchy on the rectangle with vertices ½+i(T+a),
2+i(T+a), 2+i(2T+a), ½+i(2T+a): on Re s=2, ∫Σn^{-2−iu}du=T+O(1); horizontal sides are O(T^{¼+ε}) by H4.)
(ii) Second moment: Theorem MS with φ=1 and integration against (H−|α|)dα. Write ζ(1±iα)=±1/(iα)+h(±α).
 • The terms 1/(iα) and h: ∫_{-H}^{H}(H−|α|)ζ(1+iα)dα (principal value). For σ>1,
 ∫_{-H}^{H}(H−|α|)ζ(σ+iα)dα=Σ_nn^{-σ}F(log n), F(y)=4sin²(Hy/2)/y²≥0, F(0)=H²; so it lies in [H²,H²+C₃].
 Letting σ→1⁺: h-part converges, and ∫(H−|α|)dα/(σ−1+iα)→πH. Hence PV∫(H−|α|)ζ(1+iα)dα∈[H²−πH,H²−πH+C₃].
 • The X-terms, X=e^{-2iαλ}; replace λ by L (cost O_H(1/t)):
 ∫(H−|α|)e^{-2iαL}(−1/(iα))dα=∫(H−|α|)sin(2αL)/α dα=2H·Si(2HL)−(1−cos 2HL)/L=πH+O_H(1/L),
 ∫(H−|α|)e^{-2iαL}h(−α)dα=O_H(1/L).
So ∫_T^{2T}|∫_0^Hζ|²dt=T(H²+ϑC₃)+O_H(T/log T), 0≤ϑ≤1 — the two πH cancel. With (i):
∫|D|²=T(H²+ϑC₃)−2H·HT+H²T+O_H(T/log T). ∎

## Theorem H5 (Hardy–Littlewood 1921). There are c>0, T₁ with N₀(T)≥cT for T≥T₁
(N₀(T)= number of zeros ½+iγ, 0<γ≤T). More precisely N₀(2T+H)−N₀(T)≥T/(4H)−1 for a fixed H, T≥T₁.
*Proof.* Let S⊂[T,2T] be the set of t such that Z has no sign change in (t,t+H). For t∈S,
|I(t)|=∫_0^H|Z(t+a)|da=∫_0^H|ζ(½+i(t+a))|da≥|∫_0^Hζ(½+i(t+a))da|≥H−|D(t)|. Integrate over S and use
Cauchy–Schwarz with (A), (B), for T≥T₁(H):
 H|S|−(|S|(C₃+1)T)^{½}≤∫_S|I|≤(|S|(8H+1)T)^{½},
so |S|≤T(√(C₃+1)+√(8H+1))²/H²≤T·2(C₃+8H+2)/H². Choose H so large that this is ≤T/2 (e.g. H≥4(C₃+10)).
Then the set G=[T,2T]∖S has measure ≥T/2, and for each t∈G, Z changes sign in (t,t+H), so (Z is
continuous) Z has a zero there. Cut [T,2T+H] into consecutive intervals J_k of length H. At least
T/(2H) of them meet G, and if J_k meets G then J_k∪J_{k+1} contains a zero. Hence at least T/(4H)−1
distinct zeros of Z in [T,2T+H]. Summing over T,T/2,T/4,… gives N₀(T)≥cT. ∎

Remarks.
1. What stops this argument at T instead of T log T: |D| is only shown to be O(1) in mean square, so H must
be a large constant, while zeros are spaced 2π/log T apart. Selberg's mollifier replaces Z by Z·|η|² with
η≈ζ^{-½}, which makes the analogue of (A) and (B) work down to H≍1/log T. The machinery of H5.2–H5.3
(exact smoothed equation, diagonal residues, off-diagonal by parts) is the same; the off-diagonal needs
a mean-value theorem for products with the mollifier coefficients. That is the next block (not yet built).
2. The exact cancellation Xρ₂=−ρ₁ is the simplest instance of the "recipe" structure of shifted moments:
the main term is a sum over swaps of shifts, each swap carrying a χ-factor.

## Numerical checks (`src/mean_square.py`)
T=100: ∫_T^{2T}|ζ|²=441.20 vs main term 430.80; (a,b)=(0.3,−0.5): 80.87−255.17i vs 79.65−248.25i;
(a,b)=(2,0): 112.52−4.72i vs 116.40−4.90i; weighted (Z(t+1)Z(t+0.2)): 276.77 vs 261.46. All differences
are of size about √T, far inside the proved O(T^{3/4}).

Hardy–Littlewood quantities (`hl_table`, Riemann–Siegel evaluation of Z, grid step 0.02):

| T | H | (1/T)∫_T^{2T}\|I\|² | bound 8H (limit 2πH) | (1/T)∫_T^{2T}\|D\|² | bound C₃=8.439 | fraction of t with no sign change in (t,t+H) |
|---|---|---|---|---|---|---|
| 2000 | 2 | 11.42 | 16 (12.57) | 4.31 | 8.44 | 0.0027 |
| 2000 | 6 | 36.55 | 48 (37.70) | 4.68 | 8.44 | 0 |
| 20000 | 2 | 11.74 | 16 (12.57) | 4.40 | 8.44 | 3·10⁻⁶ |
| 20000 | 6 | 36.74 | 48 (37.70) | 4.75 | 8.44 | 0 |

∫|I|² grows like 2πH and ∫|D|² stays bounded independently of H, as (A) and (B) say.
