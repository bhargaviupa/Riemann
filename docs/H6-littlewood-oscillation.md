# H6. Oscillation of the prime-counting error: Schmidt (1903), Littlewood (1914)

Status: full proofs from files 04, 05, 05b, 06 and Level 0. Not independently reviewed.
Numerics: `python3 src/littlewood.py`.

Gauss observed π(x)<li(x) in all tables, and Riemann's formula explains the bias (the term −½li(x^{1/2})).
Littlewood proved the inequality nevertheless fails infinitely often. Notation: f=Ω₊(g) means
limsup f/g>0, f=Ω₋(g) means liminf f/g<0, Ω± both (g>0). Θ:=sup{Re ρ}∈[½,1]. Sums over zeros count
multiplicity; γ>0 runs over ordinates in the upper half plane.

## H6.1 Landau's theorem on integrals with a non-negative integrand
Let A:[1,∞)→ℝ be locally bounded and measurable with A(x)≥0 for x≥X₀. Suppose F(s)=∫_1^∞A(x)x^{-s-1}dx
converges for Re s>σ₁ and F extends analytically to a neighbourhood of the real segment (σ₀,σ₁].
Then the integral converges for Re s>σ₀ (so F is analytic in that half-plane).
*Proof.* The part ∫_1^{X₀} is entire, so assume A≥0 throughout. Let σ_c be the infimum of real σ where
the integral converges and suppose σ_c>σ₀. F is analytic in Re s>σ_c and in a disc D(σ_c,2ε). Put
a=σ_c+ε/2; then D(a,ε)⊂{Re s>σ_c}∪D(σ_c,2ε), so the Taylor series of F at a converges at the real
point s=σ_c−ε/4. Since F^{(k)}(a)=(−1)^k∫A(x)(log x)^kx^{-a-1}dx,
 F(s)=Σ_k((a−s)^k/k!)∫A(x)(log x)^kx^{-a-1}dx=∫A(x)x^{-a-1}e^{(a−s)log x}dx=∫A(x)x^{-s-1}dx
(all terms ≥0, Tonelli). So the integral converges at s<σ_c: contradiction. For A≥0 convergence at real
σ implies convergence for Re s≥σ. ∎

## H6.2 No real zeros in (0,1)
ζ(σ)<0 for 0<σ<1. *Proof.* η(s)=Σ(−1)^{n−1}n^{-s} converges for σ>0 (alternating; analytic by A1), and
η(s)=(1−2^{1−s})ζ(s) for σ>1, hence for σ>0. For real σ>0, η(σ)>0 (grouping in pairs) and 1−2^{1−σ}<0
for σ<1. ∎

## Theorem H6.A (Schmidt 1903). For every ε>0: Ψ(x)−x=Ω±(x^{Θ−ε}). If Θ>½ also π(x)−li(x)=Ω±(x^{Θ−ε}).
*Proof.* Take 0<ε<Θ (so Θ−ε>0) and suppose Ψ(x)−x≤x^{Θ−ε} for x≥X₀. Put A(x)=x^{Θ−ε}−Ψ(x)+x≥0. For
Re s>1, since ∫_1^∞Ψ(x)x^{-s-1}dx=−ζ′(s)/(sζ(s)) (A1 applied to ΣΛ(n)n^{-s}),
 F(s)=1/(s−Θ+ε)+ζ′(s)/(sζ(s))+1/(s−1).
On the real axis s>Θ−ε this is analytic: at s=1 the poles cancel (ζ′/ζ(s)=−1/(s−1)+analytic), and ζ has
no real zeros in (0,1) (H6.2). By H6.1, F is analytic in Re s>Θ−ε. But by definition of Θ there is a
zero ρ with Re ρ>Θ−ε, a pole of ζ′/(sζ): contradiction. So Ψ(x)−x=Ω₊(x^{Θ−ε}); for Ω₋ use
A(x)=x^{Θ−ε}+Ψ(x)−x.

For π: J(x)=Σ_kπ(x^{1/k})/k has log ζ(s)=s∫_2^∞J(x)x^{-s-1}dx, and by file 05b (Theorem 11′, Step 1)
s∫_2^∞li(x)x^{-s-1}dx=2^{-s}li(2)+E₁((s−1)log 2)=−log(s−1)+(entire). If J(x)−li(x)≤x^{Θ−ε} for large x,
A(x)=x^{Θ−ε}−J(x)+li(x) on [2,∞) gives
 F(s)=2^{-(s−Θ+ε)}/(s−Θ+ε)−[log((s−1)ζ(s))+entire]/s,
analytic on the real axis s>Θ−ε because (s−1)ζ(s)>0 there (H6.2). By H6.1 F is analytic in Re s>Θ−ε,
so (s−1)ζ(s)=exp(analytic) has no zero there: contradiction. Same for Ω₋. Finally 0≤J(x)−π(x)=
Σ_{k≥2}π(x^{1/k})/k≤√x+x^{1/3}log x, so for Θ−ε>½ the oscillation passes to π(x)−li(x). ∎

Corollary. If RH is false, π(x)−li(x) changes sign infinitely often (with huge amplitude x^{Θ−ε}).
The hard case is therefore **RH true**, where Schmidt gives only Ω±(x^{½−ε}), too weak to beat the bias
−√x/log x.

## H6.3 Averaged explicit formula under RH
Assume RH. For 0<δ≤½, x≥max(4,1/δ), u=log x:
 (1/(xe^δ−xe^{-δ}))∫_{xe^{-δ}}^{xe^{δ}}(Ψ(y)−y)dy=−2√x·κ_δ·[S_δ(u)+O(1)]+O(1),  κ_δ=δ/sinh δ∈[0.95,1],
 S_δ(u):=Σ_{γ>0}(sin γδ/(γδ))·sin(γu)/γ  (absolutely convergent).
The O-constants are absolute.
*Proof.* Integrate Theorem 8 over [2,x]; by Theorem 8′ the partial sums Σ_{|γ|<T}y^ρ/ρ are bounded on
[2,x] uniformly in T, so the sum is integrated termwise:
 G(x):=∫_2^x(Ψ(y)−y)dy=−Σ_ρx^{ρ+1}/(ρ(ρ+1))−x log 2π+c₀+r(x), r(x)=−½∫_2^xlog(1−y^{-2})dy=O(1).
Hence G(xe^δ)−G(xe^{-δ})=−Σ_ρx^{ρ+1}·2sinh(δ(ρ+1))/(ρ(ρ+1))−2x sinh δ·log 2π+O(1). With ρ=½+iγ:
sinh(δ(3/2+iγ))=i sin γδ+O(δ), 1/((½+iγ)(3/2+iγ))=−γ^{-2}+O(γ^{-3}), |sin γδ|≤γδ, so the pair ±γ gives
 2Re[x^{3/2}e^{iγu}·2(−i sin γδ/γ²+O(δ/γ²))]=x^{3/2}[4 sin(γu)sin(γδ)/γ²+O(δ/γ²)].
Σγ^{-2}<∞. Divide by 2x sinh δ. ∎
Check (1000 zeros vs direct computation from primes): x=10⁶, δ=0.05: −112.70 vs −112.77; x=10⁶,
δ=0.02: −238.41 vs −239.12; x=10⁵, δ=0.05: 49.48 vs 49.57.

## H6.4 The trigonometric sum is large near u=0
There are absolute c₀>0, δ₀>0 with S_δ(δ)≥c₀log(1/δ) and S_δ(−δ)≤−c₀log(1/δ) for 0<δ<δ₀.
*Proof.* S_δ(δ)=Σ_{γ>0}sin²(γδ)/(γ²δ), all terms ≥0. For 1/(2δ)≤γ≤1/δ: sin²(γδ)≥sin²(½)>0.22 and
1/(γ²δ)≥δ. By file 04, N(1/δ)−N(1/2δ)=(1/(4πδ))log(1/δ)(1+o(1)). So S_δ(δ)≥(0.22/4π)log(1/δ)(1+o(1)).
S_δ is odd in u. ∎
(Asymptotically S_δ(δ)~¼log(1/δ): numerically 0.36, 0.60 at δ=0.03, 0.01 from the first 1000 zeros.)

## H6.5 Dirichlet's theorem
For real θ₁,…,θ_N and an integer q≥1 there is an integer n, 1≤n≤q^N, with ‖nθ_j‖≤1/q for all j
(‖·‖= distance to the nearest integer).
*Proof.* The q^N+1 points ({nθ_1},…,{nθ_N}), 0≤n≤q^N, lie in [0,1)^N, cut into q^N boxes of side
1/q. Two of them, n₁<n₂, share a box; n=n₂−n₁. ∎

## Theorem H6.B (Littlewood 1914, Ψ-form). Under RH, Ψ(x)−x=Ω±(√x·log log log x).
*Proof.* File 04 gives absolute C₁ with Σ_{γ>T}γ^{-2}≤C₁log T/T and Σ_{0<γ<T}1/γ≤C₁log²T (T≥2).
Fix K:=8C₁/c₀. Let δ be small, T=K/δ, N=N(T), q=⌈log²T⌉, U=T. Apply H6.5 to
θ_j=γ_jU/2π (γ_j<T): get u₀=nU∈[U,Uq^N] with |γ_ju₀−2πk_j|≤2π/q. Then for γ<T,
|sin(γ(u₀±δ))−sin(±γδ)|≤2π/q, hence
 |S_δ(u₀±δ)−S_δ(±δ)|≤(2π/q)Σ_{γ<T}1/γ+2Σ_{γ>T}1/(γ²δ)≤2πC₁+2C₁log(K/δ)/K≤2πC₁+(4C₁/K)log(1/δ)=2πC₁+(c₀/2)log(1/δ)
for δ<1/K. With H6.4: S_δ(u₀+δ)≥(c₀/2)log(1/δ)−2πC₁ and S_δ(u₀−δ)≤−(c₀/2)log(1/δ)+2πC₁.
Put x_±=e^{u₀±δ}. By H6.3 the mean of Ψ(y)−y over [x₊e^{-δ},x₊e^{δ}] is ≤−2√x₊·0.95·[(c₀/2)log(1/δ)−C]+C,
so some y in that window has Ψ(y)−y≤−(c₀/3)√y·log(1/δ) (δ small; √y≤e^{δ/2}√x₊); likewise some y near
x₋ has Ψ(y)−y≥(c₀/3)√y·log(1/δ).
Size of y: log y≤Uq^N+1, so log log y≤log U+N log q+1≤CT log T·log log T and
log log log y≤2log T≤3log(1/δ) for small δ; and y≥e^{U−1}→∞ as δ→0. Therefore
Ψ(y)−y≤−(c₀/9)√y·logloglog y and ≥+(c₀/9)√y·logloglog y for arbitrarily large y. ∎

## Theorem H6 (Littlewood 1914). π(x)−li(x) changes sign infinitely often. Under RH,
π(x)−li(x)=Ω±(√x·logloglog x/log x).
*Proof.* If Θ>½ this is Theorem H6.A. Assume RH. By A1 (as in Theorem 11),
 J(x)−li(x)=(Ψ(x)−x)/log x+∫_2^x(Ψ(t)−t)dt/(t log²t)+O(1).
With G from H6.3, G(t)=O(t^{3/2}) under RH, and integrating by parts
 ∫_2^xG′(t)dt/(t log²t)=G(x)/(x log²x)+∫_2^xG(t)·O(1/(t²log²t))dt=O(√x/log²x).
By the prime number theorem (file 06), J(x)−π(x)=½π(√x)+O(x^{1/3}log x)=(1+o(1))√x/log x. Hence
 π(x)−li(x)=(Ψ(x)−x)/log x−(1+o(1))√x/log x+O(√x/log²x),
and Theorem H6.B makes the first term ≥(c₀/9)√x·logloglog x/log x and ≤−(c₀/9)(…) for arbitrarily large x. ∎

## Remarks
1. The proof is constructive but the x it produces is astronomically large, of order
exp exp(T log T·log log T). Skewes's bounds and the modern value (first sign
change near 1.4·10^316; cited, conf M) come from numerical use of the explicit formula with many zeros.
2. Structure worth noticing: the bias term −√x/log x comes from the prime squares (J vs π), i.e. from
the simple fact that ζ has a pole — in the quantum dictionary, from repetitions of orbits. The sign
changes come from simultaneous alignment of many zero phases γ·log x mod 2π, a recurrence phenomenon of
an almost-periodic function. Under the (unproved) linear independence of the γ over ℚ the logarithmic
density of {x: π(x)>li(x)} exists and is about 2.6·10⁻⁷ (Rubinstein–Sarnak 1994; cited, conf M).
3. The same alignment argument is what limits our "zeros from primes" experiments in reverse: both
are statements about the almost-periodic function Σ sin(γu)/γ.
