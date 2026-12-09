# Q2. Montgomery's pair-correlation theorem (1973), under RH, for 0≤α<1

Status: full proof from files 04, 05, 05b (PNT with error) and H5.1; **RH is assumed** in Theorem Q2
and its corollaries (the explicit formula Q2.1 is unconditional). Not independently reviewed.
Numerics: `python3 src/pair_correlation.py`.

Why it matters. This is the theorem behind the "zeros look like eigenvalues of random Hermitian
matrices" statement. It computes the Fourier transform of the pair-correlation of zeros in the band
|α|<1, where it agrees with the GUE prediction; beyond the band it is a conjecture. The band edge is
exactly where sums over primes of length x=T^α stop being "diagonal": α<1 means x<T.

Notation. τ=|t|+2. K(w)=2/(1−w²)=1/(1−w)+1/(1+w). w(u)=4/(4+u²). γ, γ′ run over ordinates of zeros
(with multiplicity). For T≥2 and real α,
 F(α)=F(α,T):=((T/2π)log T)^{-1}Σ_{0<γ,γ′≤T}T^{iα(γ−γ′)}w(γ−γ′)   (real, even in α).

## Q2.1 Explicit formula with the kernel K (unconditional)
For x≥1 and real t, with s₀=½+it:
 Σ_ρx^{ρ−s₀}K(ρ−s₀)=−x^{-1/2−it}B(x,t)−x^{-1}ζ′/ζ(−½+it)+x^{1/2−it}K(½−it)−Σ_{k≥1}x^{-2k−s₀}K(−2k−s₀),
 B(x,t):=Σ_{n≤x}Λ(n)(x/n)^{-1/2+it}+Σ_{n>x}Λ(n)(x/n)^{3/2+it}.
Under RH, ρ−s₀=i(γ−t) and K(i(γ−t))=2/(1+(t−γ)²), so after multiplying by x^{it}:
 **L(x,t):=2Σ_γx^{iγ}/(1+(t−γ)²)=−x^{-1/2}B(x,t)−x^{-1+it}ζ′/ζ(−½+it)+x^{1/2}K(½−it)−x^{-1/2}Σ_kx^{-2k}K(−2k−s₀).**
*Proof.* Fix ½<c<1 and I:=(1/2πi)∫_{(c)}(−ζ′/ζ)(s₀+w)x^wK(w)dw. On the line, −ζ′/ζ(s₀+w)=ΣΛ(n)n^{-s₀−w}
converges absolutely and K=O(|w|^{-2}), so I=ΣΛ(n)n^{-s₀}·(1/2πi)∫_{(c)}(x/n)^wK(w)dw. For n<x close the
contour to the left: only pole w=−1, residue (x/n)^{-1}. For n>x close to the right: only pole w=1,
residue −(x/n), traversed clockwise, giving +(x/n). (n=x: both give 1.) Hence
I=Σ_{n≤x}Λ(n)n^{-s₀}(n/x)+Σ_{n>x}Λ(n)n^{-s₀}(x/n)=x^{-s₀}B(x,t).
Now move the line to Re w=−U, U→∞ with ½−U an odd integer, using rectangles with horizontal sides at
the good heights of Lemma 8.3 (file 05): there |ζ′/ζ|≤C log²(height) for −1≤σ≤2 and ≤C log(|s|+2) for
σ≤−1, and on Re s=odd negative integer; since |x^w|≤x^c, |K|≤C|w|^{-2}, the horizontal sides and the
left side tend to 0 (x≥1). Residues of (−ζ′/ζ)(s₀+w)x^wK(w): at w=ρ−s₀: −x^{ρ−s₀}K(ρ−s₀) (absolutely
summable, K=O(γ^{-2})); at w=1−s₀ (pole of ζ): +x^{1−s₀}K(1−s₀); at w=−2k−s₀: −x^{-2k−s₀}K(−2k−s₀);
at w=−1 (pole of K, residue 1): −ζ′/ζ(s₀−1)x^{-1}. So I equals the sum of these residues. ∎
Check with 1000 zeros: x=7.5, t=30: 0.00420−1.76564i vs 0.00429−1.76602i; x=50.5, t=100:
−0.13089−0.36611i vs −0.13041−0.36675i (differences = tail of the zero sum).

## Q2.2 Size of the smooth terms
For t≥0: −ζ′/ζ(−½+it)=ℓ₁(t)+ℓ₂(t) with
 ℓ₁(t)=−log 2π−(π/2)cot(π(−½+it)/2)+dig(3/2−it): |ℓ₁(t)−log τ|≤C, ∫_0^T|ℓ₁′|≤C log T;
 ℓ₂(t)=ζ′/ζ(3/2−it), |ℓ₂|≤C.
(File 05 (FE′) at s=−½+it; H5.1(b) for dig; cot(π(−½+it)/2) and its derivative are bounded.)
Also |K(½−it)|≤2/(¾+t²) and |Σ_kx^{-2k}K(−2k−s₀)|≤Cx^{-2}.
So under RH, for 0≤t≤T, x≥1:
 L=−P+Q+E,  P:=x^{-1/2}B(x,t),  Q:=−x^{-1+it}ℓ₁(t),  |E|≤C(x^{-1}+x^{1/2}τ^{-2}).
(The sign of Q is immaterial below.)

## Q2.3 The left side: ∫_0^T|L|²dt=F(α)·T log T+O(log³T), where x=T^α
*Proof.* (i) Σ_γ1/(1+(t−γ)²)≤C log τ (file 04: N(u+1)−N(u)≪log u). For 0≤t≤T the zeros outside (0,T]
contribute ≤C log T·(1/(t+1)+1/(T−t+1)). With L_T the sum over 0<γ≤T:
∫_0^T||L|²−|L_T|²|≤∫_0^T|L−L_T|(|L|+|L_T|)≪log²T∫_0^T(1/(t+1)+1/(T−t+1))dt≪log³T.
(ii) For t∉[0,T], |L_T(t)|≤C log T/(1+dist(t,[0,T])), so ∫_{ℝ∖[0,T]}|L_T|²≪log²T.
(iii) ∫_{-∞}^{∞}|L_T|²dt=4Σ_{0<γ,γ′≤T}x^{i(γ−γ′)}∫dt/((1+(t−γ)²)(1+(t−γ′)²))=2πΣx^{i(γ−γ′)}w(γ−γ′),
because ∫_{-∞}^{∞}dt/((1+t²)(1+(t−u)²))=2π/(4+u²) (residues). With x=T^α this is F(α)T log T. ∎

## Q2.4 The right side
Let b_n=Λ(n)(n/x)^{1/2} (n≤x), b_n=Λ(n)(x/n)^{3/2} (n>x), so P=x^{-1/2+it}Σb_nn^{-it}.
**(a) Σb_n²=x log x+O(x); Σb_n≤Cx; Σb_n²n log n≤Cx²log²(x+2).**
*Proof.* Σ_{n≤y}Λ(n)²=y log y+O(y): Σ_{n≤y}Λ(n)log n=Ψ(y)log y−∫_1^yΨ(u)du/u=y log y+O(y) by
Ψ(y)=y+O(y/log y) (file 05b, Cor. B), and prime powers p^k, k≥2 change it by O(√y log²y). Partial
summation (A1): Σ_{n≤x}Λ²n=½x²log x+O(x²), Σ_{n>x}Λ²n^{-3}=½x^{-2}log x+O(x^{-2}). The other two are
the same computation with Chebyshev's Ψ(y)≪y. ∎
**(b) Mean value.** For real b_n≥0 with Σb_n<∞, Σb_n²n log(n+1)<∞:
 ∫_0^T|Σb_nn^{-it}|²dt=TΣb_n²+O((Σb_n)²+Σb_n²n log(n+1)).
*Proof.* Expand: diagonal TΣb_n²; off-diagonal Σ_{m≠n}b_mb_n(e^{-iT log(m/n)}−1)/(−i log(m/n)), bounded by
2Σ_{m≠n}b_mb_n/|log(m/n)|. Pairs with m∉[n/2,2n]: |log|≥log 2, total ≤C(Σb_n)². Pairs with m∈[n/2,2n]:
b_mb_n≤½(b_m²+b_n²) and Σ_{m∈[n/2,2n],m≠n}1/|log(m/n)|≤Cn log(n+1). ∎
Hence **M₁:=∫_0^T|P|²dt=T(log x+O(1))+O(x log²(x+2)).**
**(c) M₂:=∫_0^T|Q|²dt=x^{-2}∫_0^T|ℓ₁|²dt=(T/x²)(log²T+O(log T)).**
**(d) Cross term.** ∫_0^TP·conj(Q)dt=−x^{-3/2}Σ_nb_n∫_0^Tn^{-it}conj(ℓ₁(t))dt, and for n≥2 one
integration by parts gives |∫_0^Tn^{-it}conj ℓ₁|≤(2sup|ℓ₁|+∫|ℓ₁′|)/log n≤C log T/log n. So
|∫P conj Q|≤Cx^{-1/2}log T.
**(e) Errors.** ∫_0^T|E|²≤C(T/x²+x).

## Theorem Q2 (Montgomery). Assume RH. Fix ε>0. Uniformly for 0≤α≤1−ε, as T→∞,
 F(α)=α+T^{-2α}log T·(1+O(1/√log T))+O(1/√log T).
*Proof.* x=T^α∈[1,T^{1−ε}]. By Q2.4, ∫|−P+Q|²=M₁+M₂+O(x^{-1/2}log T) and
∫|L|²=∫|−P+Q|²+O(√((M₁+M₂)(T/x²+x))+T/x²+x). Divide by T log T and use Q2.3:
M₁/(T log T)=α+O(1/log T)+O(T^{-ε}log T); M₂/(T log T)=T^{-2α}log T(1+O(1/log T));
√((M₁+M₂)(T/x²+x))/(T log T)≪√((α log T+T^{-2α}log²T)(T^{-2α}+T^{-ε}))/log T≪1/√log T+T^{-2α}. ∎

Remarks on the two terms. α comes from the diagonal of the prime sum (Σb_n²≈x log x: this is the
prime number theorem, in quantum language the Hannay–Ozorio de Almeida sum rule for periodic orbits).
T^{-2α}log T comes from the smooth term log τ, i.e. from the mean density of zeros; as T→∞ it acts as
a unit point mass at α=0. At finite T the lower-order terms matter: with T=1419.4 (our 1000 zeros)
the main terms of the proof, x^{-2}∫_0^Tlog²(τ/2π)dt+(T/x)Σb_n², predict and the zeros give:

| α | 0 | 0.1 | 0.2 | 0.3 | 0.5 | 0.7 |
|---|---|---|---|---|---|---|
| F(α) from 1000 zeros | 2.854 | 0.758 | 0.326 | 0.288 | 0.454 | 0.616 |
| main terms of the proof | 2.856 | 0.754 | 0.326 | 0.291 | 0.466 | 0.677 |

(For α≥0.7 the off-diagonal error O(x log²x) is no longer small at this height.) For α≥1 the zeros
give F≈0.64, 0.58, 0.63 at α=1, 1.5, 2: no longer growing like α. Montgomery's conjecture is
F(α)=1+o(1) for α≥1; at T≈1400 the data sit well below 1, an instance of slow convergence.

## Corollary Q2.A (test functions in the band). Assume RH. Let r∈L¹(ℝ) be continuous with
r̂(α)=∫r(u)e^{-2πiαu}du continuous and supported in [−1+ε,1−ε]. Then, with L=log T,
 Σ_{0<γ,γ′≤T}r((γ−γ′)L/2π)w(γ−γ′)=(T/2π)L·[r(0)+∫r(u)(1−(sin πu/πu)²)du+o(1)].
*Proof.* r(u)=∫r̂(α)e^{2πiαu}dα, so the left side is (T/2π)L∫F(α)r̂(α)dα. By Theorem Q2 (F even),
∫Fr̂=∫|α|r̂(α)dα+r̂(0)+o(1) (∫T^{-2|α|}log T·r̂(α)dα→r̂(0)). And r(0)=∫r̂, while the Fourier transform of
1−(sin πu/πu)² is δ(α)−max(0,1−|α|); so r(0)+∫r(1−sinc²)=∫r̂+r̂(0)−∫(1−|α|)r̂=r̂(0)+∫|α|r̂. ∎
The term r(0) is the diagonal γ=γ′; the rest says: **the pair correlation of zeros is
1−(sin πu/πu)², tested against functions whose Fourier transform lives in (−1,1)** — the GUE
pair-correlation function (Dyson's observation). Extending the band is the pair-correlation conjecture.

## Corollary Q2.B (simple zeros). Assume RH. At least 2/3 of the zeros are simple:
liminf N_s(T)/N(T)≥2/3 (N_s counts simple zeros).
*Proof.* Take λ=1−ε and r(u)=(sin πλu/(πλu))²≥0, r̂(α)=λ^{-1}max(0,1−|α|/λ). All terms on the left of
Q2.A are ≥0, and the terms with γ=γ′ contribute Σ_{0<γ≤T}m_γ (m_γ= multiplicity; sum over zeros with
multiplicity). So Σ_{γ≤T}m_γ≤(T/2π)L[∫Fr̂+o(1)]=(T/2π)L[λ/3+1/λ+o(1)]. Since 2−m≤1 for m=1 and ≤0
for m≥2, N_s(T)≥Σ_{γ≤T}(2−m_γ)≥(2−λ/3−1/λ−o(1))N(T). Let ε→0: 2−4/3=2/3. ∎

## What is and is not proved
1. Proved (under RH): F(α) for |α|<1; pair correlation against band-limited test functions; ≥2/3 simple.
Montgomery states the theorem on the closed range 0≤α≤1; reaching α=1 needs the sharper mean-value
theorem of Montgomery–Vaughan (Σ|a_n|²(T+O(n))), not built here.
2. Not proved by anyone: F(α) for α>1. There the prime sum is longer than T and its off-diagonal terms
(correlations Λ(n)Λ(n+h), the Hardy–Littlewood twin-prime type conjectures) take over. Bogomolny–Keating
derive the GUE form heuristically from those conjectures. This is the precise arithmetic content
hiding behind "GUE statistics".
3. For the Hilbert–Pólya programme: an operator whose eigenvalues are the γ must have, in the
semiclassical dictionary, periodic orbits with the diagonal sum rule (≡ PNT) *and* the off-diagonal
orbit correlations (≡ prime pair correlations). The first is a theorem; the second is open on both
sides of the dictionary.
