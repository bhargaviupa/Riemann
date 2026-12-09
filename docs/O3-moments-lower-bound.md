# O3. Open item "moments of ζ": what can be proved — the lower bound of the conjectured order

Status. The Keating–Snaith conjecture (Q4.2) for k≥3 is **open** and stays open. **Proved here** (not
independently reviewed): for every integer k≥1 the 2k-th moment is at least of the conjectured order
T(log T)^{k²}. The result is due to Ramachandra and Heath-Brown; the proof below follows the short
method of Rudnick and Soundararajan (2005), using only the convexity bound H4. **Not proved, cited**:
the asymptotic for k=2 (Ingham 1926); upper bounds of the same order, known only under RH
(Soundararajan 2009, Harper 2013; from memory). Numerics: `python3 src/open_items.py`.

## Theorem ML
For every integer k≥1 there are c_k>0 and T_k such that for T≥T_k
 ∫_T^{2T}|ζ(½+it)|^{2k}dt ≥ c_k·T·(log T)^{k²}.

## O3.1 Divisor sums (elementary)
d_m(n)=#{(n₁,…,n_m): n₁⋯n_m=n}; d_m is multiplicative, d_m(p^a)=C(a+m−1,a).
**(D1)** (log x/m)^m ≤ Σ_{n≤x}d_m(n)/n ≤ (1+log x)^m.
*Proof.* (Σ_{n≤x^{1/m}}1/n)^m ≤ Σ_{n≤x}d_m(n)/n ≤ (Σ_{n≤x}1/n)^m. ∎
**(D2)** d_k(n)² ≤ d_{k²}(n).
*Proof.* By multiplicativity take n=p^a. A pair (x,y) of k-tuples of non-negative integers, each with
sum a, determines by the north-west corner rule a k×k non-negative integer matrix with row sums x and
column sums y; the map is injective and the matrix is a k²-tuple with sum a. ∎
**(D3)** Σ_{n≤x}d_k(n)²/n ≥ c(log x)^{k²} with c=c(k)>0.
*Proof.* Let m=k². For squarefree n, d_k(n)²=k^{2ω(n)}=d_m(n). Every n factors uniquely as n=ab with a
squarefree, b squarefull, (a,b)=1, and d_m(n)=d_m(a)d_m(b). Hence
 Σ_{n≤x}d_m(n)/n ≤ (Σ_{a≤x, a squarefree}d_m(a)/a)·C, C=Σ_{b squarefull}d_m(b)/b=Π_p(1+Σ_{j≥2}d_m(p^j)p^{-j})<∞,
because (1−1/p)^{-m}−1−m/p=O_m(p^{-2}). With (D1): Σ_{n≤x}d_k(n)²/n ≥ C^{-1}(log x/m)^m. ∎

## O3.2 The twisted first moment (from the convexity bound alone)
**Lemma FM.** For integers a,b≥1 and T≥2, with 1_{a|b} the indicator of a|b:
 ∫_T^{2T}ζ(½+it)(b/a)^{it}dt = T·√(a/b)·1_{a|b} + O_ε((b/a)^{3/2}(b+T^{¼+ε})+T^{¼+ε}).
*Proof.* The left side is (1/i)∫ζ(s)(b/a)^{s−½}ds over the segment from ½+iT to ½+2iT. Move it to
Re s=2 (no pole in the rectangle). On the horizontal sides ζ(σ+it)≪t^{¼+ε} for ½≤σ≤2 (Theorem H4 and
its proof: the bound t^{(1+ε−σ)/2} on ½≤σ≤1+ε, and ζ bounded beyond), giving O(T^{¼+ε}(1+(b/a)^{3/2})).
On Re s=2, ζ(s)=Σm^{-s} converges absolutely:
 (b/a)^{3/2}Σ_mm^{-2}∫_T^{2T}(b/(am))^{it}dt.
The term am=b (if a|b) gives T(b/a)^{3/2}(a/b)²=T√(a/b). For am≠b the integral is at most
2/|log(b/(am))|; if m>2b/a this is ≤2/log 2, and otherwise |log(b/(am))|≥1/max(b,am)≥1/(2b). So the
remaining terms contribute ≪(b/a)^{3/2}·b. ∎

## O3.3 Proof of Theorem ML
Let N=⌊T^{1/(4k)}⌋ and A(t)=Σ_{n≤N}n^{-½−it}. Write
 A(t)^k=Σ_bβ(b)b^{-½−it}, A(t)^{k−1}=Σ_aα(a)a^{-½−it},
β(b)=#{(n₁..n_k): n_i≤N, Πn_i=b}, α likewise with k−1 factors (α=δ₁ if k=1). So 0≤β≤d_k, β(b)=d_k(b) for
b≤N, β=0 for b>N^k, Σ_bβ(b)=N^k, Σ_aα(a)=N^{k−1}. Put
 I=∫_T^{2T}|ζ(½+it)|^{2k}dt, S₁=∫_T^{2T}ζ(½+it)·A(t)^{k−1}·conj(A(t))^k dt, S₂=∫_T^{2T}|A(t)|^{2k}dt.
**Hölder** (exponents 2k and 2k/(2k−1)): |S₁| ≤ I^{1/(2k)}·S₂^{(2k−1)/(2k)}, i.e. **I ≥ |S₁|^{2k}/S₂^{2k−1}**.

*S₂ from above.* S₂=Σ_{b,b′}β(b)β(b′)(bb′)^{-½}∫(b′/b)^{it}dt = TΣ_bβ(b)²/b + O(N^k(Σ_bβ(b)b^{-½})²)
(for b≠b′, |log(b′/b)|≥N^{-k}). The error is ≤N^{3k}≤T^{3/4}, and by (D2), (D1)
Σβ(b)²/b ≤ Σ_{b≤N^k}d_{k²}(b)/b ≤ (1+log T)^{k²}. So S₂ ≤ 2T(1+log T)^{k²} for large T.

*S₁ from below.* S₁=Σ_{a,b}α(a)β(b)(ab)^{-½}∫_T^{2T}ζ(½+it)(b/a)^{it}dt. By Lemma FM the main term is
 TΣ_bβ(b)b^{-1}Σ_{a|b}α(a).
For b in the support of β, Σ_{a|b}α(a) ≥ β(b): dropping the last entry of a k-tuple with product b gives
a (k−1)-tuple whose product divides b, injectively. So the main term is ≥TΣ_bβ(b)²/b ≥ TΣ_{b≤N}d_k(b)²/b
≥ c·T·(log N)^{k²} by (D3). The error terms of Lemma FM sum to at most
 Σ_{a,b}α(a)β(b)[(b/a²)(b+T^{¼+ε})+T^{¼+ε}] ≤ N^{k−1}·N^k·[N^k(N^k+T^{¼+ε})+T^{¼+ε}] ≪ T^{1−1/(4k)+ε}=o(T).
So |S₁| ≥ c′T(log T)^{k²} for large T.

Together: I ≥ (c′T(log T)^{k²})^{2k}/(2T(1+log T)^{k²})^{2k−1} ≥ c_kT(log T)^{k²}. ∎

## O3.4 What this does and does not give
* The order (log T)^{k²} of the Keating–Snaith conjecture is a proved **lower** bound for all integer
 k. The constant c_k obtained is far from a_kf(k).
* The matching upper bound is the open part. Unconditionally it is known only for k≤2. The obstruction
 is visible in the proof: the method needs a Dirichlet polynomial A^k of length N^k<T, and the true
 2k-th moment is governed by divisor sums of length T^{k/2}. For k≥3 this is longer than T, so
 off-diagonal terms can no longer be discarded; they contribute to the main term (this is where the
 factor in f(k) beyond the "diagonal" guess comes from) and nobody can evaluate them.
* Nothing here bears on RH.

## Checks (`moment_chain`)
T=2000, grid step 0.05 on [T,2T], ζ from the Riemann–Siegel sum (agrees with mpmath to 6·10⁻⁴):

| k | N | I=∫\|ζ\|^{2k} | \|S₁\| | diagonal term | S₂ | diagonal term | Hölder bound / I |
|---|---|---|---|---|---|---|---|
| 1 | 3 | 1.468·10⁴ | 3675 | 3667 | 3673 | 3667 | 0.250 |
| 2 | 3 | 7.11·10⁵ | 1.216·10⁴ | 1.211·10⁴ | 1.075·10⁴ | 1.072·10⁴ | 0.025 |
| 3 | 3 | 6.29·10⁷ | 4.787·10⁴ | 4.763·10⁴ | 3.846·10⁴ | 3.832·10⁴ | 0.002 |
| 3 | 6 | 6.29·10⁷ | 2.693·10⁵ | 2.665·10⁵ | 2.065·10⁵ | 2.048·10⁵ | 0.016 |

The diagonal terms predicted in the proof match the integrals to under 1%, the inequality holds, and
the bound improves as N grows — but N is limited to N^k<T, which is the obstruction described above.
