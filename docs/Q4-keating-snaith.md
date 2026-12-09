# Q4. Keating–Snaith: moments of ζ and of characteristic polynomials of random unitary matrices

Status. The moment **conjecture for ζ is open** for k≥3 (k=1, 2 are theorems). **Proved here** (not
independently reviewed): the random-matrix moment formula for all integer k and all N (given Weyl's integration formula); the leading asymptotics for
integer k given the product formula; the arithmetic factor for k=1, 2; the match with our own proved
mean square (k=1). **Cited**: the product formula for non-integer k (Selberg's integral), Weyl's
integration formula, Ingham's fourth moment, the conjectured constants 42 and 24024.
Numerics: `python3 src/quantum_checks.py`.

## Q4.1 The random-matrix side
U(N) with Haar measure (the CUE), Z_U(θ)=det(I−Ue^{-iθ}); by invariance the law of Z_U(θ) does not depend
on θ. M_N(k):=E|Z_U(0)|^{2k}.
**Weyl's integration formula (cited).** For a class function, E F=(1/(N!(2π)^N))∫F(θ₁..θ_N)Π_{j<l}|e^{iθ_j}−e^{iθ_l}|²dθ.
**Heine's identity.** For f on the circle with Fourier coefficients c_j: E Π_{j}f(θ_j)=det[c_{i−j}]_{i,j<N}.
*Proof.* Π_{j<l}|e^{iθ_j}−e^{iθ_l}|²=det[e^{i(a−1)θ_b}]·conj(same); expand both Vandermonde determinants
and integrate termwise (Andréief): the N! diagonal pairings each give det[c_{i−j}]. ∎
**Theorem (Keating–Snaith 2000; cited, via Selberg's integral).** For Re k>−½:
 M_N(k)=Π_{j=1}^NΓ(j)Γ(j+2k)/Γ(j+k)².
**Proved here.** (i) k=1: f(θ)=|1−e^{iθ}|²=2−e^{iθ}−e^{-iθ}; the Toeplitz matrix is tridiagonal (2 on the
diagonal, −1 beside it), its determinant D_N satisfies D_N=2D_{N−1}−D_{N−2}, D₁=2, D₂=3, so
**M_N(1)=N+1**, as the product formula says (Π(j+1)/j).
(ii) For integer k≤4 and N≤8 the Toeplitz determinant with c_j=(−1)^j·binom(2k,k+j) equals the product
formula exactly (rational arithmetic; e.g. N=5, k=2: 196).
(ii′) **The product formula for every integer k≥1 and every N** (given Weyl's formula). By Heine,
M_N(k)=det[c_{i−j}]_{0≤i,j<N} with c_m=(−1)^m·binom(2k,k+m); conjugating by diag((−1)^i) removes the signs.
Multiply row i by (k+i)!(k+N−1−i)!/(2k)!: the entry becomes P_j(i), where
 P_j(x)=Π_{m=0}^{j−1}(x+k−m)·Π_{m=j+1}^{N−1}(k+m−x)
is a polynomial of degree N−1 in x (it vanishes exactly where the binomial coefficient does). For
polynomials of degree <N, det[P_j(x_i)]=det(coefficients)·Π_{i<i′}(x_{i′}−x_i), and the Vandermonde factor
is the same for the points x_i=i and y_i=k+i. But P_j(k+l)=0 for l>j, so [P_j(y_l)] is triangular:
 det[P_j(i)]=det[P_j(k+l)]=Π_jP_j(k+j)=Π_{j=0}^{N−1}((2k+j)!/(2k)!)·(N−1−j)!.
Dividing by the row factors: M_N(k)=Π_{j=0}^{N−1}j!(j+2k)!/((j+k)!)². ∎
(Non-integer k needs Selberg's integral; cited.)
(iii) **Asymptotics for integer k** from the product formula: the product telescopes to
 M_N(k)=Π_{i=0}^{k−1}[i!/(k+i)!]·Π_{i=0}^{k−1}(N+k+i)!/(N+i)!,
and (N+k+i)!/(N+i)!=N^k(1+O(1/N)). Hence M_N(k)=f(k)·N^{k²}(1+O_k(1/N)), f(k)=Π_{i=0}^{k−1}i!/(i+k)!.
Values: f(1)=1, f(2)=1/12, f(3)=42/9!, f(4)=24024/16!.

## Q4.2 The conjecture for ζ
**Conjecture (Keating–Snaith).** For fixed k>−½, as T→∞:
 (1/T)∫_0^T|ζ(½+it)|^{2k}dt ~ a_k·f(k)·(log T)^{k²},
 a_k=Π_p(1−1/p)^{k²}Σ_{m≥0}(Γ(m+k)/(m!Γ(k)))²p^{-m}.
Heuristic: near height T the zeros have mean density (1/2π)log(T/2π), eigenangles of U(N) have density
N/2π, so N↔log(T/2π); the primes are invisible to U(N) and contribute the separate factor a_k (the
moment of the Euler product treated as independent factors).
**What is known.**
* k=1: a₁=1 (Σ_mp^{-m}=(1−1/p)^{-1}), f(1)=1: the conjecture reads (1/T)∫|ζ|²~log T. **This is proved in
 this project** (H5, Corollary 1, Hardy–Littlewood 1918).
* k=2: Σ_m(m+1)²p^{-m}=(1+1/p)(1−1/p)^{-3}, so a₂=Π_p(1−p^{-2})=6/π², and a₂f(2)=1/(2π²): this is Ingham's
 theorem (1926), cited, not proved here.
* k=3, 4: the constants 42 and 24024 agree with the earlier conjectures of Conrey–Ghosh and
 Conrey–Gonek, obtained by number-theoretic heuristics. Open.
* Lower-order terms: the full conjecture (Conrey–Farmer–Keating–Rubinstein–Snaith "recipe") predicts a
 polynomial of degree k² in log T. Not derived here.
Numerical illustration (it shows how far the leading term is from the truth at accessible heights):
| T | mean |ζ|² on [T,2T] | log T | mean |ζ|⁴ on [T,2T] | log⁴T/(2π²) |
|---|---|---|---|---|
| 2000 | 7.342 | 7.601 | 355.5 | 169.1 |
| 20000 | 9.605 | 9.903 | 883.8 | 487.3 |
For k=1 the difference is the known constant (H5: mean on [T,2T] is log(T/2π)+2 log 2−1+2γ+o(1), i.e.
7.304 and 9.606). For k=2 the lower-order terms are larger than the leading one in this range.

## What is and is not claimed
* The link between ζ and random matrices here is conjectural (except k=1, 2 where both sides are known).
* Nothing here bears on RH; moments concern the size of ζ on the line, not the location of zeros.
