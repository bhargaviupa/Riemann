# L0.8 Hadamard factorization (order ≤1)

"Order ≤1" here means: for every ε>0 there is C_ε with log M(r)≤C_εr^{1+ε} for all r≥1.

## Theorem H
Let f be entire of order ≤1 with f(0)≠0 and zeros a_1,a_2,… (multiplicity, |a_k|↑). Then
Σ|a_k|^{-μ}<∞ for every μ>1, and for some A,B∈C
 f(z)=e^{A+Bz}∏_k(1−z/a_k)e^{z/a_k},
the product converging absolutely and locally uniformly. (If f has finitely many zeros the
product is a finite product and the exponential e^{A+Bz} has degree 1 at most.)

*Proof.* Fix μ∈(1,2) and μ'∈(1,μ).
**Step 1 (counting).** By J2 (λ=μ'), n(r)≤C(1+r^{μ'}) and Σ|a_k|^{-ν}<∞ for ν>μ'; in
particular Σ|a_k|^{-μ}<∞ and Σ|a_k|^{-2}<∞.

**Step 2 (the canonical product).** E(u)=(1−u)e^{u}. For |u|≤½, log E(u)=−Σ_{m≥2}u^m/m, so
|log E(u)|≤|u|². Hence ∏E(z/a_k) converges absolutely and locally uniformly (only finitely
many |a_k|<2|z|, the rest contribute Σ|z/a_k|²<∞) to an entire function P with the same
zeros as f. Upper bound: for all u, log|E(u)|≤log(1+|u|)+|u|≤c|u|^μ (if |u|≤½ use |u|²≤|u|^μ;
if ½≤|u|≤1 both sides are bounded above/below by constants; if |u|≥1 use |u|≤|u|^μ).
So log|P(z)|≤c|z|^μΣ|a_k|^{-μ}=C₁|z|^μ.

**Step 3 (lower bound for P on good circles).** Claim: there exist r_j→∞, r_j∈[2^j,2^{j+1}],
with log|P(z)|≥−C₂r_j^μ on |z|=r_j. Fix R_0=2^j. The numbers |a_k|≤4R_0 number
n(4R_0)≤CR_0^{μ'}. The set of r∈[R_0,2R_0] with ||a_k|−r|<R_0^{-μ} for some k has measure
≤2R_0^{-μ}·CR_0^{μ'}<R_0 for j large, so we can choose r=r_j outside it: ||a_k|−r|≥R_0^{-μ}
for all k. Now let |z|=r and split the zeros:
 (a) |a_k|≥2r: |z/a_k|≤½, log|E(z/a_k)|≥−|z/a_k|²≥−r^μ|a_k|^{-μ}; total ≥−r^μΣ|a_k|^{-μ}.
 (b) |a_k|<2r: log|E(z/a_k)|=log|a_k−z|−log|a_k|+Re(z/a_k)≥log||a_k|−r|−log2r−r/|a_k|.
 Now log||a_k|−r|≥−μlogR_0≥−μlog r; the number of such k is n(2r)≤Cr^{μ'}; so these two
 terms total ≥−C r^{μ'}log r. And Σ_{|a_k|<2r}r/|a_k|≤r(2r)^{μ−1}Σ|a_k|^{-μ}=Cr^μ.
Adding (a),(b): log|P(z)|≥−C₂r^μ (since r^{μ'}log r≤r^μ for large r). ∎(claim)

**Step 4 (the exponential factor).** g=f/P is entire (zeros cancel) and zero-free, so g=e^h,
h entire. On |z|=r_j: Re h=log|f|−log|P|≤C_εr_j^μ+C₂r_j^μ (f has order ≤1, take ε=μ−1).
By J4 with λ=μ<2, h is a polynomial of degree ≤1: h=A+Bz. ∎

## Consequences used elsewhere
* **File 02**: Theorem 2 gives log M(r)≤4r log r+C ≤ C_εr^{1+ε}, so Theorem H applies to ξ.
* **Sine product** (G6) is the case f=sin(πz)/(πz): order 1, zeros ±n, and the exponential
  factor is e^0 by evenness; consistent with G6 derived independently from Γ.
* **Convergence exponent**: Σ|ρ|^{-μ}<∞ for all μ>1 for the zeros of ξ — so the number of
  zeros up to height T is O(T^{1+ε}); the sharp N(T)~(T/2π)log T is file 04.
* **1/Γ** has order 1 (log M(r)~r log r), zeros at 0,−1,−2,…; G3 is its factorization
  (with the genus-1 convergence factors e^{s/n} and B=γ_E).
