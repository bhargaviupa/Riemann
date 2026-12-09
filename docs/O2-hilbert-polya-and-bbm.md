# O2. Open items "Hilbert–Pólya" and "Bender–Brody–Müller": precise statements, what is proved, a scoreboard

Status. Both items are **open** and stay open. **Proved here** (elementary, not independently
reviewed): the remarks in O2.1; the formal identities of the Bender–Brody–Müller (BBM) operator and
three facts that block reading it as a spectral problem (O2.3). **Cited**: BBM, arXiv:1608.03679;
Bellissard's comment, arXiv:1704.02644; the authors' reply, arXiv:1705.06767 (abstract-level reading
only). Numerics: `python3 src/open_items.py`, `python3 src/weil_form.py`.

## O2.1 What the Hilbert–Pólya programme asks
Write the zeros as ½+iγ.
* **Trivial equivalence.** RH ⇔ there is a self-adjoint operator whose spectrum is {γ}. (If RH holds,
 take the diagonal operator on ℓ²; conversely a self-adjoint operator has real spectrum.) So existence
 is not the question. The programme asks for an operator **defined without reference to the zeros**,
 whose self-adjointness is provable, and whose spectral determinant is ξ(½+iE).
* **Why "defined without the zeros" is still not enough.** File O1 gives finite matrices built only
 from primes ≤13, whose spectra reproduce zeros to 10⁻⁴⁶. They are not a solution: the limit is not
 controlled, and in the basis used there the operator is Hermitian only for an indefinite form.

## O2.2 Constraints any candidate must meet (each is a theorem in this repository or a tested fact)
1. Counting: N(E)=(E/2π)log(E/2π)−E/2π+7/8+S(E), S(E)=O(log E) (file 04). The
 phase-space count of H=xp gives the smooth part up to the constant (Q3), but H=xp itself has
 continuous spectrum ℝ (Q3, proved).
2. Trace formula: the oscillating part of the density must be −(1/π)Σ_nΛ(n)n^{-½}cos(E log n) (explicit
 formula, file 05; tested in Q1). Compared with Gutzwiller's formula (S2): periods log p, each
 repetition counted with amplitude log p/p^{k/2}, and an overall **minus** sign that no known chaotic
 flow produces. The Selberg trace formula (S1) has the same shape with the opposite sign.
3. Statistics: local spacings follow GUE (Q1 numerics; Q2 proves Montgomery's theorem for restricted
 test functions under RH). GUE means no time-reversal symmetry.
4. Positivity: any proof of self-adjointness must imply Weil positivity (O1.1), which is equivalent to
 RH. There is no route that avoids proving a positivity statement of this strength.

## O2.3 The Bender–Brody–Müller operator
On functions on (0,∞) let p=−i·d/dx, (Δf)(x)=f(x)−f(x−1) (formally Δ=1−e^{-ip}), and
 H=Δ^{-1}(xp+px)Δ.
**B1 (formal eigenfunctions; proved).** For z≠1 put ψ_z(x)=−ζ(z,x+1) (Hurwitz zeta, continued in z). Then
 Δψ_z(x)=x^{-z}, (xp+px)x^{-z}=i(2z−1)x^{-z}, so Hψ_z=i(2z−1)ψ_z for one choice of Δ^{-1},
and ψ_z(0)=−ζ(z). Hence the boundary condition ψ(0)=0 selects the z with ζ(z)=0, and for z=½+iγ the
eigenvalue is i(2z−1)=−2γ.
*Proof.* ζ(z,x)−ζ(z,x+1)=x^{-z} for Re z>1 and by continuation; −i(2x·d/dx+1)x^{-z}=−i(1−2z)x^{-z}. ∎
**B2 (not normalisable; proved).** For z≠1, ψ_z(x)=−x^{1−z}/(z−1)+O(x^{-Re z}) as x→∞. So |ψ_z|² grows like
x^{2−2Re z}, and ψ_z∉L²(0,∞) unless Re z>3/2, where ζ has no zeros. No eigenfunction attached to a zero
of ζ, trivial or not, lies in L²(0,∞).
*Proof.* Euler–Maclaurin (L0.1): ζ(z,x+1)=x^{1−z}/(z−1)−½x^{-z}+O(|z|x^{-Re z−1}) for Re z>−1, and by repeated
use of ζ(z,x+1)=ζ(z,x+2)+(x+1)^{-z} in general. ∎
**B3 (the boundary condition also selects the trivial zeros; proved).** ψ_z(0)=0 for z=−2,−4,…, with
formal eigenvalues i(2z−1)=−5i, −9i, …, which are not real. Any argument for real eigenvalues must
therefore use a condition that separates the trivial zeros; ψ(0)=0 and the eigen-equation alone do not.
**B4 (Δ^{-1} is not unique; proved).** Δ annihilates every 1-periodic function, so Δ^{-1} is defined
only up to adding one, and H is not determined by the displayed formula until a domain is fixed.
**Status.** BBM give a heuristic argument (PT symmetry of iH) for reality and state that they cannot
prove it. Bellissard's comment objects that p on the half-line and H are not self-adjoint and that
the eigenfunctions are not square-integrable (B2); the reply is that a different inner product, not
yet identified, would be needed. So the proposal reduces RH to finding a positive-definite inner
product for which H is self-adjoint and which excludes B3. By O2.2(4) that is not easier than RH.
Nothing in B1–B4 is new; they are written out here so that the status is checkable.
Checks (`bbm_checks`, 30 digits): Δψ_z=x^{-z} to 2·10⁻³¹ (three values of z, three of x);
|ψ_{ρ₁}(0)|<10⁻²⁵; ψ_{−2}(0)=0 exactly; ψ_z(x)(z−1)x^{z−1}→−1 (7·10⁻⁸ at x=10⁸).

## O2.4 Scoreboard (same three questions for each candidate)
| candidate | defined without zeros | self-adjoint, proved | spectrum = zeros |
|---|---|---|---|
| diagonal operator diag(γ_n) | no | yes | yes, by construction (worthless) |
| H=xp on L²(0,∞) (Q3) | yes | yes | no: continuous spectrum ℝ; only the smooth count matches |
| Laplacian on a compact hyperbolic surface (S1) | yes | yes | zeros of a different function (Selberg's zeta) |
| Frobenius on a curve over F_q (F2, F3) | yes | positivity proved | zeros of the curve's zeta function |
| BBM operator (O2.3) | yes | **no** (no Hilbert space; B2–B4) | formally, including trivial zeros |
| zero operator of the truncated Weil form (O1.4) | yes (primes ≤13) | **no** in the basis used (indefinite form); real spectrum observed | first 11 of 20 eigenvalues, numerically; limit unproved |
| Connes–Consani–Moscovici spectral triples (arXiv:2511.22755) | yes | not checked here | convergence to the zeros would imply RH (stated there; unproved) |

## O2.5 Where this leaves the two open items
* Hilbert–Pólya: every candidate fails exactly one column, and the failing column always amounts to
 a positivity statement equivalent to RH. The experiment in O1 shows that excellent numerical
 agreement is available cheaply and proves nothing.
* BBM: open in the specific sense of O2.3 — an inner product is missing.
