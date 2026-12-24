# 01. Continuation and the functional equation (R1–R3)

**Lean.** The statements of this file are machine-checked in `lean/RiemannLean/`, including formula (2)
for all s ≠ 0, 1 and the functional equation derived from it; several other statements are
restatements of Mathlib theorems. See `docs/LEAN.md`.

**Notation.** s = σ+it, ψ(x)=Σ_{n≥1} e^{-πn²x}, θ(x)=1+2ψ(x)=Σ_{n∈Z} e^{-πn²x}, x>0.

## Lemma 1 (theta inversion)
θ(1/x)=√x θ(x).

*Proof.* Poisson summation Σ f(n)=Σ f̂(k) with f(y)=e^{-πxy²}, whose Fourier
transform is f̂(k)=x^{-1/2}e^{-πk²/x} (Gaussian is self-dual). So θ(x)=x^{-1/2}θ(1/x). ∎

Equivalently ψ(1/x)=√x ψ(x)+(√x−1)/2.  (1)

## Lemma 2 (Mellin representation, σ>1)
For σ>1: π^{-s/2}Γ(s/2)ζ(s)=∫_0^∞ ψ(x)x^{s/2−1}dx.

*Proof.* ∫_0^∞ e^{-πn²x}x^{s/2−1}dx=Γ(s/2)(πn²)^{-s/2}. Sum over n; Tonelli
justifies exchange since all terms are positive for real s>1, and Σ n^{-σ}<∞ gives
absolute convergence for complex s. ∎

## Theorem 1
For σ>1,
  π^{-s/2}Γ(s/2)ζ(s) = 1/(s(s−1)) + ∫_1^∞ ψ(x)(x^{s/2−1}+x^{−(s+1)/2})dx.  (2)
The right side is meromorphic on C with poles only at s=0,1 and is invariant under
s↦1−s.  Consequently ζ extends meromorphically with a single simple pole at s=1
(residue 1), and Λ(s):=π^{-s/2}Γ(s/2)ζ(s)=Λ(1−s).

*Proof.* Split ∫_0^∞=∫_0^1+∫_1^∞. Substitute x=1/u in ∫_0^1 and use (1):
∫_0^1 ψ(x)x^{s/2−1}dx=∫_1^∞[√uψ(u)+(√u−1)/2]u^{−s/2−1}du
 =∫_1^∞ψ(u)u^{−(s+1)/2}du+½[1/((s−1)/2)−1/(s/2)]
 =∫_1^∞ψ(u)u^{−(s+1)/2}du+1/(s−1)−1/s.
Since 1/(s−1)−1/s=1/(s(s−1)), (2) follows. Because ψ(x)≤Ce^{-πx} for x≥1,
the integral converges absolutely and locally uniformly for all s∈C, so it is entire.
The right side of (2) is visibly symmetric under s↦1−s (swap the two powers).
Γ(s/2) has poles at s=0,−2,−4,…, so ζ(s)=π^{s/2}·RHS/Γ(s/2): the pole of RHS
at s=0 cancels against the pole of Γ(s/2) (giving ζ(0)=−1/2), the pole at s=1
remains, and RHS is finite at s=−2k so ζ(−2k)=0 for k≥1 (trivial zeros). ∎

## Corollary (R3)
ξ(s):=½s(s−1)Λ(s) is entire, ξ(s)=ξ(1−s), ξ(0)=ξ(1)=½, and ξ is real on the
real axis and on Re s=½ ( since ξ(s̄)=conj ξ(s) and ξ(½+it)=ξ(½−it) ). 
Nontrivial zeros are exactly the zeros of ξ, symmetric under ρ↦1−ρ and ρ↦ρ̄.

## Remark (deferred to file 02)
That ξ has order 1 growth, |ξ(s)| ≤ exp(C|s| log|s|), needs Stirling for Γ plus a
polynomial bound for ζ in the strip. It is the input to the Hadamard product (R5),
which Riemann asserted without proof. It is the first gap we must close ourselves.
