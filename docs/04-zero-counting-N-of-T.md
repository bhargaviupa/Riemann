# 04. The Riemann–von Mangoldt formula (R6)

*Historical context.* Riemann stated N(T)≈(T/2π)log(T/2π)−T/2π without proof; von Mangoldt
(1905) proved it with error O(log T). The sharper form N(T)=θ(T)/π+1+S(T) is Backlund's (1914).

N(T)=#{ρ=β+iγ: 0<γ≤T} (multiplicity); S(T)=(1/π)arg ζ(½+iT), where arg is obtained by
continuous variation along the path 2→2+iT→½+iT starting from arg ζ(2)=0 (T not an ordinate).

## Theorem 7
For T≥2 not an ordinate of a zero,
 N(T)=(T/2π)log(T/2π)−T/2π+7/8+S(T)+O(1/T),  and |S(T)|≤C log T.
Hence N(T)=(T/2π)log(T/2π)−T/2π+O(log T).

*Proof.* **(a) Contour.** ξ is entire; its zeros are the nontrivial zeros, none with real part
−1 or 2 (Lemma 3) and none on the real axis (Thm 5). Take the rectangle R with vertices
2±iT, −1±iT (T not an ordinate). By conjugation symmetry the number of zeros inside is 2N(T), so
 4πN(T)=Δ_R arg ξ (argument principle).
ξ>0 on R (Thm 5). Let P be the path 2→2+iT→½+iT. The map s↦1−s̄ preserves the rectangle,
satisfies ξ(1−s̄)=ξ(s̄)=conj ξ(s), hence arg ξ(1−s̄)=−arg ξ(s); it sends P to −1→−1+iT→½+iT.
Reversing that path and reversing the sign gives the same change as along P; so the change
along 2→2+iT→−1+iT→−1 is 2Δ_P, and by conjugation Δ_R=4Δ_P. Thus
 N(T)=(1/π)Δ_P arg ξ.
**(b) Evaluate.** ξ(s)=½s(s−1)π^{-s/2}Γ(s/2)ζ(s). Along P:
 • π^{-s/2}: Δ arg=−(T/2)logπ.
 • s(s−1): s, s−1 stay in the closed upper half-plane; arg goes 0→(π/2+O(1/T))+(π/2+O(1/T)):
 Δ=π+O(1/T).
 • Γ(s/2): s/2 stays in Re>0, where logΓ (G7) is the continuous branch real at s/2=1;
 Δ arg=Im logΓ(¼+iT/2)=(T/2)log(T/2)−T/2−π/8+O(1/T) by G8 (σ=¼, t=T/2).
 • ζ(s): Δ arg=πS(T) by definition.
Sum: πN(T)=−(T/2)logπ+π+(T/2)log(T/2)−T/2−π/8+πS(T)+O(1/T). Since
(T/2)(log(T/2)−logπ)=(T/2)log(T/2π), dividing by π gives the stated formula (π−π/8=7π/8).

**(c) Backlund's bound |S(T)|≤C log T.** Vertical part: Re ζ(2+it)≥2−π²/6>0, so
|arg ζ(2+iT)|<π/2. Horizontal part σ∈[½,2]: along it, arg ζ can change by at most π between
consecutive zeros of Re ζ(σ+iT) (between them Re ζ≠0, so ζ stays in a half-plane). Let
 f(s)=½(ζ(s+iT)+ζ(s−iT)),
holomorphic for σ>0, f(σ)=Re ζ(σ+iT) for real σ. Then #zeros of Re ζ on the segment ≤ n_f(3/2),
the number of zeros of f in |s−2|≤3/2. Jensen (J2) on |s−2|≤7/4 (inside σ>0): |f(2)|=Re ζ(2+iT)
≥2−π²/6>0.35, and by A3, for σ≥¼, |ζ(s)|≤|s|/|s−1|+|s|/σ≤C(1+|t|), so
log max|f|≤log(CT). Hence n_f(3/2)≤[log(CT)+log(1/0.35)]/log(7/6)=O(log T). So
|Δ_horizontal arg ζ|≤π(n_f+1), thus |S(T)|=O(log T). ∎

## Corollaries
1. N(T+1)−N(T)=O(log T): at most O(log T) zeros in any unit-height window.
2. Σ_{0<γ≤T}1/γ diverges like (log T)²/(4π) while Σ1/γ² converges; tail Σ_{γ>T}γ^{-2}~(log(T/2π)+1)/(2πT)
   (the estimate used in the numerical checks of file 02).
3. Average gap between zeros at height T is 2π/log(T/2π).
4. Together with Hadamard (file 02): the genus of ξ is exactly 1 and the zero series
   Σ1/ρ converges only conditionally in the unsymmetrized sense — the root of gap R10.
