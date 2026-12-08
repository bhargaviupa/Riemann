# L0.3 Poisson summation and the theta inversion

Fourier transform: f̂(ξ)=∫_R f(y)e^{-2πiyξ}dy.

## Theorem P1 (Poisson summation)
Let f∈C²(R) with |f^{(j)}(x)|≤K(1+|x|)^{-2} for j=0,1,2. Then Σ_{n∈Z}f(n)=Σ_{k∈Z}f̂(k),
both sides absolutely convergent.
*Proof.* F(x)=Σ_nf(x+n) and its first two derivatives converge locally uniformly (M-test
with K(1+|x+n|)^{-2}), so F∈C²(R) is 1-periodic. Its Fourier coefficient is
F̂(k)=∫_0^1Σ_nf(x+n)e^{-2πikx}dx=Σ_n∫_0^1f(x+n)e^{-2πikx}dx=∫_Rf(y)e^{-2πiky}dy=f̂(k) (e^{-2πik n}=1; Fubini).
Integrating by parts twice (periodicity kills boundary terms): F̂(k)=(2πik)^{-2}∫_0^1F''e^{-2πikx}dx,
so |F̂(k)|≤‖F''‖_∞/(4π²k²) for k≠0: summable. By baseline (F), F(0)=ΣF̂(k). ∎

## Lemma P2 (Gaussian)
∫_Re^{-πy²}dy=1 and the Fourier transform of e^{-πy²} is e^{-πξ²}.
*Proof.* I²=∬e^{-π(x²+y²)}=∫_0^{2π}∫_0^∞e^{-πr²}r dr dθ=1, I>0. For G(ξ)=∫e^{-πy²}e^{-2πiyξ}dy,
differentiate under the integral and use −2πy e^{-πy²}=(e^{-πy²})': G'(ξ)=i∫(e^{-πy²})'e^{-2πiyξ}dy=
−i∫e^{-πy²}(−2πiξ)e^{-2πiyξ}dy=−2πξG(ξ). G(0)=1 ⇒ G=e^{-πξ²}. ∎

## Corollary P3 (theta inversion; Lemma 1 of file 01)
With θ(x)=Σ_ne^{-πn²x}, x>0:  θ(1/x)=√x θ(x).
*Proof.* f(y)=e^{-πxy²} satisfies the hypotheses; by P2 and the substitution y↦y/√x,
f̂(k)=x^{-1/2}e^{-πk²/x}. P1: θ(x)=x^{-1/2}θ(1/x). ∎

## Example P4 (a non-Gaussian check)
f(y)=1/(y²+c²), c>0: f̂(k)=(π/c)e^{-2πc|k|} (residues), so P1 gives
Σ_n1/(n²+c²)=(π/c)coth(πc). (Checked numerically in `src/level0_checks.py`.)
