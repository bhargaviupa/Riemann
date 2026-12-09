# Q3. Berry–Keating: the Hamiltonian H=xp, what is proved about it and what is heuristic

Status. **Proved here** (not independently reviewed): the phase-space count (Q3.2), the spectral
theory of the dilation generator (Q3.3), and the appearance of ζ as a multiplier with the zeros as
missing spectral lines (Q3.4). **Heuristic or cited**: the interpretation of the count as a spectrum,
the Maslov constant, Connes' trace formula and its equivalence with RH, later modifications of xp.
There is no operator here whose spectrum is the zeros. Numerics: `python3 src/quantum_checks.py`.

## Q3.1 Classical xp
H=xp: ẋ=x, ṗ=−p, so x=x₀e^t, p=p₀e^{-t}; E=xp is conserved. Every orbit is an unbounded hyperbola: there
are **no periodic orbits**, and the energy shell has infinite area. Instability exponent 1 (matching
S2.4), no time-reversal symmetry (matching GUE statistics). The dictionary of S2.4 asks for periodic
orbits of period log p: xp alone has none.

## Q3.2 The regularised count (Berry–Keating 1999)
Cut off phase space at |x|≥l_x, |p|≥l_p with l_xl_p=2πħ (one Planck cell). In the quadrant x,p>0:
 Area{xp≤E, x≥l_x, p≥l_p}=∫_{l_x}^{E/l_p}(E/x−l_p)dx=E log(E/(l_xl_p))−E+l_xl_p.
Dividing by h=2πħ and putting ħ=1:
 N_BK(E)=(E/2π)(log(E/2π)−1)+1.
Compare the smooth part of the zero count (file 04): θ(T)/π+1=(T/2π)(log(T/2π)−1)+7/8+O(1/T).
**So the count reproduces both leading terms exactly and misses the constant by 1/8.** Berry and Keating
attribute −1/8 to a Maslov phase; that is an interpretation, not a derivation.
Check on the first 1000 zeros: the mean of (n−½)−N_BK(γ_n) is −0.12517 (predicted −0.125).

## Q3.3 Quantum xp is the generator of dilations: spectrum ℝ, no eigenvalues
On L²(0,∞) let (U_tf)(x)=e^{-t/2}f(e^{-t}x) (unitary group) and Ĥ=½(x̂p̂+p̂x̂)=−i(x d/dx+½), so U_t=e^{-itĤ}.
**Proposition.** The Mellin transform (𝔐f)(E)=(2π)^{-½}∫_0^∞f(x)x^{-½−iE}dx is a unitary map
L²(0,∞)→L²(ℝ), and 𝔐U_t𝔐^{-1} is multiplication by e^{-itE}. Hence Ĥ is self-adjoint with purely
continuous spectrum ℝ; its generalised eigenfunctions are x^{-½+iE}, none of them in L².
*Proof.* x=e^u, F(u)=e^{u/2}f(e^u): ‖F‖_{L²(ℝ)}=‖f‖ and 𝔐f is the Fourier transform of F (Plancherel). U_t
becomes translation F(u)↦F(u−t), i.e. multiplication by e^{-itE}. ∎
So quantum xp has too much spectrum, not a discrete one: something must select the zeros.

## Q3.4 Where ζ enters: zeros as missing lines
For f in the Schwartz space of ℝ, even, with f(0)=0 and ∫f=0, put (Zf)(x)=Σ_{n≥1}f(nx), x>0.
**Proposition.** Zf is rapidly decreasing at ∞ and O(x^A) at 0 for every A; and for Re s>0
 ∫_0^∞(Zf)(x)x^{s−1}dx=ζ(s)·f̃(s), f̃(s)=∫_0^∞f(x)x^{s−1}dx.
In particular 𝔐(Zf)(E)=(2π)^{-½}ζ(½−iE)f̃(½−iE): **the Mellin transform of every Zf vanishes at every
zero ½+iγ of ζ on the critical line.**
*Proof.* Poisson summation (L0-3) for the even function f with f(0)=f̂(0)=0: Σ_{n≥1}f(nx)=x^{-1}Σ_{n≥1}f̂(n/x),
and f̂ is Schwartz, so Zf(x)=O(x^A) as x→0. For Re s>1 termwise integration gives ζ(s)f̃(s). The left side
is entire; f̃ is analytic in Re s>0 and f̃(1)=½∫f=0 cancels the pole of ζ. Analytic continuation. ∎
Reading (Connes 1999): in the spectral decomposition of the dilation group on a suitable quotient of
functions on (0,∞) by the range of Z, the critical zeros appear as *absorption* lines — spectral
values that are missing — which accounts for the minus sign in S2.4. Connes proves a trace formula in
this setting and shows that its validity in a global (adelic) form is **equivalent** to RH. Cited; not
reproduced. Zeros off the line do not show up as spectrum at all in this picture, so nothing is gained
toward RH by the Proposition alone.

## Q3.5 What is still missing (as of the sources read)
* A self-adjoint operator with discrete spectrum {γ_n}. Modifications of xp (Sierra–Townsend, Berry–Keating
 2011, Bender–Brody–Müller 2017) either reproduce only the smooth count or lack a proof of
 self-adjointness (node Q.bbm).
* A classical system with periodic orbits of periods m·log p and the sign of S2.4.
