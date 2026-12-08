# L0.1 Abel summation and Euler–Maclaurin

## Theorem A1 (Abel)
Let c_n∈C, C(t)=Σ_{n≤t}c_n, f∈C¹[a,b], 0≤a<b. Then
 Σ_{a<n≤b}c_n f(n)=C(b)f(b)−C(a)f(a)−∫_a^b C(t)f'(t)dt.
*Proof.* f(n)=f(b)−∫_n^b f'. Sum over a<n≤b: =(C(b)−C(a))f(b)−∫_a^b f'(t)·Σ_{a<n≤t}c_n dt
(swap finite sum and integral), and Σ_{a<n≤t}c_n=C(t)−C(a). Expand; the C(a) terms give
−C(a)f(b)+C(a)(f(b)−f(a))=−C(a)f(a). ∎

## Theorem A2 (Euler–Maclaurin, orders 1 and 2)
For f∈C¹[a,b]:  Σ_{a<n≤b}f(n)=∫_a^b f+∫_a^b{t}f'(t)dt−{b}f(b)+{a}f(a).  (A2.1)
Equivalently, with B1: Σ=∫_a^b f−B1(b)f(b)+B1(a)f(a)+∫_a^b B1 f'.
For f∈C²: Σ_{a<n≤b}f(n)=∫_a^b f−B1(b)f(b)+B1(a)f(a)+P2(b)f'(b)−P2(a)f'(a)−∫_a^b P2 f''.  (A2.2)
*Proof.* A1 with c_n=1: C(t)=⌊t⌋=t−{t}. Then Σ=⌊b⌋f(b)−⌊a⌋f(a)−∫(t−{t})f'; integrate
∫tf'=[tf]−∫f. Collect: (A2.1). Replace {t}=B1+½: ∫½f'=½(f(b)−f(a)) gives the B1 form.
P2 is continuous, periodic, P2'=B1 off Z, so ∫B1f'=[P2f']−∫P2f''. ∎

## Theorem A3 (continuation to σ>0)
For σ>1: ζ(s)=s/(s−1)−s∫_1^∞{t}t^{-s−1}dt. The right side is holomorphic on σ>0 except a
simple pole at s=1 (residue 1); hence ζ continues to σ>0 with that formula.
*Proof.* (A2.1), a=1, b=N, f=t^{-s}: Σ_{1<n≤N}n^{-s}=(1−N^{1−s})/(s−1)−s∫_1^N{t}t^{-s−1}dt
({N}={1}=0). Add n=1 term, let N→∞ (σ>1). The integral converges absolutely and locally
uniformly for σ>0 (|{t}t^{-s−1}|≤t^{-σ−1}); Weierstrass ⇒ holomorphic. Identity theorem. ∎

## Theorem A4 (Euler's constant)
H_N−log N→γ_E=1−∫_1^∞{t}t^{-2}dt, and ζ(s)=1/(s−1)+γ_E+O(|s−1|) near s=1.
*Proof.* (A2.1) with f=1/t, a=1,b=N: H_N−1=log N−∫_1^N{t}t^{-2}dt (as {N}={1}=0).
So H_N−log N=1−∫_1^N{t}t^{-2}dt, convergent as N→∞: this *defines* γ_E. In A3, s/(s−1)=
1/(s−1)+1 and −s∫{t}t^{-s−1} is holomorphic with value −∫{t}t^{-2}=γ_E−1 at s=1. ∎
(This supplies the fact (s−1)ζ(s)=1+γ_E(s−1)+… used in file 02, Prop. 5.)

## Theorem A5 (harmonic-type estimates)
Σ_{n≤x}1/n=log x+γ_E+O(1/x);  Σ_{n≤x}n^{-s}=x^{1−s}/(1−s)+ζ(s)+O(x^{-σ}) (σ>0, s≠1, |s| fixed).
*Proof.* A2.1 on [x,∞) tails: tail of ∫{t}t^{-s-1} is O(x^{-σ}/σ); boundary term {x}x^{-s}=O(x^{-σ}). ∎
