# F1. Where the Riemann hypothesis is a theorem: curves over finite fields (F.weil)

Status: the general theorems are **cited**; a family of curves is proved from scratch in F2, and
Hasse's bound for every elliptic curve (characteristic ≥5) in F3.

*Historical context.* Artin (1924) defined zeta functions of curves over F_q and conjectured RH for
them; Hasse (1933) proved it for elliptic curves, Weil (1948) for all curves, Deligne (1974) for all
smooth projective varieties (Weil conjectures). This is the one setting where the "Hilbert–Pólya
operator" exists: the Frobenius endomorphism.

## Statement
For a smooth projective curve C of genus g over F_q, with N_m=#C(F_{q^m}),
 Z(C,T)=exp(Σ_{m≥1}N_mT^m/m)=P(T)/((1−T)(1−qT)), P(T)=∏_{j=1}^{2g}(1−α_jT)∈Z[T].
**RH (Weil):** |α_j|=√q for all j. Writing T=q^{-s}, all zeros of ζ_C(s)=Z(C,q^{-s}) have Re s=½.
Equivalently |N_m−(q^m+1)|≤2g·q^{m/2}.

## The mechanism for genus 1 (why positivity proves RH)
Let E be an elliptic curve over F_p, φ the Frobenius (x,y)↦(x^p,y^p). Cited facts (Silverman,
*Arithmetic of Elliptic Curves*, III.6, V.1): (a) End(E) carries deg: End(E)→Z≥0, a positive
definite quadratic form with deg(m+nφ)=m²+mn·tr(φ)+n²·p; (b) 1−φ is separable, so
#E(F_p)=deg(1−φ)=1−a_p+p with a_p=tr(φ).
**Proof of Hasse's bound from (a),(b).** The binary form m²−a_pmn+pn²=deg(m−nφ) is ≥0 for all
integers m,n, hence for all reals; so its discriminant a_p²−4p≤0. Therefore the roots α,ᾱ of
X²−a_pX+p have |α|=√p, and Z(E,T)=(1−a_pT+pT²)/((1−T)(1−pT)) has its zeros on |T|=p^{-1/2}. ∎
The whole proof is **positivity of one quadratic form** on a space where Frobenius acts. Weil's
proof for genus g is the same statement for the intersection form on C×C (Castelnuovo–Severi /
Hodge index); Deligne's uses cohomology.

## Numerical test (`python3 src/function_field.py`)
E: y²=x³+x+1, 427 primes of good reduction below 3000: max|a_p|/(2√p)=0.9917≤1; every zero of
Z(E/F_p,T) has Re s=0.5000. The normalised traces a_p/(2√p) follow the Sato–Tate semicircle
(KS distance 0.032; to the uniform law 0.082) — the analogue of the GUE statistics in Q1.

## What transfers and what does not
| function fields | number field Q |
|---|---|
| curve C, surface C×C | "Spec Z", no known "Spec Z × Spec Z" |
| Frobenius φ, α_j its eigenvalues on H¹ | no known operator; zeros γ_n play the role of log α_j |
| positivity of intersection form (Hodge index) | Weil's positivity criterion (equivalent to RH, unproved) |
| explicit formula = Lefschetz trace formula | explicit formula (file 05), proved, but no cohomology |
Li's criterion (file E1) and Weil positivity are the number-field shadows of the positive form.


**Update (F2).** For the curves x^a+y^b=1 (including y²=x³+1) the Riemann hypothesis is proved from scratch in
`F2-diagonal-curves.md`. The general theorems above remain cited.
