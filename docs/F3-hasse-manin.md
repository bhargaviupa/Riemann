# F3. Hasse's theorem for every elliptic curve, by Manin's elementary method

Status. **Full elementary proof below** (not independently reviewed) of Hasse's bound (1933) for all
elliptic curves y²=x³+ax+b over all finite fields of characteristic ≥5, following Manin (1956). It uses
only polynomial arithmetic over F_q (unique factorisation in F_q[t], Gauss's lemma) and the chord
construction on a cubic. **Cited, not proved**: characteristics 2 and 3; the rationality of the zeta
function of the curve (needed to turn the bound into "all zeros on Re s=½"); Weil's theorem for
curves of higher genus and Deligne's theorem. Numerics: `python3 src/manin_hasse.py`.

## Theorem F3 (Hasse)
Let q be a power of a prime p≥5, a,b∈F_q with 4a³+27b²≠0, and
 N=1+#{(x,y)∈F_q²: y²=x³+ax+b}.
Then **|N−(q+1)|≤2√q**.

Since the statement holds for every finite field, it also gives |N_k−(q^k+1)|≤2q^{k/2} for the number
N_k of points over F_{q^k}. Together with the (cited) rationality
Z(T)=exp(ΣN_kT^k/k)=(1−αT+qT²)/((1−T)(1−qT)), α=q+1−N, the bound α²≤4q says exactly that the two zeros
of Z have |T|=q^{-½}: the Riemann hypothesis for the curve.

## Setting
K=F_q(t), λ=t³+at+b∈F_q[t] (squarefree, since 4a³+27b²≠0 and p≠2,3). Consider the cubic over K
 C: λy²=x³+ax+b,
its points (X,Y)∈K² together with one point O at infinity. C is nonsingular. For P=(X,Y) put P̄=(X,−Y),
Ō=O. Two points are known:
 Q=(t,1), P₀=(t^q, λ^{(q−1)/2}) (since λ·λ^{q−1}=λ^q=t^{3q}+at^q+b, as a,b∈F_q).

**Lemma 1 (chords; no associativity needed).** A line through two points of C (a tangent, if the two
points coincide; a vertical line, if one of them is O) meets C in a third point, again with
coordinates in K (or O). Write P∗P′ for it and P+P′:=(P∗P′)‾. Then P+O=P, P+P̄=O, and
 (P+Q)+Q̄=P and (P+Q̄)+Q=P for all P.
*Proof.* A cubic equation over K with two roots in K has its third root in K. The line through
(P+Q)=(P∗Q)‾ and Q̄ is the mirror image of the line through P∗Q and Q, which is the line PQ; its third
point is therefore P̄, and (P+Q)+Q̄=P; exchange Q and Q̄ for the second identity. (Two points of a nonsingular cubic, counted with multiplicity,
determine the line.) ∎

Define P_n for n∈ℤ by P_{n+1}=P_n+Q, P_{n−1}=P_n+Q̄; by Lemma 1 this is consistent. For P=(X,Y)≠O write
X=f/g in lowest terms and
 d(P)=deg f, δ(P)=deg f−deg g, d(O)=0, d_n=d(P_n).

**Formulas.** If P=(X,Y)∉{O,Q,Q̄} then X≠t (X=t forces Y=±1), and the line y=1+m(x−t), m=(Y−1)/(X−t),
gives λm² as the sum of the three x-coordinates:
 x(P+Q)=λ((Y−1)/(X−t))²−X−t, x(P+Q̄)=λ((Y+1)/(X−t))²−X−t.
The tangent at Q has slope (3t²+a)/(2λ), so
 x(Q+Q)=x(Q̄+Q̄)=((3t²+a)²−8tλ)/(4λ)=(t⁴−2at²−8bt+a²)/(4λ),
in lowest terms (a common factor would divide λ and λ′=3t²+a); so d(2Q)=4, δ(2Q)=1.

## Lemma 2 (sum and product)
For P=(X,Y)∉{O,Q,Q̄}, X=f/g, put x_±=x(P+Q), x(P+Q̄). Then x₊+x₋=2U/S and x₊x₋=R/S with
 S=(f−tg)², U=(ft+ag)(f+tg)+2bg², R=(ft−ag)²−4bg(f+tg).
*Proof.* Use λY²=A:=X³+aX+b. Sum: x₊+x₋=[2A+2λ−2(X+t)(X−t)²]/(X−t)²=2V/(X−t)² with
V=tX²+t²X+aX+at+2b=(Xt+a)(X+t)+2b. Product: with W=(X+t)(X−t)², x_±=(A+λ−W∓2λY)/(X−t)² and A+λ−W=V, so
x₊x₋=(V²−4λA)/(X−t)⁴, and the polynomial identity
 V²−4λA=(X−t)²·[(Xt−a)²−4b(X+t)]
(expand; checked by machine in `product_identity_check`) gives the claim. ∎

## Lemma 3 (no common factor)
If gcd(f,g)=1 then R, S, U have no common irreducible factor in F_q[t].
*Proof.* Let π|S, so f≡tg (mod π); then π∤g. Modulo π: U≡2g²(t³+at+b)=2g²λ and R≡g²[(t²−a)²−8bt].
If π divides both, then π|λ and π|(t²−a)²−8bt=(3t²+a)²−8tλ, so π|λ′: λ would have a repeated factor. ∎

**Corollary.** Let x_±=f_±/g_± in lowest terms. Then f₊f₋=c·R and g₊g₋=c·S with c∈F_q^×.
*Proof.* SZ²−2UZ+R=S(Z−x₊)(Z−x₋) is primitive in F_q[t][Z] by Lemma 3; (g₊Z−f₊)(g₋Z−f₋) is primitive
by Gauss's lemma. They are proportional over K, hence over F_q^×. ∎

## Lemma 4 (pole at infinity)
If P∉{O,Q,Q̄} and δ(P)≥1, then δ(P+Q)≥1 and δ(P+Q̄)≥1. Consequently **δ(P_n)≥1 for every n with P_n≠O**.
*Proof.* Write δ(·) also for the degree (numerator minus denominator) of a rational function, δ=δ(X).
By Lemma 2, x₊x₋=[(Xt−a)²−4b(X+t)]/(X−t)², x₊+x₋=2[(Xt+a)(X+t)+2b]/(X−t)².
If δ(X−t)≥1 (always when δ≥2, and when δ=1 unless X has leading term t): δ(x₊x₋)=2δ+2−2δ(X−t)=2 and
δ(x₊+x₋)≤1. If one of δ(x_±) were ≤0 the other would be ≥2 and the sum would have degree ≥2. So both
are ≥1 (in fact both equal 1).
If X=t+(lower) and e=δ(X−t)≤0: δ(x₊x₋)=4−2e=:D≥4 and δ(x₊+x₋)=3−2e=D−1. If δ(x₊)=δ(x₋) both equal D/2≥2.
Otherwise the larger equals D−1 and the smaller equals 1. In all cases both are ≥1.
Induction: δ(P₀)=q; if P_n=O then P_{n±1}=Q, Q̄ with δ=1; if P_n=Q then P_{n+1}=2Q with δ=1 and P_{n−1}=O;
likewise for Q̄. ∎

## Lemma 5 (the recurrence)
d_{n−1}+d_{n+1}=2d_n+2 for all n∈ℤ.
*Proof.* If P_n∉{O,Q,Q̄}: by Lemma 4, deg f>deg g for x(P_n)=f/g, so R=(ft−ag)²−4bg(f+tg) has degree
exactly 2d_n+2 (leading term f²t²), and by the Corollary d_{n−1}+d_{n+1}=deg R. If P_n=O: 1+1=0+2.
If P_n=Q or Q̄: 0+4=2·1+2. ∎

## Lemma 6 (the first two values)
d₀=q and d₁=2q+2−N.
*Proof.* P₀≠Q,Q̄, and
 x(P₁)=λ(λ^{(q−1)/2}−1)²/(t^q−t)²−(t^q+t).
Expanding, the numerator over the denominator (t^q−t)² is
t^{2q+1}+t^{q+2}+at^q+at+2b−2λ^{(q+1)/2}, monic of degree 2q+1 (3(q+1)/2<2q+1). So d₁=2q+1−κ, where κ is the
degree cancelled, and since t^q+t is a polynomial, κ=Σ_{c∈F_q}min(2, ord_{t=c}[λ(λ^{(q−1)/2}−1)²])
((t^q−t)²=Π_c(t−c)²). For c∈F_q:
* λ(c)=0: λ has a simple zero and λ^{(q−1)/2}−1 takes the value −1: order 1.
* λ(c) a nonzero square: λ(c)^{(q−1)/2}=1, order ≥2: cancels 2.
* λ(c) a non-square: λ(c)^{(q−1)/2}=−1, order 0.
These are exactly the numbers of y∈F_q with y²=c³+ac+b, so κ=N−1. ∎

## Proof of Theorem F3
By Lemmas 5 and 6, **d_n=n²+(q+1−N)n+q** for all n∈ℤ. By definition d_n≥0, and d_n=0 only if P_n=O
(Lemma 4: d(P)>deg g≥0 otherwise). P_n=O for at most one n: if P_n=P_m=O with n<m, then by Lemma 1 the
sequence (P_k) has period m−n, so (d_k) is bounded, contradicting d_k→∞.
Let α=q+1−N and D=α²−4q, and suppose D>0. If D is a perfect square, the roots (−α±√D)/2 of
n²+αn+q are two distinct integers (D≡α mod 2): two zeros of d_n. If not, D≥2, the roots are at
distance √D>1, and an integer lies strictly between them, where d_n<0. Both are impossible. Hence
α²≤4q. ∎

## Remarks
* What makes this work is that the degree of the x-coordinate is a quadratic form on the group
 generated by P₀ and Q (it is the degree of the endomorphism Frobenius+n), and a non-negative
 quadratic form has non-positive discriminant. This is the same positivity mechanism as in Weil's
 proof for general curves (file F1), in its smallest instance. No analogue is known for ζ.
* Only (P+Q)+Q̄=P was needed from the group law, so the proof avoids associativity.
* The case y²=x³+1 was already covered by Jacobi sums in F2; here nothing about the curve is assumed.

## Checks (`python3 src/manin_hasse.py`)
For seven curves over F_p, p∈{5,7,11,13,17,19} (traces from −5 to +7), with exact arithmetic in F_p(t):
all P_n, |n|≤4, lie on C; the sum and product formulas of Lemma 2 and gcd(R,S,U)=1 hold for every
|n|≤3; and d_n=n²+(p+1−N)n+p for |n|≤3 with N counted by brute force. Example p=19, y²=x³+2:
N=13, d_{−3..3}=7, 9, 13, 19, 27, 37, 49.
