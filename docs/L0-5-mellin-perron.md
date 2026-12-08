# L0.5 Mellin transform and Perron's formula

## M1 Mellin transform and inversion
For f measurable on (0,∞), F(s)=∫_0^∞f(x)x^{s-1}dx (where absolutely convergent).
Example: f=e^{-x} gives F=Γ. 
*Inversion.* Suppose c is such that x^{c-1}f(x)∈L¹(dx), f continuous, and F(c+i·)∈L¹(R).
With x=e^u, g(u)=f(e^u)e^{cu}: F(c+it)=∫g(u)e^{itu}du=ĝ(−t/2π). By Fourier inversion (F2),
g(u)=(1/2π)∫F(c+it)e^{-itu}dt, i.e.
 f(x)=(1/2πi)∫_{c−i∞}^{c+i∞}F(s)x^{-s}ds.
Cahen–Mellin: e^{-x}=(1/2πi)∫_{(c)}Γ(s)x^{-s}ds (c>0); hypotheses hold by G8 (exponential
decay of Γ on vertical lines).

## M2 Perron's kernel
For c>0, y>0, T>0, I(y,T)=(1/2πi)∫_{c−iT}^{c+iT}y^s ds/s, δ(y)=1 (y>1), ½ (y=1), 0 (y<1). Then
 |I(y,T)−δ(y)|≤y^c·min(1, 1/(πT|log y|)) for y≠1,  |I(1,T)−½|≤c/(πT).
*Proof.* y>1: close the contour to the left. Residue of y^s/s at 0 is 1. Horizontal pieces
(from −U to c at height ±T): |s|≥T, each ≤(1/2πT)∫_{-∞}^cy^σdσ=y^c/(2πT log y); the left
vertical piece is ≤(T/π)y^{-U}/U→0 as U→∞. So |I−1|≤y^c/(πT log y). For the bound y^c, use
instead the left half of the circle |s|=R=√(c²+T²) through c±iT (it encloses 0): there
|y^s|≤y^c, |s|=R, length ≤πR, so |I−1|≤y^c/2. y<1: close to the right (no pole); same
two bounds with y^σ decreasing, ∫_c^∞y^σdσ=y^c/|log y|. y=1: I(1,T)=(1/2π)∫_{-T}^T
c dt/(c²+t²) (odd part cancels)=½−(1/π)arctan(c/T). ∎

## M3 Truncated Perron formula
Let A(s)=Σa_nn^{-s} converge absolutely for σ=c>0. For x>0, T>0,
 Σ'_{n≤x}a_n=(1/2πi)∫_{c−iT}^{c+iT}A(s)x^s/s ds+E,
 |E|≤Σ_{n≠x}|a_n|(x/n)^cmin(1,1/(πT|log(x/n)|))+|a_x|c/(πT),
where Σ' gives weight ½ to n=x (if x is an integer).
*Proof.* Interchange the finite integral with the absolutely/uniformly convergent sum;
apply M2 with y=x/n. ∎
(Used for the explicit formula in R.05 with a_n=Λ(n).)
