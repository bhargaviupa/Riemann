# Dependency graph (generated)

```mermaid
graph TD
  L0_base["L0.base<br/>Baseline: assumed undergraduate analysis + notat"]:::done
  L0_abel["L0.abel<br/>Abel summation, Euler-Maclaurin"]:::done
  L0_gamma["L0.gamma<br/>Gamma function: continuation, reflection, Stirli"]:::done
  L0_poisson["L0.poisson<br/>Poisson summation and Gaussian self-duality"]:::done
  L0_mellin["L0.mellin<br/>Mellin transform and inversion; Perron formula"]:::done
  L0_jensen["L0.jensen<br/>Jensen formula, Borel-Caratheodory, zero countin"]:::done
  L0_hadamard["L0.hadamard<br/>Hadamard factorization theorem"]:::done
  L0_phragmen["L0.phragmen<br/>Phragmen-Lindelof strip theorem and three lines "]:::done
  L0_euler["L0.euler<br/>Euler product and unique factorisation"]:::done
  R_01["R.01<br/>Continuation, functional equation, xi entire (R1"]:::done
  R_02["R.02<br/>xi of order 1; Hadamard product; sum Re(1/rho) ("]:::done
  R_03["R.03<br/>No zeros on Re s=1; Mertens 3-4-1 inequality (R4"]:::todo
  R_04["R.04<br/>Riemann-von Mangoldt N(T) formula (R6)"]:::todo
  R_05["R.05<br/>Explicit formula for psi(x), J(x), pi(x) (R7,R8,"]:::todo
  R_06["R.06<br/>Prime number theorem (R9)"]:::todo
  R_07["R.07<br/>Riemann-Siegel formula (R12)"]:::todo
  H_zfree["H.zfree<br/>Zero-free regions (de la Vallee Poussin; Vinogra"]:::todo
  H_Z["H.Z<br/>Hardy Z-function: real on the line, |Z|=|zeta|"]:::todo
  H_hardy["H.hardy<br/>Hardy 1914: infinitely many zeros on Re s=1/2"]:::todo
  H_afe["H.afe<br/>Approximate functional equation; mean value of |"]:::todo
  H_hl["H.hl<br/>Hardy-Littlewood 1921: N0(T) >> T (positive-dens"]:::todo
  H_sel["H.sel<br/>Selberg 1942: N0(T) >> T log T (positive proport"]:::todo
  H_lev["H.lev<br/>Levinson 1974: at least 1/3 of zeros on the line"]:::todo
  H_con["H.con<br/>Conrey 1989: at least 2/5 of zeros on the line"]:::todo
  H_lind["H.lind<br/>Convexity bound and Lindelof hypothesis equivale"]:::todo
  H_lit["H.lit<br/>Littlewood: pi(x)-Li(x) changes sign infinitely "]:::todo
  E_rh["E.rh<br/>Riemann Hypothesis: all nontrivial zeros on Re s"]:::open
  E_mert["E.mert<br/>RH <=> M(x)=O(x^{1/2+eps})"]:::todo
  E_psi["E.psi<br/>RH <=> psi(x)-x=O(x^{1/2} log^2 x)"]:::todo
  E_robin["E.robin<br/>Robin: RH <=> sigma(n)<e^gamma n loglog n (n>504"]:::todo
  E_li["E.li<br/>Li criterion: RH <=> lambda_n>=0 for all n"]:::todo
  E_dbn["E.dbn<br/>de Bruijn-Newman constant Lambda>=0 (Rodgers-Tao"]:::todo
  L0_base --> L0_abel
  L0_abel --> L0_gamma
  L0_base --> L0_gamma
  L0_base --> L0_poisson
  L0_abel --> L0_mellin
  L0_gamma --> L0_mellin
  L0_base --> L0_jensen
  L0_jensen --> L0_hadamard
  L0_base --> L0_phragmen
  L0_base --> L0_euler
  L0_abel --> L0_euler
  L0_poisson --> R_01
  L0_gamma --> R_01
  L0_euler --> R_01
  R_01 --> R_02
  L0_hadamard --> R_02
  L0_gamma --> R_02
  L0_abel --> R_02
  R_01 --> R_03
  L0_euler --> R_03
  R_02 --> R_04
  L0_gamma --> R_04
  L0_jensen --> R_04
  R_02 --> R_05
  R_04 --> R_05
  L0_mellin --> R_05
  R_03 --> R_06
  R_05 --> R_06
  R_01 --> R_07
  L0_abel --> R_07
  R_03 --> H_zfree
  R_04 --> H_zfree
  R_01 --> H_Z
  L0_gamma --> H_Z
  H_Z --> H_hardy
  R_02 --> H_hardy
  L0_poisson --> H_hardy
  H_Z --> H_afe
  R_07 --> H_afe
  L0_mellin --> H_afe
  H_hardy --> H_hl
  H_afe --> H_hl
  H_hl --> H_sel
  R_04 --> H_sel
  H_sel --> H_lev
  L0_phragmen --> H_lev
  H_lev --> H_con
  L0_phragmen --> H_lind
  H_afe --> H_lind
  R_05 --> H_lit
  R_06 --> H_lit
  R_02 --> E_rh
  R_04 --> E_rh
  R_05 --> E_mert
  L0_mellin --> E_mert
  R_05 --> E_psi
  E_rh --> E_psi
  E_psi --> E_robin
  R_02 --> E_li
  R_02 --> E_dbn
  L0_poisson --> E_dbn
  classDef done fill:#cfe8cf;
  classDef cited fill:#fff2b3;
  classDef todo fill:#eee;
  classDef open fill:#f6c6c6;
```
