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
  L0_phragmen["L0.phragmen<br/>Phragmen-Lindelof (strip, half-strip with polyno"]:::done
  L0_euler["L0.euler<br/>Euler product and unique factorisation"]:::done
  R_01["R.01<br/>Continuation, functional equation, xi entire (R1"]:::done
  R_02["R.02<br/>xi of order 1; Hadamard product; sum Re(1/rho) ("]:::done
  R_03["R.03<br/>No zeros on Re s=1; Mertens 3-4-1 inequality (R4"]:::done
  R_04["R.04<br/>Riemann-von Mangoldt N(T) formula (R6)"]:::done
  R_05["R.05<br/>Explicit formula for Psi(x) (von Mangoldt); symm"]:::done
  R_06["R.06<br/>Prime number theorem (Newman route, from zeta(1+"]:::done
  R_07["R.07<br/>Riemann-Siegel formula with the first correction"]:::done
  H_zfree["H.zfree<br/>de la Vallee Poussin zero-free region (Vinogrado"]:::done
  H_Z["H.Z<br/>Hardy Z-function: real on the line, |Z|=|zeta|"]:::done
  H_hardy["H.hardy<br/>Hardy 1914: infinitely many zeros on Re s=1/2"]:::done
  H_afe["H.afe<br/>Mean square of zeta on the line with shifts and "]:::done
  H_hl["H.hl<br/>Hardy-Littlewood 1921: N0(T) >= cT (full proof)"]:::done
  H_sel["H.sel<br/>Selberg 1942: N0(T) >> T log T. The statement fo"]:::done
  H_lev["H.lev<br/>Levinson 1974 (in M. Young's form, P=x, Q=1-x): "]:::done
  H_con["H.con<br/>Conrey 1989: more than 2/5 of zeros on the line "]:::cited
  H_lind["H.lind<br/>Convexity bound zeta(1/2+it) << t^{1/4+eps}; Lin"]:::done
  H_lit["H.lit<br/>Schmidt 1903 and Littlewood 1914: Psi(x)-x = Ome"]:::done
  E_rh["E.rh<br/>Riemann Hypothesis: all nontrivial zeros on Re s"]:::cited
  E_mert["E.mert<br/>RH <=> M(x)=O(x^{1/2+eps}) (both directions prov"]:::done
  E_psi["E.psi<br/>von Koch: RH <=> Psi(x)-x=O(x^{1/2} log^2 x) <=>"]:::done
  E_robin["E.robin<br/>Robin's criterion, eventual form: RH <=> sigma(n"]:::done
  E_robin5040["E.robin5040<br/>Robin 1984, explicit threshold: under RH the ine"]:::cited
  E_li["E.li<br/>Li criterion: RH <=> lambda_n>=0 (both direction"]:::done
  E_weilpos["E.weilpos<br/>Weil explicit formula for band-limited test func"]:::done
  E_dbn["E.dbn<br/>de Bruijn's theorem (zero strip shrinks under th"]:::done
  S_sel["S.sel<br/>Selberg trace formula (1956) for compact hyperbo"]:::done
  S_gutz["S.gutz<br/>Gutzwiller trace formula: exact cases proved (ci"]:::done
  F_weil["F.weil<br/>Function-field RH in general (Weil 1948 for all "]:::cited
  Q_hp["Q.hp<br/>Hilbert-Polya program: find self-adjoint H with "]:::open
  Q_pair["Q.pair<br/>Montgomery 1973 (under RH): F(alpha)=alpha+T^(-2"]:::done
  Q_bk["Q.bk<br/>Berry-Keating (1999), H=xp: phase-space count re"]:::done
  Q_moments["Q.moments<br/>Keating-Snaith conjecture for the moments of zet"]:::open
  Q_momlow["Q.momlow<br/>Lower bound for moments: int_T^2T |zeta(1/2+it)|"]:::done
  Q_bbm["Q.bbm<br/>Bender-Brody-Muller (2017) operator: open. No in"]:::open
  Q_bbm_formal["Q.bbm_formal<br/>BBM operator: formal eigenfunctions -zeta(z,x+1)"]:::done
  R_05b["R.05b<br/>Riemann's J(x), pi(x) formulas including the con"]:::done
  R_06b["R.06b<br/>PNT with error term x*exp(-c sqrt(log x)) from z"]:::done
  E_psi_conv["E.psi_conv<br/>Psi(x)-x=O(x^theta) => no zeros with Re>theta (s"]:::done
  E_mert_conv["E.mert_conv<br/>M(x)=O(x^theta) => no zeros with Re>theta (Merte"]:::done
  Q_num_gue["Q.num_gue<br/>Experiment: spacing/pair-correlation/number-vari"]:::done
  Q_orbit["Q.orbit<br/>Experiment: S(T) and the zeros themselves reprod"]:::done
  R_05t["R.05t<br/>Truncated explicit formula with explicit remaind"]:::done
  E_lh["E.lh<br/>RH => log zeta = o(log t) right of the line => L"]:::done
  R_07a["R.07a<br/>Exact smoothed approximate functional equation ("]:::done
  H_num_line["H.num_line<br/>Numerical: first 1000 zeros on the line and simp"]:::done
  H_tw["H.tw<br/>Twisted second moment of zeta; mean square of ze"]:::done
  H_moll["H.moll<br/>Mollified mean square tends to 1+1/theta for mol"]:::done
  H_mob["H.mob<br/>Moebius sums from the PNT with error: M(x) << x/"]:::done
  H_levineq["H.levineq<br/>Levinson's inequality, direct form: simple zeros"]:::done
  E_mertens3["E.mertens3<br/>Mertens' theorems with the constant e^gamma; Gro"]:::done
  E_nicolas["E.nicolas<br/>Nicolas' criterion, eventual form: RH => N_k/phi"]:::done
  H_lev2["H.lev2<br/>Levinson method with general weights P, Q (theta"]:::done
  E_rt["E.rt<br/>Newman: Lambda > -infinity; Rodgers-Tao 2018: La"]:::cited
  F_diag["F.diag<br/>RH for the curves x^a+y^b=1 over finite fields ("]:::done
  F_hasse["F.hasse<br/>Hasse's theorem |N-q-1| <= 2 sqrt q for every el"]:::done
  Q_cue["Q.cue<br/>CUE moments: E|det(1-U)|^{2k} = prod Gamma(j)Gam"]:::done
  R_k_null["R.k_null<br/>Riemann's 1859 kernel k (Xi = 4 * Fourier transf"]:::done
  Q_spacetime["Q.spacetime<br/>Models tying the zeros to a spacetime (Sierra et"]:::done
  P_criterion["P.criterion<br/>One-sided fourth-power criterion (Holtz, arXiv:2"]:::cited
  P_lemniscate["P.lemniscate<br/>Lemniscate shadow of the announced proof (after "]:::done
  P_outline["P.outline<br/>Reading report on Rubinstein's outline of the sh"]:::done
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
  L0_abel --> R_03
  R_02 --> R_04
  R_03 --> R_04
  L0_gamma --> R_04
  L0_jensen --> R_04
  L0_abel --> R_04
  R_02 --> R_05
  R_04 --> R_05
  L0_mellin --> R_05
  L0_gamma --> R_05
  R_03 --> R_05
  R_03 --> R_06
  L0_euler --> R_06
  L0_abel --> R_06
  R_01 --> R_07
  L0_gamma --> R_07
  H_Z --> R_07
  R_03 --> H_zfree
  R_04 --> H_zfree
  R_02 --> H_zfree
  L0_gamma --> H_zfree
  R_01 --> H_Z
  L0_gamma --> H_Z
  H_Z --> H_hardy
  R_01 --> H_hardy
  L0_poisson --> H_hardy
  L0_gamma --> H_afe
  R_01 --> H_afe
  H_lind --> H_afe
  H_Z --> H_afe
  H_afe --> H_hl
  H_Z --> H_hl
  H_lev --> H_sel
  H_levineq --> H_lev
  H_moll --> H_lev
  H_tw --> H_lev
  H_afe --> H_lev
  H_mob --> H_lev
  H_lev2 --> H_con
  L0_phragmen --> H_lind
  L0_gamma --> H_lind
  R_01 --> H_lind
  L0_abel --> H_lind
  R_04 --> H_lit
  R_05 --> H_lit
  R_05t --> H_lit
  R_05b --> H_lit
  R_06 --> H_lit
  L0_abel --> H_lit
  R_02 --> E_rh
  R_04 --> E_rh
  L0_jensen --> E_mert
  L0_phragmen --> E_mert
  L0_mellin --> E_mert
  E_mert_conv --> E_mert
  H_lind --> E_mert
  R_05t --> E_psi
  R_04 --> E_psi
  E_psi_conv --> E_psi
  E_nicolas --> E_robin
  E_mertens3 --> E_robin
  H_lit --> E_robin
  R_05t --> E_robin
  E_robin --> E_robin5040
  R_02 --> E_li
  R_04 --> E_li
  R_02 --> E_weilpos
  R_05 --> E_weilpos
  L0_gamma --> E_weilpos
  R_02 --> E_dbn
  L0_poisson --> E_dbn
  L0_hadamard --> E_dbn
  H_hardy --> E_dbn
  R_05 --> S_sel
  S_sel --> S_gutz
  L0_poisson --> S_gutz
  F_diag --> F_weil
  F_hasse --> F_weil
  R_04 --> Q_hp
  F_weil --> Q_hp
  S_gutz --> Q_hp
  R_04 --> Q_pair
  R_05 --> Q_pair
  R_06b --> Q_pair
  L0_gamma --> Q_pair
  R_04 --> Q_bk
  L0_poisson --> Q_bk
  R_01 --> Q_bk
  Q_cue --> Q_moments
  H_afe --> Q_moments
  H_lind --> Q_momlow
  L0_base --> Q_momlow
  Q_hp --> Q_bbm
  R_01 --> Q_bbm_formal
  L0_abel --> Q_bbm_formal
  R_05 --> R_05b
  R_05t --> R_05b
  R_02 --> R_05b
  R_05t --> R_06b
  H_zfree --> R_06b
  R_06 --> R_06b
  L0_euler --> E_psi_conv
  L0_abel --> E_psi_conv
  L0_euler --> E_mert_conv
  L0_abel --> E_mert_conv
  R_04 --> Q_num_gue
  R_05 --> Q_orbit
  R_04 --> Q_orbit
  R_05 --> R_05t
  R_04 --> R_05t
  L0_mellin --> R_05t
  L0_jensen --> E_lh
  L0_phragmen --> E_lh
  H_lind --> E_lh
  R_01 --> R_07a
  L0_gamma --> R_07a
  H_Z --> H_num_line
  R_04 --> H_num_line
  H_afe --> H_tw
  H_tw --> H_moll
  H_mob --> H_moll
  R_06b --> H_mob
  R_06 --> H_mob
  L0_euler --> H_mob
  L0_abel --> H_mob
  H_Z --> H_levineq
  R_04 --> H_levineq
  L0_jensen --> H_levineq
  L0_gamma --> H_levineq
  H_lind --> H_levineq
  R_01 --> H_levineq
  R_06b --> E_mertens3
  L0_gamma --> E_mertens3
  L0_euler --> E_mertens3
  L0_abel --> E_mertens3
  E_mertens3 --> E_nicolas
  E_psi --> E_nicolas
  H_lit --> E_nicolas
  R_05t --> E_nicolas
  R_02 --> E_nicolas
  H_lev --> H_lev2
  H_levineq --> H_lev2
  H_moll --> H_lev2
  H_mob --> H_lev2
  E_dbn --> E_rt
  L0_base --> F_diag
  L0_base --> F_hasse
  L0_base --> Q_cue
  R_01 --> R_k_null
  E_weilpos --> R_k_null
  Q_bk --> Q_spacetime
  R_07 --> Q_spacetime
  H_lit --> P_criterion
  R_03 --> P_criterion
  L0_base --> P_lemniscate
  L0_base --> P_outline
  classDef done fill:#cfe8cf;
  classDef cited fill:#fff2b3;
  classDef todo fill:#eee;
  classDef open fill:#f6c6c6;
```
