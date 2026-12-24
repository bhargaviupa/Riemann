import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).parent.parent / "src"))
import riemann_checks as rc

def test_theta():   assert rc.check_theta_inversion() < 1e-20
def test_thm1():    assert rc.check_theorem1() < 1e-15
def test_xi_sym():  assert rc.check_xi_symmetry() < 1e-15
def test_xi_real(): assert rc.check_xi_real_on_line() < 1e-15
def test_count():
    n, approx = rc.check_zero_counting(50)
    assert abs(n - approx) < 2
def test_line():    assert rc.check_zeros_on_line(10) < 1e-20

def test_mertens_ineq():
    assert rc.check_mertens() >= 1 and rc.check_trig_identity() < 1e-12
def test_real_neg(): assert rc.check_real_zeta_negative() < 0
def test_RvM_path():
    for T, a, b in rc.check_RvM((30.0,)): assert abs(a - b) < 5e-3

def test_asym_fe_and_logderiv0():
    assert rc.check_asym_FE() < 1e-20
    a, b = rc.check_zeta_logderiv_at_0(); assert a < 1e-15 and b < 1e-20

def test_pnt_data():
    d = rc.check_PNT(300000)
    assert abs(d["theta/x"] - 1) < 0.01 and abs(d["int (theta-x)/x^2 to N"] - d["predicted -1-gamma-E"]) < 0.02
def test_chebyshev():
    w, b = rc.check_chebyshev(50000); assert w < b
def test_341_logderiv(): assert rc.check_3_4_1_logderiv() >= 0
def test_Xi_integral():
    for t, e in rc.check_Xi_integral((0, 5)): assert e < 1e-20
def test_Z_real(): assert rc.check_Z_real() < 1e-20
def test_theta_null_at_i():
    assert rc.Phi_boundary(0.775) < 1e-6

def test_li_coefficients():
    res, T = rc.check_Li(3)
    for n, a, b in res: assert abs(a - b) < 5e-4 and b > 0

def test_spectral_stats_and_orbits():
    import math, spectral_stats as ss, orbit_sum as osum, zeros_data
    g = zeros_data.load(1000); x = ss.unfold(g)
    s = [x[i + 1] - x[i] for i in range(len(x) - 1)]
    assert abs(sum(s) / len(s) - 1) < 0.01
    assert ss.ks(s, ss.gue_cdf) < 0.08 < ss.ks(s, lambda v: 1 - math.exp(-v))
    pts = osum.S_actual(g)[::2]; act = [v for _, v in pts]
    L = osum.lambda_table(300); est = [osum.S_orbits(t, L, True) for t, _ in pts]
    assert osum.corr(act, est) > 0.99

def test_truncated_and_riemann_pi():
    for x, T, err, bound in rc.check_truncated((50.5,), (100,)): assert err < bound
    a, b = rc.C0_check(1000); assert abs(a - b) < 2e-3
    assert abs(rc.pi_riemann(1000.5, 1000) - 168) < 0.3

def test_chi_and_mertens():
    assert all(abs(v - 1) < 1e-3 for v in rc.check_chi_size())
    M, worst = rc.mertens_table(10**5); assert M == -48 and worst[0] < 1

def test_riemann_siegel_and_smooth_identity():
    for t, e0, e1, scale in rc.check_riemann_siegel((1000.3,)): assert e1 < scale and e1 < e0
    assert rc.check_exact_smooth_identity(25.0) < 1e-15

def test_function_field_hasse():
    import function_field as ff
    rows = ff.experiment(pmax=400)
    assert max(abs(r[2]) for r in rows) <= 1

def test_J_constant():
    a, lhs, rhs = rc.check_J_constant(3, 300)
    assert a < 1e-15 and abs(lhs - rhs) < 2e-3

def test_hardy_littlewood_bounds():
    import mean_square as ms
    A, B, nos = ms.hl_fast(2000, 2, step=0.05)
    assert A < 16 and B < 8.44 and nos < 0.05

def test_littlewood_window_mean():
    import littlewood as lw, zeros_data
    g = zeros_data.load(1000)
    assert abs(lw.window_mean_direct(10 ** 5, 0.05) - lw.window_mean_zeros(10 ** 5, 0.05, g)) < 0.5

def test_montgomery_explicit_formula_and_F():
    import pair_correlation as pc, zeros_data
    g = zeros_data.load(1000)
    l, r = pc.explicit_sides(7.5, 30.0, g, nmax=20000)
    assert abs(l - r) < 5e-3
    assert abs(pc.F(0.2, g) - pc.F_predicted(0.2, g[-1])) < 0.02

def test_mollified_mean_square():
    import mollifier as mo, math
    T, y = 2000, 3
    Lc = math.log(T / (2 * math.pi)) + 2 * math.log(2) - 1 + 2 * mo.EG
    assert abs(mo.mollified_direct(T, y, step=0.1) - mo.S(y, Lc)) < 0.1


def test_levinson():
    import levinson as lv
    rw, z2, iw, zp = lv.line_identity(100.3)
    assert abs(rw - z2) < 1e-9 and abs(iw - zp) < 1e-7
    assert abs(lv.c_young(1.3, 0.5) - 2.35007) < 1e-4
    assert abs(lv.c_operators(1.3, 0.5) - lv.c_young(1.3, 0.5)) < 1e-6
    assert 0.342 < lv.kappa(1.3, 0.5) < 0.343
    assert abs(lv.mollified_direct(200, 3, 1.3, step=0.1) - lv.mollified_main(200, 3, 1.3)) < 0.15
    import math
    l = math.log(1000)
    assert abs(l * lv.S_sum(1000, 0.0, 0.0) - 1) < 1 / l


def test_selberg_trace_formula():
    import selberg_trace as st, math
    lhs, h, k0 = st.transforms_check()
    assert abs(lhs.real - h) < 1e-6 and abs(k0 - 1) < 1e-6
    a, b = st.identity_integral_check()
    assert abs(a - b) < 1e-6
    ell, chord = st.geodesics_through_F(8.0)
    spec = st.length_spectrum(ell, chord)
    assert all(abs(n - round(n)) < 1e-6 for _, n in spec)
    assert abs(spec[0][0] - 2 * math.acosh(1 + math.sqrt(2))) < 1e-9 and round(spec[0][1]) == 24
    ident, geo = st.heat_trace_geometric(1.0, ell, chord)
    assert abs(ident + geo - 1 - 0.084000) < 2e-5


def test_robin_nicolas():
    import robin, math
    assert abs(robin.mertens(10 ** 5) - 1) < 1e-3
    exc, nmax, rmax = robin.robin(20000)
    assert max(exc) == 5040 and len(exc) == 26 and rmax < math.exp(robin.EG)
    pk, logf, sc = robin.nicolas(10 ** 6)
    assert (logf < 0).all() and -2.2 < sc[-1] < -1.9


def test_quantum_side_checks():
    import quantum_checks as qc
    assert abs(qc.bk_constant() + 0.125) < 0.005
    assert all(qc.toeplitz_moment(N, k) == qc.ks_formula(N, k) for N in range(1, 7) for k in range(1, 4))
    assert qc.toeplitz_moment(6, 1) == 7
    r, geo, spec = qc.bolza_smoothed_density([0.0])[0]
    assert abs(geo - spec) < 1e-3


def test_partials_built():
    import levinson as lv, debruijn_newman as dbn, fermat_curves as fc
    assert 0.3657 < lv.kappa_general("conrey_1983") < 0.3659
    assert 0.3474 < lv.kappa_general("levinson_linear") < 0.3475
    assert lv.kappa_general("simple_zeros", 0.4999) > 0.356
    rw, z, _ = lv.line_identity_general(100.3)
    assert abs(rw - z) < 1e-8
    assert dbn.strip_shrink_check(trials=50) < 1e-6
    for p, a, b in ((7, 2, 3), (13, 4, 4), (31, 5, 3)):
        assert abs(fc.count_Fp(p, a, b) - fc.predicted(p, a, b, 1)[0]) < 1e-6
        assert abs(fc.count_Fp2(p, a, b) - fc.predicted(p, a, b, 2)[0]) < 1e-6
        assert fc.predicted(p, a, b, 1)[1] < 1e-9


def test_robin_eventual_and_hasse_manin():
    import robin, manin_hasse as mh, math
    rows = robin.ca_scaled((10 ** 4, 10 ** 5))
    assert all(-1.0 < r[3] < -0.6 for r in rows)                  # scaled gap near 2 - 2 sqrt 2, negative
    assert all(0.9 < r[2] < 1.0 for r in rows)                    # y ~ sqrt(2x)
    assert all(abs(r[4] - r[5] - r[6] - r[3]) < 0.25 and r[4] - r[5] - r[6] >= r[3] for r in rows)
    assert mh.product_identity_check()
    for p, a, b in mh.CURVES:
        d, N, ident = mh.manin_degrees(p, a, b)
        assert ident and all(d[n] == n * n + (p + 1 - N) * n + p for n in d) and (p + 1 - N) ** 2 <= 4 * p


def test_open_items_exploration():
    import weil_form as wf, open_items as oi, mpmath as mp
    L = mp.log(14); n = 8
    Q = wf.weil_matrix(L, n, 40); lam, c, spec = wf.minimal_vector(Q)
    assert 0 < lam < mp.mpf(10) ** -15 and spec[-1] < 5                      # positive, tiny, from primes <= 13 only
    zs = wf.fhat_zeros(L, n, c, 20)
    assert abs(min(zs, key=lambda z: abs(z - mp.zetazero(1).imag)) - mp.zetazero(1).imag) < mp.mpf(10) ** -10
    neg, E = wf.zero_operator(L, n, c)
    d1, d2, d3, tmin = wf.ccm_selfadjoint_check(L, n, Q)
    assert d1 < mp.mpf(10) ** -25 and d3 < mp.mpf(10) ** -25 and tmin > -mp.mpf(10) ** -30   # CCM, key lemma of section 5.2
    assert all(abs(z.imag) < mp.mpf(10) ** -20 for z in E)                  # real spectrum, as the theorem requires
    P = wf.offline_perturbation(L, n, mp.zetazero(1).imag, mp.mpf("1e-4"))
    assert wf.minimal_vector(Q + P)[0] < 0                                   # an off-line first zero breaks positivity
    b = oi.bbm_checks()
    assert b["difference"] < 1e-25 and b["boundary_at_zero_of_zeta"] < 1e-25 and b["boundary_at_trivial_zero"] == 0
    assert b["growth"] < 1e-6 and b["xp_eigen"] < 1e-25
    assert oi.binomial_injection()
    I, S1, S2, m1, m2 = oi.moment_chain(200, 2, 3, step=0.1)
    assert I >= abs(S1) ** 4 / S2 ** 3 and abs(abs(S1) / m1 - 1) < 0.05 and abs(S2 / m2 - 1) < 0.05


def test_riemann_other_works_links():
    import riemann_links as rl, mpmath as mp
    mp.mp.dps = 30
    assert abs(4 * rl.k_transform(5) - rl.Xi(5)) < mp.mpf(10) ** -20           # Xi = 4 * transform of Riemann's k
    assert abs(rl.k(mp.mpf(2)) - rl.k(mp.mpf(1) / 2)) < mp.mpf(10) ** -25
    a, b = rl.nachlass_check(20)
    assert abs(a.real - b.real) < mp.mpf(10) ** -15 and abs(b.imag) > mp.mpf(10) ** -8   # Lambda = Re phi, phi not real
    assert abs(rl.riemann_zero_sum() - mp.mpf("0.0230957089")) < mp.mpf(10) ** -10      # Riemann's own figure
    r = rl.k_versus_minimal(14, 6, 40)
    assert r["overlap"] > 0.98 and r["lam_min"] < r["rayleigh"] < mp.mpf(10) ** -6


def test_sierra_mirror_model_exact_product():
    import sierra_mirrors as sm, numpy as np
    K = 20000; mu = sm.mobius(K); g1 = 14.134725141734693
    assert mu[30] == -1 and mu[12] == 0 and mu[35] == 1
    t = sm.tuned_theta(g1, 0.05, K, mu, (2000, K))
    assert abs(t[2000][0] - t[K][0]) < 0.03 and t[K][1] < 0.25 and t[K][2] > 15      # phase settles, tuned state decays
    ex = sm.amplitudes(g1, 0.05, t[K][0], K, mu, (K,)); fo = sm.first_order(g1, 0.05, t[K][0], K, mu, (K,))
    assert abs(ex[K][0] / fo[K] - 1) < 0.1                                             # first order is accurate at small eps
    u = sm.tuned_theta(17.0, 0.05, K, mu, (K,))
    assert u[K][1] > 1                                                                 # away from a zero nothing decays


def test_announced_proof_criterion_arithmetic():
    import mpmath as mp
    Q, d = 18480, 9239
    assert Q == 16 * 3 * 5 * 7 * 11 and all(d % p for p in range(2, 97))          # 9239 is prime (97^2 > 9239)
    assert all((-d) % m == 1 for m in (8, 3, 5, 7, 11))                             # primes dividing Q split in Q(sqrt(-d))
    a, s = mp.mpf(7), mp.mpc(1.7, 0.9)                                              # single prime-power term of the Mellin transform
    I = mp.quad(lambda y: (1 / a - 1 / y) * y ** (-s), [a, 100, mp.inf])
    assert abs(I - a ** (-s) / (s * (s - 1))) < mp.mpf(10) ** -10
    v, N, phi = mp.mpf("0.8"), 1, 3840                                              # sign of the residue in the Landau step
    assert -N / (phi * v ** 2 * (1 - v)) < 0


def test_lemniscate_shadow_of_announced_proof():
    import lemniscate_shadow as ls
    A = ls.lemniscate_derivatives(101)
    assert A[1] == 1 and A[5] == -12 and A[9] == 3024 and A[2] == A[3] == A[4] == 0
    s, r, g = ls.size_and_ramp(101, A)
    assert abs(s - 245.18) < 0.01 and abs(r - 333.26) < 0.01 and abs(s - r - g - 3.14) < 0.01     # Rubinstein, table in A.1
    assert all(ls.vp(A[101], p) == 101 * p // (p * p - 1) for p in (3, 7, 11, 19, 23))
    assert all(ls.vp(A[101], p) == 0 for p in (5, 13, 17, 29))
    fac, cof = ls.gram_example()
    assert cof == 1 and fac == {2: 216, 3: 109, 5: 51, 7: 31, 11: 17, 13: 14, 17: 8, 19: 7, 23: 5, 29: 2, 31: 1}


def test_rubinstein_outline_statements():
    """Displayed statements from the body of Rubinstein's outline, on small or toy data (file P3)."""
    import rubinstein_checks as rc
    assert rc.inert_prime_example() == (-1, 2641, 1)
    assert rc.partner_congruence(trials=5)
    first, ok, hits157, split = rc.lemniscate_congruences(N=270)
    assert first == [1, -12, 3024, -4390848] and ok
    assert hits157 == [101, 257] and split == []
    for d, eK, hK in ((4, 4, 1), (7, 2, 1), (23, 2, 3)):
        assert abs(rc.logderiv_L_direct(d) - rc.logderiv_L_gamma(d, eK, hK)) < 1e-20
    assert abs(rc.logderiv_L_direct(23) - float(rc.mp.euler) - 1 + 1.99934) < 1e-5
    u, v = rc.lemniscate_period_identity()
    assert abs(u - v) < 1e-20
    rem, rhs, info = rc.two_scale_identity()
    assert rem == rhs and info == (16, 4, 4, 2)
    assert rc.cancellation() <= 1e-6
    assert rc.places_count() == (True, True, 8, 6, 5040)


def test_prime_resonance_experiment():
    import prime_resonance_experiment as pr
    rec = pr.recovered_zeros(10 ** 5, count=3)
    for (sig, t), t0 in zip(rec, pr.ZEROS):
        assert abs(sig - 0.5) < 0.01 and abs(t - t0) < 0.01
    sig, t = pr.control_off_line(X=10 ** 5)
    assert abs(sig - 0.7) < 0.01 and abs(t - 27.0) < 0.02


def test_mean_square_norm():
    import prime_resonance_experiment as pr
    assert abs(pr.critical_exponent(10 ** 6) - 0.5) < 0.02
    defect, lam_min, norm2 = pr.isometry_defect(10 ** 6)
    assert defect < 0.02 and lam_min > -1e-12
    assert abs(norm2 / pr.mean_square_predicted(40) - 1) < 0.05


def test_gonek_finite_euler_products():
    import gonek_checks as gk
    d = gk.zeros_near(30, count=5)
    assert max(abs(x) for x in d) < 0.01
    for t, row in gk.chi_modulus_check():
        assert row[0] > 1 > row[2] and abs(row[1] - 1) < 1e-12


def test_gonek_operator_fejer_vs_gonek():
    import gonek_operator as go
    r = go.build(10, 100.0, 130.0, fejer=True)
    assert r["interlaced"] and r["min_deriv"] > 0 and r["min_weight"] > 0 and r["max_eig_error"] < 1e-9
    r = go.build(10, 100.0, 130.0, fejer=False)
    assert r["min_deriv"] < 0 and not r["interlaced"]
