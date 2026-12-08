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
