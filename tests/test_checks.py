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
