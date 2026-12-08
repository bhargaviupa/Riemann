import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).parent.parent / "src"))
import mpmath as mp
import level0_checks as c

def test_A3():     assert c.check_A3(mp.mpf(2)) < 1e-12 and c.check_A3(mp.mpc(1.5, 2)) < 1e-9
def test_A4():     assert c.check_A4() < 1e-9
def test_EM2():    assert c.check_EM2() < 1e-15
def test_euler():  assert c.check_euler_product(N=20000) < 1e-4 and c.check_vonMangoldt(N=20000) < 1e-7
def test_poisson():assert c.check_poisson_cauchy() < 1e-15 and c.check_gauss_ft() < 1e-15
def test_gamma():
    assert c.check_gauss_limit(n=10**4) < 1e-3
    assert c.check_digamma_half() < 1e-15 and c.check_reflection_duplication() < 1e-15
    assert c.check_stirling() <= 1
def test_perron():
    for y, err, bound in c.check_perron_kernel(): assert err <= bound
def test_jensen(): assert c.check_jensen() < 1e-9
def test_bc():
    M, b = c.check_borel_caratheodory(); assert M <= b
