import sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).parent.parent / "src"))
import series_euler as se
from mpmath import mpf, mpc, zeta, fabs


def test_user_example_steps():
    s = se.partial_sums([mpf(1) / 3 ** k for k in range(1, 4)])      # 1/3, 4/9, 13/27
    vals = [r["P"] for r in se.run_sequence(s)]
    for v, ref in zip(vals, (4.84732210186307, 9.76328574897619, 15.9090011311097)):
        assert abs(v - ref) < 1e-12


def test_euler_product_tends_to_zeta_above_one():
    assert abs(se.partial_product(mpf(2), 1000) - zeta(2)) < 1e-4


def test_lower_bound_on_vertical_lines():
    ps = se.first_primes(12)
    for sig in (mpf("0.1"), mpf(1) / 3, mpf("0.5"), mpf("0.9")):
        lb = se.lower_bound(sig, 12, ps)
        assert lb > 0
        for k in range(1, 400):
            assert fabs(se.partial_product(mpc(sig, k * mpf("0.137")), 12, primes=ps)) >= lb


def test_truncated_factor_zero_on_imaginary_axis():
    from mpmath import pi, log
    s = mpc(0, 2 * pi / (2 * log(3)))                                 # 3^-s = -1, K = 1
    assert fabs(se.factor(3, s, K=1)) < 1e-25


def test_scan_series_respects_floor():
    s = se.partial_sums([mpf(1) / 3 ** k for k in range(1, 7)])
    for N, p, sN, t0, v, lb in se.scan_series(s, T=30, step=0.01):
        assert v >= lb > 0
