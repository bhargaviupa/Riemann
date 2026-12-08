"""Random-matrix statistics of the computed zeta zeros vs GUE (Wigner surmise / sine kernel) and Poisson."""
import math, sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import zeros_data

def smooth_N(t):  # Riemann-von Mangoldt smooth part (mean density log(t/2pi)/2pi)
    x = t / (2 * math.pi)
    return x * math.log(x) - x + 7 / 8

def unfold(g): return [smooth_N(t) for t in g]

def gue_cdf(s, steps=2000):   # Wigner surmise p(s)=(32/pi^2) s^2 exp(-4 s^2/pi)
    if s <= 0: return 0.0
    h = s / steps
    return sum((32 / math.pi ** 2) * ((i + .5) * h) ** 2 * math.exp(-4 * ((i + .5) * h) ** 2 / math.pi) for i in range(steps)) * h

def ks(sample, cdf):
    xs = sorted(sample); n = len(xs)
    return max(max(abs((i + 1) / n - cdf(x)), abs(i / n - cdf(x))) for i, x in enumerate(xs))

def pair_correlation(x, umax=3.0, nb=30):
    n = len(x); h = umax / nb; cnt = [0] * nb
    j0 = 0
    for i in range(n):
        j = i + 1
        while j < n and x[j] - x[i] < umax:
            cnt[int((x[j] - x[i]) / h)] += 1; j += 1
    # density per unit length: pairs counted once => R2(u) = 2*count/(n*h) for symmetric ±u collapse to u>0 once => count/(n*h)
    return [(h * (k + .5), cnt[k] / (n * h)) for k in range(nb)]

def sine_kernel_R2(u): return 1 - (math.sin(math.pi * u) / (math.pi * u)) ** 2

def number_variance(x, L, samples=3000):
    lo, hi = x[0] + 1, x[-1] - L - 1
    counts = []
    import bisect
    for k in range(samples):
        a = lo + (hi - lo) * k / (samples - 1)
        counts.append(bisect.bisect_right(x, a + L) - bisect.bisect_right(x, a))
    m = sum(counts) / len(counts)
    return sum((c - m) ** 2 for c in counts) / len(counts)

def gue_number_variance(L): return (math.log(2 * math.pi * L) + 0.5772156649 + 1 - math.pi ** 2 / 8) / math.pi ** 2

if __name__ == "__main__":
    g = zeros_data.load(1000); x = unfold(g)
    s = [x[i + 1] - x[i] for i in range(len(x) - 1)]
    n = len(s); mean = sum(s) / n; var = sum((v - mean) ** 2 for v in s) / n
    print(f"zeros: {len(g)} up to height {g[-1]:.2f};  mean unfolded spacing {mean:.4f} (should be ~1)")
    print(f"spacing variance {var:.4f}   GUE surmise 0.178 (exact GUE 0.180)   Poisson 1.000")
    frac = sum(v < 0.5 for v in s) / n
    print(f"P(s<0.5) = {frac:.4f}   GUE surmise {gue_cdf(0.5):.4f}   Poisson {1 - math.exp(-0.5):.4f}")
    print(f"min spacing {min(s):.3f}  (Poisson would give ~{-math.log(1 - 1 / n):.4f} typical min)")
    print(f"KS distance to GUE surmise {ks(s, gue_cdf):.4f};  to Poisson {ks(s, lambda v: 1 - math.exp(-v)):.4f}")
    print("pair correlation R2(u): u, empirical, 1-sinc^2")
    for u, r in pair_correlation(x)[::3]: print(f"   {u:.2f}  {r:.3f}  {sine_kernel_R2(u):.3f}")
    print("number variance L, empirical, GUE asymptotic, Poisson")
    for L in (1, 2, 3, 5, 8): print(f"   {L}  {number_variance(x, L):.3f}  {gue_number_variance(L):.3f}  {L}")
