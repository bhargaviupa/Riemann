"""Gutzwiller-style test: S(T) (fluctuation of the zero count) vs a sum over prime-power 'periodic orbits'.
S(T) ~ -(1/pi) sum_{n<=X} Lambda(n) sin(T log n) / (sqrt(n) log n)   (heuristic, assumes RH, sharp/smoothed cutoff)."""
import math, sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import zeros_data

def theta(t):  # Riemann-Siegel theta, asymptotic series (good for t>=14)
    return t / 2 * math.log(t / (2 * math.pi)) - t / 2 - math.pi / 8 + 1 / (48 * t) + 7 / (5760 * t ** 3)

def lambda_table(X):
    sv = [True] * (X + 1); L = [0.0] * (X + 1)
    for p in range(2, X + 1):
        if sv[p]:
            for m in range(p * p, X + 1, p): sv[m] = False
            q = p
            while q <= X: L[q] = math.log(p); q *= p
    return L

def S_actual(g):
    pts = []
    for n in range(1, len(g)):                    # between zero n and n+1 : N = n
        t = (g[n - 1] + g[n]) / 2
        pts.append((t, n - theta(t) / math.pi - 1))
    return pts

def S_orbits(t, L, smooth=True):
    X = len(L) - 1; lx = math.log(X); tot = 0.0
    for n in range(2, X + 1):
        if L[n]:
            w = (1 - math.log(n) / lx) if smooth else 1.0
            tot += w * L[n] * math.sin(t * math.log(n)) / (math.sqrt(n) * math.log(n))
    return -tot / math.pi

def corr(a, b):
    ma, mb = sum(a) / len(a), sum(b) / len(b)
    num = sum((x - ma) * (y - mb) for x, y in zip(a, b))
    return num / math.sqrt(sum((x - ma) ** 2 for x in a) * sum((y - mb) ** 2 for y in b))

if __name__ == "__main__":
    g = zeros_data.load(1000); pts = S_actual(g)[:: 2]       # every second midpoint
    act = [s for _, s in pts]
    print(f"S(T) actual at {len(pts)} midpoints: mean {sum(act)/len(act):+.3f}, std {math.sqrt(sum(a*a for a in act)/len(act)):.3f}"
          f"  (leading theory var term (1/2pi^2) loglog T = {math.log(math.log(1000)) / (2 * math.pi ** 2):.3f}; constant-order corrections are large at this height)")
    for X in (50, 300, 2000, 20000):
        L = lambda_table(X)
        for smooth in (False, True):
            est = [S_orbits(t, L, smooth) for t, _ in pts]
            print(f"  orbits up to n<={X:6d} {'smooth' if smooth else 'sharp '}: correlation with true S(T) = {corr(act, est):+.3f}")


def zeros_from_primes(X, g, smooth=True, nmax=1000):
    """Predict zero n as the root of  theta(t)/pi + 1 + S_orbits(t) = n - 1/2  near the true location; return errors in mean spacings."""
    L = lambda_table(X); errs = []
    for n in range(1, min(nmax, len(g)) + 1):
        f = lambda t: theta(t) / math.pi + 1 + S_orbits(t, L, smooth) - (n - 0.5)
        lo, hi = g[n - 1] - 1.2, g[n - 1] + 1.2
        if f(lo) * f(hi) > 0: errs.append(None); continue
        for _ in range(40):
            mid = (lo + hi) / 2
            if f(lo) * f(mid) <= 0: hi = mid
            else: lo = mid
        sp = 2 * math.pi / math.log(g[n - 1] / (2 * math.pi))
        errs.append(((lo + hi) / 2 - g[n - 1]) / sp)
    return errs

if __name__ == "__main__" and len(sys.argv) > 1 and sys.argv[1] == "zeros":
    g = zeros_data.load(1000)
    print("Predicting zeros from prime-power orbits only (error in units of the local mean spacing):")
    for X in (50, 300, 2000):
        e = zeros_from_primes(X, g, True, 300)
        ok = [v for v in e if v is not None]
        rms = math.sqrt(sum(v * v for v in ok) / len(ok))
        print(f"  n<= {X:5d}: located {len(ok)}/{len(e)} of first 300 zeros, rms error {rms:.3f} spacings, max {max(abs(v) for v in ok):.3f}")


def blind_zeros(X, tmax=400.0, step=0.01, smooth=True):
    """Scan t in [12,tmax]; predicted zeros = upward crossings of half-integers by theta/pi+1+S_orbits. No true zeros used."""
    L = lambda_table(X); pred = []
    prev_t = 12.0; prev = theta(prev_t) / math.pi + 1 + S_orbits(prev_t, L, smooth)
    t = prev_t + step
    while t < tmax:
        cur = theta(t) / math.pi + 1 + S_orbits(t, L, smooth)
        a, b = prev - 0.5, cur - 0.5
        if math.floor(a) != math.floor(b) and b > a:
            pred.append(t - step * b / (b - a) if False else prev_t + step * (math.ceil(a) - a) / (b - a) if b != a else t)
        prev_t, prev, t = t, cur, t + step
    return pred

if __name__ == "__main__" and len(sys.argv) > 1 and sys.argv[1] == "blind":
    g = [x for x in zeros_data.load(1000) if x < 400]
    for X in (50, 300, 2000):
        pr = blind_zeros(X)
        import bisect
        errs = []; missed = 0
        for z in g:
            i = bisect.bisect_left(pr, z)
            cand = [pr[j] for j in (i - 1, i) if 0 <= j < len(pr)]
            e = min((abs(c - z), c - z) for c in cand)[1] if cand else None
            sp = 2 * math.pi / math.log(z / (2 * math.pi))
            if e is None or abs(e) > 0.5 * sp: missed += 1
            else: errs.append(e / sp)
        rms = math.sqrt(sum(v * v for v in errs) / len(errs))
        print(f"blind, n<= {X:5d}: true zeros below 400: {len(g)}, predicted crossings: {len(pr)}, matched within half a spacing: {len(errs)}, rms error {rms:.3f} spacings")
