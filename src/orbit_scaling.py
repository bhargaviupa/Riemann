"""How many prime-power orbits are needed to resolve individual zeros at height T?
Blind test: predicted zeros = upward half-integer crossings of theta(t)/pi + 1 + S_X(t) in a window; compare with true zeros."""
import math, sys, pathlib, bisect
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import zeros_data
from orbit_sum import theta, lambda_table

ROOT = pathlib.Path(__file__).resolve().parent.parent

def make_S(X, smooth=True):
    L = lambda_table(X); lx = math.log(X)
    terms = [(math.log(n), (1 - math.log(n) / lx if smooth else 1.0) * L[n] / (math.sqrt(n) * math.log(n))) for n in range(2, X + 1) if L[n]]
    def S(t):
        return -sum(c * math.sin(t * ln) for ln, c in terms) / math.pi
    return S, len(terms)

def blind(window_zeros, X, pad=0.0):
    lo, hi = window_zeros[0], window_zeros[-1]
    sp = 2 * math.pi / math.log(lo / (2 * math.pi))
    a, b = lo - 0.5 * sp, hi + 0.5 * sp          # scan window: half a spacing beyond the end zeros
    S, nt = make_S(X)
    step = sp / 60
    F = lambda t: theta(t) / math.pi + 1 + S(t) - 0.5
    pred = []; t0 = a; f0 = F(t0); t = a + step
    while t <= b:
        f1 = F(t)
        if f1 > f0 and math.floor(f0) != math.floor(f1):
            pred.append(t0 + step * (math.ceil(f0) - f0) / (f1 - f0))
        t0, f0, t = t, f1, t + step
    errs = []; missed = 0
    for z in window_zeros:
        i = bisect.bisect_left(pred, z)
        cand = [pred[j] for j in (i - 1, i) if 0 <= j < len(pred)]
        e = min(cand, key=lambda c: abs(c - z)) - z if cand else None
        if e is None or abs(e) > 0.5 * sp: missed += 1
        else: errs.append(e / sp)
    rms = math.sqrt(sum(v * v for v in errs) / len(errs)) if errs else float("nan")
    return len(window_zeros), len(pred), missed, rms, nt

if __name__ == "__main__":
    g1000 = zeros_data.load(1000)
    hi = [float(x) for x in (ROOT / "data/zeros_10000_10150.txt").read_text().split()]
    windows = {"T~300": [z for z in g1000 if 250 < z < 400], "T~1350": [z for z in g1000 if 1300 < z < 1419], "T~9940": hi}
    for name, w in windows.items():
        T = (w[0] + w[-1]) / 2; h = T / (2 * math.pi)
        print(f"{name}: {len(w)} zeros, T/2pi = {h:.0f}, log(T/2pi) = {math.log(h):.2f}")
        for frac in (0.02, 0.05, 0.1, 0.25, 0.5, 1.0, 3.0):
            X = max(6, int(frac * h))
            n, npred, missed, rms, nt = blind(w, X)
            print(f"   X = {frac:>4} * T/2pi = {X:6d} ({nt:4d} orbits): predicted {npred:4d} / {n}, missed {missed:3d}, rms {rms:.3f} spacings")
