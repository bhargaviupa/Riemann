"""Close pair of zeros near t=7005.08 (gap 0.042 mean spacings): what do prime-power sums see?
Prediction: half-integer upward crossings of theta/pi + 1 + S_X(t), smooth cutoff at X. No zeros used as input."""
import math, sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
from orbit_sum import theta
from orbit_scaling import make_S
ROOT = pathlib.Path(__file__).resolve().parent.parent

def run(Xs=(100, 1115, 10**4, 10**5, 10**6), npts=600):
    g = [float(x) for x in (ROOT / "data/zeros_6690_6730.txt").read_text().split()]
    i = min(range(len(g) - 1), key=lambda j: g[j + 1] - g[j])
    z1, z2 = g[i], g[i + 1]; sp = 2 * math.pi / math.log(z1 / (2 * math.pi))
    a, b = (g[i - 1] + z1) / 2, (z2 + g[i + 2]) / 2            # window between neighbouring midpoints (for reporting only)
    out = []
    for X in Xs:
        S, nt = make_S(X)
        ts = [a + (b - a) * k / npts for k in range(npts + 1)]
        F = [theta(t) / math.pi + 1 + S(t) - 0.5 for t in ts]
        pred = [ts[k] + (ts[k + 1] - ts[k]) * (math.ceil(F[k]) - F[k]) / (F[k + 1] - F[k])
                for k in range(npts) if F[k + 1] > F[k] and math.floor(F[k]) != math.floor(F[k + 1])]
        slope = max((F[k + 1] - F[k]) / (ts[k + 1] - ts[k]) for k in range(npts)) * sp   # steepest rise, in levels per mean spacing
        out.append((X, nt, len(pred), [(p - z1) / sp for p in pred], slope))
    return (z1, z2, (z2 - z1) / sp), out

if __name__ == "__main__":
    (z1, z2, gap), out = run()
    print(f"pair {z1:.6f}, {z2:.6f}; gap {gap:.4f} mean spacings; T/2pi = {z1/2/math.pi:.0f}")
    for X, nt, n, pos, slope in out:
        pg = f"{pos[1]-pos[0]:.4f}" if n == 2 else "-"
        print(f"X={X:8d} ({nt:6d} orbits): {n} crossings at {['%.4f' % p for p in pos]} (true: 0, {gap:.4f}); predicted gap {pg}; max slope {slope:.1f}")
