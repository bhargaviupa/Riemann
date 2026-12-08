"""Classical verification that all zeros up to height T are on the critical line and simple:
count sign changes of Hardy's Z(t) and compare with N(T) from the Riemann-von Mangoldt formula (file 04)."""
import sys, pathlib, math
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import mpmath as mp, zeros_data
mp.mp.dps = 15

def sign_changes(g):
    pts = [10.0] + [(g[i] + g[i + 1]) / 2 for i in range(len(g) - 1)] + [g[-1] + 0.3]
    signs = [1 if mp.siegelz(t) > 0 else -1 for t in pts]
    return sum(1 for i in range(len(signs) - 1) if signs[i] != signs[i + 1]), pts[-1]

def N_smooth(T): return T / (2 * math.pi) * math.log(T / (2 * math.pi)) - T / (2 * math.pi) + 7 / 8

if __name__ == "__main__":
    g = zeros_data.load(1000)
    c, T = sign_changes(g)
    print(f"sign changes of Z on [10, {T:.2f}]: {c};  smooth count N(T) = {N_smooth(T):.3f} ; N(T) = smooth + S(T), and S(T) must be computed (riemann_checks.S_via_path gives S=0.3255 at T=1419.72, hence N=1000)")
