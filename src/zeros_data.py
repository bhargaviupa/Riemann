"""Compute and cache the first N nontrivial zeros (imaginary parts) with mpmath. Usage: python3 src/zeros_data.py 1000"""
import sys, pathlib, mpmath as mp
ROOT = pathlib.Path(__file__).resolve().parent.parent
mp.mp.dps = 20
def load(n):
    f = ROOT / f"data/zeros_{n}.txt"
    return [float(x) for x in f.read_text().split()] if f.exists() else None
if __name__ == "__main__":
    n = int(sys.argv[1]); out = ROOT / f"data/zeros_{n}.txt"
    vals = [mp.nstr(mp.zetazero(k).imag, 18) for k in range(1, n + 1)]
    out.write_text("\n".join(vals) + "\n"); print("wrote", out, vals[0], vals[-1])
