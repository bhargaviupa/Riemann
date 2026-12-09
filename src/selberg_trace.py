"""Numerical checks for docs/S1-selberg-trace-formula.md.
(1) transforms: k -> Q -> g -> h; Selberg's lemma on y^s; k(0) = (1/4pi) int h(r) r tanh(pi r) dr.
(2) the integral  int r tanh(pi r) [1/(r^2+(s-1/2)^2) - 1/(r^2+(b-1/2)^2)] dr = 2 sum_k [1/(s+k) - 1/(b+k)].
(3) Bolza surface (genus 2, regular octagon): enumerate group elements, closed geodesics through the
    fundamental octagon with their chord lengths; length spectrum; heat trace from the geometric side."""
import math
import numpy as np
import mpmath as mp

# ---------------------------------------------------------------- (1), (2)
def transforms_check(c=4.0, r=1.3):
    """k(u) = exp(-c u), u = sinh^2(d/2).  Q(v) = sqrt(pi/c) e^{-c v},  g(eta) = 2 Q(sinh^2(eta/2))."""
    k = lambda u: mp.exp(-c * u)
    g = lambda eta: 2 * mp.sqrt(mp.pi / c) * mp.exp(-c * mp.sinh(eta / 2) ** 2)
    h = lambda rr: 2 * mp.quad(lambda e: g(e) * mp.cos(rr * e), [0, 2, 6])
    s = 0.5 + 1j * r
    # Selberg's lemma at z = i with f(w) = Im(w)^s:  int_H k(u(i,w)) y^s dx dy / y^2
    lhs = mp.quad(lambda y: y ** (s - 2) * 2 * mp.quad(lambda x: k((x * x + (y - 1) ** 2) / (4 * y)), [0, 1, 10, mp.inf]),
                  [0, 0.2, 1, 5, mp.inf])
    k0 = mp.quad(lambda rr: h(rr) * rr * mp.tanh(mp.pi * rr), [0, 2, 6, 14]) / (2 * mp.pi)
    return complex(lhs), float(h(r)), float(k0)

def identity_integral_check(s=1.7, b=3.2):
    f = lambda r: r * mp.tanh(mp.pi * r) * (1 / (r * r + (s - 0.5) ** 2) - 1 / (r * r + (b - 0.5) ** 2))
    lhs = 2 * mp.quad(f, [0, 1, 10, 100, mp.inf])
    rhs = 2 * mp.nsum(lambda k: 1 / (s + k) - 1 / (b + k), [0, mp.inf])
    return float(lhs), float(rhs)

# ---------------------------------------------------------------- (3) Bolza surface
J = np.diag([1.0, 1.0, -1.0])           # Minkowski form on (x1, x2, x0); hyperboloid <X,X> = -1, x0 > 0
RF = math.acosh((1 + math.sqrt(2)) ** 2)  # circumradius of the octagon
SHIFT = 0.3                               # distance of the generic base point from the centre

def _gens():
    """8 side pairings as SO(2,1) matrices: boost by l0 along directions k*pi/4, cosh(l0/2) = 1+sqrt2."""
    l0 = 2 * math.acosh(1 + math.sqrt(2)); out = []
    for k in range(8):
        a = k * math.pi / 4; c, s = math.cos(a), math.sin(a)
        R = np.array([[c, -s, 0], [s, c, 0], [0, 0, 1.0]])
        B = np.array([[math.cosh(l0), 0, math.sinh(l0)], [0, 1, 0], [math.sinh(l0), 0, math.cosh(l0)]])
        out.append(R @ B @ R.T)
    return np.array(out)

def enumerate_group(D):
    """all gamma in the Bolza group with d(O, gamma O) <= D, as an array of 3x3 matrices (BFS over tiles)."""
    G = _gens(); cD = math.cosh(D)
    allm = np.eye(3)[None]; front = allm
    while len(front):
        new = np.einsum('nij,kjl->nkil', front, G).reshape(-1, 3, 3)
        new = new[new[:, 2, 2] <= cD]
        cat = np.concatenate([allm, new]); old = np.arange(len(cat)) < len(allm)
        X1 = 0.5403 * cat[:, 0, 2] + 0.8415 * cat[:, 1, 2]; X2 = -0.8415 * cat[:, 0, 2] + 0.5403 * cat[:, 1, 2]
        order = np.lexsort((~old, X1))          # generic direction: copies of one tile are adjacent
        X1s, X2s, olds = X1[order], X2[order], old[order]
        dup = np.zeros(len(cat), bool)
        for sh in range(1, 12):
            d = (np.abs(X1s[sh:] - X1s[:-sh]) < 1e-4) & (np.abs(X2s[sh:] - X2s[:-sh]) < 1e-4)
            dup[sh:] |= d & ~olds[sh:]                       # a later new copy is dropped
            dup[:-sh] |= d & ~olds[:-sh] & olds[sh:]         # a new copy before an old one is dropped
        keepnew = order[(~olds) & (~dup)]
        front = cat[keepnew]; allm = np.concatenate([allm, front])
    return allm

def geodesics_through_F(Lmax):
    """returns (lengths, chords): for every gamma != 1 with length <= Lmax whose axis meets the octagon F,
    its translation length and the length of axis ∩ F."""
    M = enumerate_group(Lmax + 3 * RF + 2 * SHIFT)
    near = M[(M[:, 2, 2] <= math.cosh(2 * RF + 2 * SHIFT + 0.5)) & (M[:, 2, 2] > 1.5)]
    tr = M[:, 0, 0] + M[:, 1, 1] + M[:, 2, 2]
    ch = (tr - 1) / 2
    sel = (ch > 1 + 1e-6) & (ch <= math.cosh(Lmax)) & (M[:, 2, 2] <= math.cosh(Lmax + 2 * RF + 2 * SHIFT + 0.01))
    M = M[sel]; ell = np.arccosh(ch[sel])
    Minv = J @ np.transpose(M, (0, 2, 1)) @ J
    w = np.array([0.3, 0.2, 1.0])
    I = np.eye(3)
    def attract(A, e):                    # (A - I)(A - e^{-l} I) w : the eigenvector for e^{l}
        v = np.einsum('nij,nj->ni', A - np.exp(-e)[:, None, None] * I, np.broadcast_to(w, (len(A), 3)))
        return np.einsum('nij,nj->ni', A - I, v)
    vp = attract(M, ell); vm = attract(Minv, ell)
    vp *= np.sign(vp[:, 2])[:, None]; vm *= np.sign(vm[:, 2])[:, None]
    ip = np.einsum('ni,ij,nj->n', vp, J, vm)                 # < 0
    vp = vp / np.sqrt(-2 * ip)[:, None]; vm = vm / np.sqrt(-2 * ip)[:, None]      # <vp,vm> = -1/2
    A = vp + vm; B = vp - vm                                 # X(s) = A cosh s + B sinh s = vp e^s + vm e^-s
    # Dirichlet domain F_p of a generic base point p (so that no closed geodesic runs along its boundary)
    P = np.array([math.sinh(SHIFT) * math.cos(0.7), math.sinh(SHIFT) * math.sin(0.7), math.cosh(SHIFT)])
    lo = np.zeros(len(M)); hi = np.full(len(M), np.inf)      # interval in u = e^{2s}
    for g in near:
        Dk = J @ (P - g @ P)                                 # <X, P - gP> >= 0  <=>  d(X,P) <= d(X,gP)
        p = vp @ Dk; m = vm @ Dk                             # p*u + m >= 0
        pos = p > 0
        with np.errstate(divide='ignore', invalid='ignore'):
            root = -m / p
        lo = np.where(pos, np.maximum(lo, root), lo)
        hi = np.where(~pos, np.minimum(hi, np.where(p < 0, root, np.where(m >= 0, np.inf, -1.0))), hi)
    ok = (hi > lo) & (lo > 0) & np.isfinite(hi)
    chord = np.where(ok, 0.5 * np.log(np.where(ok, hi / np.where(lo > 0, lo, 1), 1.0)), 0.0)
    return ell[ok], chord[ok]

def length_spectrum(ell, chord, tol=1e-6):
    """group by length: returns list of (length, sum of chords / length)."""
    o = np.argsort(ell); ell, chord = ell[o], chord[o]; out = []
    i = 0
    while i < len(ell):
        j = i
        while j < len(ell) and ell[j] - ell[i] < tol: j += 1
        out.append((float(ell[i]), float(chord[i:j].sum() / ell[i]))); i = j
    return out

def heat_trace_geometric(t, ell, chord, area=4 * math.pi):
    ident = area / (4 * math.pi) * 2 * float(mp.quad(lambda r: mp.exp(-t * (r * r + 0.25)) * r * mp.tanh(mp.pi * r), [0, 1, 5, 20]))
    g = np.exp(-t / 4 - ell ** 2 / (4 * t)) / math.sqrt(4 * math.pi * t)
    return ident, float((chord * g / (2 * np.sinh(ell / 2))).sum())

if __name__ == "__main__":
    mp.mp.dps = 15
    lhs, h, k0 = transforms_check()
    print(f"Selberg lemma on y^s: integral {lhs.real:.8f}{lhs.imag:+.1e}i   h(r) = {h:.8f};   k(0) from h: {k0:.8f} (exact 1)")
    print("identity integral: %.8f vs %.8f" % identity_integral_check())
    import sys
    Lmax = float(sys.argv[1]) if len(sys.argv) > 1 else 8.0
    ell, chord = geodesics_through_F(Lmax)
    spec = length_spectrum(ell, chord)
    print(f"elements with axis through F and length <= {Lmax}: {len(ell)}; distinct lengths {len(spec)}")
    for l, n in spec[:8]:
        print(f"  length {l:.6f}  cosh(l/2) = {math.cosh(l/2):.6f}   sum of chords / length = {n:.6f}")
    for t in (0.5, 0.7, 1.0, 1.3):
        a, b = heat_trace_geometric(t, ell, chord)
        lit = 1 + 3 * math.exp(-3.8388872588 * t) + 4 * math.exp(-5.353601 * t) + 2 * math.exp(-8.249554 * t)
        print(f"t={t}: identity {a:.6f} + geodesics {b:.6f} = {a+b:.6f};  minus 1: {a+b-1:.6f};  first three eigenvalue groups (literature): {lit-1:.6f}")
