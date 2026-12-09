"""Checks for docs/F2-diagonal-curves.md: points on x^a + y^b = 1 over F_p and F_{p^2} by brute force
against the Jacobi-sum formula  N_k = q^k - sum_j eps_j^k - sum_i (-J_i)^k  (Hasse-Davenport)."""
import cmath, math

def primitive_root(p):
    for g in range(2, p):
        if all(pow(g, (p - 1) // r, p) != 1 for r in range(2, p) if (p - 1) % r == 0 and all(r % s for s in range(2, int(r ** .5) + 1))):
            return g

def characters(p, a):
    """the a characters of order dividing a on F_p^*, as dicts u -> complex (chi(0)=0, except trivial: 1)."""
    g = primitive_root(p); idx = {pow(g, i, p): i for i in range(p - 1)}
    out = []
    for j in range(a):
        chi = {u: cmath.exp(2j * math.pi * j * idx[u] / a) for u in range(1, p)}
        chi[0] = 1.0 if j == 0 else 0.0
        out.append(chi)
    return out

def jacobi_data(p, a, b):
    """returns (eps list, J list) for the nontrivial pairs."""
    X, Y = characters(p, a), characters(p, b); eps, Js = [], []
    for i in range(1, a):
        for j in range(1, b):
            J = sum(X[i][u] * Y[j][(1 - u) % p] for u in range(p))
            if abs(abs(J) - 1) < 1e-9 and (i * b + j * a) % (a * b) == 0:   # chi * psi trivial
                eps.append(J)            # equals -chi(-1)
            else:
                Js.append(J)
    return eps, Js

def count_Fp(p, a, b):
    ca = {}; cb = {}
    for x in range(p):
        ca[pow(x, a, p)] = ca.get(pow(x, a, p), 0) + 1; cb[pow(x, b, p)] = cb.get(pow(x, b, p), 0) + 1
    return sum(n * cb.get((1 - u) % p, 0) for u, n in ca.items())

def count_Fp2(p, a, b):
    """F_{p^2} = F_p[w]/(w^2 - n), n a non-residue; elements (c0, c1)."""
    n = next(m for m in range(2, p) if pow(m, (p - 1) // 2, p) == p - 1)
    mul = lambda x, y: ((x[0] * y[0] + n * x[1] * y[1]) % p, (x[0] * y[1] + x[1] * y[0]) % p)
    def power(x, e):
        r = (1, 0)
        while e:
            if e & 1: r = mul(r, x)
            x = mul(x, x); e >>= 1
        return r
    ca = {}; cb = {}
    for c0 in range(p):
        for c1 in range(p):
            u = power((c0, c1), a); ca[u] = ca.get(u, 0) + 1
            v = power((c0, c1), b); cb[v] = cb.get(v, 0) + 1
    return sum(m * cb.get(((1 - u[0]) % p, (-u[1]) % p), 0) for u, m in ca.items())

def predicted(p, a, b, k):
    eps, Js = jacobi_data(p, a, b)
    val = p ** k + sum(-(-e) ** k for e in eps) - sum((-J) ** k for J in Js)
    return val.real, max(abs(abs(J) - math.sqrt(p)) for J in Js), len(Js)

if __name__ == "__main__":
    for p, a, b in ((7, 2, 3), (13, 2, 3), (13, 3, 3), (13, 2, 4), (13, 4, 4), (31, 5, 3), (31, 5, 5), (37, 4, 6)):
        n1, n2 = count_Fp(p, a, b), count_Fp2(p, a, b) if p < 40 else None
        p1, dev, twog = predicted(p, a, b, 1); p2 = predicted(p, a, b, 2)[0]
        print(f"x^{a}+y^{b}=1 over F_{p}: N1={n1} (formula {p1:.6f}), N2={n2} (formula {p2:.6f}); 2g={twog}, max ||J|-sqrt p|={dev:.1e}")
