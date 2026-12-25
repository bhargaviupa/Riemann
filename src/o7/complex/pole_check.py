import numpy as np
from scipy.special import exp1
from mpmath import zeta, mpc
def sieve(n):
    b = np.ones(n+1, bool); b[:2]=False
    for i in range(2, int(n**.5)+1):
        if b[i]: b[i*i::i]=False
    return np.nonzero(b)[0].astype(float)
P = sieve(3_000_000); LP=np.log(P)
g1 = 14.134725141734693790
def la(sig,t,N):
    r = P[:N]**(-sig); return -0.5*np.log(1-2*r*np.cos(t*LP[:N])+r*r).sum()
print('t=gamma_1: log|P_N| and pole term -Re E1((s-1)log p_N)')
for N in [1000, 10000, 20000, 50000, 100000, 150000, 200000]:
    x = P[N-1]; s = 0.5+1j*g1
    pole = -exp1((s-1)*np.log(x)).real
    print(N, int(x), 'log|P|=%.3f'%la(0.5,g1,N), ' pole term=%.3f'%pole, ' diff=%.3f'%(la(0.5,g1,N)-pole), ' -loglog x=%.3f'%(-np.log(np.log(x))))
print('t=17 (not a zero): log|P_N| - pole term vs log|zeta|')
for N in [1000, 10000, 100000, 200000]:
    x = P[N-1]; s = 0.5+17j
    print(N, '%.3f'%(la(0.5,17,N)+exp1((s-1)*np.log(x)).real), ' log|zeta|=%.3f'%float(abs(zeta(mpc(0.5,17)))).__class__(np.log(float(abs(zeta(mpc(0.5,17)))))))
