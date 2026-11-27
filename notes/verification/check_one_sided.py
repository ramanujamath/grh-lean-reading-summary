"""Numerical companion to notes/one-sided-criterion.tex.

For q = 8 and primes d = 7 mod 8 we compute the remainder
    R(x) = sum_{n<=x, n=1 mod q} Lambda(n)(1-chi_d(n))(1/n-1/x) - log x/phi(q) - c_q,
with the constant c_q = Re G_q(1) computed independently from values of L'/L(1, .)
(Cesaro-averaged partial sums of the Dirichlet series).  We check:
  (1) R(x) -> 0 and sqrt(x)|R(x)| stays bounded (as GRH for the characters mod 8d predicts);
  (2) the slow-variation bound |R(z)-R(y)| <= 13 (z-y)/y  (lemma on slow variation);
  (3) the Dirichlet series identity at s = 2 (lemma on the Dirichlet series), with L'/L(2, .) computed independently.
"""
import numpy as np, math, sys

N = 10**7
Q = 8
GAMMA = 0.5772156649015329

def legendre_table(d):
    t = np.zeros(d, dtype=np.int8)
    for r in range(1, d):
        t[r * r % d] = 1
    return np.where(t == 1, 1, -1).astype(np.int8) * (np.arange(d) % d != 0)

def chars_mod8():
    # the four characters mod 8 as tables on 0..7
    c = {}
    c['psi0'] = np.array([0,1,0,1,0,1,0,1])
    c['chi-4'] = np.array([0,1,0,-1,0,1,0,-1])
    c['chi8'] = np.array([0,1,0,-1,0,-1,0,1])
    c['chi-8'] = np.array([0,1,0,1,0,-1,0,-1])
    return c

n = np.arange(N + 1, dtype=np.float64)
logn = np.log(np.maximum(n, 1))

def cesaro(terms, period):
    """Sum of a series whose terms are chi(n) f(n) with periodic chi of mean 0:
    average of partial sums over the last full period (error O(log N/N^2))."""
    S = np.cumsum(terms)
    return S[-period:].mean()

def logderiv_at(s, table):
    m = len(table)
    chi = table[(np.arange(N + 1) % m)].astype(np.float64)
    chi[0] = 0
    w = np.zeros(N + 1); w[1:] = n[1:] ** (-s)
    L = cesaro(chi * w, m)
    Lp = -cesaro(chi * w * logn, m)
    return Lp / L

def sieve_lambda(N):
    lam = np.zeros(N + 1)
    is_p = np.ones(N + 1, dtype=bool); is_p[:2] = False
    for p in range(2, int(N ** 0.5) + 1):
        if is_p[p]:
            is_p[p * p::p] = False
    for p in np.nonzero(is_p)[0]:
        pk = int(p)
        while pk <= N:
            lam[pk] = math.log(p)
            pk *= int(p)
    return lam

lam = sieve_lambda(N)
chars = chars_mod8()
ok = True
print(f"q = {Q}, N = {N:.0e}")
for d in [7, 23, 31, 47, 71]:
    leg = legendre_table(d)
    chiK = leg[(np.arange(N + 1) % d)].astype(np.float64)
    # c_q = G_q(1)
    tw = 0.0
    for name, t in chars.items():
        tab = np.array([t[r % 8] * leg[r % d] for r in range(8 * d)])
        tw += logderiv_at(1.0, tab)
    untw = (GAMMA + math.log(2)) + sum(logderiv_at(1.0, t) for k, t in chars.items() if k != 'psi0')
    c = (tw - untw - 1) / 4
    # remainder on a grid, exactly via cumulative sums
    w = lam * (1 - chiK) * ((np.arange(N + 1) % Q) == 1)
    A = np.cumsum(w / np.maximum(n, 1)); B = np.cumsum(w)
    xs = np.unique(np.geomspace(1e3, N, 4000).astype(np.int64))
    R = A[xs] - B[xs] / xs - np.log(xs) / 4 - c
    norm = np.abs(R) * np.sqrt(xs)
    tail = np.abs(R[xs > 10**6]).max()
    # Lemma 1.3 on consecutive integers (worst case is a jump at a prime power)
    ys = np.arange(1000, N, dtype=np.int64)
    Rint = A[ys] - B[ys] / ys - np.log(ys) / 4
    jump = np.abs(np.diff(Rint)) * ys[:-1]
    slow_ok = jump.max() <= 13
    # Lemma 1.2 at s = 2: sum lambda n^-2  vs  s/(phi(s-1)) + G(2)
    lhs = (w[1:] / n[1:] ** 2).sum()
    tw2 = sum(logderiv_at(2.0, np.array([t[r % 8] * leg[r % d] for r in range(8 * d)])) for t in chars.values())
    zeta2 = math.pi ** 2 / 6
    zp2 = -((logn[1:] / n[1:] ** 2).sum())        # zeta'(2), tail error ~ log N/N
    principal2 = zp2 / zeta2 + math.log(2) / 3 + 1.0  # (s-1)zeta(s)(1-2^-s): log-derivative at 2
    untw2 = principal2 + sum(logderiv_at(2.0, t) for k, t in chars.items() if k != 'psi0')
    rhs = 2 / 4 + (tw2 - untw2 - 1) / 4
    ser_ok = abs(lhs - rhs) < 1e-4
    this = tail < 0.02 and norm.max() < 20 and slow_ok and ser_ok
    ok &= this
    print(f"d={d:3d}: c_q={c:+.6f}  max sqrt(x)|R| on [1e3,1e7] = {norm.max():6.3f}  "
          f"max |R| for x>1e6 = {tail:.2e}  slow-variation max = {jump.max():.2f} (<=13)  "
          f"series at s=2: {lhs:.6f} vs {rhs:.6f}  {'OK' if this else 'FAIL'}")
print("ALL CHECKS PASSED" if ok else "SOME CHECK FAILED")
sys.exit(0 if ok else 1)
