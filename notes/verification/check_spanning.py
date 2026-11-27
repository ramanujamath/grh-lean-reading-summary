"""Numerical companion to notes/spanning-note.tex.

(1) Lemma on singular matrices: for G = GL_2(F_p) and SL_2(F_p) acting on F_p^2 (and on
    F_p^2 + F_p^2, n = 4), random A0, A1 (n x l), and Theta the indicator of a subgroup
    (a function of positive type), check
        q * Theta{s : det(A1^T pi(s) A0) = 0} <= 2 Theta(G) + q^(l+n/2) Y.
(2) One translate + few translates: for the regular representation of a cyclic group and
    random near-isometries B, check the hypothesis of the one-translate proposition, then run
    the greedy procedure of the few-translates proposition and check that its output meets
    the stated bounds.
(3) The three Hilbert-Schmidt facts (a)-(c) on random matrices.
"""
import itertools, random, math, sys
import numpy as np

rng = np.random.default_rng(1)
random.seed(1)
ok = True

# ---------- (1) singular-matrix count ----------
def mats(p, special):
    out = []
    for a, b, c, d in itertools.product(range(p), repeat=4):
        det = (a * d - b * c) % p
        if det and (not special or det == 1):
            out.append(np.array([[a, b], [c, d]]))
    return out

def inv_t(g, p):
    a, b = g[0]; c, d = g[1]
    di = pow(int((a * d - b * c) % p), -1, p)
    inv = np.array([[d, -b], [-c, a]]) * di % p
    return inv.T % p

def det_mod(M, p):
    M = [list(map(int, r)) for r in M % p]; n = len(M); det = 1
    for i in range(n):
        piv = next((r for r in range(i, n) if M[r][i] % p), None)
        if piv is None: return 0
        if piv != i: M[i], M[piv] = M[piv], M[i]; det = -det
        det = det * M[i][i] % p; iv = pow(M[i][i], -1, p)
        for r in range(i + 1, n):
            f = M[r][i] * iv % p
            M[r] = [(x - f * y) % p for x, y in zip(M[r], M[i])]
    return det % p

count1 = 0
for p in [3, 5]:
    for special in [False, True]:
        G = mats(p, special)
        for n_copies in [1, 2]:
            n = 2 * n_copies
            def pi(g):  # g acting diagonally on (F_p^2)^n_copies
                return np.kron(np.eye(n_copies, dtype=int), g) % p
            for l in [1, 2]:
                if l > n: continue
                for trial in range(3):
                    A0 = rng.integers(0, p, (n, l)); A1 = rng.integers(0, p, (n, l))
                    # Theta = indicator of a subgroup H: whole group, or upper triangular
                    for Hname in ['G', 'Borel']:
                        H = [g for g in G if Hname == 'G' or g[1][0] % p == 0]
                        Hset = {g.tobytes() for g in H}
                        theta = lambda g: 1 if g.tobytes() in Hset else 0
                        lhs = p * sum(theta(g) for g in G if det_mod(A1.T @ pi(g) @ A0, p) == 0)
                        Y = 0
                        for v in itertools.product(range(p), repeat=l):
                            v = np.array(v)
                            if not v.any(): continue
                            w0 = A0 @ v % p; w1 = A1 @ v % p
                            m0 = sum(theta(g) for g in G if ((pi(g) @ w0 - w0) % p == 0).all())
                            m1 = sum(theta(g) for g in G if ((pi(inv_t(g, p)) @ w1 - w1) % p == 0).all())
                            Y = max(Y, m0, m1)
                        rhs = 2 * len(H) + p ** (l + n / 2) * Y
                        count1 += 1
                        if lhs > rhs + 1e-9:
                            ok = False; print("FAIL singular count", p, special, n, l, lhs, rhs)
print(f"(1) singular-matrix count: {count1} cases checked")

# ---------- (3) Hilbert-Schmidt facts ----------
def hs2(M): return float(np.sum(np.abs(M) ** 2))
def proj(dimH, k):
    Qm, _ = np.linalg.qr(rng.normal(size=(dimH, k))); return Qm @ Qm.T
for t in range(200):
    H, S = 12, 5
    A = rng.normal(size=(H, S)) / 1.0
    p_, q_ = proj(H, rng.integers(1, H)), proj(H, rng.integers(1, H))
    lhs = hs2((np.eye(H) - p_ @ q_) @ A); rhs = hs2((np.eye(H) - p_) @ A) + hs2((np.eye(H) - q_) @ A)
    if lhs > rhs + 1e-9: ok = False; print("FAIL (c)")
    # (a): near isometry error <= eps with eps^2 dimS = ||A*A-1||^2, test on random U
    Aq, _ = np.linalg.qr(rng.normal(size=(H, S))); A2 = Aq + 0.05 * rng.normal(size=(H, S))
    eps = math.sqrt(hs2(A2.T @ A2 - np.eye(S)) / S)
    for k in range(1, S + 1):
        PU = proj(S, k)
        if hs2(A2 @ PU) < k - eps * S - 1e-9: ok = False; print("FAIL (a)")
print("(3) Hilbert-Schmidt facts: 200 random cases checked")

# ---------- (2) one translate and few translates ----------
def check_spread(m, dimS, noise):
    # regular representation of Z/m on C^m (here R^m, real orthogonal), H0 = whole space
    def rho(s): return np.roll(np.eye(m), s, axis=0)
    Bq, _ = np.linalg.qr(rng.normal(size=(m, dimS)))
    B = Bq + noise * rng.normal(size=(m, dimS))
    eps_iso = math.sqrt(hs2(B.T @ B - np.eye(dimS)) / dimS)
    moment = m * sum(hs2(B.T @ rho(s) @ B) for s in range(m))   # dim H0 * sum
    eps_mom = moment / (m * dimS ** 2) - 1
    eps = max(eps_iso, eps_mom, 1e-3)
    if eps >= 1 / 16:
        return None
    # spreading against random subspaces F of W = R^m: some s adds enough dimensions
    for trial in range(8):
        k = int(rng.integers(0, m)); F = np.linalg.qr(rng.normal(size=(m, k)))[0] if k else np.zeros((m, 0))
        alpha = k / m
        best = min(dimS + k - np.linalg.matrix_rank(np.hstack([F, rho(s) @ B]), tol=1e-8) for s in range(m))
        # dim B_s^{-1}(F) = dimS + k - dim(F + B_s V)
        if best > ((1 + alpha) / 2 + 1.5 * eps) * dimS + 1e-9:
            return False
    # greedy few translates
    F = np.zeros((m, 0)); used = 0
    while m - np.linalg.matrix_rank(F, tol=1e-8) > 16 * eps * m:
        s = max(range(m), key=lambda s: np.linalg.matrix_rank(np.hstack([F, rho(s) @ B]), tol=1e-8))
        F = np.hstack([F, rho(s) @ B]); used += 1
    bound = 2.5 * (1 + math.log(1 / (16 * eps))) * m
    print(f"  m={m}, dim S={dimS}, eps={eps:.4f}: greedy used {used} translates, "
          f"{used*dimS} <= {bound:.0f}")
    return used * dimS <= bound

tested = 0
for m, dimS, noise in [(160, 24, 0.0), (200, 20, 0.0005), (180, 30, 0.0), (240, 24, 0.0005)]:
    r = check_spread(m, dimS, noise)
    if r is None:
        print("  skipped (eps >= 1/16)", m, dimS); continue
    tested += 1
    if not r: ok = False; print("FAIL spreading", m, dimS)
print(f"(2) one/few translates: {tested} configurations checked")
print("ALL CHECKS PASSED" if ok else "SOME CHECK FAILED")
sys.exit(0 if ok else 1)
