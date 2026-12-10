# Checks for the pair potential Psi, the mark potential Phi_p and the bound E T <= (3/4) n^2 (3n-1).
# Self-contained: uses only the set-level step of the chain.
# Parts:
#  A  exact drift of Psi(U) = sum_{pairs} psi(d), psi(d) = d(K-d), against the closed formula   (exact rationals)
#  B  exact drift of Phi_p(U) = sum_{j != p} psi(x_j - p) for the coupled pair (U - p, U), against formula (*)
#  C  two-mark chain: E T, and the stopped identity  E Phi_p(X_T) - Phi_p(x) = E sum_{t<T} drift(X_t)   (float solve)
#  D  the bound E T <= (3/4) n^2 (3n-1) and the intermediate inequality, on every case of part C
import itertools, sys
from fractions import Fraction as Fr
import numpy as np

def step(X, y, eps, K):
    """one step of the chain on the set X (frozenset) with target y and direction eps"""
    if y in X:
        return X
    z = (y + eps) % K
    while z not in X:
        z = (z + eps) % K
    return (X - {z}) | {y}

def psi(d, K):
    d %= K
    return d * (K - d)

def Psi(X, K):
    xs = sorted(X)
    return sum(psi(b - a, K) for a, b in itertools.combinations(xs, 2))

def gaps(X, K):
    xs = sorted(X)
    n = len(xs)
    if n == 1:
        return [K]
    return [(xs[(i + 1) % n] - xs[i]) % K or K for i in range(n)]

def gaps_at(X, p, K):
    """(D^-, D^+) of the point p of X; for |X| = 1 both are K"""
    xs = sorted(X)
    n = len(xs)
    if n == 1:
        return K, K
    i = xs.index(p)
    dm = (p - xs[i - 1]) % K or K
    dp = (xs[(i + 1) % n] - p) % K or K
    return dm, dp

def Phi(U, p, K):
    return sum(psi(x - p, K) for x in U if x != p)

def drift_Psi_formula(U, K):
    n = len(U)
    return sum(Fr((n + 2) * D**3 - 3 * D**2 - (n - 1) * D, 6 * K) - Fr(D * (D - 1), 2) for D in gaps(U, K))

def drift_Phi_formula(U, p, K):
    n = len(U)
    dm, dp = gaps_at(U, p, K)
    v = Fr(dm * dp * (dm + dp), 2 * K)
    return Fr(sum(D**3 for D in gaps(U, K)) - K, 6 * K) + dm * dp * (1 + Fr(1, K)) - (n + 1) * v

fails = 0
def check(cond, msg):
    global fails
    if not cond:
        fails += 1
        print("FAIL:", msg)

# ---------------- part A
print("PART A: drift of Psi against the closed formula (exact)")
for K, n in [(3, 1), (4, 2), (5, 2), (7, 2), (5, 3), (6, 3), (8, 3), (6, 4), (8, 4), (9, 4), (7, 5), (9, 5), (8, 6), (10, 6), (7, 7), (11, 3)]:
    cnt = 0
    for U in itertools.combinations(range(K), n):
        U = frozenset(U)
        if 0 not in U:
            continue  # rotation invariance: the formula and the chain are both rotation invariant
        ex = Fr(0)
        for y in range(K):
            for eps in (1, -1):
                ex += Fr(Psi(step(U, y, eps, K), K) - Psi(U, K), 2 * K)
        check(ex == drift_Psi_formula(U, K), f"A K={K} n={n} U={sorted(U)}")
        cnt += 1
    print(f"  K={K:2d} n={n}: {cnt} sets (those containing 0) checked")

# ---------------- part B
print("PART B: drift of Phi_p against formula (*) (exact); also Phi_p = Psi(U) - Psi(U-p), nestedness, range of Phi_p")
for K, n in [(4, 2), (5, 2), (7, 2), (5, 3), (6, 3), (8, 3), (11, 3), (6, 4), (8, 4), (9, 4), (7, 5), (9, 5), (8, 6), (10, 6), (7, 7), (8, 7)]:
    cnt = 0
    for U in itertools.combinations(range(K), n):
        U = frozenset(U)
        if 0 not in U:
            continue
        for p in U:
            A = U - {p}
            ph = Phi(U, p, K)
            check(ph == Psi(U, K) - Psi(A, K), f"B identity K={K} n={n}")
            check((n - 1) * (K - 1) <= ph and 4 * ph <= (n - 1) * K * K, f"B range K={K} n={n}")
            ex = Fr(0)
            for y in range(K):
                for eps in (1, -1):
                    U2 = step(U, y, eps, K)
                    A2 = step(A, y, eps, K)
                    check(A2 <= U2 and len(U2 - A2) == 1, f"B nested K={K} n={n}")
                    (p2,) = tuple(U2 - A2)
                    ex += Fr(Phi(U2, p2, K) - ph, 2 * K)
            check(ex == drift_Phi_formula(U, p, K), f"B drift K={K} n={n} U={sorted(U)} p={p}: {ex} vs {drift_Phi_formula(U, p, K)}")
            cnt += 1
    print(f"  K={K:2d} n={n}: {cnt} pairs (U, p) checked")

# ---------------- parts C, D
print("PART C/D: two-mark chain. columns: K n states | max E T | bound (3/4)n^2(3n-1) | max of LHS/RHS of the")
print("          intermediate inequality | max abs error of the stopped identity for Phi_p and of sum v = S0(K-S0)")
for K, n in [(4, 2), (6, 2), (4, 3), (5, 3), (6, 3), (8, 3), (10, 3), (12, 3), (5, 4), (6, 4), (8, 4), (10, 4), (6, 5), (8, 5), (9, 5), (7, 6), (9, 6)]:
    states = []
    for U in itertools.combinations(range(K), n):
        U = frozenset(U)
        for p, q in itertools.permutations(sorted(U), 2):
            states.append((U, p, q))
    idx = {s: i for i, s in enumerate(states)}
    N = len(states)
    Q = np.zeros((N, N))
    absPhi = np.zeros(N)       # sum over absorbing transitions of prob * Phi_p at the absorbed state
    dP = np.zeros(N)           # formula drift of Phi_p
    vP = np.zeros(N); vQ = np.zeros(N)
    PhiP = np.zeros(N); S0 = np.zeros(N)
    for (U, p, q), i in idx.items():
        A = U - {p}; A2 = U - {q}
        for y in range(K):
            for eps in (1, -1):
                Un = step(U, y, eps, K); An = step(A, y, eps, K); Bn = step(A2, y, eps, K)
                (pn,) = tuple(Un - An); (qn,) = tuple(Un - Bn)
                if pn == qn:
                    check(An == Bn, "C absorbed but sets differ")
                    absPhi[i] += Phi(Un, pn, K) / (2 * K)
                else:
                    check(An != Bn, "C not absorbed but sets equal")
                    Q[i, idx[(Un, pn, qn)]] += 1 / (2 * K)
        dP[i] = float(drift_Phi_formula(U, p, K))
        dm, dp = gaps_at(U, p, K); vP[i] = dm * dp * (dm + dp) / (2 * K)
        dm, dp = gaps_at(U, q, K); vQ[i] = dm * dp * (dm + dp) / (2 * K)
        PhiP[i] = Phi(U, p, K)
        S0[i] = (q - p) % K
    M = np.eye(N) - Q
    ET = np.linalg.solve(M, np.ones(N))
    h = np.linalg.solve(M, absPhi)          # E Phi_p(X_T)
    Gd = np.linalg.solve(M, dP)             # E sum_{t<T} drift
    Gv = np.linalg.solve(M, vP + vQ)        # E sum_{t<T} (v_p + v_q)
    err1 = np.max(np.abs(h - PhiP - Gd)) / K**2
    err2 = np.max(np.abs(Gv - S0 * (K - S0))) / K**2
    bound = 0.75 * n * n * (3 * n - 1)
    lhs = 2 * ET * ((K * K - n * n) / (6 * n * n) + 1 + 1 / K)
    rhs = (n + 1) * S0 * (K - S0) + (n - 1) * (K - 2) ** 2 / 2
    ratio = np.max(lhs / rhs)
    check(err1 < 1e-9 and err2 < 1e-9, f"C identities K={K} n={n}: {err1} {err2}")
    check(ET.max() <= bound, f"D bound K={K} n={n}")
    check(ratio <= 1 + 1e-9, f"D intermediate inequality K={K} n={n}: {ratio}")
    print(f"  K={K:2d} n={n} states={N:6d} | max E T = {ET.max():10.6f} | bound {bound:8.2f} | ratio {ratio:.4f} | errs {err1:.1e} {err2:.1e}")
    sys.stdout.flush()

print("ALL CHECKS PASSED" if fails == 0 else f"{fails} CHECKS FAILED")
