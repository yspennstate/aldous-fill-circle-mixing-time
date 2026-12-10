# Lemmas A and B at larger K (exact rationals), on random and extreme states.
# Uses the functions of check_phi.py only through a fresh copy of the set-level step (kept separate on purpose:
# importing check_phi would rerun its parts).
import itertools, random, sys
from fractions import Fraction as Fr

def step(X, y, eps, K):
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
    xs = sorted(X); n = len(xs)
    return [(xs[(i + 1) % n] - xs[i]) % K or K for i in range(n)]

def Phi(U, p, K):
    return sum(psi(x - p, K) for x in U if x != p)

def formulas(U, p, K):
    n = len(U); xs = sorted(U); i = xs.index(p)
    dm = (p - xs[i - 1]) % K or K
    dp = (xs[(i + 1) % n] - p) % K or K
    g = gaps(U, K)
    fA = sum(Fr((n + 2) * D**3 - 3 * D**2 - (n - 1) * D, 6 * K) - Fr(D * (D - 1), 2) for D in g)
    fB = Fr(sum(D**3 for D in g) - K, 6 * K) + dm * dp * (1 + Fr(1, K)) - (n + 1) * Fr(dm * dp * (dm + dp), 2 * K)
    cK = Fr(K * K - n * n, 6 * n * n) + 1 + Fr(1, K)
    v = Fr(dm * dp * (dm + dp), 2 * K)
    return fA, fB, cK, v

def exact(U, p, K):
    A = U - {p}; ph = Phi(U, p, K); ps = Psi(U, K)
    eA = Fr(0); eB = Fr(0)
    for y in range(K):
        for eps in (1, -1):
            U2 = step(U, y, eps, K); A2 = step(A, y, eps, K)
            assert A2 <= U2 and len(U2 - A2) == 1
            (p2,) = tuple(U2 - A2)
            eA += Fr(Psi(U2, K) - ps, 2 * K)
            eB += Fr(Phi(U2, p2, K) - ph, 2 * K)
    return eA, eB

random.seed(20261210)
fails = 0; count = 0; min_slack = None
cases = []
for K, n in [(50, 2), (50, 5), (50, 13), (97, 3), (97, 8), (97, 30), (200, 4), (200, 12), (200, 40), (331, 7)]:
    # extreme states: packed block, block with one far point, equal-ish gaps, two blocks
    ext = [frozenset(range(n)), frozenset(list(range(n - 1)) + [K // 2]),
           frozenset((i * K) // n for i in range(n)),
           frozenset(list(range(n // 2)) + [K // 2 + i for i in range(n - n // 2)])]
    rnd = [frozenset(random.sample(range(K), n)) for _ in range(12)]
    # clustered random states: points drawn from a short arc
    rnd += [frozenset(random.sample(range(min(K, 2 * n + 3)), n)) for _ in range(6)]
    for U in ext + rnd:
        if len(U) != n:
            continue
        ps = sorted(U)
        for p in {ps[0], ps[len(ps) // 2], ps[-1], random.choice(ps)}:
            eA, eB = exact(U, p, K)
            fA, fB, cK, v = formulas(U, p, K)
            count += 1
            if eA != fA or eB != fB:
                fails += 1; print("FAIL identity", K, n, sorted(U), p)
            slack = eB - (cK - (n + 1) * v)      # inequality (4): must be >= 0
            if slack < 0:
                fails += 1; print("FAIL inequality (4)", K, n, sorted(U), p)
            if min_slack is None or slack < min_slack[0]:
                min_slack = (slack, K, n)
    print(f"K={K:3d} n={n:2d}: done"); sys.stdout.flush()
print(f"{count} (U, p) checked at K = 50..331; smallest slack in (4): {float(min_slack[0]):.6f} at K={min_slack[1]}, n={min_slack[2]}")
print("LARGE-K CHECKS PASSED" if fails == 0 else f"{fails} FAILED")
