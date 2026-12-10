# Checks for the two-mark description of the same-target coupling.
# Part A: exhaustive comparison of the set-level coupling with the mark rule (small K, m).
# Part B: martingale and conditional variance of S = q - p, exact rationals.
# Part C: exact max E[T] over all (U, p, q) for small m as K grows (sparse linear solve).
# Part D: continuum (K = infinity) Monte Carlo of T / (m+1)^3 from several starts.
# Usage: python check_marks.py [A] [B] [C] [D]   (no argument = all parts)
import sys, itertools, random, bisect, time
from fractions import Fraction

OK = True
def check(cond, msg):
    global OK
    if not cond:
        OK = False
        print("FAIL:", msg)

# ---------- the chain on sets ----------
def step_set(A, y, eps, K):
    """One step of P_{K,|A|} from frozenset A with target y and direction eps (+1/-1)."""
    if y in A:
        return A
    x = y
    while True:
        x = (x + eps) % K
        if x in A:
            break
    return (A - {x}) | {y}

# ---------- the mark rule ----------
def step_marks(U, p, q, y, eps, K):
    """U frozenset of size m+1, marks p != q in U. Returns (U', p', q', coalesced)."""
    def nxt(V, x, e):
        z = x
        while True:
            z = (z + e) % K
            if z in V:
                return z
    if y in U:
        if y == p:
            u = nxt(U, p, eps)
            return (U, u, q, u == q)
        if y == q:
            u = nxt(U, q, eps)
            return (U, p, u, u == p)
        return (U, p, q, False)
    u1 = nxt(U, y, eps)
    U2 = (U - {u1}) | {y}
    if u1 == p:
        u2 = nxt(U, p, eps)
        return (U2, u2, q, u2 == q)
    if u1 == q:
        u2 = nxt(U, q, eps)
        return (U2, p, u2, u2 == p)
    return (U2, p, q, False)

def part_A():
    print("Part A: set-level coupling against the mark rule, all states and all (y, eps)")
    for (K, m) in [(6, 2), (7, 2), (7, 3), (8, 3), (9, 4), (10, 3), (9, 6), (11, 5)]:
        n = m + 1
        cnt = 0
        for Ut in itertools.combinations(range(K), n):
            U = frozenset(Ut)
            for p in Ut:
                for q in Ut:
                    if p == q:
                        continue
                    A, A2 = U - {p}, U - {q}
                    for y in range(K):
                        for eps in (1, -1):
                            B, B2 = step_set(A, y, eps, K), step_set(A2, y, eps, K)
                            U1, p1, q1, co = step_marks(U, p, q, y, eps, K)
                            cnt += 1
                            if co:
                                check(B == B2, "coalescence predicted but sets differ %s" % ((K, m, Ut, p, q, y, eps),))
                            else:
                                check(B != B2 and B == U1 - {p1} and B2 == U1 - {q1},
                                      "mark rule mismatch %s" % ((K, m, Ut, p, q, y, eps),))
                                # U evolves as the (m+1)-ball chain
                                check(U1 == step_set(U, y, eps, K), "U is not the (m+1)-chain %s" % ((K, m, Ut, y, eps),))
        print("  K=%d m=%d: %d (state, y, eps) triples compared" % (K, m, cnt))

def lifted_S(U, p, q, K):
    return (q - p) % K

def part_B():
    print("Part B: E[dS] = 0 and Var[dS] = formula, exact, all states")
    for (K, m) in [(6, 2), (7, 3), (8, 3), (9, 4), (10, 3), (10, 5)]:
        n = m + 1
        cnt = 0
        vmin = None
        for Ut in itertools.combinations(range(K), n):
            U = frozenset(Ut)
            srt = sorted(Ut)
            def nb(x):
                i = srt.index(x)
                return (x - srt[i - 1]) % K, (srt[(i + 1) % n] - x) % K   # D^-, D^+
            for p in Ut:
                for q in Ut:
                    if p == q:
                        continue
                    S = (q - p) % K
                    mean = Fraction(0); second = Fraction(0)
                    for y in range(K):
                        for eps in (1, -1):
                            U1, p1, q1, co = step_marks(U, p, q, y, eps, K)
                            if co:
                                # which end: a mark hopping in direction + onto the other from below gives 0 or K
                                # decide by the lifted displacement of the mark that moved
                                if p1 != p:      # p hopped by d (signed, lifted)
                                    d = ((p1 - p) % K) if eps == 1 else -((p - p1) % K)
                                    S1 = S - d
                                else:
                                    d = ((q1 - q) % K) if eps == 1 else -((q - q1) % K)
                                    S1 = S + d
                                check(S1 in (0, K), "coalescence not at an end %s" % ((K, m, Ut, p, q, y, eps, S1),))
                            else:
                                S1 = (q1 - p1) % K
                                check(0 < S1 < K, "S left (0,K)")
                                # a non-coalescing hop must agree with the lifted displacement
                                if p1 != p:
                                    d = ((p1 - p) % K) if eps == 1 else -((p - p1) % K)
                                    check(S1 == S - d, "lift mismatch p %s" % ((K, m, Ut, p, q, y, eps),))
                                elif q1 != q:
                                    d = ((q1 - q) % K) if eps == 1 else -((q - q1) % K)
                                    check(S1 == S + d, "lift mismatch q %s" % ((K, m, Ut, p, q, y, eps),))
                                else:
                                    check(S1 == S, "S moved without a hop")
                            mean += Fraction(S1 - S, 2 * K)
                            second += Fraction((S1 - S) ** 2, 2 * K)
                    a, b = nb(p); c, d2 = nb(q)
                    v = Fraction(a * b * (a + b) + c * d2 * (c + d2), 2 * K)
                    check(mean == 0, "S is not a martingale at %s" % ((K, m, Ut, p, q),))
                    check(second == v, "variance formula fails at %s: %s vs %s" % ((K, m, Ut, p, q), second, v))
                    vmin = v if vmin is None else min(vmin, v)
                    cnt += 1
        check(vmin >= Fraction(2, K), "v below 2/K")
        print("  K=%d m=%d: %d states, min v = %s (2/K = %s)" % (K, m, cnt, vmin, Fraction(2, K)))

# ---------- Part C: exact max E[T] ----------
def compositions(K, n):
    # all tuples of n positive integers summing to K
    for cuts in itertools.combinations(range(1, K), n - 1):
        prev = 0; out = []
        for c in cuts:
            out.append(c - prev); prev = c
        out.append(K - prev)
        yield tuple(out)

def solve_tau(K, m):
    """States: (gaps D_0..D_{n-1} starting at mark p = index 0, index j of mark q). Returns dict of results."""
    import numpy as np
    import scipy.sparse as sp
    import scipy.sparse.linalg as spl
    n = m + 1
    idx = {}
    states = []
    for D in compositions(K, n):
        for j in range(1, n):
            idx[(D, j)] = len(states); states.append((D, j))
    N = len(states)
    rows = []; cols = []; vals = []
    w = 1.0 / (2 * K)
    hold = np.zeros(N)
    def norm(D, ip, jq):
        # rotate so that p is index 0
        D2 = D[ip:] + D[:ip]
        return (tuple(D2), (jq - ip) % n)
    for s, (D, j) in enumerate(states):
        marks = {0: 'p', j: 'q'}
        acc = {}
        absorbed = 0.0
        def add(Dn, ip, jq):
            key = idx[norm(tuple(Dn), ip, jq)]
            acc[key] = acc.get(key, 0.0) + w
        # targets at U-points
        for k in range(n):
            for eps in (1, -1):
                if k in marks:
                    k2 = (k + eps) % n
                    if k2 in marks:
                        absorbed += w
                    else:
                        if marks[k] == 'p':
                            add(D, k2, j)
                        else:
                            add(D, 0, k2)
                else:
                    add(D, 0, j)
        # targets inside gap k at offset o
        for k in range(n):
            Dk = D[k]
            for o in range(1, Dk):
                # direction +: point k+1 moves to y
                k1 = (k + 1) % n
                Dn = list(D); Dn[k] = o; Dn[k1] = D[k1] + Dk - o
                if k1 in marks:
                    k2 = (k1 + 1) % n
                    if k2 in marks:
                        absorbed += w
                    elif marks[k1] == 'p':
                        add(Dn, k2, j)
                    else:
                        add(Dn, 0, k2)
                else:
                    add(Dn, 0, j)
                # direction -: point k moves to y
                km = (k - 1) % n
                Dn = list(D); Dn[km] = D[km] + o; Dn[k] = Dk - o
                if k in marks:
                    if km in marks:
                        absorbed += w
                    elif marks[k] == 'p':
                        add(Dn, km, j)
                    else:
                        add(Dn, 0, km)
                else:
                    add(Dn, 0, j)
        tot = absorbed + sum(acc.values())
        if abs(tot - 1.0) > 1e-9:
            check(False, "row sum %r at %r" % (tot, (D, j)))
        for c, v in acc.items():
            rows.append(s); cols.append(c); vals.append(-v)
        rows.append(s); cols.append(s); vals.append(1.0)
    M = sp.csr_matrix((vals, (rows, cols)), shape=(N, N))
    def solve(b):
        # iterative solve of (I - Q) x = b; the residual is checked explicitly afterwards
        x, info = spl.bicgstab(M, b, rtol=1e-12, atol=0.0, maxiter=20000)
        res = float(np.max(np.abs(M @ x - b)) / max(1.0, float(np.max(np.abs(b)))))
        if info != 0 or res > 1e-8:
            check(False, "bicgstab info=%r residual=%g at %r" % (info, res, (K, m)))
        return x
    tau = solve(np.ones(N))
    # identity check: E sum v = S0 (K - S0), solved the same way
    vvec = np.zeros(N); s0 = np.zeros(N)
    for s, (D, j) in enumerate(states):
        vvec[s] = (D[-1] * D[0] * (D[-1] + D[0]) + D[j - 1] * D[j] * (D[j - 1] + D[j])) / (2.0 * K)
        S0 = sum(D[:j]); s0[s] = S0 * (K - S0)
    g = solve(vvec)
    err = float(np.max(np.abs(g - s0)))
    imax = int(np.argmax(tau))
    # packed start, marks adjacent in the middle of the cluster: gaps all 1 except the one after the last point
    res = {"N": N, "taumax": float(tau[imax]), "argmax": states[imax], "idcheck": err}
    if K > n:
        # p at cluster index a, q = a+1; cluster points 0..n-1 at consecutive boxes; big gap after the last point
        a = (n - 2) // 2
        # gaps from p: p is cluster index a; points after it a+1..n-1 each at distance 1, then the big gap, then 0..a-1
        D = [1] * n
        D[n - 1 - a] = K - (n - 1)      # the gap after the cluster's last point, counted from p
        res["packed_mid"] = float(tau[idx[(tuple(D), 1)]])
    return res

def part_C():
    print("Part C: exact max over (U, p, q) of E[T]; bound K^3/8; n = m+1")
    plan = {2: [3, 4, 5, 6, 8, 12, 16, 24, 32, 48, 64],
            3: [4, 5, 6, 8, 10, 12, 16, 20, 24, 32, 40],
            4: [5, 6, 7, 8, 10, 12, 16, 20, 24],
            5: [6, 7, 8, 10, 12, 14, 16],
            6: [7, 8, 9, 10, 12, 14],
            7: [8, 9, 10, 12]}
    for m in sorted(plan):
        n = m + 1
        for K in plan[m]:
            t0 = time.time()
            r = solve_tau(K, m)
            check(r["taumax"] <= K ** 3 / 8.0 + 1e-6, "tau* above K^3/8 at %s" % ((K, m),))
            check(r["idcheck"] < 1e-6 * K * K, "identity E sum v = S0(K-S0) fails at %s: %g" % ((K, m), r["idcheck"]))
            if K == n:
                check(abs(r["taumax"] - (K // 2) * (K - K // 2) * K / 2.0) < 1e-6, "K = m+1 value")
            print("  m=%d K=%2d states=%6d  tau*=%10.3f  tau*/n^3=%7.4f  K^3/8=%9.1f  packed-mid=%s  argmax=%s  [%.1fs]" % (
                m, K, r["N"], r["taumax"], r["taumax"] / n ** 3, K ** 3 / 8.0,
                ("%.3f" % r["packed_mid"]) if "packed_mid" in r else "-", r["argmax"], time.time() - t0))
            sys.stdout.flush()

# ---------- Part D: continuum Monte Carlo ----------
def sim_T(pos, ip, jq, rng, tmax):
    """pos: sorted list of n points in [0,1); marks at indices ip != jq. Returns coalescence time (steps)."""
    n = len(pos)
    t = 0
    rnd = rng.random
    while t < tmax:
        t += 1
        y = rnd()
        if rnd() < 0.5:
            # direction +: first point to the right of y
            k = bisect.bisect_right(pos, y)
            if k == n:
                # wraps: index 0 moves to y and becomes the last point
                pos.pop(0); pos.append(y)
                # the moved point had index 0; a mark on it hops to old index 1 = new index 0
                if ip == 0:
                    if jq == 1: return t
                    ip = 0; jq -= 1
                elif jq == 0:
                    if ip == 1: return t
                    jq = 0; ip -= 1
                else:
                    ip -= 1; jq -= 1
            else:
                pos[k] = y
                if ip == k:
                    k2 = (k + 1) % n
                    if jq == k2: return t
                    ip = k2
                elif jq == k:
                    k2 = (k + 1) % n
                    if ip == k2: return t
                    jq = k2
        else:
            k = bisect.bisect_left(pos, y) - 1
            if k < 0:
                # wraps: last point moves to y and becomes the first point
                pos.pop(); pos.insert(0, y)
                last = n - 1
                # a mark on the moved point (old index n-1) hops to old index n-2 = new index n-1
                if ip == last:
                    if jq == n - 2: return t
                    ip = last; jq += 1
                elif jq == last:
                    if ip == n - 2: return t
                    jq = last; ip += 1
                else:
                    ip += 1; jq += 1
            else:
                pos[k] = y
                if ip == k:
                    k2 = (k - 1) % n
                    if jq == k2: return t
                    ip = k2
                elif jq == k:
                    k2 = (k - 1) % n
                    if ip == k2: return t
                    jq = k2
    return tmax

def part_D():
    print("Part D: continuum chain (K = infinity), n = m+1 points, T in units of n^3; mean, s.e., median, q90, q99, max")
    rng = random.Random(20261210)
    def starts(n):
        yield "equispaced, antipodal marks", (lambda: [i / n for i in range(n)]), 0, n // 2
        yield "stationary, antipodal indices", (lambda: sorted(rng.random() for _ in range(n))), 0, n // 2
        yield "packed, marks adjacent mid", (lambda: [0.5] * n), n // 2 - 1, n // 2
        yield "packed, marks at n/4, 3n/4", (lambda: [0.5] * n), n // 4, (3 * n) // 4
        yield "two clusters, marks buried", (lambda: [0.25] * (n // 2) + [0.75] * (n - n // 2)), n // 4, n // 2 + (n - n // 2) // 2
    budget = {5: 2000, 9: 2000, 17: 1000, 33: 400, 65: 120}
    for n in (5, 9, 17, 33, 65):
        for name, mk, ip, jq in starts(n):
            if ip == jq:
                continue
            t0 = time.time()
            R = budget[n]
            tmax = 400 * n ** 3
            Ts = []
            for _ in range(R):
                Ts.append(sim_T(mk(), ip, jq, rng, tmax))
            Ts.sort()
            mean = sum(Ts) / R
            var = sum((x - mean) ** 2 for x in Ts) / (R - 1)
            se = (var / R) ** 0.5
            c = float(n ** 3)
            check(Ts[-1] < tmax, "a run hit tmax")
            print("  n=%2d %-30s mean=%.4f +- %.4f  med=%.4f  q90=%.4f  q99=%.4f  max=%.4f  (R=%d, %.1fs)" % (
                n, name, mean / c, se / c, Ts[R // 2] / c, Ts[(9 * R) // 10] / c, Ts[(99 * R) // 100] / c, Ts[-1] / c,
                R, time.time() - t0))
            sys.stdout.flush()

if __name__ == "__main__":
    parts = [a.upper() for a in sys.argv[1:]] or ["A", "B", "C", "D"]
    if "A" in parts: part_A()
    if "B" in parts: part_B()
    if "C" in parts: part_C()
    if "D" in parts: part_D()
    print("ALL CHECKS PASSED" if OK else "SOME CHECKS FAILED")
