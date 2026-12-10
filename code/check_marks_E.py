# Part E: the one-mark chain (U, p) has the uniform law as a stationary law (every state has
# exactly 2K incoming (state, y, eps) triples), and Parts A, B for m = 1.
import itertools, sys
from fractions import Fraction
import check_marks as cm

ok = True
for (K, m) in [(5, 1), (6, 2), (7, 2), (7, 3), (8, 3), (9, 4), (10, 3), (10, 6), (11, 5)]:
    n = m + 1
    indeg = {}
    cnt = 0
    for Ut in itertools.combinations(range(K), n):
        U = frozenset(Ut)
        for p in Ut:
            # use a dummy second mark far from the action: run the one-mark rule directly
            for y in range(K):
                for eps in (1, -1):
                    if y in U:
                        if y == p:
                            z = p
                            while True:
                                z = (z + eps) % K
                                if z in U: break
                            new = (U, z)
                        else:
                            new = (U, p)
                    else:
                        z = y
                        while True:
                            z = (z + eps) % K
                            if z in U: break
                        U2 = (U - {z}) | {y}
                        if z == p:
                            w = p
                            while True:
                                w = (w + eps) % K
                                if w in U: break
                            new = (U2, w)
                        else:
                            new = (U2, p)
                    # the hole chain: A = U - p must be one step of P_{K,m} from the old A
                    if cm.step_set(U - {p}, y, eps, K) != new[0] - {new[1]}:
                        ok = False; print("FAIL hole chain", K, m, Ut, p, y, eps)
                    indeg[new] = indeg.get(new, 0) + 1
                    cnt += 1
    bad = [s for s, d in indeg.items() if d != 2 * K]
    nstates = sum(1 for _ in itertools.combinations(range(K), n)) * n
    if bad or len(indeg) != nstates:
        ok = False; print("FAIL in-degree", K, m, len(bad), len(indeg), nstates)
    print("K=%d m=%d: %d states, every in-degree = 2K = %d: %s" % (K, m, nstates, 2 * K, not bad and len(indeg) == nstates))

# m = 1 through the two-mark rule
for K in (4, 5, 7):
    for p in range(K):
        for q in range(K):
            if p == q: continue
            U = frozenset((p, q))
            for y in range(K):
                for eps in (1, -1):
                    U1, p1, q1, co = cm.step_marks(U, p, q, y, eps, K)
                    B, B2 = cm.step_set(U - {p}, y, eps, K), cm.step_set(U - {q}, y, eps, K)
                    if not co or B != B2:
                        ok = False; print("FAIL m=1", K, p, q, y, eps)
    print("K=%d m=1: every step coalesces: True" % K)
print("PART E PASSED" if ok else "PART E FAILED")
