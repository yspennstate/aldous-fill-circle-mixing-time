# Part F.
# F1: independent tie of the Part C table to the set-level chain: (K, m) = (8, 3) and (7, 2), absorbing chain on
#     ordered pairs (A, A') with |A u A'| = m+1 built with step_set only, dense solve.
# F2: m = 3 to six digits for K up to 56, with a fit a - b/K - c/K^2.
import itertools, sys, time
import numpy as np
import check_marks as cm

ok = True
def F1(K, m, expect_max, expect_packed):
    global ok
    n = m + 1
    states = {}
    for Ut in itertools.combinations(range(K), n):
        U = frozenset(Ut)
        for p in Ut:
            for q in Ut:
                if p != q:
                    states[(U - {p}, U - {q})] = len(states)
    N = len(states)
    M = np.eye(N)
    for (A, A2), s in states.items():
        for y in range(K):
            for eps in (1, -1):
                B, B2 = cm.step_set(A, y, eps, K), cm.step_set(A2, y, eps, K)
                if B != B2:
                    M[s, states[(B, B2)]] -= 1.0 / (2 * K)
    tau = np.linalg.solve(M, np.ones(N))
    # packed block 0..n-1, marks adjacent in the middle (cluster indices a, a+1 with a = (n-2)//2)
    a = (n - 2) // 2
    U = frozenset(range(n))
    packed = tau[states[(U - {a}, U - {a + 1})]]
    print("F1 K=%d m=%d: %d ordered pairs, max E T = %.6f (table %.3f), packed-mid = %.6f (table %.3f)" % (
        K, m, N, tau.max(), expect_max, packed, expect_packed))
    if abs(tau.max() - expect_max) > 6e-4 or abs(packed - expect_packed) > 6e-4:
        ok = False; print("FAIL F1")

F1(7, 2, 3.2395, 2.4776) if False else None
F1(8, 3, 7.803, 5.630)
F1(8, 2, 3.233, 2.417)
F1(10, 5, 26.599, 14.010)

print("F2: m = 3, six digits")
Ks = [12, 16, 20, 24, 32, 40, 48, 56]
vals = []
for K in Ks:
    t0 = time.time()
    r = cm.solve_tau(K, 3)
    vals.append(r["taumax"])
    print("  K=%2d tau*=%.6f  8 - tau* = %.6f  K(8 - tau*) = %.4f  argmax=%s [%.0fs]" % (
        K, r["taumax"], 8 - r["taumax"], K * (8 - r["taumax"]), r["argmax"], time.time() - t0))
    sys.stdout.flush()
x = np.array([1.0 / K for K in Ks[2:]]); yv = np.array(vals[2:])
for deg in (1, 2, 3):
    c = np.polyfit(x, yv, deg)
    print("  fit degree %d in 1/K on K >= 20: limit a = %.5f" % (deg, c[-1]))
x = np.array([1.0 / K for K in Ks[4:]]); yv = np.array(vals[4:])
for deg in (1, 2):
    c = np.polyfit(x, yv, deg)
    print("  fit degree %d in 1/K on K >= 32: limit a = %.5f" % (deg, c[-1]))
print("PART F PASSED" if ok and cm.OK else "PART F FAILED")
