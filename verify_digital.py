"""
Boolean minimization / Karnaugh map (SOP & POS) - independent verification.

Algorithm under test (mirrors kmap.html): Quine-McCluskey prime implicants,
exact minimum cover by branch & bound (min literals, then min terms).

Independent references (no QM, no branch & bound):
  * prime implicants = maximal cubes among ALL 3^n cubes that cover no 0-cell
  * minimum cover   = exhaustive search over ALL subsets of the primes

Checks:
  (1) exhaustive: every 2-variable and 3-variable function with don't-cares
      (3^4 + 3^8 functions): prime set, optimal cost, number of optimal covers
  (2) 700 random 4-variable functions with don't-cares: same
  (3) SOP and POS evaluate equal to the truth table on every care cell
  (4) textbook functions with known answers
        sum m(1,3,7,11,15)+d(0,2,5) -> {A'B' + CD , A'D + CD} (tie)
        full adder carry = AB + AC + BC ; sum has no simplification
        sum m(0,2,8,10) = B'D' ; 4-var XOR needs 8 terms
  (5) K-map Gray-code layout: every minterm once, neighbours (incl. wrap) differ in 1 bit
  (6) term formatting <-> parsing round trip

Exit code 0 = all pass.
"""
import itertools, random, sys

fails = []


def check(name, ok, detail=""):
    print("  [%s] %s %s" % ("PASS" if ok else "FAIL", name, detail))
    if not ok:
        fails.append(name)


# ======================================================== algorithm under test
def pc(x):
    return bin(x).count("1")


def covers(pi, x):
    val, mask = pi
    return (x & ~mask) == val


def qm_primes(n, ones):
    """ones = care minterms + don't-cares.  Returns set of (val, mask)."""
    terms = {(v, 0) for v in ones}
    primes = set()
    while terms:
        used, nxt = set(), set()
        tl = sorted(terms)
        for i in range(len(tl)):
            for j in range(i + 1, len(tl)):
                (v1, m1), (v2, m2) = tl[i], tl[j]
                if m1 == m2:
                    d = v1 ^ v2
                    if d and (d & (d - 1)) == 0 and not (d & m1):
                        nxt.add((v1 & ~d, m1 | d))
                        used.add(tl[i]); used.add(tl[j])
        primes |= terms - used
        terms = nxt
    return primes


def lits(pi, n):
    return n - pc(pi[1])


def min_cover(n, primes, care):
    """exact: returns (cost, [sorted tuple of PIs, ...]) over all optimal covers"""
    care = sorted(care)
    if not care:
        return (0, 0), [()]
    prs = sorted(p for p in primes if any(covers(p, x) for x in care))
    best = [None]
    sols = set()

    def rec(chosen, uncovered, cl, ct):
        if best[0] is not None and (cl, ct) > best[0]:
            return
        if not uncovered:
            c = (cl, ct)
            if best[0] is None or c < best[0]:
                best[0] = c; sols.clear()
            if c == best[0]:
                sols.add(tuple(sorted(chosen)))
            return
        # branch on the most constrained minterm
        x = min(uncovered, key=lambda m: sum(1 for p in prs if covers(p, m)))
        for p in prs:
            if covers(p, x):
                rec(chosen + [p], {u for u in uncovered if not covers(p, u)}, cl + lits(p, n), ct + 1)

    rec([], set(care), 0, 0)
    return best[0], sorted(sols)


def minimize(n, ones, dcs):
    primes = qm_primes(n, set(ones) | set(dcs))
    cost, sols = min_cover(n, primes, set(ones))
    return primes, cost, sols


def sop_eval(cover, x):
    return int(any(covers(p, x) for p in cover))


def pos_cover(n, ones, dcs):
    full = set(range(1 << n))
    zeros = full - set(ones) - set(dcs)
    pr, cost, sols = minimize(n, zeros, dcs)       # minimise F'
    return cost, sols[0]


def pos_eval(cover_of_fprime, x):
    # F = AND over terms of F' of (complemented-literal sum) = NOT(any term true)
    return int(not any(covers(p, x) for p in cover_of_fprime))


VARS = "ABCD"


def fmt_term(pi, n):
    val, mask = pi
    if mask == (1 << n) - 1:
        return "1"
    s = ""
    for i in range(n):
        bit = 1 << (n - 1 - i)
        if not (mask & bit):
            s += VARS[i] + ("" if val & bit else "'")
    return s


def parse_term(s, n):
    if s == "1":
        return (0, (1 << n) - 1)
    val, mask = 0, (1 << n) - 1
    i = 0
    while i < len(s):
        v = VARS.index(s[i]); neg = i + 1 < len(s) and s[i + 1] == "'"
        bit = 1 << (n - 1 - v)
        mask &= ~bit
        if not neg:
            val |= bit
        i += 2 if neg else 1
    return (val, mask)


# ======================================================== independent references
def bf_primes(n, zeros):
    full = list(range(1 << n))
    cubes = []
    for mask in range(1 << n):
        for val in range(1 << n):
            if val & mask:
                continue
            cov = frozenset(x for x in full if (x & ~mask) == val)
            if not (cov & zeros):
                cubes.append(((val, mask), cov))
    prime = set()
    for p, c in cubes:
        if not any(c < c2 for _, c2 in cubes):
            prime.add(p)
    return prime


def bf_min_cover(n, primes, care):
    care = frozenset(care)
    if not care:
        return (0, 0), 1
    prs = sorted(p for p in primes if any(covers(p, x) for x in care))
    covs = [frozenset(x for x in care if covers(p, x)) for p in prs]
    best, cnt = None, 0
    for r in range(1, len(prs) + 1):
        for comb in itertools.combinations(range(len(prs)), r):
            u = frozenset().union(*[covs[i] for i in comb])
            if u >= care:
                c = (sum(lits(prs[i], n) for i in comb), r)
                if best is None or c < best:
                    best, cnt = c, 1
                elif c == best:
                    cnt += 1
    return best, cnt


def compare(n, ones, dcs):
    full = set(range(1 << n)); zeros = full - set(ones) - set(dcs)
    primes, cost, sols = minimize(n, ones, dcs)
    bfp = bf_primes(n, frozenset(zeros))
    bfc, bfn = bf_min_cover(n, bfp, ones)
    care_primes = {p for p in primes if any(covers(p, x) for x in ones)}
    bf_care = {p for p in bfp if any(covers(p, x) for x in ones)}
    ok = (primes == bfp and care_primes == bf_care and cost == bfc and len(sols) == bfn)
    # SOP and POS truth
    sop = sols[0]
    pcost, pcov = pos_cover(n, ones, dcs)
    for x in range(1 << n):
        if x in ones:
            ok = ok and sop_eval(sop, x) == 1 and pos_eval(pcov, x) == 1
        elif x not in dcs:
            ok = ok and sop_eval(sop, x) == 0 and pos_eval(pcov, x) == 0
    return ok


# ======================================================== (1) exhaustive 2 and 3 vars
print("=" * 66)
print("(1) exhaustive functions with don't-cares vs brute force")
for n in (2, 3):
    bad = 0
    N = 1 << n
    for assign in itertools.product((0, 1, 2), repeat=N):     # 0, 1, 2 = don't care
        ones = {i for i, v in enumerate(assign) if v == 1}
        dcs = {i for i, v in enumerate(assign) if v == 2}
        if not compare(n, ones, dcs):
            bad += 1
    check("%d variables: %d functions" % (n, 3 ** N), bad == 0, "(%d mismatches)" % bad)

# ======================================================== (2) random 4 vars
print("=" * 66)
print("(2) random 4-variable functions")
random.seed(20261130)
bad = 0; maxp = 0
for _ in range(700):
    p1 = random.choice([0.2, 0.4, 0.5, 0.7]); p2 = random.choice([0.0, 0.1, 0.25])
    ones, dcs = set(), set()
    for i in range(16):
        r = random.random()
        if r < p2: dcs.add(i)
        elif r < p2 + p1 * (1 - p2): ones.add(i)
    if not compare(4, ones, dcs):
        bad += 1
    maxp = max(maxp, len(qm_primes(4, ones | dcs)))
check("700 functions", bad == 0, "(%d mismatches, max #primes seen %d)" % (bad, maxp))

# ======================================================== (4) textbook
print("=" * 66)
print("(4) textbook functions")
primes, cost, sols = minimize(4, {1, 3, 7, 11, 15}, {0, 2, 5})
got = sorted(sorted(fmt_term(p, 4) for p in s) for s in sols)
check("m(1,3,7,11,15)+d(0,2,5)", cost == (4, 2) and got == [["A'B'", "CD"], ["A'D", "CD"]], "-> %s (cost %s)" % (got, cost))
primes, cost, sols = minimize(3, {3, 5, 6, 7}, set())
got = sorted(fmt_term(p, 3) for p in sols[0])
check("full adder carry m(3,5,6,7) = AB + AC + BC", cost == (6, 3) and len(sols) == 1 and got == ["AB", "AC", "BC"], "-> %s" % got)
primes, cost, sols = minimize(3, {1, 2, 4, 7}, set())
check("full adder sum m(1,2,4,7): no simplification", cost == (12, 4) and len(primes) == 4, "(cost %s)" % (cost,))
primes, cost, sols = minimize(4, {0, 2, 8, 10}, set())
check("m(0,2,8,10) = B'D'", [fmt_term(p, 4) for p in sols[0]] == ["B'D'"] and cost == (2, 1))
xor4 = {i for i in range(16) if pc(i) % 2 == 1}
primes, cost, sols = minimize(4, xor4, set())
check("4-variable XOR: 8 terms, 32 literals", cost == (32, 8) and len(primes) == 8)
primes, cost, sols = minimize(4, {0, 2, 3, 5, 6, 7, 8, 9}, set(range(10, 16)))
got = sorted(fmt_term(p, 4) for p in sols[0])
check("7-segment a (BCD, 10..15 don't care) = A + C + BD + B'D'", cost == (6, 4) and len(sols) == 1 and got == ["A", "B'D'", "BD", "C"], "-> %s" % got)
primes, cost, sols = minimize(3, set(range(8)), set())
check("all ones: F = 1", [fmt_term(p, 3) for p in sols[0]] == ["1"] and cost == (0, 1))
primes, cost, sols = minimize(3, set(), set())
check("all zeros: F = 0 (empty cover)", sols == [()] and cost == (0, 0))
primes, cost, sols = minimize(3, set(), {1, 5})
check("only don't-cares: F = 0", sols == [()] and cost == (0, 0))
primes, cost, sols = minimize(4, {0, 1, 2, 5, 6, 7, 8, 9, 10, 14}, set())
bf = bf_min_cover(4, bf_primes(4, frozenset(set(range(16)) - {0, 1, 2, 5, 6, 7, 8, 9, 10, 14})), {0, 1, 2, 5, 6, 7, 8, 9, 10, 14})
check("m(0,1,2,5,6,7,8,9,10,14)", cost == bf[0] and len(sols) == bf[1], "(cost %s, %d optimal covers)" % (cost, len(sols)))

# ======================================================== (5) K-map layout
print("=" * 66)
print("(5) K-map Gray layout")
def layout(n):
    g2 = [0, 1, 3, 2]
    if n == 2: rows, cols, cb = [0, 1], [0, 1], 1
    elif n == 3: rows, cols, cb = [0, 1], g2, 2
    else: rows, cols, cb = g2, g2, 2
    return [[(r << cb) | c for c in cols] for r in rows]
for n in (2, 3, 4):
    L = layout(n); R, C = len(L), len(L[0])
    flat = sorted(v for row in L for v in row)
    ok = flat == list(range(1 << n))
    for r in range(R):
        for c in range(C):
            for dr, dc in ((0, 1), (1, 0)):
                if (dr == 1 and R == 1) or (dc == 1 and C == 1):
                    continue
                r2, c2 = (r + dr) % R, (c + dc) % C
                if (r2, c2) != (r, c):
                    ok = ok and pc(L[r][c] ^ L[r2][c2]) == 1
    check("%d variables (%dx%d)" % (n, R, C), ok)

# ======================================================== (6) formatting
print("=" * 66)
print("(6) term formatting round trip")
bad = 0
for n in (2, 3, 4):
    for mask in range(1 << n):
        for val in range(1 << n):
            if val & mask: continue
            if parse_term(fmt_term((val, mask), n), n) != (val, mask): bad += 1
check("all cubes for n=2,3,4", bad == 0, "(%d failures)" % bad)

print("=" * 66)
if fails:
    print("FAILED:", ", ".join(fails))
    sys.exit(1)
print("ALL PASS")
sys.exit(0)
