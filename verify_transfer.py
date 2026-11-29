"""
Transfer function / Bode / step response (RC and series RLC) - independent verification.

Checks (must match transfer.html):
  (1) H(s) polynomial form vs DIRECT impedance (voltage divider) at jw,
      for all 6 topologies, 5 damping regimes, 25 frequencies
  (2) poles = eigenvalues of the circuit state matrix A (closed form 2x2),
      zeros = roots of N(s); D(p)=0 residual
  (3) standard-form invariants: w0=1/sqrt(LC), zeta=(R/2)sqrt(C/L), Q=1/(2 zeta);
      |H(j w0)| = Q (LPF/HPF), 1 (BPF), 0 (notch); phase -90/+90/0
  (4) step response: RK4 of the CIRCUIT ODE (vC, iL) vs analytic Laplace
      inversion (partial fractions, own implementation incl. critical damping)
  (5) LPF overshoot Mp = exp(-pi zeta/sqrt(1-zeta^2)) and peak time pi/wd,
      measured from the numeric step; initial/final value theorems
  (6) BPF: -3 dB band edges found numerically -> bandwidth = w0/Q, geometric
      mean of the edges = w0
  (7) first order: wc = 1/RC, |H|=1/sqrt2 and phase -/+45 deg at wc,
      -20 dB/dec asymptote, 1st-order step 1-exp(-t/tau)
  (8) Bode straight-line asymptote vs exact: error bound far from corners
  (9) steady state: sinusoidal response of the ODE started at the phasor
      solution stays on |H| sin(wt + arg H)

Exit code 0 = all pass.
"""
import cmath, math, sys

fails = []


def check(name, ok, detail=""):
    print("  [%s] %s %s" % ("PASS" if ok else "FAIL", name, detail))
    if not ok:
        fails.append(name)


# ---------------------------------------------------------------- circuits
TOPOS = ["rc_lp", "rc_hp", "rlc_lp", "rlc_bp", "rlc_hp", "rlc_notch"]


def coeffs(topo, R, L, C):
    """N=[n2,n1,n0], D=[d2,d1,d0] (descending powers of s)"""
    if topo == "rc_lp":    return [0, 0, 1],        [0, R * C, 1]
    if topo == "rc_hp":    return [0, R * C, 0],    [0, R * C, 1]
    D = [L * C, R * C, 1]
    if topo == "rlc_lp":   return [0, 0, 1], D
    if topo == "rlc_bp":   return [0, R * C, 0], D
    if topo == "rlc_hp":   return [L * C, 0, 0], D
    if topo == "rlc_notch": return [L * C, 0, 1], D
    raise ValueError(topo)


def H_poly(topo, R, L, C, w):
    s = 1j * w
    N, D = coeffs(topo, R, L, C)
    return (N[0] * s * s + N[1] * s + N[2]) / (D[0] * s * s + D[1] * s + D[2])


def H_direct(topo, R, L, C, w):
    """voltage divider with complex impedances (no polynomial involved)"""
    Zr, Zl, Zc = R, 1j * w * L, 1.0 / (1j * w * C)
    if topo == "rc_lp":  return Zc / (Zr + Zc)
    if topo == "rc_hp":  return Zr / (Zr + Zc)
    Z = Zr + Zl + Zc
    if topo == "rlc_lp":    return Zc / Z
    if topo == "rlc_bp":    return Zr / Z
    if topo == "rlc_hp":    return Zl / Z
    if topo == "rlc_notch": return (Zl + Zc) / Z


L0, C0 = 10e-3, 1e-6          # w0 = 1e4 rad/s, Z0 = 100 ohm
W0 = 1.0 / math.sqrt(L0 * C0)
Z0 = math.sqrt(L0 / C0)
ZETAS = [0.05, 0.2, 1.0 / math.sqrt(2.0), 1.0, 2.5]
def R_of(zeta): return 2.0 * zeta * Z0     # zeta = R/(2 Z0)


# ---------------------------------------------------------------- (1)
print("=" * 66)
print("(1) H(s) polynomial vs direct impedance divider")
for topo in TOPOS:
    worst = 0.0
    cases = [(R_of(z), L0, C0) for z in ZETAS] if topo.startswith("rlc") else \
            [(1000.0, 0.0, 0.1e-6), (47.0, 0.0, 2.2e-6)]
    for R, L, C in cases:
        for k in range(25):
            w = 10 ** (math.log10(W0) - 2.0 + 4.0 * k / 24.0)
            a, b = H_poly(topo, R, L, C, w), H_direct(topo, R, L, C, w)
            worst = max(worst, abs(a - b) / max(abs(b), 1.0))   # |H|<=1 scale: absolute near zeros
    check(topo, worst < 1e-9, "max err (rel., floor |H|=1) %.2e" % worst)


# ---------------------------------------------------------------- (2)
print("=" * 66)
print("(2) poles = eig(A), zeros = roots(N)")


def eig2(A):
    (a, b), (c, d) = A
    tr, det = a + d, a * d - b * c
    disc = cmath.sqrt(tr * tr / 4.0 - det)
    return sorted([tr / 2.0 + disc, tr / 2.0 - disc], key=lambda z: (z.real, z.imag))


def roots_poly(c):
    c = list(c)
    while c and c[0] == 0:
        c.pop(0)
    r = []
    while len(c) > 1 and c[-1] == 0:
        c.pop(); r.append(0j)
    if len(c) == 2:
        r.append(complex(-c[1] / c[0]))
    elif len(c) == 3:
        A, B, Cc = c
        disc = cmath.sqrt(complex(B * B - 4 * A * Cc))
        r += [(-B + disc) / (2 * A), (-B - disc) / (2 * A)]
    return sorted(r, key=lambda z: (z.real, z.imag))


for z in ZETAS:
    R = R_of(z)
    A = [[0.0, 1.0 / C0], [-1.0 / L0, -R / L0]]          # x = (vC, iL)
    ev = eig2(A)
    pol = roots_poly(coeffs("rlc_lp", R, L0, C0)[1])
    ok = all(abs(p - e) < 1e-6 * max(1, abs(e)) for p, e in zip(pol, ev))
    # D(p)=0
    Dc = coeffs("rlc_lp", R, L0, C0)[1]
    res = max(abs(Dc[0] * p * p + Dc[1] * p + Dc[2]) /
              (abs(Dc[0]) * abs(p) ** 2 + abs(Dc[1]) * abs(p) + abs(Dc[2])) for p in pol)
    # critical damping: double root -> eigenvalues are only sqrt(eps)-accurate
    crit = abs(z - 1.0) < 1e-9
    tol = 2e-3 if crit else 1e-6
    ok = all(abs(p - e) < tol * abs(e) for p, e in zip(pol, ev))
    check("zeta=%.4f eig(A) vs roots(D)" % z, ok and res < (1e-6 if crit else 1e-9),
          "poles=%s resid=%.1e" % ([("%.1f%+.1fj" % (p.real, p.imag)) for p in pol], res))
for topo, Z in [("rlc_notch", [1j * W0, -1j * W0]), ("rlc_hp", [0j, 0j]), ("rlc_bp", [0j]), ("rlc_lp", [])]:
    zr = roots_poly(coeffs(topo, R_of(0.2), L0, C0)[0])
    ok = len(zr) == len(Z) and all(min(abs(a - b) for b in Z) < 1e-6 * W0 for a in zr)
    check("zeros of %s" % topo, ok, str([("%.0f%+.0fj" % (a.real, a.imag)) for a in zr]))


# ---------------------------------------------------------------- (3)
print("=" * 66)
print("(3) standard-form invariants")
for z in ZETAS:
    R = R_of(z)
    zeta_f = (R / 2.0) * math.sqrt(C0 / L0)
    Q = 1.0 / (2.0 * zeta_f)
    check("zeta, Q from R,L,C (zeta=%.4f)" % z, abs(zeta_f - z) < 1e-12 and abs(Q - 1 / (2 * z)) < 1e-9,
          "Q=%.4f" % Q)
    lp = H_direct("rlc_lp", R, L0, C0, W0)
    bp = H_direct("rlc_bp", R, L0, C0, W0)
    hp = H_direct("rlc_hp", R, L0, C0, W0)
    nt = H_direct("rlc_notch", R, L0, C0, W0)
    ok = (abs(abs(lp) - Q) < 1e-9 and abs(math.degrees(cmath.phase(lp)) + 90) < 1e-6 and
          abs(abs(bp) - 1) < 1e-9 and abs(cmath.phase(bp)) < 1e-9 and
          abs(abs(hp) - Q) < 1e-9 and abs(math.degrees(cmath.phase(hp)) - 90) < 1e-6 and
          abs(nt) < 1e-9 * max(1, Q))
    check("|H(jw0)|: LPF=Q, BPF=1, HPF=Q, notch=0 (zeta=%.4f)" % z, ok)
check("w0 = 1e4 rad/s", abs(W0 - 1e4) < 1e-6, "(f0 = %.2f Hz)" % (W0 / (2 * math.pi)))


# ---------------------------------------------------------------- (4)
print("=" * 66)
print("(4) step response: RK4 of circuit ODE vs analytic Laplace inversion")


def out_map(topo, R, x, u):
    """output from state x=(vC, iL) [RC: x=(vC,)] and input u"""
    if topo == "rc_lp":  return x[0]
    if topo == "rc_hp":  return u - x[0]
    vC, i = x
    if topo == "rlc_lp":    return vC
    if topo == "rlc_bp":    return R * i
    if topo == "rlc_hp":    return u - R * i - vC
    if topo == "rlc_notch": return u - R * i


def deriv(topo, R, L, C, x, u):
    if topo.startswith("rc"):
        return [(u - x[0]) / (R * C)]
    vC, i = x
    return [i / C, (u - R * i - vC) / L]


def step_rk4(topo, R, L, C, T, n, u=lambda t: 1.0, x0=None):
    x = list(x0) if x0 else ([0.0] if topo.startswith("rc") else [0.0, 0.0])
    h = T / n
    ts, ys = [0.0], [out_map(topo, R, x, u(0.0))]
    for k in range(n):
        t = k * h
        k1 = deriv(topo, R, L, C, x, u(t))
        k2 = deriv(topo, R, L, C, [a + 0.5 * h * b for a, b in zip(x, k1)], u(t + 0.5 * h))
        k3 = deriv(topo, R, L, C, [a + 0.5 * h * b for a, b in zip(x, k2)], u(t + 0.5 * h))
        k4 = deriv(topo, R, L, C, [a + h * b for a, b in zip(x, k3)], u(t + h))
        x = [a + h / 6.0 * (b + 2 * c + 2 * d + e) for a, b, c, d, e in zip(x, k1, k2, k3, k4)]
        ts.append((k + 1) * h)
        ys.append(out_map(topo, R, x, u((k + 1) * h)))
    return ts, ys


def step_analytic(topo, R, L, C, t):
    """y(t) = L^-1 { N(s) / (s D(s)) } by partial fractions (own implementation)."""
    N, D = coeffs(topo, R, L, C)
    # strip D to degree
    while D and D[0] == 0:
        D = D[1:]
    n2 = [0] * (3 - len(N)) + list(N)
    Nn = lambda s: n2[0] * s * s + n2[1] * s + n2[2]
    dN = lambda s: 2 * n2[0] * s + n2[1]
    if len(D) == 2:                       # a1 s + a0 -> pole p=-a0/a1
        a1, a0 = D
        p = -a0 / a1
        # Y = N/(s a1 (s-p)); N has degree<=1 here
        A = Nn(0) / (a1 * (0 - p))
        B = Nn(p) / (a1 * p)
        # degree of N might be 1 (HP): then there is a direct term handled by residues
        return (A + B * cmath.exp(p * t)).real
    a2, a1, a0 = D
    disc = a1 * a1 - 4 * a2 * a0
    if abs(disc) < 1e-9 * a1 * a1:        # critical damping: double pole
        p = -a1 / (2 * a2)
        A = Nn(0) / (a2 * p * p)
        Cc = Nn(p) / (a2 * p)
        Bc = (dN(p) * p - Nn(p)) / (a2 * p * p)
        return (A + Bc * math.exp(p * t) + Cc * t * math.exp(p * t))
    sq = cmath.sqrt(disc)
    p1, p2 = (-a1 + sq) / (2 * a2), (-a1 - sq) / (2 * a2)
    A = Nn(0) / (a2 * p1 * p2)
    B1 = Nn(p1) / (a2 * p1 * (p1 - p2))
    B2 = Nn(p2) / (a2 * p2 * (p2 - p1))
    return (A + B1 * cmath.exp(p1 * t) + B2 * cmath.exp(p2 * t)).real


for topo in ["rlc_lp", "rlc_bp", "rlc_hp", "rlc_notch"]:
    for z in ZETAS:
        R = R_of(z)
        sigma = min(-p.real for p in roots_poly(coeffs(topo, R, L0, C0)[1]))
        T = min(6.0 / sigma, 4e-2)
        n = 40000
        ts, ys = step_rk4(topo, R, L0, C0, T, n)
        worst = 0.0
        for k in range(0, n + 1, 400):
            worst = max(worst, abs(ys[k] - step_analytic(topo, R, L0, C0, ts[k])))
        check("%s zeta=%.4f" % (topo, z), worst < 2e-5, "max |RK4 - analytic| = %.2e" % worst)
for topo, R, C in [("rc_lp", 1000.0, 0.1e-6), ("rc_hp", 1000.0, 0.1e-6)]:
    tau = R * C
    ts, ys = step_rk4(topo, R, 0.0, C, 6 * tau, 6000)
    worst = max(abs(ys[k] - step_analytic(topo, R, 0.0, C, ts[k])) for k in range(0, 6001, 100))
    ref = (lambda t: 1 - math.exp(-t / tau)) if topo == "rc_lp" else (lambda t: math.exp(-t / tau))
    w2 = max(abs(ys[k] - ref(ts[k])) for k in range(0, 6001, 100))
    check(topo, worst < 1e-6 and w2 < 1e-6, "vs analytic %.1e, vs 1-e^(-t/tau) %.1e" % (worst, w2))


# ---------------------------------------------------------------- (5)
print("=" * 66)
print("(5) LPF overshoot / peak time, initial & final value")
for z in (0.05, 0.2, 1 / math.sqrt(2)):
    R = R_of(z)
    wd = W0 * math.sqrt(1 - z * z)
    Mp_f = math.exp(-math.pi * z / math.sqrt(1 - z * z))
    tp_f = math.pi / wd
    T = 8.0 * math.pi / wd if z > 0.1 else 3 * math.pi / wd
    n = 60000
    ts, ys = step_rk4("rlc_lp", R, L0, C0, T, n)
    ymax = max(ys); kp = ys.index(ymax)
    Mp_n, tp_n = ymax - 1.0, ts[kp]
    ok = abs(Mp_n - Mp_f) < 2e-4 and abs(tp_n - tp_f) / tp_f < 2e-3
    check("zeta=%.4f" % z, ok, "Mp num=%.5f cf=%.5f  tp num=%.4e cf=%.4e" % (Mp_n, Mp_f, tp_n, tp_f))
for topo in TOPOS:
    cases = [(R_of(0.3), L0, C0)] if topo.startswith("rlc") else [(1000.0, 0.0, 0.1e-6)]
    R, L, C = cases[0]
    Hinf = H_poly(topo, R, L, C, 1e12 * W0)
    H0 = H_poly(topo, R, L, C, 1e-12 * W0)
    ts, ys = step_rk4(topo, R, L, C, 40.0 / (R / (2 * L) if topo.startswith("rlc") else 1 / (R * C)),
                      200000)
    check("%s y(0+)=H(inf), y(inf)=H(0)" % topo,
          abs(ys[0] - Hinf.real) < 1e-6 and abs(ys[-1] - H0.real) < 1e-6,
          "y0=%.4f Hinf=%.4f yend=%.4f H0=%.4f" % (ys[0], Hinf.real, ys[-1], H0.real))


# ---------------------------------------------------------------- (6)
print("=" * 66)
print("(6) BPF -3 dB bandwidth = w0/Q")
for z in (0.05, 0.2, 0.5):
    R = R_of(z)
    Q = 1 / (2 * z)
    mag = lambda w: abs(H_direct("rlc_bp", R, L0, C0, w))
    def bisect(lo, hi, f):
        for _ in range(200):
            mid = 0.5 * (lo + hi)
            if (f(lo) > 0) == (f(mid) > 0): lo = mid
            else: hi = mid
        return 0.5 * (lo + hi)
    g = lambda w: mag(w) - 1 / math.sqrt(2)
    w1 = bisect(W0 * 0.01, W0, g)
    w2 = bisect(W0, W0 * 100, g)
    bw, gm = w2 - w1, math.sqrt(w1 * w2)
    check("zeta=%.2f" % z, abs(bw - W0 / Q) / (W0 / Q) < 1e-9 and abs(gm - W0) / W0 < 1e-9,
          "BW=%.2f vs w0/Q=%.2f, sqrt(w1 w2)=%.2f" % (bw, W0 / Q, gm))


# ---------------------------------------------------------------- (7)
print("=" * 66)
print("(7) first order")
R, C = 1000.0, 0.1e-6
wc = 1.0 / (R * C)
lp, hp = H_direct("rc_lp", R, 0, C, wc), H_direct("rc_hp", R, 0, C, wc)
check("wc = 1/RC = 1e4", abs(wc - 1e4) < 1e-6)
check("|H(jwc)| = 1/sqrt2 (-3.0103 dB)",
      abs(abs(lp) - 1 / math.sqrt(2)) < 1e-12 and abs(20 * math.log10(abs(lp)) + 3.0103) < 1e-4)
check("phase -45 (LPF) / +45 (HPF)",
      abs(math.degrees(cmath.phase(lp)) + 45) < 1e-9 and abs(math.degrees(cmath.phase(hp)) - 45) < 1e-9)
slope = 20 * math.log10(abs(H_direct("rc_lp", R, 0, C, 1000 * wc)) / abs(H_direct("rc_lp", R, 0, C, 100 * wc)))
check("-20 dB/dec above wc", abs(slope + 20) < 0.01, "(%.4f dB)" % slope)


# ---------------------------------------------------------------- (8)
print("=" * 66)
print("(8) Bode straight-line asymptote vs exact")


def asym_db(topo, R, L, C, w):
    N, D = coeffs(topo, R, L, C)
    low = lambda c: next(v for v in reversed(c) if v != 0)
    # powers: index from the end is the power of s
    pw = lambda c: next(i for i, v in enumerate(reversed(c)) if v != 0)
    kk = pw(N) - pw(D)
    K0 = abs(low(N) / low(D))
    db = 20 * math.log10(K0) + 20 * kk * math.log10(w)
    for r in roots_poly(N):
        if abs(r) > 0: db += 20 * math.log10(max(1.0, w / abs(r)))
    for r in roots_poly(D):
        if abs(r) > 0: db -= 20 * math.log10(max(1.0, w / abs(r)))
    return db


for topo in TOPOS:
    cases = [(R_of(0.707), L0, C0)] if topo.startswith("rlc") else [(1000.0, 0.0, 0.1e-6)]
    R, L, C = cases[0]
    wref = W0 if topo.startswith("rlc") else 1 / (R * C)
    worst = 0.0
    for wf in (0.01, 0.03, 0.1, 10, 30, 100):
        w = wf * wref
        ex = 20 * math.log10(max(abs(H_direct(topo, R, L, C, w)), 1e-30))
        worst = max(worst, abs(ex - asym_db(topo, R, L, C, w)))
    # at a decade from the corner the straight-line error of these cases is < 0.5 dB
    check(topo, worst < 0.5, "max |exact - asym| at 0.01..100 w_ref = %.3f dB" % worst)


# ---------------------------------------------------------------- (9)
print("=" * 66)
print("(9) steady-state sinusoid (ODE started on the phasor solution)")
for topo in TOPOS:
    zs = ZETAS if topo.startswith("rlc") else [None]
    for z in zs:
        if z is None: R, L, C = 1000.0, 0.0, 0.1e-6
        else:         R, L, C = R_of(z), L0, C0
        wref = W0 if topo.startswith("rlc") else 1 / (R * C)
        w = 0.7 * wref
        s = 1j * w
        if topo.startswith("rlc"):
            I = 1.0 / (R + s * L + 1.0 / (s * C))
            Vc = I / (s * C)
            x0 = [Vc.imag, I.imag]                    # u = sin(wt) -> Im{e^{jwt}}
        else:
            Vc = (1.0 / (s * C)) / (R + 1.0 / (s * C))
            x0 = [Vc.imag]
        T = 4 * 2 * math.pi / w
        n = 6400
        ts, ys = step_rk4(topo, R, L, C, T, n, u=lambda t, w=w: math.sin(w * t), x0=x0)
        Hjw = H_poly(topo, R, L, C, w)
        err = max(abs(ys[k] - (Hjw * cmath.exp(1j * w * ts[k])).imag) for k in range(0, n + 1, 10))
        check("%s%s" % (topo, "" if z is None else " zeta=%.4f" % z), err < 1e-6, "max err %.2e" % err)

print("=" * 66)
if fails:
    print("FAILED:", ", ".join(fails))
    sys.exit(1)
print("ALL PASS")
sys.exit(0)
