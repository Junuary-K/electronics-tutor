"""
Phasors and impedance matching (maximum power transfer) - independent verification.

Series loop:  Vs (rms, phase 0) - Zs = Rs + jXs - ZL = RL + jXL.

Checks (must match phasor-match.html):
  (1) mesh equation solved as a REAL 2x2 system vs complex division;
      V_L = I*ZL vs voltage divider Vs*ZL/(Zs+ZL); KVL closure
  (2) Tellegen balance:  Re(Vs I*) = I^2 (Rs+RL),  Im(Vs I*) = I^2 (Xs+XL);
      S_L^2 = P^2 + Q^2,  pf = RL/|ZL|
  (3) TIME DOMAIN: P = mean[v_L(t) i(t)],  Q = -mean[v_L(t) i(t - T/4)]
      by numeric integration over one period
  (4) element laws in the time domain (v = R i, v = L di/dt, v = (1/C) int i dt)
      reproduce the phasor voltages and KVL  vs(t) = sum of element voltages
  (5) maximum power transfer found by NUMERIC SEARCH (golden section, no formula):
        XL fixed -> RL* = |Zs + jXL|;  RL fixed -> XL* = -Xs;
        global -> ZL = Zs*, P_max = V^2/(4 Rs);  random sampling never exceeds P_max
  (6) efficiency eta = RL/(Rs+RL) = P_L/P_src; eta = 50 % at the conjugate match
  (7) textbook numbers (Zs = 4+j3, V = 100 V rms)

Exit code 0 = all pass.
"""
import cmath, math, random, sys

fails = []


def check(name, ok, detail=""):
    print("  [%s] %s %s" % ("PASS" if ok else "FAIL", name, detail))
    if not ok:
        fails.append(name)


# (V rms, Rs, Xs, RL, XL, f)
CASES = [
    (100.0, 4.0, 3.0, 8.0, 0.0, 60.0),
    (100.0, 4.0, 3.0, 4.0, -3.0, 60.0),     # conjugate match
    (100.0, 4.0, 3.0, 6.0, -10.0, 60.0),    # capacitive load
    (230.0, 50.0, 0.0, 200.0, 0.0, 1e3),    # resistive 50 ohm source
    (12.0, 0.5, -20.0, 30.0, 45.0, 1e5),    # capacitive source, inductive load
    (5.0, 75.0, 40.0, 75.0, -40.0, 1e6),
]


def solve(V, Rs, Xs, RL, XL):
    # real 2x2 for (a+jb)(R+jX) = V:  R a - X b = V,  X a + R b = 0
    R, X = Rs + RL, Xs + XL
    det = R * R + X * X
    a = V * R / det
    b = -V * X / det
    return complex(a, b)


def P_of(V, Rs, Xs, RL, XL):
    return V * V * RL / ((Rs + RL) ** 2 + (Xs + XL) ** 2)


# ------------------------------------------------------------------ (1)
print("=" * 66)
print("(1) mesh equation (real 2x2) vs complex division; divider; KVL")
for V, Rs, Xs, RL, XL, f in CASES:
    Zs, ZL = complex(Rs, Xs), complex(RL, XL)
    I1 = solve(V, Rs, Xs, RL, XL)
    I2 = V / (Zs + ZL)
    VL1, VL2 = I1 * ZL, V * ZL / (Zs + ZL)
    kvl = abs(V - I1 * Zs - VL1)
    ok = abs(I1 - I2) < 1e-12 * abs(I2) and abs(VL1 - VL2) < 1e-12 * abs(VL2) and kvl < 1e-12 * V
    check("Zs=%g%+gj ZL=%g%+gj" % (Rs, Xs, RL, XL), ok, "I=%.4f<%.2f deg" % (abs(I2), math.degrees(cmath.phase(I2))))

# ------------------------------------------------------------------ (2)
print("=" * 66)
print("(2) Tellegen balance, power triangle")
for V, Rs, Xs, RL, XL, f in CASES:
    Zs, ZL = complex(Rs, Xs), complex(RL, XL)
    I = V / (Zs + ZL); VL = I * ZL
    Ssrc = V * I.conjugate()
    SL = VL * I.conjugate()
    I2 = abs(I) ** 2
    ok = (abs(Ssrc.real - I2 * (Rs + RL)) < 1e-9 * abs(Ssrc) and
          abs(Ssrc.imag - I2 * (Xs + XL)) < 1e-9 * abs(Ssrc) and
          abs(SL.real - I2 * RL) < 1e-9 * abs(SL) and abs(SL.imag - I2 * XL) < 1e-9 * abs(SL) and
          abs(abs(SL) ** 2 - SL.real ** 2 - SL.imag ** 2) < 1e-6 * abs(SL) ** 2 and
          abs(SL.real / abs(SL) - RL / abs(ZL)) < 1e-12)
    check("P_src=%.3f W  P_L=%.3f W  Q_L=%.3f var  pf=%.4f" % (Ssrc.real, SL.real, SL.imag, SL.real / abs(SL)), ok)

# ------------------------------------------------------------------ (3)
print("=" * 66)
print("(3) time-domain power: mean(v i) and quarter-period-delay quadrature")
N = 20000
for V, Rs, Xs, RL, XL, f in CASES:
    Zs, ZL = complex(Rs, Xs), complex(RL, XL)
    I = V / (Zs + ZL); VL = I * ZL
    w = 2 * math.pi * f; T = 1.0 / f
    v = lambda t: math.sqrt(2) * abs(VL) * math.cos(w * t + cmath.phase(VL))
    i = lambda t: math.sqrt(2) * abs(I) * math.cos(w * t + cmath.phase(I))
    P_num = sum(v(T * k / N) * i(T * k / N) for k in range(N)) / N
    Q_num = -sum(v(T * k / N) * i(T * k / N - T / 4) for k in range(N)) / N
    P_f, Q_f = abs(I) ** 2 * RL, abs(I) ** 2 * XL
    sc = max(abs(P_f), abs(Q_f), 1e-12)
    ok = abs(P_num - P_f) < 1e-9 * sc and abs(Q_num - Q_f) < 1e-9 * sc
    check("f=%g Hz" % f, ok, "P num=%.5f cf=%.5f   Q num=%.5f cf=%.5f" % (P_num, P_f, Q_num, Q_f))

# ------------------------------------------------------------------ (4)
print("=" * 66)
print("(4) element laws in the time domain vs phasors, and KVL")
def elem_voltage(R, X, w, ifun, t, h):
    """v = R i + (L di/dt  or  (1/C) int i dt) from the ELEMENT LAWS"""
    v = R * ifun(t)
    if X > 0:                                  # inductor L = X/w
        L = X / w
        v += L * (ifun(t + h) - ifun(t - h)) / (2 * h)
    elif X < 0:                                # capacitor C = 1/(w|X|)
        C = 1.0 / (w * abs(X))
        # integral from 0 to t by Simpson, minus its one-period mean (no DC offset in steady state)
        def integ(tt, n=2000):
            hh = tt / n
            s = ifun(0) + ifun(tt)
            for k in range(1, n):
                s += (4 if k % 2 else 2) * ifun(k * hh)
            return s * hh / 3
        T = 2 * math.pi / w
        m = sum(integ(T * (k + 0.5) / 64, 400) for k in range(64)) / 64   # mean over a period
        v += (integ(t) - m) / C
    return v
for V, Rs, Xs, RL, XL, f in CASES:
    Zs, ZL = complex(Rs, Xs), complex(RL, XL)
    I = V / (Zs + ZL); VL = I * ZL; VZs = I * Zs
    w = 2 * math.pi * f; T = 1.0 / f; h = T / 20000.0
    ifun = lambda t: math.sqrt(2) * abs(I) * math.cos(w * t + cmath.phase(I))
    worst_ph = 0.0; worst_kvl = 0.0
    for k in range(1, 12):
        t = T * (1.0 + k / 12.0)               # second period (steady state)
        vL = elem_voltage(RL, XL, w, ifun, t, h)
        vZ = elem_voltage(Rs, Xs, w, ifun, t, h)
        vs = math.sqrt(2) * V * math.cos(w * t)
        vL_ph = (math.sqrt(2) * VL * cmath.exp(1j * w * t)).real
        worst_ph = max(worst_ph, abs(vL - vL_ph))
        worst_kvl = max(worst_kvl, abs(vs - vZ - vL))
    sc = math.sqrt(2) * max(abs(VL), V)
    check("f=%g Hz" % f, worst_ph < 1e-5 * sc and worst_kvl < 1e-5 * sc,
          "max|v_L(elem) - Re(V_L e^jwt)|=%.1e  KVL=%.1e (V)" % (worst_ph, worst_kvl))

# ------------------------------------------------------------------ (5)
print("=" * 66)
print("(5) maximum power transfer by numeric search")
def golden_max(f, lo, hi, it=300):
    g = (math.sqrt(5) - 1) / 2
    a, b = lo, hi
    c, d = b - g * (b - a), a + g * (b - a)
    for _ in range(it):
        if f(c) > f(d): b, d = d, c; c = b - g * (b - a)
        else:           a, c = c, d; d = a + g * (b - a)
    return 0.5 * (a + b)
for V, Rs, Xs, RL, XL, f in CASES:
    # RL search (log domain), XL fixed
    lr = golden_max(lambda u: P_of(V, Rs, Xs, math.exp(u), XL), math.log(1e-6), math.log(1e6))
    RL_star = math.exp(lr)
    RL_cf = math.hypot(Rs, Xs + XL)
    # XL search, RL fixed
    XL_star = golden_max(lambda x: P_of(V, Rs, Xs, RL, x), -1e6, 1e6)
    # global: coordinate ascent
    r, x = RL, XL
    for _ in range(8):
        x = golden_max(lambda xx: P_of(V, Rs, Xs, r, xx), -1e6, 1e6)
        r = math.exp(golden_max(lambda u: P_of(V, Rs, Xs, math.exp(u), x), math.log(1e-6), math.log(1e6)))
    Pmax_num = P_of(V, Rs, Xs, r, x); Pmax_cf = V * V / (4 * Rs)
    ok = (abs(RL_star - RL_cf) < 1e-5 * RL_cf and abs(XL_star + Xs) < 1e-4 * max(1, abs(Xs)) and
          abs(r - Rs) < 1e-5 * Rs and abs(x + Xs) < 1e-4 * max(1, abs(Xs)) and
          abs(Pmax_num - Pmax_cf) < 1e-9 * Pmax_cf)
    check("Zs=%g%+gj" % (Rs, Xs), ok,
          "RL*=%.5f(cf %.5f) XL*=%.4f(-Xs=%.4f) Pmax=%.4f(cf %.4f)" % (RL_star, RL_cf, XL_star, -Xs, Pmax_num, Pmax_cf))
random.seed(3)
worst = 0.0; Pm = V * V / (4 * 4.0)
for _ in range(20000):
    rr = 10 ** random.uniform(-2, 3); xx = random.uniform(-200, 200)
    worst = max(worst, P_of(100.0, 4.0, 3.0, rr, xx) / 625.0)
check("20000 random loads never exceed P_max", worst <= 1.0 + 1e-12, "(max P/Pmax = %.6f)" % worst)

# ------------------------------------------------------------------ (6)
print("=" * 66)
print("(6) efficiency")
for V, Rs, Xs, RL, XL, f in CASES:
    Zs, ZL = complex(Rs, Xs), complex(RL, XL)
    I = V / (Zs + ZL)
    Psrc = (V * I.conjugate()).real; PL = abs(I) ** 2 * RL
    check("RL/(Rs+RL) = P_L/P_src", abs(PL / Psrc - RL / (Rs + RL)) < 1e-12, "eta=%.4f" % (PL / Psrc))
V, Rs, Xs = 100.0, 4.0, 3.0
I = V / (complex(Rs, Xs) + complex(Rs, -Xs))
check("eta = 50 % at conjugate match", abs(abs(I) ** 2 * Rs / (V * I.conjugate()).real - 0.5) < 1e-12)

# ------------------------------------------------------------------ (7)
print("=" * 66)
print("(7) textbook numbers: Zs = 4+j3, V = 100 V rms")
I = V / (complex(4, 3) + complex(4, -3))
check("match ZL = 4-j3: I = 12.5 A, P_L = 625 W, P_src = 1250 W",
      abs(abs(I) - 12.5) < 1e-12 and abs(abs(I) ** 2 * 4 - 625) < 1e-9 and abs((V * I.conjugate()).real - 1250) < 1e-9)
check("ZL = 8: P_L = 100^2*8/153 = 522.876 W (83.66 % of P_max)",
      abs(P_of(V, 4, 3, 8, 0) - 80000 / 153) < 1e-9 and abs(P_of(V, 4, 3, 8, 0) / 625 - 0.836601) < 1e-6)
check("XL = 0, RL optimal = |4+j3| = 5: P_L = 555.556 W (< 625 W)",
      abs(P_of(V, 4, 3, 5, 0) - 5000 / 9) < 1e-9)

print("=" * 66)
if fails:
    print("FAILED:", ", ".join(fails))
    sys.exit(1)
print("ALL PASS")
sys.exit(0)
