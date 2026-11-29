"""
Plane wave at a planar interface (normal incidence) - independent verification.

Checks (must match em-wave.html):
  (1) constants: c = 1/sqrt(mu0 eps0), eta0 = sqrt(mu0/eps0) = 376.73 ohm
  (2) Gamma, tau by solving the BOUNDARY CONDITIONS as a 2x2 linear system
      (Cramer's rule on E_t and H_t continuity) vs the closed forms
        Gamma = (eta2-eta1)/(eta2+eta1),  tau = 2 eta2/(eta2+eta1) = 1+Gamma
  (3) textbook values: air->eps_r=4 (Gamma=-1/3, tau=2/3, R=1/9, T=8/9, SWR=2),
      air->eps_r=81 (Gamma=-0.8, T=0.36), eps_r=4->air (Gamma=+1/3, tau=4/3)
  (4) power: time-average Poynting vector by NUMERIC time integration of E*H
      for incident / reflected / transmitted / total fields;
      R = S_r/S_i = Gamma^2, T = S_t/S_i = (eta1/eta2) tau^2, R + T = 1,
      and total S(z<0) is z-independent and equals S_t
  (5) standing wave: SWR and the position of the first max/min measured by
      scanning the time-domain field (max over t of |E|) vs
        SWR = (1+|G|)/(1-|G|),  first extremum at d = 0 or lambda1/4
  (6) invariants: Gamma(1->2) = -Gamma(2->1), tau12*tau21 = 1 - Gamma^2
  (7) matched case eta1 = eta2 with n != 1: Gamma = 0, SWR = 1
  (8) wavelength: lambda = c/(f sqrt(eps_r mu_r)), beta = 2 pi / lambda

Exit code 0 = all pass.
"""
import math, sys

EPS0 = 8.8541878128e-12
MU0 = 1.25663706212e-6
C0 = 1.0 / math.sqrt(MU0 * EPS0)

fails = []


def check(name, ok, detail=""):
    print("  [%s] %s %s" % ("PASS" if ok else "FAIL", name, detail))
    if not ok:
        fails.append(name)


def medium(er, mur, f):
    eta = math.sqrt(MU0 * mur / (EPS0 * er))
    v = C0 / math.sqrt(er * mur)
    lam = v / f
    return eta, v, lam, 2.0 * math.pi / lam


def solve_bc(eta1, eta2):
    """Unknowns x=(Gamma, tau).  E_t: Gamma - tau = -1.
    H_t: (1-Gamma)/eta1 = tau/eta2  ->  -Gamma/eta1 - tau/eta2 = -1/eta1."""
    a11, a12, b1 = 1.0, -1.0, -1.0
    a21, a22, b2 = -1.0 / eta1, -1.0 / eta2, -1.0 / eta1
    det = a11 * a22 - a12 * a21
    G = (b1 * a22 - a12 * b2) / det
    T = (a11 * b2 - b1 * a21) / det
    return G, T


F = 1.0e9
CASES = [
    ("air -> eps4",          1, 1, 4, 1),
    ("eps4 -> air",          4, 1, 1, 1),
    ("air -> water eps81",   1, 1, 81, 1),
    ("matched eps4 mu4",     1, 1, 4, 4),
    ("glass 2.25 -> air",    2.25, 1, 1, 1),
    ("air -> mu_r=9",        1, 1, 1, 9),
    ("generic 2,3 -> 5,1.5", 2, 3, 5, 1.5),
    ("steep 1 -> eps100",    1, 1, 100, 1),
]

print("=" * 66)
print("(1) constants")
check("c = 1/sqrt(mu0 eps0) = 299792458", abs(C0 - 299792458.0) / 299792458.0 < 1e-8,
      "(%.3f m/s)" % C0)
eta0 = math.sqrt(MU0 / EPS0)
check("eta0 = 376.730 ohm", abs(eta0 - 376.7303) < 1e-3, "(%.4f)" % eta0)

print("=" * 66)
print("(2) boundary-condition 2x2 solve vs closed form")
for name, e1, m1, e2, m2 in CASES:
    eta1, _, _, _ = medium(e1, m1, F)
    eta2, _, _, _ = medium(e2, m2, F)
    G_bc, T_bc = solve_bc(eta1, eta2)
    G_cf = (eta2 - eta1) / (eta2 + eta1)
    T_cf = 2.0 * eta2 / (eta2 + eta1)
    ok = (abs(G_bc - G_cf) < 1e-12 and abs(T_bc - T_cf) < 1e-12 and
          abs(T_bc - (1.0 + G_bc)) < 1e-12)
    check(name, ok, "G=%+.6f tau=%.6f" % (G_bc, T_bc))

print("=" * 66)
print("(3) textbook values")
def GT(e1, m1, e2, m2):
    a, _, _, _ = medium(e1, m1, F); b, _, _, _ = medium(e2, m2, F)
    G, T = solve_bc(a, b)
    return G, T, G * G, (a / b) * T * T, (1 + abs(G)) / (1 - abs(G)), a, b

G, T, R, Tp, swr, a, b = GT(1, 1, 4, 1)
check("air->eps4: eta2 = eta0/2", abs(b - eta0 / 2) < 1e-9, "(%.3f)" % b)
check("air->eps4: Gamma=-1/3", abs(G + 1 / 3) < 1e-12)
check("air->eps4: tau=2/3", abs(T - 2 / 3) < 1e-12)
check("air->eps4: R=1/9, T=8/9", abs(R - 1 / 9) < 1e-12 and abs(Tp - 8 / 9) < 1e-12)
check("air->eps4: SWR=2", abs(swr - 2) < 1e-12)
G, T, R, Tp, swr, a, b = GT(1, 1, 81, 1)
check("air->eps81: Gamma=-0.8, tau=0.2, T=0.36",
      abs(G + 0.8) < 1e-12 and abs(T - 0.2) < 1e-12 and abs(Tp - 0.36) < 1e-12,
      "(SWR=%.3f)" % swr)
G, T, R, Tp, swr, a, b = GT(4, 1, 1, 1)
check("eps4->air: Gamma=+1/3, tau=4/3 (>1 yet T<1)",
      abs(G - 1 / 3) < 1e-12 and abs(T - 4 / 3) < 1e-12 and abs(Tp - 8 / 9) < 1e-12)

print("=" * 66)
print("(4) time-average Poynting vector by numeric time integration")
NT = 4000
def S_avg(eta, Ecomp, Hcomp):
    """mean over one period of E*H; Ecomp/Hcomp are functions of phase"""
    s = 0.0
    for k in range(NT):
        ph = 2.0 * math.pi * (k + 0.5) / NT
        s += Ecomp(ph) * Hcomp(ph)
    return s / NT

for name, e1, m1, e2, m2 in CASES:
    eta1, _, _, b1 = medium(e1, m1, F)
    eta2, _, _, b2 = medium(e2, m2, F)
    G, T = solve_bc(eta1, eta2)           # from BC solve, not the closed form
    z1, z2 = -0.137, 0.091               # arbitrary observation points
    # components (Ei = 1); H = +E/eta for +z travelling, -E/eta for -z
    Si = S_avg(eta1, lambda p: math.cos(p - b1 * z1), lambda p: math.cos(p - b1 * z1) / eta1)
    Sr = S_avg(eta1, lambda p: G * math.cos(p + b1 * z1), lambda p: -G * math.cos(p + b1 * z1) / eta1)
    St = S_avg(eta2, lambda p: T * math.cos(p - b2 * z2), lambda p: T * math.cos(p - b2 * z2) / eta2)
    Etot = lambda z: (lambda p: math.cos(p - b1 * z) + G * math.cos(p + b1 * z))
    Htot = lambda z: (lambda p: (math.cos(p - b1 * z) - G * math.cos(p + b1 * z)) / eta1)
    Sa = S_avg(eta1, Etot(-0.137), Htot(-0.137))
    Sb = S_avg(eta1, Etot(-0.401), Htot(-0.401))
    R_num = -Sr / Si                       # reflected flows in -z
    T_num = St / Si
    ok = (abs(Si - 1 / (2 * eta1)) < 1e-9 * Si and
          abs(R_num - G * G) < 1e-9 and
          abs(T_num - (eta1 / eta2) * T * T) < 1e-9 and
          abs(R_num + T_num - 1.0) < 1e-9 and
          abs(Sa - Sb) < 1e-12 and abs(Sa - St) < 1e-9 * abs(St))
    check(name, ok, "R=%.6f T=%.6f R+T=%.12f" % (R_num, T_num, R_num + T_num))

print("=" * 66)
print("(5) standing wave scanned in the time domain")
NZ, NTH = 400, 360
for name, e1, m1, e2, m2 in CASES:
    eta1, _, lam1, b1 = medium(e1, m1, F)
    eta2, _, _, _ = medium(e2, m2, F)
    G, T = solve_bc(eta1, eta2)
    env = []
    for k in range(NZ + 1):
        d = lam1 * k / NZ                  # distance from the interface
        z = -d
        m = 0.0
        for j in range(NTH):
            ph = 2.0 * math.pi * j / NTH
            m = max(m, abs(math.cos(ph - b1 * z) + G * math.cos(ph + b1 * z)))
        env.append(m)
    emax, emin = max(env), min(env)
    swr_num = emax / emin
    swr_cf = (1 + abs(G)) / (1 - abs(G))
    ok = abs(swr_num - swr_cf) / swr_cf < 2e-3
    # first extremum position (skip when no standing wave)
    if abs(G) < 1e-9:
        # 1-degree time sampling limits max|cos| accuracy to ~4e-5
        ok_pos = (emax - emin) < 1e-3
        pos = "flat"
    else:
        i_max = env.index(emax)
        i_min = env.index(emin)
        d_max, d_min = lam1 * i_max / NZ, lam1 * i_min / NZ
        if G > 0:     # max at interface, first min at lam/4
            ok_pos = abs(env[0] - emax) < 1e-3 and abs(d_min - lam1 / 4) < lam1 / NZ
        else:         # min at interface, first max at lam/4
            ok_pos = abs(env[0] - emin) < 1e-3 and abs(d_max - lam1 / 4) < lam1 / NZ
        pos = "d_max=%.3f lam d_min=%.3f lam" % (d_max / lam1, d_min / lam1)
    check(name, ok and ok_pos, "SWR num=%.4f cf=%.4f %s" % (swr_num, swr_cf, pos))

print("=" * 66)
print("(6) reciprocity invariants")
for name, e1, m1, e2, m2 in CASES:
    eta1, _, _, _ = medium(e1, m1, F)
    eta2, _, _, _ = medium(e2, m2, F)
    G12, T12 = solve_bc(eta1, eta2)
    G21, T21 = solve_bc(eta2, eta1)
    ok = abs(G12 + G21) < 1e-12 and abs(T12 * T21 - (1 - G12 * G12)) < 1e-12
    check(name, ok, "G12=%+.5f G21=%+.5f tau12*tau21=%.5f" % (G12, G21, T12 * T21))

print("=" * 66)
print("(7) matched case: n != 1 but eta1 = eta2")
eta1, v1, _, _ = medium(1, 1, F)
eta2, v2, _, _ = medium(4, 4, F)
G, T = solve_bc(eta1, eta2)
check("eta equal", abs(eta1 - eta2) < 1e-9, "(%.4f vs %.4f)" % (eta1, eta2))
check("Gamma=0, tau=1, SWR=1", abs(G) < 1e-12 and abs(T - 1) < 1e-12)
check("speed differs (v2 = c/4)", abs(v2 - C0 / 4) < 1e-3, "(n=4)")

print("=" * 66)
print("(8) wavelength / phase constant")
for name, e1, m1, e2, m2 in CASES:
    _, v, lam, beta = medium(e1, m1, F)
    ok = (abs(lam - C0 / (F * math.sqrt(e1 * m1))) < 1e-12 and
          abs(beta * lam - 2 * math.pi) < 1e-12)
    check(name, ok, "lambda=%.4f m" % lam)

print("=" * 66)
if fails:
    print("FAILED:", ", ".join(fails))
    sys.exit(1)
print("ALL PASS")
sys.exit(0)
