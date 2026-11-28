"""
MOSFET (n-channel, 1st-order square law + channel-length modulation) reference.

Checks the numbers our HTML app must reproduce, and cross-checks the
region boundary continuity and the small-signal parameters two ways.

Exit code 0 = all pass.
"""
import sys

# device under test
VT0 = 0.7     # V
gamma = 0.5   # sqrt(V)
phi2 = 0.6    # 2*phi_F, V
kn = 120e-6   # A/V^2
WL = 10.0
lam = 0.02    # 1/V

fail = []


def check(name, got, want, tol=1e-9):
    ok = abs(got - want) <= tol * max(1.0, abs(want))
    print("  [%s] %-44s got %.10g  want %.10g" % ("PASS" if ok else "FAIL", name, got, want))
    if not ok:
        fail.append(name)


def vth(vbs):
    return VT0 + gamma * ((phi2 + max(0.0, -vbs)) ** 0.5 - phi2 ** 0.5)


def idrain(vgs, vds, vbs=0.0):
    vt = vth(vbs)
    vov = vgs - vt
    beta = kn * WL
    if vov <= 0:
        return 0.0, 'cutoff', vt, vov
    if vds < vov:
        i = beta * (vov * vds - 0.5 * vds * vds) * (1 + lam * vds)
        return i, 'triode', vt, vov
    i = 0.5 * beta * vov * vov * (1 + lam * vds)
    return i, 'sat', vt, vov


print("=" * 74)
print("n-MOSFET  VT0=%.2f V, gamma=%.2f, 2phiF=%.1f, kn'=%.0f uA/V^2, W/L=%.1f, lambda=%.3f"
      % (VT0, gamma, phi2, kn * 1e6, WL, lam))
print("=" * 74)

cases = [
    (0.5, 1.0, "V_GS below V_T -> cutoff"),
    (2.0, 0.5, "linear region"),
    (2.0, 2.0, "saturation"),
    (1.2, 0.2, "near threshold, small V_DS"),
]
for vgs, vds, note in cases:
    i, reg, vt, vov = idrain(vgs, vds)
    print("  V_GS=%.2f V_DS=%.2f -> %-7s  V_T=%.4f V_ov=%+.4f  I_D=%.6e A   (%s)"
          % (vgs, vds, reg, vt, vov, i, note))

print()
print("  boundary continuity at V_DS = V_ov (V_GS=2.0):")
vt = vth(0.0)
vov = 2.0 - vt
b = kn * WL
i_lin = b * (vov * vov - 0.5 * vov * vov) * (1 + lam * vov)
i_sat = 0.5 * b * vov * vov * (1 + lam * vov)
check("I_D(linear) == I_D(sat) at V_DS=V_ov", i_lin, i_sat)

print()
print("  small-signal, V_GS=2.0 V, V_DS=2.0 V (saturation):")
i0, _, _, vov0 = idrain(2.0, 2.0)
gm_analytic = b * vov0 * (1 + lam * 2.0)
h = 1e-6
gm_num = (idrain(2.0 + h, 2.0)[0] - idrain(2.0 - h, 2.0)[0]) / (2 * h)
check("g_m analytic vs numeric", gm_analytic, gm_num, 1e-6)
ro_analytic = (1 + lam * 2.0) / (lam * i0)   # exact: r_o=(1+lam*V_DS)/(lam*I_D)
ro_num = 1.0 / ((idrain(2.0, 2.0 + 1e-4)[0] - idrain(2.0, 2.0 - 1e-4)[0]) / 2e-4)
check("r_o analytic vs numeric", ro_analytic, ro_num, 1e-4)
print("     g_m = %.4f mA/V,  r_o = %.2f kohm" % (gm_analytic * 1e3, ro_analytic / 1e3))

print()
print("  body effect (V_BS = -1 V):")
check("V_T(V_BS=-1) from gamma law", vth(-1.0),
      VT0 + gamma * ((0.6 + 1.0) ** 0.5 - 0.6 ** 0.5))
check("V_T(V_BS=0) == V_T0", vth(0.0), VT0)

# ---------------------------------------------------------------------------
# hybrid-pi small-signal model (app panel 'small-signal'), common-source amp
# ---------------------------------------------------------------------------
print()
print("  hybrid-pi / common-source amplifier (V_GS=2.0, V_DS=2.0, R_D=10k):")
RD = 10e3
gm0 = gm_analytic
ro0 = ro_analytic

# (1) g_m = 2*I_D/V_ov  (exact identity for I_D = 1/2*beta*Vov^2*(1+lam*Vds))
check("g_m = 2*I_D/V_ov", gm0, 2 * i0 / vov0, 1e-12)

# (2) g_mb = eta*g_m with eta = gamma/(2*sqrt(2phiF+V_SB)), vs numeric dI_D/dV_BS
for vbs0 in (-0.5, -1.0, -2.0):
    i_, _, vt_, vov_ = idrain(2.0, 2.0, vbs0)
    gm_ = b * vov_ * (1 + lam * 2.0)
    eta = gamma / (2 * (phi2 + (-vbs0)) ** 0.5)
    hb = 1e-6
    gmb_num = (idrain(2.0, 2.0, vbs0 + hb)[0] - idrain(2.0, 2.0, vbs0 - hb)[0]) / (2 * hb)
    check("g_mb analytic vs numeric (V_BS=%.1f)" % vbs0, eta * gm_, gmb_num, 1e-5)

# (3) A_v: solve the DC load line V_out = V_DD - I_D*R_D with V_DD = V_DS + I_D*R_D,
#     then differentiate V_out wrt V_GS numerically (independent of the formula)
VDD_need = 2.0 + i0 * RD


def vout_loadline(vgs):
    lo, hi = 0.0, VDD_need
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if (VDD_need - mid) / RD - idrain(vgs, mid)[0] > 0:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


check("load-line Q point V_out = V_DS", vout_loadline(2.0), 2.0, 1e-9)
hg = 1e-5
av_num = (vout_loadline(2.0 + hg) - vout_loadline(2.0 - hg)) / (2 * hg)
rout = 1.0 / (1.0 / ro0 + 1.0 / RD)
av_formula = -gm0 * rout
check("A_v = -g_m*(r_o||R_D) vs load-line derivative", av_formula, av_num, 1e-6)
print("     V_DD needed = %.4f V,  R_out = %.3f kohm,  A_v = %.4f V/V (%.2f dB),  g_m*r_o = %.2f"
      % (VDD_need, rout / 1e3, av_formula, 20 * __import__('math').log10(abs(av_formula)), gm0 * ro0))

print()
print("=" * 74)
print("RESULT:", "ALL PASS" if not fail else "FAIL: " + ", ".join(fail))
sys.exit(0 if not fail else 1)
