"""SymPy audit of the algebra in HW7_Solution_ZH.tex.

Checks, for all four problems, the Legendre transforms, conjugate momenta,
Euler-Lagrange equations, Hamiltonians and Hamilton's equations, plus the
conservation statements of Problem 4.

Run with a SymPy-equipped interpreter, e.g.
    ../../Lecture_Notes/.venv/bin/python verification/verify_hw7.py
"""

import sys
import sympy as sp

t = sp.symbols("t", real=True)
m, k, k1, k2, a, g, al, l = sp.symbols(
    "m k k_1 k_2 a g alpha l", positive=True)
Om = sp.symbols("Omega", positive=True)

checks = []


def check(name, expr):
    r = sp.simplify(sp.expand(sp.trigsimp(sp.expand(expr))))
    ok = (r == 0)
    checks.append((name, ok))
    print(("PASS" if ok else "FAIL"), name, "" if ok else f"  (residual={r})")


def fn(name):
    return sp.Function(name)(t)


# ============================================================ Problem 1
qs, ps, vq = sp.symbols("q_s p_s v_q")

# (a) H = p^2/(2m) + alpha q^3, reverse Legendre transform
Hs = ps**2 / (2 * m) + al * qs**3
p_of_v = m * vq                       # qdot = dH/dp = p/m  =>  p = m qdot
L_back = sp.expand(p_of_v * vq - Hs.subs(ps, p_of_v))
check("P1(a) L = (1/2) m qdot^2 - alpha q^3",
      L_back - (sp.Rational(1, 2) * m * vq**2 - al * qs**3))
check("P1(a) dL/dqdot = p", sp.diff(L_back, vq) - p_of_v)
check("P1(a) dL/dq = -dH/dq",
      sp.diff(L_back, qs) + sp.diff(Hs, qs).subs(ps, p_of_v))
check("P1(a) H = p qdot - L recovered",
      sp.simplify(p_of_v * vq - L_back - Hs.subs(ps, p_of_v)))

# (b) L' = -pdot q - H for the oscillator H = p^2/(2m) + k q^2/2
pdot, pv = sp.symbols("pdot p_new")
Hs2 = pv**2 / (2 * m) + sp.Rational(1, 2) * k * qs**2
q_of_pdot = sp.solve(sp.Eq(pdot, -sp.diff(Hs2, qs)), qs)[0]   # q = -pdot/k
Lprime = sp.expand(-pdot * q_of_pdot - Hs2.subs(qs, q_of_pdot))
check("P1(b) q = -pdot/k", q_of_pdot - (-pdot / k))
check("P1(b) dL'/dpdot = -q", sp.diff(Lprime, pdot) - (-q_of_pdot))
check("P1(b) dL'/dp = -dH/dp", sp.diff(Lprime, pv) + sp.diff(Hs2, pv))
# EL: d/dt(dL'/dpdot) - dL'/dp = pddot/k + p/m, which vanishes on the EOM
p_f = fn("p")
Lprime_f = p_f.diff(t) ** 2 / (2 * k) - p_f**2 / (2 * m)
ELp = sp.diff(sp.diff(Lprime_f, p_f.diff(t)), t) - sp.diff(Lprime_f, p_f)
check("P1(b) EL residual = pddot/k + p/m",
      ELp - (p_f.diff(t, 2) / k + p_f / m))
# with p = m qdot, pdot = -k q this is identically zero: qdot = p/m

# ============================================================ Problem 2
xv, P = sp.symbols("xv P")
G_sym = sp.Rational(1, 2) * m * xv**2 + P**2 / (2 * k)
check("P2 dG/dxdot = p = m xdot", sp.diff(G_sym, xv) - m * xv)
check("P2 dG/dpdot = -x = pdot/k", sp.diff(G_sym, P) - P / k)
# G really equals L - x pdot for the oscillator: x = -P/k
x_of_P = -P / k
G_constructed = (sp.Rational(1, 2) * m * xv**2
                 - sp.Rational(1, 2) * k * x_of_P**2 - x_of_P * P)
check("P2 G = L - x pdot gives (1/2) m xdot^2 + pdot^2/(2k)",
      sp.expand(G_constructed - G_sym))

# ============================================================ Problem 3
x3 = fn("x")
xd3, xdd3 = x3.diff(t), x3.diff(t, 2)
L3 = (sp.Rational(1, 2) * m * xd3**2
      - sp.Rational(1, 2) * k1 * x3**2
      - sp.Rational(1, 2) * k2 * (x3 - a) ** 2)
check("P3 p = m xdot", sp.diff(L3, xd3) - m * xd3)
V3 = sp.Rational(1, 2) * k1 * x3**2 + sp.Rational(1, 2) * k2 * (x3 - a) ** 2
p3 = m * xd3
H3 = sp.expand(p3 * xd3 - L3)
check("P3 H = p^2/(2m) + V", sp.simplify(H3 - (p3**2 / (2 * m) + V3)))
check("P3 pdot = -dH/dx", -sp.diff(H3, x3) - (-k1 * x3 - k2 * (x3 - a)))
check("P3 EL equals m xddot = -(k1+k2) x + k2 a",
      sp.simplify(sp.diff(L3, xd3).diff(t) - sp.diff(L3, x3)
                  - (m * xdd3 + (k1 + k2) * x3 - k2 * a)))

# ============================================================ Problem 4
th = fn("theta")
thd, thdd = th.diff(t), th.diff(t, 2)
# position and velocity from the geometry
X = a * sp.cos(Om * t) + l * sp.sin(th)
Z = a * sp.sin(Om * t) - l * sp.cos(th)
v2_traj = sp.expand(X.diff(t) ** 2 + Z.diff(t) ** 2)
check("P4 |v|^2 = a^2 Om^2 + l^2 thdot^2 + 2 a Om l thdot sin(th-Om t)",
      sp.simplify(v2_traj - (a**2 * Om**2 + l**2 * thd**2
                             + 2 * a * Om * l * thd
                             * sp.sin(th - Om * t))))
L4t = sp.Rational(1, 2) * m * v2_traj - m * g * Z
p4t = sp.simplify(sp.diff(L4t, thd))
check("P4 p = m l^2 thdot + m a Om l sin(th-Om t)",
      p4t - (m * l**2 * thd + m * a * Om * l * sp.sin(th - Om * t)))
EL4 = sp.diff(sp.diff(L4t, thd), t) - sp.diff(L4t, th)
check("P4 EL: l thddot + g sin th = a Om^2 cos(th-Om t)",
      sp.simplify(EL4 / (m * l)
                  - (l * thdd + g * sp.sin(th)
                     - a * Om**2 * sp.cos(th - Om * t))))
check("P4 p = m l v.e_theta",
      p4t - m * l * (X.diff(t) * sp.cos(th) + Z.diff(t) * sp.sin(th)))

# symbolic L and p for the Hamiltonian
ths, thds, pth = sp.symbols("theta_s thdot_s p_theta")
phi = ths - Om * t
v2s = (a**2 * Om**2 + l**2 * thds**2
       + 2 * a * Om * l * thds * sp.sin(phi))
V4 = m * g * (a * sp.sin(Om * t) - l * sp.cos(ths))
L4 = sp.Rational(1, 2) * m * v2s - V4
p4 = sp.expand(sp.diff(L4, thds))
thds_of_p = sp.solve(sp.Eq(pth, p4), thds)[0]
H4 = sp.expand(pth * thds_of_p - L4.subs(thds, thds_of_p))
H4_stated = ((pth - m * a * Om * l * sp.sin(phi)) ** 2 / (2 * m * l**2)
             - sp.Rational(1, 2) * m * a**2 * Om**2
             + m * g * a * sp.sin(Om * t) - m * g * l * sp.cos(ths))
check("P4 H equals stated (4.9)", sp.simplify(H4 - H4_stated))
check("P4 dH/dp = thdot", sp.simplify(sp.diff(H4_stated, pth) - thds_of_p))
check("P4 -dH/dtheta = dL/dtheta = pdot",
      sp.simplify(-sp.diff(H4_stated, ths)
                  - sp.diff(L4, ths).subs(thds, thds_of_p)))
E4 = sp.Rational(1, 2) * m * v2s + V4
# compare in the same variables (theta, thetadot): H_theta = p*thetadot - L
H4_theta = sp.expand(p4 * thds - L4)
check("P4 E - H = m a^2 Om^2 + m a Om l thdot sin(phi)",
      sp.simplify(E4 - H4_theta
                  - (m * a**2 * Om**2
                     + m * a * Om * l * thds * sp.sin(phi))))
# dH/dt = -dL/dt: evaluate L's time derivative at the conjugate thetadot
check("P4 dH/dt = -dL/dt (explicit partials, on-shell)",
      sp.simplify(sp.diff(H4_stated, t)
                  + sp.diff(L4, t).subs(thds, thds_of_p)))
check("P4 dH/dt = m a Om^2 l thdot cos(phi) + m g a Om cos(Om t)",
      sp.simplify(sp.diff(H4_stated, t).subs(pth, p4)
                  - (m * a * Om**2 * l * thds * sp.cos(phi)
                     + m * g * a * Om * sp.cos(Om * t))))

# ============================================================ report
npass = sum(1 for _, ok in checks if ok)
print(f"\n{npass}/{len(checks)} checks passed")
sys.exit(0 if npass == len(checks) else 1)
