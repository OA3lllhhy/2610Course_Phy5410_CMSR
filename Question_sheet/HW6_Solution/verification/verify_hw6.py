"""SymPy audit of the algebra in HW6_Solution_ZH.tex.

Checks every Lagrangian, Euler-Lagrange equation, Legendre transformation and
conservation statement used in the solution.  Run with a SymPy-equipped
interpreter, e.g.

    /path/to/venv/bin/python verification/verify_hw6.py

Prints one line per check and exits non-zero if any check fails.
"""

import sys
import sympy as sp

t = sp.symbols("t", real=True)
M, m, l, a, g, c, w = sp.symbols("M m l a g c omega", positive=True)
I = M * a**2 / 2

checks = []


def check(name, expr):
    """expr must simplify to zero."""
    r = sp.simplify(sp.expand(expr))
    ok = r == 0
    checks.append((name, ok))
    print(("PASS" if ok else "FAIL"), name, "" if ok else f"  (residual={r})")


def q(name):
    return sp.Function(name)(t)


# ---------------------------------------------------------------- Problem 1
x, th = q("x"), q("theta")
xd, thd = x.diff(t), th.diff(t)
xdd, thdd = x.diff(t, 2), th.diff(t, 2)

rM = sp.Matrix([x, a * x**2])
rm = sp.Matrix([x + l * sp.sin(th), a * x**2 - l * sp.cos(th)])
vM, vm = rM.diff(t), rm.diff(t)

T1 = M / 2 * vM.dot(vM) + m / 2 * vm.dot(vm)
V1 = M * g * a * x**2 + m * g * (a * x**2 - l * sp.cos(th))
L1 = T1 - V1


def EL(L, qq):
    return sp.diff(L, qq.diff(t)).diff(t) - sp.diff(L, qq)


Ex = (
    (M + m) * (1 + 4 * a**2 * x**2) * xdd
    + 4 * (M + m) * a**2 * x * xd**2
    + m * l * (2 * a * x * sp.cos(th) - sp.sin(th)) * thd**2
    + m * l * (sp.cos(th) + 2 * a * x * sp.sin(th)) * thdd
    + 2 * (M + m) * g * a * x
)
Eth = (
    l * thdd
    + (sp.cos(th) + 2 * a * x * sp.sin(th)) * xdd
    + 2 * a * sp.sin(th) * xd**2
    + g * sp.sin(th)
)
check("P1 x-equation from L equals stated (1.14)", EL(L1, x) - Ex)
check("P1 theta-equation from L equals m*l*(1.18)", EL(L1, th) - m * l * Eth)

# Legendre transform, problem 1
xs, ths, vx, vt, px, pt = sp.symbols("x_s theta_s v_x v_theta p_x p_theta")
A = (M + m) * (1 + 4 * a**2 * xs**2)
B = m * l**2
C = m * l * (sp.cos(ths) + 2 * a * xs * sp.sin(ths))
D = A * B - C**2
L1s = sp.Rational(1, 2) * A * vx**2 + sp.Rational(1, 2) * B * vt**2 + C * vx * vt
sol = sp.solve([A * vx + C * vt - px, C * vx + B * vt - pt], [vx, vt], dict=True)[0]
H1_sym = sp.expand(px * sol[vx] + pt * sol[vt] - L1s.subs(vx, sol[vx]).subs(vt, sol[vt]))
H1_stated = (B * px**2 - 2 * C * px * pt + A * pt**2) / (2 * D)
check("P1 H from p.qdot - L equals stated (1.26)", H1_sym - H1_stated)
check("P1 H = T + V (energy)", sp.simplify(H1_sym - (sp.Rational(1, 2) * A * sol[vx]**2
      + sp.Rational(1, 2) * B * sol[vt]**2 + C * sol[vx] * sol[vt])))
check("P1 mass-matrix determinant positive (no sign error)",
      sp.simplify(D - m * l**2 * ((M + m) * (1 + 4 * a**2 * xs**2)
                                 - m * (sp.cos(ths) + 2 * a * xs * sp.sin(ths))**2)))

# ---------------------------------------------------------------- Problem 2
phi, theta = q("phi"), q("theta")
phid, thetad = phi.diff(t), theta.diff(t)
phidd, thetadd = phi.diff(t, 2), theta.diff(t, 2)

rp = sp.Matrix([a * sp.cos(phi + theta), a * sp.sin(phi + theta), -c * theta])
v2 = sp.simplify(rp.diff(t).dot(rp.diff(t)))
check("P2 |v|^2 = a^2(phid+thetad)^2 + c^2 thetad^2",
      v2 - (a**2 * (phid + thetad) ** 2 + c**2 * thetad**2))

L2 = I / 2 * phid**2 + m / 2 * v2 + m * g * c * theta

p_phi = sp.diff(L2, phid)
check("P2 phi is cyclic (p_phi conserved)",
      sp.simplify(sp.diff(L2, phi)))
check("P2 p_phi = (I+ma^2)phid + ma^2 thetad",
      p_phi - ((I + m * a**2) * phid + m * a**2 * thetad))

Ephi = EL(L2, phi)
Etheta = EL(L2, theta)
lam = 2 * m / (M + 2 * m)
alpha = c**2 + M * a**2 / (M + 2 * m)
kappa = g * c / alpha
sol2 = sp.solve([Ephi, Etheta], [phidd, thetadd], dict=True)[0]
check("P2 thetadd = gc/alpha = gc/(c^2 + M a^2/(M+2m))",
      sol2[thetadd] - kappa)
check("P2 phidd = -lambda*thetadd, lambda = 2m/(M+2m)",
      sol2[phidd] - (-lam * kappa))
check("P2 alpha = a^2+c^2 - m a^4/(I+ma^2)",
      alpha - (a**2 + c**2 - m * a**4 / (I + m * a**2)))

# problem 2 Hamiltonian
ps, qs, vps, vqs, P, Q = sp.symbols("phi_s theta_s v_phi v_theta P_phi P_theta")
Mmat = sp.Matrix([[I + m * a**2, m * a**2], [m * a**2, m * (a**2 + c**2)]])
L2s = sp.Rational(1, 2) * sp.Matrix([vps, vqs]).T * Mmat * sp.Matrix([vps, vqs])
L2s = sp.expand(L2s[0, 0]) + m * g * c * qs
mom = Mmat * sp.Matrix([vps, vqs])
sol2h = sp.solve([mom[0] - P, mom[1] - Q], [vps, vqs], dict=True)[0]
H2_sym = sp.expand(P * sol2h[vps] + Q * sol2h[vqs]
                   - L2s.subs(vps, sol2h[vps]).subs(vqs, sol2h[vqs]))
H2_stated = (m * (a**2 + c**2) * P**2 - 2 * m * a**2 * P * Q
             + (I + m * a**2) * Q**2) / (2 * sp.det(Mmat)) - m * g * c * qs
check("P2 H from p.qdot - L equals stated (2.23)",
      sp.simplify(H2_sym - H2_stated))
check("P2 det M = m[I(a^2+c^2)+m a^2 c^2]",
      sp.det(Mmat) - m * (I * (a**2 + c**2) + m * a**2 * c**2))

# ---------------------------------------------------------------- Problem 3
Phi = q("Phi")
Phid, Phidd = Phi.diff(t), Phi.diff(t, 2)

Lin = m / 2 * (a**2 * Phid**2 + c**2 * (Phid - w) ** 2) + m * g * c * (Phi - w * t)
pPhi = sp.diff(Lin, Phid)
Hin_sym = sp.expand(pPhi * Phid - Lin)
Phid_of_p = sp.solve(pPhi - P, Phid)[0]
Hin_p = sp.simplify(Hin_sym.subs(Phid, Phid_of_p))
Hin_stated = ((P + m * c**2 * w) ** 2 / (2 * m * (a**2 + c**2))
              - sp.Rational(1, 2) * m * c**2 * w**2 - m * g * c * Phi + m * g * c * w * t)
check("P3(a) H_in equals stated (3.7)", sp.simplify(Hin_p - Hin_stated))

Lrot = m / 2 * (a**2 * (w + thetad) ** 2 + c**2 * thetad**2) + m * g * c * theta
pth = sp.diff(Lrot, thetad)
Hrot_sym = sp.expand(pth * thetad - Lrot)
thetad_of_q = sp.solve(pth - Q, thetad)[0]
Hrot_q = sp.simplify(Hrot_sym.subs(thetad, thetad_of_q))
Hrot_stated = ((Q - m * a**2 * w) ** 2 / (2 * m * (a**2 + c**2))
               - sp.Rational(1, 2) * m * a**2 * w**2 - m * g * c * theta)
check("P3(b) H_rot equals stated (3.11)", sp.simplify(Hrot_q - Hrot_stated))

# L_in and L_rot are the same function on the same trajectory
check("P3 L_in(Phi=theta+wt) equals L_rot",
      sp.simplify(Lin.subs(Phi, theta + w * t).subs(Phid, thetad + w) - Lrot))

# canonical momentum equality p_Phi = p_theta
check("P3 p_Phi = p_theta when Phi=theta+wt",
      sp.simplify(pPhi.subs(Phi, theta + w * t).subs(Phid, thetad + w) - pth))

# H_in = H_rot + omega p   (same canonical momentum: Q -> P)
check("P3 H_in = H_rot + omega*p",
      sp.simplify(Hin_p.subs(Phi, theta + w * t) - (Hrot_q.subs(Q, P) + w * P)))

# equations of motion
E_theta = EL(Lrot, theta)
thetadd_eom = sp.solve(E_theta, thetad.diff(t))[0]
check("P3 thetadd = gc/(a^2+c^2)", thetadd_eom - g * c / (a**2 + c**2))

# conservation statements (use H as a function of q and qdot, then impose EOM)
dHrot = sp.diff(Hrot_sym, t)
check("P3 dH_rot/dt = 0 along EOM",
      sp.simplify(dHrot.subs(thetad.diff(t), thetadd_eom)))
dHin = sp.diff(Hin_sym, t)
check("P3 dH_in/dt = m g c omega along EOM",
      sp.simplify(dHin.subs(Phidd, thetadd_eom) - m * g * c * w))

Emech = m / 2 * (a**2 * (w + thetad) ** 2 + c**2 * thetad**2) - m * g * c * theta
check("P3 dE_mech/dt = m g c omega a^2/(a^2+c^2)",
      sp.simplify(sp.diff(Emech, t).subs(thetad.diff(t), thetadd_eom)
                  - m * g * c * w * a**2 / (a**2 + c**2)))

# --------------------------------------------------------------------- report
npass = sum(1 for _, ok in checks if ok)
print(f"\n{npass}/{len(checks)} checks passed")
sys.exit(0 if npass == len(checks) else 1)
