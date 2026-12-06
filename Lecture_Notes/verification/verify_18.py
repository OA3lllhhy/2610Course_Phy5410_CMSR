#!/usr/bin/env python3
"""Reproducible audit for Lecture 18 (phase-space geometry, Hamiltonian versus
energy, symplectic matrix, Liouville, recurrence hypotheses, two-form,
quadratic Lagrangian). Requires sympy; quantities are dimensionless."""
from __future__ import annotations
import platform
import sympy as s

checks: list[str] = []


def exact(name, actual, expected=0):
    difference = s.simplify(s.expand(actual - expected))
    assert difference == 0, f'{name}: residual {difference}'
    checks.append(name)
    print(f'PASS {name}')


def truth(name, condition):
    assert condition, name
    checks.append(name)
    print(f'PASS {name}')


def zero_matrix(name, M):
    residual = M.applyfunc(lambda entry: s.simplify(entry))
    assert residual.is_zero_matrix, f'{name}: residual {residual}'
    checks.append(name)
    print(f'PASS {name}')


print('PHY5110 audit: Lecture 18')
print(f'Python {platform.python_version()}, SymPy {s.__version__}\n')

t = s.symbols('t', real=True)
m, k, v0, b = s.symbols('m k v0 b', positive=True)

# ---------- Energy conservation from the chain rule ---------------------
q, p, wq, wp = s.symbols('q p wq wp', real=True)
Hgen = s.Function('Hgen')(q, p, t)
qdot = s.diff(Hgen, p)
pdot = -s.diff(Hgen, q)
dHdt = s.diff(Hgen, q)*qdot + s.diff(Hgen, p)*pdot + s.diff(Hgen, t)
exact('dH/dt equals the partial time derivative on solutions',
      dHdt - s.diff(Hgen, t), 0)

# ---------- Moving cart: lab frame --------------------------------------
x = s.symbols('x', real=True)
Hlab = p**2/(2*m) + k*(x - v0*t)**2/2
exact('lab-frame Hamiltonian is p^2/(2m) + k(x-v0 t)^2/2',
      Hlab - (p**2/(2*m) + s.Rational(1, 2)*k*(x - v0*t)**2), 0)
exact('lab-frame dH/dt = -k v0 (x - v0 t)',
      s.diff(Hlab, t) - (-k*v0*(x - v0*t)), 0)
truth('the lab-frame Hamiltonian is not conserved for v0 != 0',
      s.simplify(s.diff(Hlab, t)) != 0)

# Lab frame also has H = T + V with T = p^2/(2m).
Tlab = p**2/(2*m)
Vlab = s.Rational(1, 2)*k*(x - v0*t)**2
exact('lab frame: H equals the instantaneous mechanical energy',
      Hlab - (Tlab + Vlab), 0)

# ---------- Moving cart: co-moving frame --------------------------------
xp, xdp, pp = s.symbols('xp xdp pp', real=True)
Hcom_v = m*xdp**2/2 + k*xp**2/2 - m*v0**2/2
Hcom_p = pp**2/(2*m) - pp*v0 + k*xp**2/2
exact('co-moving Hamiltonian: velocity form equals momentum form',
      Hcom_p.subs(pp, m*(xdp + v0)) - Hcom_v, 0)
exact('co-moving Hamiltonian has no explicit time dependence',
      s.diff(Hcom_p, t), 0)
E_lab = m*(xdp + v0)**2/2 + k*xp**2/2
exact('co-moving H differs from the lab-frame energy by -m v0 xdot - m v0^2',
      Hcom_v - E_lab - (-m*v0*xdp - m*v0**2), 0)
truth('co-moving H is not the lab-frame energy', s.simplify(Hcom_v - E_lab) != 0)

# ---------- Symplectic matrix -------------------------------------------
J = s.Matrix([[0, 1], [-1, 0]])
zero_matrix('J is skew-symmetric', J.T + J)
zero_matrix('J squared is minus the identity', J**2 + s.eye(2))
zero_matrix('J is orthogonal', J.T*J - s.eye(2))
exact('J rotates (1,0) to (0,-1)', (J*s.Matrix([1, 0]))[1] + 1, 0)
exact('J rotates (0,1) to (1,0)', (J*s.Matrix([0, 1]))[0] - 1, 0)

J4 = s.Matrix([[0, 0, 1, 0], [0, 0, 0, 1], [-1, 0, 0, 0], [0, -1, 0, 0]])
zero_matrix('2n block J is skew-symmetric', J4.T + J4)
zero_matrix('2n block J squares to minus the identity', J4**2 + s.eye(4))

# ---------- Phase-space divergence --------------------------------------
H2 = s.Function('H2')(q, p)
div1 = s.diff(s.diff(H2, p), q) + s.diff(-s.diff(H2, q), p)
exact('Hamiltonian flow has zero divergence in 1D', div1, 0)

x1, x2, p1, p2 = s.symbols('x1 x2 p1 p2', real=True)
H4 = s.Function('H4')(x1, x2, p1, p2)
div2 = (s.diff(s.diff(H4, p1), x1) + s.diff(s.diff(H4, p2), x2)
        + s.diff(-s.diff(H4, x1), p1) + s.diff(-s.diff(H4, x2), p2))
exact('Hamiltonian flow has zero divergence in 2D', div2, 0)
exact('a damped flow has divergence -b',
      s.diff(p/m, q) + s.diff(-k*q - b*p, p) + b, 0)

# ---------- Symplectic two-form -----------------------------------------
Hq = s.Function('Hq')(q, p)
vq, vp = s.diff(Hq, p), -s.diff(Hq, q)
omega = vp*wq - vq*wp   # (dp ^ dq)(v,w) = v_p w_q - v_q w_p
exact('omega(v,w) = -dH(w) with omega = dp ^ dq',
      omega + (s.diff(Hq, q)*wq + s.diff(Hq, p)*wp), 0)

# ---------- Quadratic Lagrangian ----------------------------------------
q1, q2 = s.symbols('q1 q2', real=True)
qd1, qd2 = s.symbols('qd1 qd2', real=True)
P1, P2 = s.symbols('P1 P2', real=True)
t11, t12, t22 = s.symbols('t11 t12 t22', real=True)
a1, a2, L0 = s.symbols('a1 a2 L0', real=True)
T = s.Matrix([[t11, t12], [t12, t22]])
aa = s.Matrix([a1, a2])
ps = s.Matrix([P1, P2])
qds = s.Matrix([qd1, qd2])
Lq = (qds.T*T*qds)[0]/2 + (qds.T*aa)[0] + L0
pvec = s.Matrix([s.diff(Lq, qd1), s.diff(Lq, qd2)])
zero_matrix('quadratic Lagrangian gives p = T qdot + a', pvec - (T*qds + aa))
qds_of_p = T.inv()*(ps - aa)
Hq_quad = ((ps.T*qds)[0] - Lq).subs({qd1: qds_of_p[0], qd2: qds_of_p[1]})
exact('quadratic Hamiltonian is (p-a)^T T^{-1} (p-a)/2 - L0',
      Hq_quad - (((ps - aa).T*T.inv()*(ps - aa))[0]/2 - L0), 0)

# Electromagnetic identification: T = m I, a = e A, L0 = -e Phi.
e, phi = s.symbols('e phi', real=True)
Tem = m*s.eye(2)
aem = s.Matrix([e*s.symbols('A1'), e*s.symbols('A2')])
L0em = -e*phi
Hem = (((ps - aem).T*Tem.inv()*(ps - aem))[0]/2 - L0em)
exact('electromagnetic Hamiltonian is (p-eA)^2/(2m) + e Phi',
      Hem - ((P1 - e*s.symbols('A1'))**2 + (P2 - e*s.symbols('A2'))**2)/(2*m) - e*phi, 0)

print(f'\nRESULT: {len(checks)} checks passed. No failed assertions.')
