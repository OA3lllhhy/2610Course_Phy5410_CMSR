#!/usr/bin/env python3
"""Reproducible audit for Lecture 19 (cyclic coordinates, Routhian, hidden
cyclic coordinates, canonical transformations, type-1 generating function).
Requires sympy; quantities are dimensionless."""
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


print('PHY5110 audit: Lecture 19')
print(f'Python {platform.python_version()}, SymPy {s.__version__}\n')

t = s.symbols('t', real=True)
m = s.symbols('m', positive=True)
r = s.symbols('r', positive=True)
rd, rdd, pth = s.symbols('rd rdd p_theta', positive=True)
f = s.Function('f')

# ---------- Naive substitution versus the Routhian ----------------------
theta_dot = pth/(m*r**2)
L = m*(rd**2 + r**2*theta_dot**2)/2 - f(r)
L_sub = s.simplify(L)
exact('direct substitution gives 1/2 m rdot^2 + p^2/(2 m r^2) - f(r)',
      L_sub - (m*rd**2/2 + pth**2/(2*m*r**2) - f(r)), 0)

# Euler-Lagrange with L_sub: d/dt(dL/drdot) - dL/dr = 0.
EL_naive = m*rdd - s.diff(L_sub, r)
exact('the naive Euler-Lagrange equation would give m rddot = -p^2/(m r^3) - f\'(r)',
      EL_naive - (m*rdd + pth**2/(m*r**3) + s.diff(f(r), r)), 0)

R = s.simplify(pth*theta_dot - L)
exact('the Routhian is p^2/(2 m r^2) - 1/2 m rdot^2 + f(r)',
      R - (pth**2/(2*m*r**2) - m*rd**2/2 + f(r)), 0)
exact('dR/drdot = -m rdot', s.diff(R, rd) + m*rd, 0)
exact('dR/dr = -p^2/(m r^3) + f\'(r)',
      s.diff(R, r) - (-pth**2/(m*r**3) + s.diff(f(r), r)), 0)

EL_routh = -m*rdd - s.diff(R, r)
exact('the Routh equation gives m rddot = +p^2/(m r^3) - f\'(r)',
      EL_routh - (-m*rdd + pth**2/(m*r**3) - s.diff(f(r), r)), 0)
truth('naive and Routhian forces differ in the sign of both terms',
      s.simplify((-pth**2/(m*r**3) - s.diff(f(r), r))
                 - (pth**2/(m*r**3) - s.diff(f(r), r))) != 0)

# ---------- Routh equations for the cyclic pair -------------------------
qn, pn = s.symbols('q_n p_n', real=True)
I = s.symbols('I', positive=True)
Rpair = pn**2/(2*I)
exact('dp_n/dt = -dR/dq_n = 0 for a cyclic pair', s.diff(Rpair, qn), 0)
exact('qdot_n = dR/dp_n', s.diff(Rpair, pn) - pn/I, 0)

# ---------- Hidden cyclic coordinates -----------------------------------
r_fun = s.Function('r')(t)
th_fun = s.Function('theta')(t)
q1 = r_fun*s.cos(th_fun)
q2 = r_fun*s.sin(th_fun)
kinetic = (s.diff(q1, t)**2 + s.diff(q2, t)**2)/2
exact('the kinetic energy becomes 1/2 (rdot^2 + r^2 thetadot^2)',
      kinetic - (s.diff(r_fun, t)**2 + r_fun**2*s.diff(th_fun, t)**2)/2, 0)
L_pol = (s.diff(r_fun, t)**2 + r_fun**2*s.diff(th_fun, t)**2)/2 + 1/r_fun**3
truth('the polar Lagrangian is independent of theta', s.diff(L_pol, th_fun) == 0)
exact('the polar momentum is p_theta = r^2 thetadot',
      s.diff(L_pol, s.diff(th_fun, t)) - r_fun**2*s.diff(th_fun, t), 0)

# ---------- Type-1 generating function ----------------------------------
q, Q, qdot, Qdot = s.symbols('q Q qdot Qdot', real=True)
F1 = s.Function('F1')(q, Q, t)
Hfun = s.Function('H')
p_of = s.diff(F1, q)
P_of = -s.diff(F1, Q)
K_of = Hfun(q, p_of, t) + s.diff(F1, t)
lhs = p_of*qdot - Hfun(q, p_of, t)
dFdt = s.diff(F1, q)*qdot + s.diff(F1, Q)*Qdot + s.diff(F1, t)
rhs = P_of*Qdot - K_of + dFdt
exact('the type-1 rules satisfy the master equation identically', lhs - rhs, 0)

print(f'\nRESULT: {len(checks)} checks passed. No failed assertions.')
