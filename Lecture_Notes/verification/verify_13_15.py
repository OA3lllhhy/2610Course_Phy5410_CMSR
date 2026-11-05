#!/usr/bin/env python3
"""Reproducible audit for Lectures 13--15 (Jacobi integral, cyclic coordinates,
central-force reduction, velocity phase space, Hamiltonian equations).
Requires sympy. All quantities are dimensionless; g, l, m, mu are positive symbols."""
from __future__ import annotations
import platform
import sympy as s

checks: list[str] = []


def exact(name, actual, expected=0):
    difference = s.trigsimp(s.simplify(actual - expected))
    assert difference == 0, f'{name}: residual {difference}'
    checks.append(name)
    print(f'PASS {name}')


def truth(name, condition):
    assert condition, name
    checks.append(name)
    print(f'PASS {name}')


print('PHY5110 audit: Lectures 13--15')
print(f'Python {platform.python_version()}, SymPy {s.__version__}\n')

t = s.symbols('t', real=True)
m, m1, m2, g, l, mu, kappa, b, k, a = s.symbols(
    'm m1 m2 g l mu kappa b k a', positive=True)

# ---------- Lecture 13: total derivative --------------------------------
q1, q2 = s.Function('q1')(t), s.Function('q2')(t)
Q1, Q2 = s.symbols('Q1 Q2', real=True)          # dummy coordinate labels
Vpot = s.Function('V')(Q1, Q2)
L = m1*s.diff(q1, t)**2/2 + m2*s.diff(q2, t)**2/2 - Vpot.subs({Q1: q1, Q2: q2})
F = s.Function('F')(q1, q2, t)                    # F(q,t), no velocities
Lp = L + s.diff(F, t)


def euler_operator(lag, coord):
    return s.diff(s.diff(lag, s.diff(coord, t)), t) - s.diff(lag, coord)


exact('total derivative leaves the q1 Euler operator unchanged',
      euler_operator(Lp, q1) - euler_operator(L, q1), 0)
exact('total derivative leaves the q2 Euler operator unchanged',
      euler_operator(Lp, q2) - euler_operator(L, q2), 0)

# ---------- Lecture 13: Jacobi integral ---------------------------------
T = m1*s.diff(q1, t)**2/2 + m2*s.diff(q2, t)**2/2
h = sum(s.diff(L, s.diff(q, t))*s.diff(q, t) for q in (q1, q2)) - L
Vexpr = Vpot.subs({Q1: q1, Q2: q2})
exact('Jacobi integral equals T + V for quadratic kinetic energy', h - (T + Vexpr), 0)

# The identity dh/dt = qdot_i EL_i - dL/dt is checked on a Lagrangian with an
# explicit time dependence, using coordinate symbols so that d/dt is explicit.
Q, Qd, Qdd = s.symbols('Q Qd Qdd', real=True)
Lt = m*Qd**2/2 - Q**2*t


def ddt(expr):
    return (s.diff(expr, Q)*Qd + s.diff(expr, Qd)*Qdd + s.diff(expr, t))


ht = Qd*s.diff(Lt, Qd) - Lt
ELt = ddt(s.diff(Lt, Qd)) - s.diff(Lt, Q)
exact('dh/dt + dL/dt (partial) = qdot times the Euler-Lagrange operator',
      ddt(ht) + s.diff(Lt, t) - Qd*ELt, 0)
L2 = m*Qd**2/2 - Q**2
h2 = Qd*s.diff(L2, Qd) - L2
EL2 = ddt(s.diff(L2, Qd)) - s.diff(L2, Q)
exact('for time-independent L the Jacobi integral is constant on shell',
      ddt(h2).subs(Qdd, s.solve(EL2, Qdd)[0]), 0)

# Pendulum: L0 = T + mg l cos(theta), potential V = -mg l cos(theta)
th = s.Function('theta')(t)
L0 = m*l**2*s.diff(th, t)**2/2 + m*g*l*s.cos(th)
h0 = s.diff(th, t)*s.diff(L0, s.diff(th, t)) - L0
exact('pendulum Jacobi integral equals the mechanical energy',
      h0 - (m*l**2*s.diff(th, t)**2/2 - m*g*l*s.cos(th)), 0)
eom = s.diff(th, t, 2) + g*s.sin(th)/l
exact('pendulum energy is constant on solutions',
      s.simplify(s.diff(h0, t).subs(s.diff(th, t, 2), -g*s.sin(th)/l)), 0)
L1 = L0 + kappa*s.sin(th)*s.diff(th, t)
h1 = s.diff(th, t)*s.diff(L1, s.diff(th, t)) - L1
exact('adding d(-kappa cos theta)/dt leaves the Jacobi integral unchanged', h1 - h0, 0)

# ---------- Lecture 14: cyclic coordinate and central force ------------
xcyc = s.Function('x')(t)
Lc = m*s.diff(xcyc, t)**2/2 - s.Function('U')(s.Function('y')(t))
truth('a coordinate absent from L has zero partial derivative', s.diff(Lc, xcyc) == 0)
truth('the conjugate momentum is the mechanical one, p_x = m xdot',
      s.simplify(s.diff(Lc, s.diff(xcyc, t)) - m*s.diff(xcyc, t)) == 0)

# Polar Lagrangian L = m(rdot^2 + r^2 thetadot^2)/2 + f(r), i.e. V = -f(r).
R, TH, RD, THD, RDD, THDD = s.symbols('R TH RD THD RDD THDD', real=True)
fr = s.Function('f')(R)
Lpol = m*(RD**2 + R**2*THD**2)/2 + fr
exact('the polar angle is cyclic: p_theta = m r^2 thetadot',
      s.diff(Lpol, THD) - m*R**2*THD, 0)
exact('the radial Euler-Lagrange equation is m rddot = m r thetadot^2 + f\'(r)',
      s.diff(s.diff(Lpol, RD), R)*RD + s.diff(s.diff(Lpol, RD), RD)*RDD
      + s.diff(s.diff(Lpol, RD), THD)*THDD
      - s.diff(Lpol, R)
      - (m*RDD - m*R*THD**2 - s.diff(fr, R)), 0)

r, p = s.symbols('r p', positive=True)
Veff = p**2/(2*m*r**2) - mu/r
exact("the radial force is minus dV_eff/dr with p^2 = (m r^2 thetadot)^2",
      (p**2/(m*r**3) - mu/r**2) - (-s.diff(Veff, r)), 0)
p2 = s.solve(s.diff(Veff, r), p**2)[0]
exact('circular orbit: p^2 = m mu r0', p2 - m*mu*r, 0)
Veff2 = s.diff(s.diff(Veff, r), r).subs(p**2, m*mu*r)
exact('Kepler circular orbit is a stable minimum', Veff2 - mu/r**3, 0)
Omega2 = Veff2/m
exact('radial oscillation frequency equals the orbital frequency',
      Omega2 - mu/(m*r**3), 0)

# ---------- Lecture 15: pendulum phase space ----------------------------
w = s.symbols('omega', real=True)
ev = s.Symbol('s')
M0 = s.Matrix([[0, 1], [-g*s.cos(0)/l, 0]])
Mpi = s.Matrix([[0, 1], [-g*s.cos(s.pi)/l, 0]])
exact('linearization at theta=0 has characteristic polynomial s^2 + g/l',
      M0.charpoly(ev).as_expr() - (ev**2 + g/l), 0)
exact('linearization at theta=pi has characteristic polynomial s^2 - g/l',
      Mpi.charpoly(ev).as_expr() - (ev**2 - g/l), 0)
truth('theta=0 is a centre: the linear eigenvalues are purely imaginary',
      all(not ev_.is_real for ev_ in M0.eigenvals()))
truth('theta=pi is a saddle: the linear eigenvalues are real',
      all(ev_.is_real for ev_ in Mpi.eigenvals()))

e = l**2*w**2/2 - g*l*s.cos(0)
wmax2 = s.solve(e - g*l, w**2)[0]
exact('separatrix speed at the bottom is omega_max^2 = 4 g/l', wmax2 - 4*g/l, 0)

# ---------- Lecture 15: Hamiltonian -------------------------------------
pmom = s.symbols('p_theta', real=True)
H = pmom**2/(2*m*l**2) - m*g*l*s.cos(th)
exact('pendulum Hamiltonian equals the Jacobi integral',
      H.subs(pmom, m*l**2*s.diff(th, t)) - h0, 0)
exact('theta-dot = dH/dp_theta',
      s.diff(H, pmom).subs(pmom, m*l**2*s.diff(th, t)) - s.diff(th, t), 0)
exact("Hamilton's second equation gives the pendulum equation of motion",
      (-s.diff(H, th))/(m*l**2) + g*s.sin(th)/l, 0)
qH, pH = s.symbols('qH pH', real=True)
Hgen = pH**2/(2*m) + s.Function('Vgen')(qH)
exact('Hamiltonian flow is divergence-free',
      s.diff(s.diff(Hgen, pH), qH) + s.diff(-s.diff(Hgen, qH), pH), 0)

# ---------- Lecture 15: damping and the double well ---------------------
x = s.Function('x')(t)
Vd = s.Function('Vd')(x)
Emech = s.diff(x, t)**2/2 + Vd
rate = s.diff(Emech, t).subs(s.diff(x, t, 2), -s.diff(Vd, x) - b*s.diff(x, t))
exact('damped energy decreases at rate -b xdot^2', rate + b*s.diff(x, t)**2, 0)
lam = s.symbols('lambda', real=True)
poly = lam**2 + b*lam + k
roots = s.solve(poly, lam)
exact('damped linearized roots sum to -b', sum(roots) + b, 0)
exact('damped linearized roots multiply to k', roots[0]*roots[1] - k, 0)

X = s.symbols('X', real=True)
Vdw = a*(X**2 - 1)**2 - a
crit = s.solve(s.diff(Vdw, X), X)
truth('double well has critical points at 0 and +-1', set(crit) == {-1, 0, 1})
truth('the barrier at 0 is a maximum and the wells at +-1 are minima',
      s.diff(Vdw, X, 2).subs(X, 0) < 0 and s.diff(Vdw, X, 2).subs(X, 1) > 0)

print(f'\nRESULT: {len(checks)} checks passed. No failed assertions.')
