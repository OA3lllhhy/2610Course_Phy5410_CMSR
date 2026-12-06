#!/usr/bin/env python3
"""Reproducible audit for Lecture 16 (Legendre transformation and Hamilton's
equations). Requires sympy. All quantities are dimensionless."""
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


print('PHY5110 audit: Lecture 16')
print(f'Python {platform.python_version()}, SymPy {s.__version__}\n')

m, k, a1, a2, c = s.symbols('m k a1 a2 c', positive=True)
v, w = s.symbols('v w', real=True)
u0 = s.symbols('u0', positive=True)

# ---------- Legendre transform of a quadratic ---------------------------
f = m*u0**2/2
slope = s.diff(f, u0)
u_of_v = s.solve(s.Eq(slope, v), u0)[0]
g = s.simplify(u_of_v*v - f.subs(u0, u_of_v))
exact('Legendre transform of m u^2/2 is v^2/(2m)', g - v**2/(2*m), 0)
exact('inverse map u = dg/dv', s.diff(g, v) - u_of_v, 0)
exact('involution: u v - g = f', u_of_v*v - g - f.subs(u0, u_of_v), 0)

# ---------- Intercept interpretation ------------------------------------
intercept = s.simplify(f.subs(u0, u_of_v) - u_of_v*(m*u_of_v))
exact('the Legendre transform equals minus the tangent intercept', g + intercept, 0)

# ---------- Quadratic example of the source -----------------------------
x1, x2, y1, y2 = s.symbols('x1 x2 y1 y2', real=True)
fq = s.Rational(1, 2)*x1**2 + a1*x1 + s.Rational(1, 2)*x2**2 + a2*x2
gq = s.simplify(x1*y1 + x2*y2 - fq)
gq_y = s.simplify(gq.subs({x1: y1 - a1, x2: y2 - a2}))
exact('quadratic example gives g = sum (y-a)^2/2',
      gq_y - ((y1 - a1)**2 + (y2 - a2)**2)/2, 0)
exact('inverse map for the quadratic example',
      s.diff(gq_y, y1) - (y1 - a1), 0)

# ---------- Passive variable rule ---------------------------------------
f_pass = u0**2/2 + c*u0*w
v_pass = s.diff(f_pass, u0)
u_of_vw = s.solve(s.Eq(v_pass, v), u0)[0]
g_pass = s.simplify(u_of_vw*v - f_pass.subs(u0, u_of_vw))
exact('passive derivative: dg/dw = -df/dw',
      s.diff(g_pass, w) - (-s.diff(f_pass, w)).subs(u0, u_of_vw), 0)

# Thermodynamic potential U(S,V) = S^2/(2V): T = S/V, g = TS - U.
S, V, T = s.symbols('S V T', positive=True)
U_thermo = S**2/(2*V)
T_thermo = s.diff(U_thermo, S)
S_of_T = s.solve(s.Eq(T_thermo, T), S)[0]
g_thermo = s.simplify(S_of_T*T - U_thermo.subs(S, S_of_T))
exact('thermodynamic transform gives g = T^2 V/2', g_thermo - T**2*V/2, 0)
exact('passive rule gives dg/dV = p',
      s.diff(g_thermo, V) - (-s.diff(U_thermo, V)).subs(S, S_of_T), 0)

# ---------- From Lagrange to Hamilton -----------------------------------
q, qd, p, tt, x, xd, px = s.symbols('q qd p tt x xd px', real=True)

# Concrete Lagrangian with an explicitly time-dependent force term.
gt = s.Function('gt')(tt)
Vfun = s.Function('Vfun')
L = m*qd**2/2 - Vfun(q) - gt*q
pmom = s.diff(L, qd)
H = s.simplify((pmom*qd - L).subs(qd, p/m))
exact('H equals p^2/(2m) + V(q) + g(t) q',
      H - (p**2/(2*m) + Vfun(q) + gt*q), 0)
exact('dq/dt = dH/dp', s.diff(H, p) - p/m, 0)
exact('dH/dq = -dL/dq', s.diff(H, q) + s.diff(L, q), 0)
exact('dH/dt = -dL/dt (explicit time dependence)', s.diff(H, tt) + s.diff(L, tt), 0)

# Harmonic oscillator: the six steps condensed.
Losc = m*xd**2/2 - k*x**2/2
Hosc = s.simplify((s.diff(Losc, xd)*xd - Losc).subs(xd, px/m))
exact('oscillator Hamiltonian is p^2/(2m) + k x^2/2',
      Hosc - (px**2/(2*m) + k*x**2/2), 0)
exact('oscillator canonical equations give m xddot + k x = 0',
      m*(-s.diff(Hosc, x)/m) + k*x, 0)

# Pendulum: H(theta, p_theta) reproduces the equation of motion.
th, pth = s.symbols('theta p_theta', real=True)
l, gacc, mass = s.symbols('l gacc mass', positive=True)
Hpend = pth**2/(2*mass*l**2) - mass*gacc*l*s.cos(th)
exact('pendulum canonical equation gives theta-ddot = -(g/l) sin theta',
      (-s.diff(Hpend, th))/(mass*l**2) + gacc*s.sin(th)/l, 0)
exact('conjugate momentum of the pendulum', s.diff(Hpend, pth) - pth/(mass*l**2), 0)

# ---------- Invertibility --------------------------------------------
exact('velocity Hessian of a standard kinetic term is m',
      s.diff(m*qd**2/2, qd, 2) - m, 0)
truth('the two-dimensional kinetic Hessian is nonsingular',
      s.Matrix([[m, 0], [0, 2*m]]).det() == 2*m**2)
cubic = s.Symbol('U3')**3
truth('a non-convex function has a singular Hessian somewhere',
      s.diff(cubic, s.Symbol('U3'), 2).subs(s.Symbol('U3'), 0) == 0
      and s.diff(cubic, s.Symbol('U3'), 2).subs(s.Symbol('U3'), 1) > 0
      and s.diff(cubic, s.Symbol('U3'), 2).subs(s.Symbol('U3'), -1) < 0)

print(f'\nRESULT: {len(checks)} checks passed. No failed assertions.')
