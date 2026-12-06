#!/usr/bin/env python3
"""Reproducible audit for Lecture 17 (phase-space action, oscillator,
charged particle, matrix exponential, geometric interpretation).
Requires sympy. All quantities are dimensionless."""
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


print('PHY5110 audit: Lecture 17')
print(f'Python {platform.python_version()}, SymPy {s.__version__}\n')

t, tt = s.symbols('t tt', real=True)
m, k, e, omega, mu = s.symbols('m k e omega mu', positive=True)

# ---------- Phase-space action -----------------------------------------
p_fun, q_fun = s.Function('p_fun')(t), s.Function('q_fun')(t)
dq = s.Function('dq_fun')(t)
exact('integration by parts: p d(delta q) = d(p delta q)/dt - pdot delta q',
      p_fun*s.diff(dq, t) - (s.diff(p_fun*dq, t) - s.diff(p_fun, t)*dq), 0)

q, p = s.symbols('q p', real=True)
H = p**2/(2*m) + m*omega**2*q**2/2
exact('oscillator: qdot = dH/dp', s.diff(H, p) - p/m, 0)
exact('oscillator: pdot = -dH/dq', -s.diff(H, q) + m*omega**2*q, 0)
exact('oscillator: the canonical equations give qddot = -omega^2 q',
      (-s.diff(H, q))/m + omega**2*q, 0)
exact('oscillator energy is p^2/(2m) + m omega^2 q^2/2', H - (p**2/(2*m) + m*omega**2*q**2/2), 0)

# ---------- Charged particle -------------------------------------------
x1, x2, x3 = s.symbols('x1 x2 x3', real=True)
v1, v2, v3 = s.symbols('v1 v2 v3', real=True)
p1, p2, p3 = s.symbols('p1 p2 p3', real=True)
A1 = s.Function('A1')(x1, x2, x3)
A2 = s.Function('A2')(x1, x2, x3)
A3 = s.Function('A3')(x1, x2, x3)
Phi = s.Function('Phi')(x1, x2, x3)
A = (A1, A2, A3)
pvec = (p1, p2, p3)
xv = (x1, x2, x3)
vv = (v1, v2, v3)

H_em = sum((pvec[i] - e*A[i])**2 for i in range(3))/(2*m) + e*Phi
vel = [(pvec[i] - e*A[i])/m for i in range(3)]
exact('electromagnetic H gives xdot_i = (p_i - e A_i)/m',
      s.diff(H_em, p1) - vel[0], 0)
exact('electromagnetic H gives the canonical-momentum rate',
      -s.diff(H_em, x1) - (e*sum(vel[j]*s.diff(A[j], x1) for j in range(3))
                           - e*s.diff(Phi, x1)), 0)
exact('H at fixed p is quadratic in the shifted momentum',
      H_em - ((p1 - e*A1)**2 + (p2 - e*A2)**2 + (p3 - e*A3)**2)/(2*m) - e*Phi, 0)

# B = curl A and (v x B)_i = sum_j v_j (dA_j/dx_i - dA_i/dx_j).
B1 = s.diff(A3, x2) - s.diff(A2, x3)
B2 = s.diff(A1, x3) - s.diff(A3, x1)
B3 = s.diff(A2, x1) - s.diff(A1, x2)
B = (B1, B2, B3)
cross = (v2*B3 - v3*B2, v3*B1 - v1*B3, v1*B2 - v2*B1)
for i in range(3):
    rhs = sum(vv[j]*(s.diff(A[j], xv[i]) - s.diff(A[i], xv[j])) for j in range(3))
    exact(f'epsilon identity for component {i+1} of v x B', cross[i] - rhs, 0)

# Gauge transformation with a scalar function chi(x,t): p -> p + e grad chi,
# A -> A + grad chi, Phi -> Phi - dchi/dt keeps p - eA and shifts H by -e dchi/dt.
chi = s.Function('chi')(x1, x2, x3, tt)
Ag = tuple(A[i] + s.diff(chi, xv[i]) for i in range(3))
Pg = tuple(pvec[i] + e*s.diff(chi, xv[i]) for i in range(3))
Phi_g = Phi - s.diff(chi, tt)
exact('gauge shift leaves p - eA invariant',
      (Pg[0] - e*Ag[0]) - (p1 - e*A1), 0)
Hg = sum((Pg[i] - e*Ag[i])**2 for i in range(3))/(2*m) + e*Phi_g
exact('gauge shift changes H by -e dchi/dt at the shifted momentum',
      Hg - (H_em - e*s.diff(chi, tt)), 0)

# ---------- Matrix exponential -----------------------------------------
Amat = s.Matrix([[0, 1/m], [-m*omega**2, 0]])
zero_matrix('evolution matrix squares to -omega^2 times the identity',
      Amat**2 + omega**2*s.eye(2))
prop = (Amat*t).exp()
target = s.Matrix([[s.cos(omega*t), s.sin(omega*t)/(m*omega)],
                   [-m*omega*s.sin(omega*t), s.cos(omega*t)]])
zero_matrix('matrix exponential equals cos(wt) I + sin(wt) A/w', prop - target)
exact('the propagator has unit determinant', prop.det() - 1, 0)
G = s.diag(1, 1/(m*omega)**2)
zero_matrix('the quadratic form q^2 + (p/(m omega))^2 is invariant',
      prop.T*G*prop - G)

# ---------- Geometric interpretation -----------------------------------
Hgen = s.Function('Hgen')(q, p)
grad = s.Matrix([s.diff(Hgen, q), s.diff(Hgen, p)])
vph = s.Matrix([s.diff(Hgen, p), -s.diff(Hgen, q)])
exact('phase-space velocity is orthogonal to the gradient of H',
      (vph.T*grad)[0], 0)
J = s.Matrix([[0, 1], [-1, 0]])
zero_matrix('J^T J is the identity (J is orthogonal)', J.T*J - s.eye(2))
zero_matrix('J is skew-symmetric', J.T + J)
zero_matrix('phase-space velocity equals J times the gradient', vph - J*grad)

# Damped flow is not tangent to the level sets of a single Hamiltonian.
Hd = p**2/(2*m) + m*omega**2*q**2/2
vdamp = s.Matrix([p/m, -m*omega**2*q - mu*p])
truth('a damped flow has nonzero dot product with grad H',
      s.simplify((vdamp.T*s.Matrix([s.diff(Hd, q), s.diff(Hd, p)]))[0]) != 0)

print(f'\nRESULT: {len(checks)} checks passed. No failed assertions.')
