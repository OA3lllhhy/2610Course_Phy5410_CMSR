#!/usr/bin/env python3
"""Reproducible audit for Lecture 20 (type-2 generating functions, four types,
oscillator and action-angle variables, direct conditions, symplectic condition,
phase-space swap). Requires sympy; quantities are dimensionless."""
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


print('PHY5110 audit: Lecture 20')
print(f'Python {platform.python_version()}, SymPy {s.__version__}\n')

t = s.symbols('t', real=True)
m, omega, lam = s.symbols('m omega lam', positive=True)
q, p, P, Q = s.symbols('q p P Q', real=True)
qdot, Pdot, Qdot = s.symbols('qdot Pdot Qdot', real=True)
H = s.Function('H')

# ---------- Type 2: identity transformation -----------------------------
F2_id = q*P
exact('identity: p = dF2/dq = P', s.diff(F2_id, q) - P, 0)
exact('identity: Q = dF2/dP = q', s.diff(F2_id, P) - q, 0)

# ---------- Type 2: master equation -------------------------------------
F2 = s.Function('F2')(q, P, t)
p_of = s.diff(F2, q)
Q_of = s.diff(F2, P)
K_of = H(q, p_of, t) + s.diff(F2, t)
F = F2 - Q*P
dFdt = (s.diff(F2, q)*qdot + s.diff(F2, P)*Pdot + s.diff(F2, t)
        - Qdot*P - Q*Pdot)
lhs = p_of*qdot - H(q, p_of, t)
rhs = P*Qdot - K_of + dFdt.subs(Q, Q_of)
exact('the type-2 rules satisfy the master equation identically', lhs - rhs, 0)

# ---------- Oscillator: generating function -----------------------------
F1 = m*omega*q**2*s.cos(Q)/(2*s.sin(Q))
exact('oscillator: p = dF1/dq = m omega q cot Q',
      s.diff(F1, q) - m*omega*q*s.cos(Q)/s.sin(Q), 0)
exact('oscillator: P = -dF1/dQ = m omega q^2/(2 sin^2 Q)',
      -s.diff(F1, Q) - m*omega*q**2/(2*s.sin(Q)**2), 0)

q_of = s.sqrt(2*P/(m*omega))*s.sin(Q)
p_of2 = s.sqrt(2*m*omega*P)*s.cos(Q)
exact('oscillator: q(Q,P) reproduces P = m omega q^2/(2 sin^2 Q)',
      m*omega*q_of**2/(2*s.sin(Q)**2) - P, 0)
exact('oscillator: p(Q,P) reproduces the guess',
      m*omega*q_of*s.cos(Q)/s.sin(Q) - p_of2, 0)

Hosc = p**2/(2*m) + m*omega**2*q**2/2
K = s.simplify(Hosc.subs({q: q_of, p: p_of2}))
exact('oscillator: the new Hamiltonian is K = omega P', K - omega*P, 0)

# ---------- Oscillator: solution ----------------------------------------
E, beta = s.symbols('E beta', positive=True)
q_sol = s.sqrt(2*E/(m*omega**2))*s.sin(omega*t + beta)
p_sol = s.sqrt(2*m*E)*s.cos(omega*t + beta)
exact('q(t) satisfies qddot = -omega^2 q',
      s.diff(q_sol, t, 2) + omega**2*q_sol, 0)
exact('p(t) satisfies pddot = -omega^2 p',
      s.diff(p_sol, t, 2) + omega**2*p_sol, 0)
exact('the solution has energy E', Hosc.subs({q: q_sol, p: p_sol}) - E, 0)

# ---------- Direct conditions -------------------------------------------
# Swap: Q = p, P = -q  =>  q = -P, p = Q.
Qs, Ps = p, -q
q_inv = -P
p_inv = Q
exact('swap satisfies condition 1', s.diff(Qs, q) - s.diff(p_inv, P), 0)
exact('swap satisfies condition 2', s.diff(Qs, p) + s.diff(q_inv, P), 0)
exact('swap satisfies condition 3', s.diff(Ps, q) + s.diff(p_inv, Q), 0)
exact('swap satisfies condition 4', s.diff(Ps, p) - s.diff(q_inv, Q), 0)

# Oscillator transformation: Q = atan(m omega q / p), P = (p^2 + m^2 omega^2 q^2)/(2 m omega).
Qoc = s.atan(m*omega*q/p)
Poc = (p**2 + m**2*omega**2*q**2)/(2*m*omega)
qoc_inv = s.sqrt(2*P/(m*omega))*s.sin(Q)
poc_inv = s.sqrt(2*m*omega*P)*s.cos(Q)
def numeric_zero(name, expr):
    value = s.simplify(expr.subs({m: 2, omega: s.Rational(4, 5),
                                  q: s.Rational(13, 10), p: s.Rational(7, 10)}))
    assert abs(complex(value)) < 1e-12, f'{name}: residual {value}'
    checks.append(name)
    print(f'PASS {name}')


numeric_zero('oscillator CT satisfies condition 1',
             s.diff(Qoc, q) - s.diff(poc_inv, P).subs({Q: Qoc, P: Poc}))
numeric_zero('oscillator CT satisfies condition 2',
             s.diff(Qoc, p) + s.diff(qoc_inv, P).subs({Q: Qoc, P: Poc}))
numeric_zero('oscillator CT satisfies condition 3',
             s.diff(Poc, q) + s.diff(poc_inv, Q).subs({Q: Qoc, P: Poc}))
numeric_zero('oscillator CT satisfies condition 4',
             s.diff(Poc, p) - s.diff(qoc_inv, Q).subs({Q: Qoc, P: Poc}))

# ---------- Symplectic condition ----------------------------------------
J = s.Matrix([[0, 1], [-1, 0]])


def jacobian(Qfun, Pfun):
    return s.Matrix([[s.diff(Qfun, q), s.diff(Qfun, p)],
                     [s.diff(Pfun, q), s.diff(Pfun, p)]])


M_swap = jacobian(p, -q)
M_squeeze = s.diag(lam, 1/lam)
M_osc = jacobian(Qoc, Poc)

zero_matrix('the swap Jacobian equals J', M_swap - J)
zero_matrix('the swap satisfies M J M^T = J', M_swap*J*M_swap.T - J)

M_squeeze = s.diag(lam, 1/lam)
zero_matrix('the squeeze satisfies M J M^T = J', M_squeeze*J*M_squeeze.T - J)
zero_matrix('the squeeze satisfies M^T J M = J', M_squeeze.T*J*M_squeeze - J)
truth('the source form (M^T)^{-1} J M = J fails for the squeeze',
      s.simplify((M_squeeze.T).inv()*J*M_squeeze - J) != s.zeros(2))
truth('the source form also fails for the swap',
      s.simplify((M_swap.T).inv()*J*M_swap - J) != s.zeros(2))

M_osc = jacobian(Qoc, Poc)
zero_matrix('the oscillator Jacobian is symplectic', M_osc*J*M_osc.T - J)

print(f'\nRESULT: {len(checks)} checks passed. No failed assertions.')
