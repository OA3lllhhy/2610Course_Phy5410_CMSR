#!/usr/bin/env python3
"""Independent exact checks of Poisson, flow, HJ and action-angle results.

Requires SymPy. Positive-root formulas apply inside the stated local branch.
These algebra checks do not prove global existence or Taylor convergence.
"""
import platform
import sympy as s

checks = []


def exact(name, actual, expected=0):
    residual = s.trigsimp(s.simplify(s.expand(actual - expected)))
    assert residual == 0, f'{name}: {residual}'
    checks.append(name)
    print('PASS', name)


def matrix(name, actual, expected):
    residual = (actual - expected).applyfunc(s.simplify)
    assert residual.is_zero_matrix, f'{name}: {residual}'
    checks.append(name)
    print('PASS', name)


def pb(u, v, qs, ps):
    return sum(s.diff(u, q)*s.diff(v, p)-s.diff(u, p)*s.diff(v, q)
               for q, p in zip(qs, ps))


print('PHY5110 audit: Lectures 21--24')
print(f'Python {platform.python_version()}, SymPy {s.__version__}\n')
q, p, Q, P, t, a, eps = s.symbols('q p Q P t a eps', real=True)
m, w, E, I = s.symbols('m omega E I', positive=True)
PB = lambda u, v: pb(u, v, [q], [p])
J = s.Matrix([[0, 1], [-1, 0]])

# Infinitesimal test: an arbitrary symmetric Hessian, then exact counterexample.
h11, h12, h22 = s.symbols('h11 h12 h22', real=True)
A = s.Matrix([[h11, h12], [h12, h22]])
M = s.eye(2)+eps*J*A
residual = M*J*M.T-J
matrix('arbitrary Hessian: zero first-order symplectic defect',
       residual.diff(eps).subs(eps, 0), s.zeros(2))
matrix('arbitrary Hessian: exact quadratic defect', residual,
       -eps**2*J*A*J*A*J)
Euler = s.eye(2)+eps*J
exact('Euler oscillator step has determinant 1+eps^2', Euler.det(), 1+eps**2)
rotation = s.Matrix([[s.cos(a), s.sin(a)], [-s.sin(a), s.cos(a)]])
matrix('exact oscillator-generator flow is symplectic', rotation*J*rotation.T, J)
exact('exact rotation has positive determinant', rotation.det(), 1)
squeeze = s.diag(s.exp(a), s.exp(-a))
matrix('exact squeeze is symplectic', squeeze*J*squeeze.T, J)
swap_without_sign = s.Matrix([[0, 1], [1, 0]])
matrix('unsigned swap is anti-symplectic', swap_without_sign*J*swap_without_sign.T, -J)
reflection = s.diag(1, -1)
matrix('momentum reflection is anti-symplectic', reflection*J*reflection.T, -J)
matrix('composition of two symplectic maps is symplectic',
       (squeeze*rotation)*J*(squeeze*rotation).T, J)

# Fundamental brackets and arbitrary-function algebra, not just polynomial examples.
exact('fundamental coordinate bracket', PB(q, q))
exact('fundamental momentum bracket', PB(p, p))
exact('fundamental mixed bracket', PB(q, p), 1)
u = s.Function('u')(q, p, t)
v = s.Function('v')(q, p, t)
z = s.Function('z')(q, p, t)
exact('arbitrary-function antisymmetry', PB(u, v)+PB(v, u))
exact('arbitrary-function product rule', PB(u, v*z)-v*PB(u, z)-z*PB(u, v))
exact('arbitrary-function Jacobi identity', PB(u, PB(v, z))+PB(v, PB(z, u))+PB(z, PB(u, v)))
H = s.Function('H')(q, p, t)
D = lambda f: s.diff(f, t)+PB(f, H)
exact('Poisson theorem identity including explicit time dependence',
      D(PB(u, v))-PB(D(u), v)-PB(u, D(v)))
nonlinear = s.Matrix([q, p+q**2])
Mn = nonlinear.jacobian([q, p])
matrix('nonlinear momentum shear is symplectic', Mn*J*Mn.T, J)
uf = Q**2*P+Q
vf = Q*P**2+P
old = {Q: q, P: p+q**2}
exact('observable bracket invariance for a nonlinear canonical map',
      PB(uf.subs(old), vf.subs(old)), pb(uf, vf, [Q], [P]).subs(old))
exact('free-particle explicitly time-dependent constant',
      s.diff(q-p*t/m, t)+PB(q-p*t/m, p**2/(2*m)))

x, y, zz, px, py, pz = s.symbols('x y z px py pz', real=True)
PB3 = lambda f, g: pb(f, g, [x, y, zz], [px, py, pz])
Lx, Ly, Lz = y*pz-zz*py, zz*px-x*pz, x*py-y*px
exact('angular momentum bracket xy', PB3(Lx, Ly), Lz)
exact('angular momentum bracket yz', PB3(Ly, Lz), Lx)
exact('angular momentum bracket zx', PB3(Lz, Lx), Ly)

# Lie series and genuinely nonautonomous correction.
acc = s.symbols('a0', real=True)
Hf = p**2/(2*m)-m*acc*q
first, second = PB(q, Hf), PB(PB(q, Hf), Hf)
exact('constant force: first bracket', first, p/m)
exact('constant force: second bracket', second, acc)
exact('constant force: third bracket vanishes', PB(second, Hf))
q0, p0 = s.symbols('q0 p0', real=True)
qt, pt = q0+p0*t/m+acc*t**2/2, p0+m*acc*t
exact('constant force: velocity', s.diff(qt, t), pt/m)
exact('constant force: momentum equation', s.diff(pt, t), m*acc)
exact('constant force: conserved Hamiltonian', Hf.subs({q: qt, p: pt}), Hf.subs({q: q0, p: p0}))
Ho = p**2/(2*m)+m*w**2*q**2/2
Y = q
for k, expected in enumerate([p/m, -w**2*q, -w**2*p/m, w**4*q, w**4*p/m], 1):
    Y = PB(Y, Ho)
    exact(f'oscillator: nested bracket {k}', Y, expected)
qo = q0*s.cos(w*t)+p0*s.sin(w*t)/(m*w)
po = p0*s.cos(w*t)-m*w*q0*s.sin(w*t)
exact('oscillator Lie solution: coordinate equation', s.diff(qo, t), po/m)
exact('oscillator Lie solution: momentum equation', s.diff(po, t), -m*w**2*qo)
Ht = t*p**2/(2*m)
exact('nonautonomous extra acceleration term',
      PB(PB(q, Ht), Ht)+PB(q, s.diff(Ht, t)), p/m)
exact('translation generator', PB(q, p), 1)
exact('squeeze coordinate generator', PB(q, q*p), q)
exact('squeeze momentum generator', PB(p, q*p), -p)

# HJ: exact antiderivative, parameter derivative and local mixed-Hessian rank.
root = s.sqrt(2*m*E-m**2*w**2*q**2)
W = q*root/2+E*s.asin(q*s.sqrt(m*w**2/(2*E)))/w
S = W-E*t
exact('oscillator W differentiates to the positive momentum branch', s.diff(W, q), root)
time_derivative = s.asin(q*s.sqrt(m*w**2/(2*E)))/w
exact('oscillator energy derivative gives the local time coordinate', s.diff(W, E), time_derivative)
exact('oscillator complete integral solves the HJ PDE',
      s.diff(S, q)**2/(2*m)+m*w**2*q**2/2+s.diff(S, t))
exact('oscillator mixed Hessian equals m/p on its open branch', s.diff(S, q, E), m/root)
theta0 = s.symbols('theta0', real=True)
Amp = s.sqrt(2*E/(m*w**2))
qhj, phj = Amp*s.sin(w*t+theta0), m*w*Amp*s.cos(w*t+theta0)
exact('HJ oscillator: coordinate equation', s.diff(qhj, t), phj/m)
exact('HJ oscillator: momentum equation', s.diff(phj, t), -m*w**2*qhj)
exact('HJ oscillator: Hamiltonian is E', Ho.subs({q: qhj, p: phj}), E)
Lorbit = phj**2/(2*m)-m*w**2*qhj**2/2
Son = E*(s.sin(2*w*t+2*theta0)-s.sin(2*theta0))/(2*w)
exact('on-orbit action has derivative L', s.diff(Son, t), Lorbit)
exact('on-orbit action vanishes at its reference endpoint', Son.subs(t, 0))

# Separation, relative-phase orbit geometry, and central-force quadratures.
q1, q2, p1, p2 = s.symbols('q1 q2 p1 p2', real=True)
V1, V2 = s.Function('V1')(q1), s.Function('V2')(q2)
alpha = s.symbols('alpha', real=True)
H2 = (p1**2+p2**2)/(2*m)+V1+V2
exact('additive separation recombines to the total energy',
      H2.subs({p1**2: 2*m*(alpha-V1), p2**2: 2*m*(E-alpha-V2)}), E)
phase, delta = s.symbols('phase delta', real=True)
X, Y = s.sin(phase), s.sin(phase+delta)
exact('isotropic oscillator eliminated-time orbit',
      X**2+Y**2-2*X*Y*s.cos(delta), s.sin(delta)**2)
exact('line condition permits unequal amplitudes', (Y-X).subs(delta, 0))
exact('equal amplitudes with quarter-cycle phase give a circle',
      (X**2+Y**2).subs(delta, s.pi/2), 1)
r, ell = s.symbols('r ell', real=True)
Vr = s.Function('V')(r)
pr = s.sqrt(2*m*(E-Vr)-ell**2/r**2)
exact('central-force radial quadrature solves the separated HJ equation',
      pr**2/(2*m)+ell**2/(2*m*r**2)+Vr, E)
exact('radial energy derivative yields dt/dr', s.diff(pr, E), m/pr)
exact('radial angular-momentum derivative yields minus dtheta/dr', s.diff(pr, ell), -ell/(r**2*pr))

# Action from an independent elementary integral and exact canonical check.
u_int = s.symbols('u', real=True)
area_factor = s.integrate(s.sqrt(1-u_int**2), (u_int, -1, 1))
exact('semicircle area in the rescaled action integral', area_factor, s.pi/2)
action = 2*E*area_factor/(s.pi*w)
exact('oscillator normalized action', action, E/w)
exact('action derivative equals period divided by 2pi', s.diff(action, E), 1/w)
phi = s.symbols('phi', real=True)
qa, pa = s.sqrt(2*I/(m*w))*s.sin(phi), s.sqrt(2*m*w*I)*s.cos(phi)
exact('action-angle transformation is canonical', pb(qa, pa, [phi], [I]), 1)
exact('action-angle Hamiltonian', pa**2/(2*m)+m*w**2*qa**2/2, w*I)
exact('characteristic-function angle derivative',
      s.diff(W.subs(E, w*I), I), s.asin(q*s.sqrt(m*w/(2*I))))
exact('HJ constant and moving angle are related by omega',
      s.diff(W.subs(E, w*I), I), w*s.diff(W, E).subs(E, w*I))
hbar = s.symbols('hbar', positive=True)
n = s.symbols('n', integer=True, nonnegative=True)
exact('WKB action gives the oscillator zero-point shift',
      (w*I).subs(I, hbar*(n+s.Rational(1, 2))), hbar*w*(n+s.Rational(1, 2)))

print(f'\nRESULT: {len(checks)} checks passed. No failed assertions.')
