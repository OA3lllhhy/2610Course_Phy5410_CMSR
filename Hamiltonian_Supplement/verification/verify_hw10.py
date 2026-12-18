"""Exact checks of HW10 and the HJT exam guide.

The optional elementary primitives are verified after the branch substitutions
stated in the text. Checks do not replace domain or completeness arguments.
"""
import sympy as s

passed = []


def check(name, expression):
    if isinstance(expression, s.MatrixBase):
        residual = expression.applyfunc(lambda x: s.trigsimp(s.simplify(x)))
        ok = residual.is_zero_matrix
    else:
        residual = s.trigsimp(s.simplify(s.expand(expression)))
        ok = residual == 0
    assert ok, f'{name}: {residual}'
    passed.append(name)
    print('PASS', name)


def pb(f, h, qs, ps):
    return sum(s.diff(f, q)*s.diff(h, p)-s.diff(f, p)*s.diff(h, q)
               for q, p in zip(qs, ps))


m, w, g = s.symbols('m omega g', positive=True)
q, p, t, alpha, beta = s.symbols('q p t alpha beta', real=True)
S = m*w*(q*q+alpha*alpha)*s.cot(w*t)/2-m*w*q*alpha*s.csc(w*t)
Sq = m*w*(q*s.cot(w*t)-alpha*s.csc(w*t))
St = -m*w*w*(q*q+alpha*alpha)*s.csc(w*t)**2/2 + m*w*w*q*alpha*s.csc(w*t)*s.cot(w*t)
Sa = m*w*(alpha*s.cot(w*t)-q*s.csc(w*t))
check('P1 derivative with respect to q', s.diff(S, q)-Sq)
check('P1 derivative with respect to t', s.diff(S, t)-St)
check('P1 derivative with respect to alpha', s.diff(S, alpha)-Sa)
check('P1 time-dependent HJ residual', St+Sq**2/(2*m)+m*w*w*q*q/2)
check('P1 mixed Hessian is nonzero on sin(omega t) != 0',
      s.diff(S, q, alpha)+m*w*s.csc(w*t))
qt = alpha*s.cos(w*t)-beta*s.sin(w*t)/(m*w)
pt = -m*w*alpha*s.sin(w*t)-beta*s.cos(w*t)
check('P1 parameter equation produces the trajectory', Sa.subs(q, qt)-beta)
check('P1 momentum from S_q', Sq.subs(q, qt)-pt)
check('P1 Hamilton coordinate equation', s.diff(qt, t)-pt/m)
check('P1 Hamilton momentum equation', s.diff(pt, t)+m*w*w*qt)
check('P1 initial-position limit', s.limit(qt, t, 0)-alpha)
check('P1 initial-momentum limit', s.limit(pt, t, 0)+beta)
check('P1 conserved energy', pt**2/(2*m)+m*w*w*qt**2/2
      -m*w*w*alpha**2/2-beta**2/(2*m))

x, y, a, b, E = s.symbols('x y a b E', real=True)
sigma = s.symbols('sigma', integer=True)
D = 2*m*(E-m*g*y)-a*a
Ypositive = -D**s.Rational(3, 2)/(3*m*m*g)
pypositive = s.sqrt(D)
check('P2 vertical quadrature derivative', s.diff(Ypositive, y)-pypositive)
check('P2 quadrature energy derivative', s.diff(Ypositive, E)+pypositive/(m*g))
check('P2 quadrature horizontal-momentum derivative',
      s.diff(Ypositive, a)-a*pypositive/(m*m*g))
Ssep = a*x+Ypositive-E*t
check('P2 separated HJ residual', s.diff(Ssep, t)
      +(s.diff(Ssep, x)**2+s.diff(Ssep, y)**2)/(2*m)+m*g*y)
mixed = s.Matrix([[s.diff(Ssep, qi, par) for par in (a, E)] for qi in (x, y)])
check('P2 mixed Hessian on the positive branch', mixed.det()-m/pypositive)
pxt, pyt = a, b-m*g*t
xt, yt = a*t/m, b*t/m-g*t*t/2
check('P2 beta_E has the required constant value', -pyt/(m*g)-t+b/(m*g))
check('P2 beta_a has the required constant value', xt+a*pyt/(m*m*g)-a*b/(m*m*g))
check('P2 trajectory recovers the vertical energy equation',
      a*a+pyt*pyt+2*m*m*g*yt-a*a-b*b)
check('P2 horizontal Hamilton equation', s.diff(xt, t)-pxt/m)
check('P2 vertical Hamilton equation', s.diff(yt, t)-pyt/m)
check('P2 gravity force equation', s.diff(pyt, t)+m*g)
Sf = a*x+(b-m*g*t)*y-(a*a+b*b)*t/(2*m)+b*g*t*t/2-m*g*g*t**3/6
check('P2 global time-dependent complete integral',
      s.diff(Sf, t)+(s.diff(Sf, x)**2+s.diff(Sf, y)**2)/(2*m)+m*g*y)
check('P2 global generator constant a relation', s.diff(Sf, a)-(x-a*t/m))
check('P2 global generator constant b relation', s.diff(Sf, b)-(y-b*t/m+g*t*t/2))
Mf = s.Matrix([[s.diff(Sf, qi, par) for par in (a, b)] for qi in (x, y)])
check('P2 global mixed Hessian remains identity at the apex', Mf-s.eye(2))
v0 = s.symbols('v0', positive=True)
angle = s.symbols('vartheta', real=True)
orbit = x*s.tan(angle)-g*x*x/(2*v0*v0*s.cos(angle)**2)
check('P2 elimination of time gives the orbit',
      orbit.subs(x, v0*s.cos(angle)*t)-(v0*s.sin(angle)*t-g*t*t/2))

r, theta = s.symbols('r theta', positive=True)
pr, ptheta, k, Lam = s.symbols('pr ptheta k Lambda', real=True)
H = (pr**2+ptheta**2/r**2)/(2*m)+m*w*w*r*r/2+k/(r*r*s.sin(theta)**2)
sep = ptheta**2+2*m*k/s.sin(theta)**2
check('P3 multiply-and-rearrange separation identity',
      2*m*r*r*(H-E)-(r*r*pr*pr+m*m*w*w*r**4+sep-2*m*E*r*r))
pr2 = 2*m*E-m*m*w*w*r*r-Lam/(r*r)
ptheta2 = Lam-2*m*k/s.sin(theta)**2
check('P3 separated squared momenta solve HJ for arbitrary real k',
      H.subs({pr**2: pr2, ptheta**2: ptheta2}, simultaneous=True)-E)
check('P3 separation constant is conserved', pb(sep, H, [r, theta], [pr, ptheta]))
check('P3 theta momentum is generally not conserved',
      -s.diff(H, theta)-2*k*s.cos(theta)/(r*r*s.sin(theta)**3))
prfun, pthfun = s.sqrt(pr2), s.sqrt(ptheta2)
check('P3 radial energy derivative', s.diff(prfun, E)-m/prfun)
check('P3 radial separation-constant derivative', s.diff(prfun, Lam)+1/(2*r*r*prfun))
check('P3 angular separation-constant derivative', s.diff(pthfun, Lam)-1/(2*pthfun))
M3 = s.Matrix([[s.diff(prfun, par) for par in (E, Lam)],
               [s.diff(pthfun, par) for par in (E, Lam)]])
check('P3 complete-integral mixed Hessian', M3.det()-m/(2*prfun*pthfun))

# Elementary primitives: compare derivatives in substitution coordinates.
u, u0, d, chi = s.symbols('u u0 d chi', positive=True)
u_sub = u0+d*s.cos(chi)
check('P3 radial quadratic completes the square',
      (-m*m*w*w*u*u+2*m*E*u-Lam).subs(
          {E: m*w*w*u0, Lam: m*m*w*w*(u0*u0-d*d)})
      -m*m*w*w*(d*d-(u-u0)**2))
check('P3 radial rational decomposition',
      d*d*s.sin(chi)**2/u_sub
      -(u0-d*s.cos(chi)-(u0*u0-d*d)/u_sub))
c, h, B, psi = s.symbols('c h B psi', positive=True)
Lpositive = B+c  # The optional angular primitive assumes Lambda > B > 0.
angular_primitive = -s.sqrt(Lpositive)*psi+s.sqrt(B)*s.atan(s.sqrt(B/Lpositive)*s.tan(psi))
angular_integrand = -s.sqrt(Lpositive)*(1-(B/Lpositive)/(1-(1-B/Lpositive)*s.sin(psi)**2))
check('P3 explicit angular primitive after cosine-sine substitution',
      s.diff(angular_primitive, psi)-angular_integrand)

# Half-angle expression in a domain with u0>d>0, parameterized by u0=d+h.
u0pos = d+h
sqrtprod = s.sqrt(h*(2*d+h))
Fr = m*w*(d*s.sin(chi)/2-u0pos*chi/2
     +sqrtprod*s.atan(s.sqrt(h/(2*d+h))*s.tan(chi/2)))
target = -m*w*d*d*s.sin(chi)**2/(2*(u0pos+d*s.cos(chi)))
expr = s.diff(Fr, chi)-target
z = s.symbols('z', real=True)
expr = s.expand_trig(expr).subs({s.sin(chi): 2*z/(1+z*z),
    s.cos(chi): (1-z*z)/(1+z*z), s.tan(chi/2): z,
    s.cos(chi/2)**2: 1/(1+z*z)})
check('P3 explicit radial primitive on the stated real branch', expr)

print(f'\n{len(passed)} HW10 symbolic checks passed.')
print('Scope: stated local branches; no assertion about marking policy or global single-valuedness.')
