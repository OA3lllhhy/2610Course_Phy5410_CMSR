"""Check nontrivial algebra used in the standalone Hamiltonian supplement.

Run with Python 3 and SymPy. Domain, branch, and global statements are argued
in the text; these symbolic checks do not replace those arguments.
"""
import sympy as s

passed = []


def check(name, value):
    if isinstance(value, s.MatrixBase):
        ok = all(s.simplify(x) == 0 for x in value)
    else:
        ok = s.simplify(value) == 0
    if not ok:
        raise AssertionError(f"{name}: {s.simplify(value)}")
    passed.append(name)
    print(f"PASS {name}")


def pb(f, g, qs, ps):
    return sum(s.diff(f, q)*s.diff(g, p)-s.diff(f, p)*s.diff(g, q)
               for q, p in zip(qs, ps))


m, w, E, a = s.symbols('m omega E a', positive=True)
q, p, t = s.symbols('q p t', real=True)
q1, q2, p1, p2, v1, v2, lam, k = s.symbols(
    'q1 q2 p1 p2 v1 v2 lambda k', real=True)
A = m*s.Matrix([[1, lam], [lam, 1]])
vv = s.Matrix([v1, v2])
pp = s.Matrix([p1, p2])
vel = A.inv()*pp
L = (vv.T*A*vv)[0]/2-k*(q1*q1+q2*q2)/2
H = (pp.T*A.inv()*pp)[0]/2+k*(q1*q1+q2*q2)/2
check('coupled Legendre transform',
      (pp.T*vel)[0]-L.subs({v1:vel[0],v2:vel[1]}, simultaneous=True)-H)
check('Hamilton momentum Hessian equals inverse mass matrix',
      s.hessian(H, (p1,p2))-A.inv())
check('coupled Hamilton velocity',s.Matrix([s.diff(H,p1),s.diff(H,p2)])-vel)

b = s.Function('a')(t)
V = s.Function('V')(q)
Hg = (p-b)**2/(2*m)+V
check('linear velocity term Hamiltonian time derivative',
      s.diff(Hg,t)+(p-b)*s.diff(b,t)/m)
check('explicit-time free-particle first integral',
      pb(q-p*t/m,p*p/(2*m),[q],[p])+s.diff(q-p*t/m,t))
check('polynomial Poisson bracket',pb(q*q*p,q*p*p,[q],[p])-3*q*q*p*p)

x,y,z,px,py,pz=s.symbols('x y z px py pz',real=True)
Lx=y*pz-z*py; Ly=z*px-x*pz; Lz=x*py-y*px
check('angular momentum bracket',pb(Lx,Ly,[x,y,z],[px,py,pz])-Lz)
f=q1*q1*p1+q2*p2*p2
g=q1*p2+q2*q2*p1
h=q1*q2+p1*p2*p2
qs=[q1,q2]; ps=[p1,p2]
check('Jacobi identity on mixed polynomials',
      pb(f,pb(g,h,qs,ps),qs,ps)+pb(g,pb(h,f,qs,ps),qs,ps)
      +pb(h,pb(f,g,qs,ps),qs,ps))

qp=s.symbols('q_positive',positive=True)
check('logarithmic canonical transformation',pb(s.log(qp),qp*p,[qp],[p])-1)
check('cubic canonical transformation',pb(q**3,p/(3*q*q),[q],[p])-1)
check('scaled coordinate-momentum swap',pb(p/(m*w),-m*w*q,[q],[p])-1)
Jmat=s.Matrix([[0,0,1,0],[0,0,0,1],[-1,0,0,0],[0,-1,0,0]])
M=s.diag(2,1,1,s.Rational(1,2))
check('volume counterexample determinant',M.det()-1)
assert M*Jmat*M.T != Jmat
passed.append('volume-preserving counterexample is not symplectic')
print('PASS volume-preserving counterexample is not symplectic')

Q,P=s.symbols('Q P',real=True)
at=s.Function('shift')(t)
K=P*P/(2*m)+m*w*w*(Q+at)**2/2-s.diff(at,t)*P
Qdot=s.diff(K,P); Pdot=-s.diff(K,Q)
Qddot=s.diff(Qdot,Q)*Qdot+s.diff(Qdot,P)*Pdot+s.diff(Qdot,t)
check('time-dependent translation acceleration',
      Qddot+w*w*(Q+at)+s.diff(at,t,2))

alpha=s.symbols('alpha',real=True)
S=alpha*q-alpha*alpha*t/(2*m)
check('free-particle HJ complete integral',s.diff(S,t)+s.diff(S,q)**2/(2*m))
Sneg=-s.sqrt(2*m*E)*q-E*t
check('negative-momentum HJ branch',s.diff(Sneg,t)+s.diff(Sneg,q)**2/(2*m))

amp=s.sqrt(2*E/(m*w*w))
W=m*w*(q*s.sqrt(amp*amp-q*q)+amp*amp*s.asin(q/amp))/2
check('oscillator W_q equals positive momentum',
      s.diff(W,q)-m*w*s.sqrt(amp*amp-q*q))
check('oscillator W_E cancellation',s.diff(W,E)-s.asin(q/amp)/w)
check('oscillator stationary HJ',s.diff(W,q)**2/(2*m)+m*w*w*q*q/2-E)
D=p*p+m*m*w*w*q*q
theta_q=m*w*p/D; theta_p=-m*w*q/D
J=(p*p/(2*m)+m*w*w*q*q/2)/w
check('action-angle Poisson bracket',theta_q*s.diff(J,p)-theta_p*s.diff(J,q)-1)
jj,theta=s.symbols('J theta',positive=True)
qq=s.sqrt(2*jj/(m*w))*s.sin(theta)
ppp=s.sqrt(2*m*w*jj)*s.cos(theta)
G=jj*s.sin(theta)*s.cos(theta)
check('action-angle one-form theta coefficient',ppp*s.diff(qq,theta)-jj-s.diff(G,theta))
check('action-angle one-form J coefficient',ppp*s.diff(qq,jj)-s.diff(G,jj))

grav=s.symbols('g',positive=True)
Wgrav=-2*s.sqrt(2*m)*(E-m*grav*q)**s.Rational(3,2)/(3*m*grav)
check('uniform-gravity W_q',s.diff(Wgrav,q)-s.sqrt(2*m*(E-m*grav*q)))
check('uniform-gravity W_E',s.diff(Wgrav,E)+s.sqrt(2*m*(E-m*grav*q))/(m*grav))

r,ell,kappa=s.symbols('r ell kappa',positive=True)
pr=s.sqrt(2*m*E+2*m*kappa/r-ell*ell/(r*r))
check('Kepler momentum energy derivative',s.diff(pr,E)-m/pr)
check('Kepler momentum angular derivative',s.diff(pr,ell)+ell/(r*r*pr))
ee,semi,eta=s.symbols('e semimajor eta',positive=True)
rr=semi*(1-ee*s.cos(eta))
dt=s.sqrt(m*semi**3/kappa)*(1-ee*s.cos(eta))
rdot=s.diff(rr,eta)/dt
ell2=m*kappa*semi*(1-ee*ee)
check('Kepler ellipse energy in eccentric anomaly',
      m*rdot*rdot/2+ell2/(2*m*rr*rr)-kappa/rr+kappa/(2*semi))
cosphi=(s.cos(eta)-ee)/(1-ee*s.cos(eta))
check('Kepler conic and anomaly radius agree',
      rr-semi*(1-ee*ee)/(1+ee*cosphi))

gauge=s.Function('gauge')(q,t)
Sbase=s.Function('S')(q,t)
Pprime=s.diff(Sbase+gauge,q)
check('HJ gauge cancellation',
      s.diff(Sbase+gauge,t)+(Pprime-s.diff(gauge,q))**2/(2*m)
      +V-s.diff(gauge,t)-(s.diff(Sbase,t)+s.diff(Sbase,q)**2/(2*m)+V))

print(f'\n{len(passed)} symbolic checks passed.')
print('Scope: algebraic identities only; local domains and branch assumptions are in the handout.')
