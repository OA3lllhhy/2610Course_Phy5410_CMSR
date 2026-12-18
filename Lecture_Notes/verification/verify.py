#!/usr/bin/env python3
"""Reproducible algebraic/numerical audit. Requires sympy; uses c=1 in scattering tests."""
from __future__ import annotations
import math
import platform
import sympy as s

checks: list[str] = []


def exact(name, actual, expected=0):
    difference = s.trigsimp(s.simplify(actual - expected))
    assert difference == 0, f'{name}: residual {difference}'
    checks.append(name)
    print(f'PASS {name}')


def numeric(name, actual, expected, tol=1e-11):
    assert math.isclose(float(actual), float(expected), rel_tol=tol, abs_tol=tol), (
        f'{name}: {actual} vs {expected}')
    checks.append(name)
    print(f'PASS {name}')


def truth(name, condition):
    assert condition, name
    checks.append(name)
    print(f'PASS {name}')


print('PHY5110 complete lecture-notes audit: retained Lectures 9--12 checks')
print(f'Python {platform.python_version()}, SymPy {s.__version__}')
print('Symbolic checks use explicit assumptions; numerical tolerance is 1e-11 unless stated.\n')

# Lecture 9. Energy variables use c=1 to avoid irrelevant unit factors.
E, a, b, W = s.symbols('E a b W', positive=True)
P, beta, px, py, ez = s.symbols('P beta px py ez', real=True)
gam = 1 / s.sqrt(1-beta**2)
exact('Lorentz mass-shell invariance', (gam*(ez+beta*px))**2
      -(gam*(px+beta*ez))**2-py**2, ez**2-px**2-py**2)
exact('stationary-target invariant COM energy', (E+b)**2-(E**2-a**2), a**2+b**2+2*b*E)
# Substitute the defining COM speed before checking this relation.
exact('total COM energy squared', ((E-(P/E)*P)**2/(1-(P/E)**2)), E**2-P**2)
K = W**4+a**4+b**4-2*W**2*a**2-2*W**2*b**2-2*a**2*b**2
E3 = (W**2+a**2-b**2)/(2*W)
E4 = (W**2+b**2-a**2)/(2*W)
pstar2 = K/(4*W**2)
exact('two-body COM energy sum', E3+E4, W)
exact('two-body particle-3 mass shell', E3**2-pstar2, a**2)
exact('two-body particle-4 mass shell', E4**2-pstar2, b**2)
exact('Kallen factorization', K, (W**2-(a+b)**2)*(W**2-(a-b)**2))
eta = (a*a+b*E)/(b*(E+b))
exact('fixed-target elastic eta minus one', eta-1, (a*a-b*b)/(b*(E+b)))
z, th = s.symbols('z th', real=True)
exact('scattering angular derivative', s.diff(s.sin(th)/(s.cos(th)+z), th),
      (1+z*s.cos(th))/(z+s.cos(th))**2)
zpos = s.symbols('zpos', positive=True)
exact('forward cone maximum tangent squared',
      (1-1/zpos**2)/(zpos-1/zpos)**2, 1/(zpos**2-1))


def boost(e, x, y, B):
    G=1/math.sqrt(1-B*B)
    return (G*(e+B*x), G*(x+B*e), y)


def scattering_case(name, m1, m2, e1, angle, expected_angle):
    p1=math.sqrt(e1*e1-m1*m1)
    total=e1+m2
    w=math.sqrt(total*total-p1*p1)
    B=p1/total
    e3=(w*w+m1*m1-m2*m2)/(2*w)
    e4=w-e3
    p=math.sqrt(e3*e3-m1*m1)
    u=math.radians(angle)
    k3=boost(e3,p*math.cos(u),p*math.sin(u),B)
    k4=boost(e4,-p*math.cos(u),-p*math.sin(u),B)
    numeric(name+' particle 3 invariant', k3[0]**2-k3[1]**2-k3[2]**2, m1*m1)
    numeric(name+' particle 4 invariant', k4[0]**2-k4[1]**2-k4[2]**2, m2*m2)
    for label, v, target in zip(('energy','px','py'),
                               (k3[i]+k4[i] for i in range(3)), (total,p1,0)):
        numeric(name+' conserved '+label, v, target)
    theta=math.degrees(math.atan2(k3[2],k3[1]))
    numeric(name+' lab angle', theta, expected_angle)
    print(f'  particle 3 (E, px, py) = {k3}; angle = {theta:.10f} deg')
    return k3

v=scattering_case('equal mass',1,1,3,60,math.degrees(math.atan(1/math.sqrt(6))))
for label, val, target in zip(('E','px','py'), v, (2.5,3/math.sqrt(2),math.sqrt(3)/2)):
    numeric('equal mass printed '+label,val,target)
v=scattering_case('backward case',1,2,2,150,118.13730796252548)
for label, val, target in zip(('E','px','py'),v,
        ((20-3*math.sqrt(3))/13,(5*math.sqrt(3)-12)/13,math.sqrt(3/13))):
    numeric('backward case printed '+label,val,target)

# Generalized-coordinate Euler operator with q, qdot, qddot treated independently.
t=s.symbols('t',real=True)
q,r,u,v,A,B=s.symbols('q r u v A B',real=True)

def D(f):
    return s.diff(f,t)+u*s.diff(f,q)+v*s.diff(f,r)+A*s.diff(f,u)+B*s.diff(f,v)


def EL(L, coord=q, vel=u):
    return s.simplify(D(s.diff(L,vel))-s.diff(L,coord))

m,l,g,R=s.symbols('m l g R',positive=True)
x,y,theta=s.symbols('x y theta',real=True)
f1=s.Matrix([0,0,1]); hp=s.symbols('hp',real=True)
f2=s.Matrix([-hp,1,0])
truth('curve constraints have rank two',s.Matrix.vstack(f1.T,f2.T).rank()==2)
truth('knife constraint has rank one',s.Matrix([[-s.sin(theta),s.cos(theta),0]]).rank()==1)
truth('upright wheel velocity constraints have rank two',
      s.Matrix([[1,0,0,-R*s.cos(theta)],[0,1,0,-R*s.sin(theta)]]).rank()==2)
exact('straight-track rolling is an exact derivative', D(q-R*r),u-R*v)
h=s.Function('h')(q); V=s.Function('V')(q)
Lcurve=m*(1+s.diff(h,q)**2)*u*u/2-V
exact('curve-coordinate Euler equation',EL(Lcurve),
      m*(1+s.diff(h,q)**2)*A+m*s.diff(h,q)*s.diff(h,q,2)*u*u+s.diff(V,q))
m1,m2=s.symbols('m1 m2',positive=True)
M=m1+m2
omega,vx,vy=s.symbols('omega vx vy',real=True)
e=s.Matrix([s.cos(theta),s.sin(theta)])
n=s.Matrix([-s.sin(theta),s.cos(theta)])
VG=s.Matrix([vx,vy])
v1=VG-m2/M*l*omega*n; v2=VG+m1/M*l*omega*n
exact('rod kinetic-energy decomposition',(m1*v1.dot(v1)+m2*v2.dot(v2))/2,
      M*VG.dot(VG)/2+(m1*m2/M)*l*l*omega*omega/2)
exact('rod normal orthogonality',e.dot(n))
for j,vel in enumerate((VG-l*omega*n/2,VG+l*omega*n/2),1):
    exact(f'rod endpoint {j} axial no-slip projection',vel.dot(e),VG.dot(e))

# A genuinely time-dependent 2-coordinate map checks the kinetic identity.
rmap=s.Matrix([q*s.cos(t)-r*s.sin(t)+t*t,q*s.sin(t)+r*s.cos(t)])
vel=rmap.diff(t)+rmap.diff(q)*u+rmap.diff(r)*v
acc=vel.diff(t)+vel.diff(q)*u+vel.diff(r)*v+vel.diff(u)*A+vel.diff(v)*B
T=m*vel.dot(vel)/2
for coord, speed in ((q,u),(r,v)):
    exact('moving-map kinetic identity for '+str(coord), EL(T,coord,speed),m*acc.dot(rmap.diff(coord)))

# Lecture 11: polar acceleration, pendulum, pulley and damping.
er=s.Matrix([s.sin(r),-s.cos(r)])
et=s.Matrix([s.cos(r),s.sin(r)])
rpolar=q*er
vpolar=rpolar.diff(q)*u+rpolar.diff(r)*v
apolar=vpolar.diff(q)*u+vpolar.diff(r)*v+vpolar.diff(u)*A+vpolar.diff(v)*B
expected=(A-q*v*v)*er+(q*B+2*u*v)*et
for i in range(2): exact(f'polar acceleration component {i}',apolar[i],expected[i])
Lp=m*l*l*u*u/2+m*g*l*s.cos(q)
exact('pendulum Euler equation',EL(Lp),m*l*l*A+m*g*l*s.sin(q))
pend_acc=-g/l*s.sin(q)
energy=m*l*l*u*u/2+m*g*l*(1-s.cos(q))
exact('pendulum energy derivative',D(energy).subs(A,pend_acc))
erq=s.Matrix([s.sin(q),-s.cos(q)]); etq=s.Matrix([s.cos(q),s.sin(q)])
tau=m*l*u*u+m*g*s.cos(q)
force=s.Matrix([0,-m*g])-tau*erq
accp=-l*u*u*erq+l*pend_acc*etq
for i in range(2): exact(f'pendulum full Newton equation {i}',force[i],m*accp[i])
a_at=(m2-m1)*g/(m1+m2); tension=2*m1*m2*g/(m1+m2)
exact('Atwood mass 2 Newton equation',m2*g-tension,m2*a_at)
exact('Atwood mass 1 Newton equation',tension-m1*g,m1*a_at)

mass,k,b=s.symbols('mass k b',positive=True)
Losc=mass*u*u/2-k*q*q/2
exact('spring-damper Euler equation',EL(Losc)+b*u,mass*A+b*u+k*q)
exact('spring-damper energy loss',D(mass*u*u/2+k*q*q/2).subs(A,(-b*u-k*q)/mass),-b*u*u)
alpha,wd,x0,v0=s.symbols('alpha wd x0 v0',positive=True)
sol=s.exp(-alpha*t)*(x0*s.cos(wd*t)+(v0+alpha*x0)/wd*s.sin(wd*t))
exact('underdamped solution ODE',s.diff(sol,t,2)+2*alpha*s.diff(sol,t)+(wd*wd+alpha*alpha)*sol)
exact('underdamped initial position',sol.subs(t,0),x0)
exact('underdamped initial velocity',s.diff(sol,t).subs(t,0),v0)
crit=s.exp(-alpha*t)*(x0+(v0+alpha*x0)*t)
exact('critical-damping solution',s.diff(crit,t,2)+2*alpha*s.diff(crit,t)+alpha*alpha*crit)
exact('critical-damping initial position',crit.subs(t,0),x0)
exact('critical-damping initial velocity',s.diff(crit,t).subs(t,0),v0)
zeta=s.symbols('zeta',positive=True)
for sign in (-1,1):
    root=-alpha+sign*zeta
    exact(f'overdamped characteristic root {sign}',root*root+2*alpha*root+alpha*alpha-zeta*zeta)

# Lecture 12: stationary path, second variation, equivalent Lagrangians.
Tend,amp,om=s.symbols('Tend amp om',positive=True)
x1,x2=s.symbols('x1 x2',real=True)
free=x1+(x2-x1)*t/Tend
exact('free-particle Euler equation',s.diff(free,t,2))
exact('free-particle action',s.integrate(m*s.diff(free,t)**2/2,(t,0,Tend)),m*(x2-x1)**2/(2*Tend))
pert=amp*s.sin(s.pi*t/Tend)
exact('free-particle action difference for sine variation',
      s.integrate(m*(s.diff(free+pert,t)**2-s.diff(free,t)**2)/2,(t,0,Tend)),
      m*amp**2*s.pi**2/(4*Tend))
second=s.integrate(m*(s.diff(pert,t)**2-om*om*pert*pert),(t,0,Tend))
exact('oscillator second variation',second,m*amp*amp*(s.pi**2/Tend-om*om*Tend)/2)
truth('long-interval second variation is negative',second.subs(Tend,2*s.pi/om).is_negative)
kappa=s.symbols('kappa',real=True)
exact('pendulum total-derivative invariance',EL(Lp+kappa*s.sin(q)*u),EL(Lp))
F=s.Function('F')(q,r,t)
exact('general total-derivative Euler operator for q',EL(D(F)))
exact('general total-derivative Euler operator for r',EL(D(F),r,v))
Fexample=q*r*s.sin(t)+q*q*t
for coord,speed in ((q,u),(r,v)):
    exact('explicit time-dependent F invariance for '+str(coord),EL(D(Fexample),coord,speed))
Ltest=m*(u*u+v*v)/2-q*q-r*r
Lprime=Ltest+D(Fexample)
H=lambda LL:u*s.diff(LL,u)+v*s.diff(LL,v)-LL
exact('energy-function total-derivative shift',H(Lprime)-H(Ltest),-s.diff(Fexample,t))

# Numerical response printed in Example 11.4 (rounded to eight decimal places).
x_num=.1*math.exp(-1)*(math.cos(math.sqrt(3))+math.sin(math.sqrt(3))/math.sqrt(3))
v_num=-.4/math.sqrt(3)*math.exp(-1)*math.sin(math.sqrt(3))
numeric('numerical oscillator displacement at 1 s',x_num,.01505744,tol=1e-8)
numeric('numerical oscillator velocity at 1 s',v_num,-.08385593,tol=1e-8)
numeric('numerical oscillator energy at 1 s',.5*v_num*v_num+2*x_num*x_num,.00396936,tol=1e-8)
print(f'  oscillator at 1 s: x={x_num:.10f} m, v={v_num:.10f} m/s, E={.5*v_num*v_num+2*x_num*x_num:.10f} J')

print(f'\nRetained checks passed: {len(checks)}. Beginning Lectures 1--8 and cross-course checks.\n')

# New material: Lectures 1--8, with the common +--- convention and SI factors.
import json
from pathlib import Path


def matrix_equal(name, actual, expected):
    residual = (actual-expected).applyfunc(lambda z:s.trigsimp(s.simplify(z)))
    assert residual == s.zeros(*residual.shape), f'{name}: {residual}'
    checks.append(name)
    print(f'PASS {name}')


c, mass, ell, wav = s.symbols('c mass ell wav',positive=True)
beta = s.symbols('beta',real=True)
gamma = 1/s.sqrt(1-beta**2)
metric = s.diag(1,-1,-1,-1)
boost = s.Matrix([[gamma,-gamma*beta,0,0],[-gamma*beta,gamma,0,0],
                  [0,0,1,0],[0,0,0,1]])
matrix_equal('Lorentz matrix preserves the common +--- metric',boost.T*metric*boost,metric)
matrix_equal('opposite boost is inverse',boost.subs(beta,-beta)*boost,s.eye(4))
exact('physical boost determinant',boost.det(),1)
# The same 2D transformation verifies the time/spatial derivative quadratic form.
Dop = s.Matrix([[gamma,-gamma*beta],[-gamma*beta,gamma]])
matrix_equal('Lorentz wave-operator quadratic-form invariance',Dop.T*s.diag(1,-1)*Dop,s.diag(1,-1))
exact('Galilean momentum example',2*(10-3),14)
exact('Galilean kinetic-energy example',100-3*20+s.Rational(1,2)*2*3**2,49)
exact('constant-speed circle acceleration and centrifugal force',mass*(s.symbols('v',positive=True)/ell)**2*ell,mass*s.symbols('v',positive=True)**2/ell)

bsmall=s.symbols('bsmall',real=True)
mm=2*ell/c*(1/(1-bsmall**2)-1/s.sqrt(1-bsmall**2))
exact('Michelson--Morley leading time difference',s.series(mm,bsmall,0,4).removeO(),ell*bsmall**2/c)
exact('Michelson--Morley phase includes pi',2*s.pi*c/wav*2*(ell*bsmall**2/c),4*s.pi*ell*bsmall**2/wav)
numeric('Michelson--Morley illustrative fringe count',2*10/(500e-9)*(1e-4)**2,.4)
numeric('Michelson--Morley illustrative phase',2*math.pi*.4,.8*math.pi)

ct,dx=s.symbols('ct dx',real=True)
ctprime=gamma*(ct-beta*dx); xprime=gamma*(dx-beta*ct)
exact('event interval invariance',ctprime**2-xprime**2,ct**2-dx**2)
exact('time-dilation tick separation',ctprime.subs(dx,beta*ct),ct/gamma)
exact('length-contraction interval check',(-3)**2-5**2,-4**2)
exact('clock example Lorentz factor',gamma.subs(beta,s.Rational(3,5)),s.Rational(5,4))
exact('clock example microsecond interval',s.Rational(5,4)*2,s.Rational(5,2))
exact('ruler example length',5/s.Rational(5,4),4)
for label,ctval,xval,cttarget,xtarget in (
        ('spacelike reversed pair',1,2,-1,2),('timelike ordered pair',2,1,2,-1)):
    exact(label+' time',ctprime.subs({ct:ctval,dx:xval,beta:s.Rational(4,5)}),cttarget)
    exact(label+' position',xprime.subs({ct:ctval,dx:xval,beta:s.Rational(4,5)}),xtarget)
exact('spacelike simultaneity boost',ctprime.subs({ct:1,dx:2,beta:s.Rational(1,2)}))
chi1,chi2=s.symbols('chi1 chi2',real=True)
Lchi=lambda h:s.Matrix([[s.cosh(h),-s.sinh(h)],[-s.sinh(h),s.cosh(h)]])
matrix_equal('rapidity addition',Lchi(chi2)*Lchi(chi1),Lchi(chi1+chi2))
b1,b2=s.symbols('b1 b2',real=True)
b12=(b1+b2)/(1+b1*b2)
exact('subluminal addition identity',1-b12*b12,(1-b1*b1)*(1-b2*b2)/(1+b1*b2)**2)
exact('numerical velocity-addition example',(s.Rational(4,5)+s.Rational(3,5))/(1+s.Rational(4,5)*s.Rational(3,5)),s.Rational(35,37))
exact('light speed fixed by velocity addition',(1+b1)/(1+b1),1)
vx,vy,vz,ax,ay,az=s.symbols('vx vy vz ax ay az',real=True)
vvec=s.Matrix([vx,vy,vz]); avec=s.Matrix([ax,ay,az]); v2=vvec.dot(vvec)
den=1-beta*vx/c
vp=s.Matrix([(vx-beta*c)/den,vy/(gamma*den),vz/(gamma*den)])
exact('3D velocity transformation preserves causal speed type',1-vp.dot(vp)/c**2,(1-v2/c**2)/(gamma**2*den**2))
rr,pol,azi=s.symbols('rr pol azi',real=True)
spherical=s.Matrix([rr*s.sin(pol)*s.cos(azi),rr*s.sin(pol)*s.sin(azi),rr*s.cos(pol)])
Jac=spherical.jacobian((rr,pol,azi))
matrix_equal('spherical spatial metric from coordinate Jacobian',Jac.T*Jac,s.diag(1,rr**2,rr**2*s.sin(pol)**2))

Gv=1/s.sqrt(1-v2/c**2)
U=s.Matrix([Gv*c,Gv*vx,Gv*vy,Gv*vz])
exact('four-velocity norm',(U.T*metric*U)[0],c*c)
p4=mass*U
exact('four-momentum mass shell',(p4.T*metric*p4)[0],mass*mass*c*c)
dG=sum(s.diff(Gv,v)*a for v,a in zip(vvec,avec))
exact('particle gamma derivative',dG,Gv**3*vvec.dot(avec)/c**2)
Fthree=mass*(Gv*avec+dG*vvec)
power=mass*c*c*dG
exact('relativistic force-power identity',Fthree.dot(vvec),power)
fourforce=s.Matrix([Gv*power/c,*list(Gv*Fthree)])
exact('constant-mass four-force orthogonality',(U.T*metric*fourforce)[0])
bs=s.symbols('bs',real=True)
exact('kinetic-energy expansion',s.series((1/s.sqrt(1-bs*bs)-1)*mass*c*c,bs,0,6).removeO(),mass*c*c*(bs*bs/2+3*bs**4/8))
exact('massive energy-momentum example mass',s.Rational(5,2)**2-s.Rational(3,2)**2,4)
exact('massive energy-momentum example rest energy',s.Rational(5,4)*(s.Rational(5,2)-s.Rational(3,5)*s.Rational(3,2)),2)

# Potential and tensor identities with x0=ct as the independent time coordinate.
x0,x,y,z=s.symbols('x0 x y z',real=True)
coords=(x0,x,y,z)
Phi=s.Function('Phi')(*coords)
AA=s.Matrix([s.Function('A'+str(i))(*coords) for i in range(1,4)])
A4=s.Matrix([Phi/c,*list(AA)])
signs=(1,-1,-1,-1)
partial=lambda mu,fun:s.diff(fun,coords[mu])
partial_up=lambda mu,fun:signs[mu]*partial(mu,fun)
Ft=s.Matrix(4,4,lambda mu,nu:partial_up(mu,A4[nu])-partial_up(nu,A4[mu]))
Efield=s.Matrix([-s.diff(Phi,q)-c*s.diff(AA[i],x0) for i,q in enumerate((x,y,z))])
Bfield=s.Matrix([s.diff(AA[2],y)-s.diff(AA[1],z),s.diff(AA[0],z)-s.diff(AA[2],x),s.diff(AA[1],x)-s.diff(AA[0],y)])
Ex,Ey,Ez=s.symbols('Ex Ey Ez',real=True); Bx,By,Bz=s.symbols('Bx By Bz',real=True)
Fmatrix=lambda EF,BF:s.Matrix([[0,-EF[0]/c,-EF[1]/c,-EF[2]/c],
    [EF[0]/c,0,-BF[2],BF[1]],[EF[1]/c,BF[2],0,-BF[0]],
    [EF[2]/c,-BF[1],BF[0],0]])
matrix_equal('field tensor signs follow from the potential definition',Ft,Fmatrix(Efield,Bfield))
charge=s.symbols('charge',real=True)
FG=Fmatrix(s.Matrix([Ex,Ey,Ez]),s.Matrix([Bx,By,Bz]))
fem=charge*FG*metric*U
exact('Lorentz tensor force time component',fem[0],charge*Gv*(Ex*vx+Ey*vy+Ez*vz)/c)
matrix_equal('Lorentz tensor force spatial components',fem[1:4,0],charge*Gv*(s.Matrix([Ex,Ey,Ez])+vvec.cross(s.Matrix([Bx,By,Bz]))))
exact('electromagnetic force automatically preserves mass shell',(U.T*metric*fem)[0])
exact('magnetic force does no work',vvec.dot(vvec.cross(s.Matrix([Bx,By,Bz]))))
box=lambda f:s.diff(f,x0,2)-s.diff(f,x,2)-s.diff(f,y,2)-s.diff(f,z,2)
divA=sum(partial(mu,A4[mu]) for mu in range(4))
maxwell=s.Matrix([sum(partial(mu,Ft[mu,nu]) for mu in range(4)) for nu in range(4)])
matrix_equal('potential wave equation before imposing Lorenz gauge',maxwell,
             s.Matrix([box(A4[nu])-partial_up(nu,divA) for nu in range(4)]))
exact('Maxwell temporal equation is div E over c',maxwell[0],sum(s.diff(Efield[i],q) for i,q in enumerate((x,y,z)))/c)
curlB=s.Matrix([s.diff(Bfield[2],y)-s.diff(Bfield[1],z),s.diff(Bfield[0],z)-s.diff(Bfield[2],x),s.diff(Bfield[1],x)-s.diff(Bfield[0],y)])
matrix_equal('Maxwell spatial equations are curl B minus time derivative E',maxwell[1:4,0],curlB-Efield.diff(x0)/c)
eps0,rho=s.symbols('eps0 rho',positive=True)
mu0=1/(eps0*c*c)
exact('SI temporal source normalization',mu0*c*rho,rho/(eps0*c))
Flow=metric*Ft*metric
for triple in ((0,1,2),(0,1,3),(0,2,3),(1,2,3)):
    a,b,d=triple
    exact('homogeneous Maxwell identity '+str(triple),partial(a,Flow[b,d])+partial(b,Flow[d,a])+partial(d,Flow[a,b]))
psi=s.Function('psi')(*coords)
Ag=A4+s.Matrix([partial_up(mu,psi) for mu in range(4)])
Fg=s.Matrix(4,4,lambda mu,nu:partial_up(mu,Ag[nu])-partial_up(nu,Ag[mu]))
matrix_equal('electromagnetic gauge transformation leaves F unchanged',Fg,Ft)
exact('antisymmetric field divergence implies charge continuity',sum(partial(nu,maxwell[nu]) for nu in range(4)))

Force,time=s.symbols('Force time',positive=True)
Gforce=s.sqrt(1+(Force*time/(mass*c))**2)
xf=mass*c*c/Force*(Gforce-1)
vf=(Force*time/mass)/Gforce
Ef=mass*c*c*Gforce
exact('constant force position derivative',s.diff(xf,time),vf)
exact('constant force work relation',Ef-mass*c*c,Force*xf)
exact('constant force power relation',s.diff(Ef,time),Force*vf)
exact('constant force longitudinal acceleration',s.diff(vf,time),Force/(mass*Gforce**3))
exact('constant force proper acceleration',s.diff(vf,time)*Gforce**3,Force/mass)
exact('constant force small-time trajectory',s.series(xf,time,0,4).removeO(),Force*time*time/(2*mass))
Bmag,qabs,speed=s.symbols('Bmag qabs speed',positive=True)
pmod=Gv*mass*speed; omegaB=qabs*Bmag/(Gv*mass); radius=pmod/(qabs*Bmag)
exact('magnetic orbit force magnitude',omegaB*pmod,qabs*speed*Bmag)
exact('magnetic orbit radius-speed relation',omegaB*radius,speed)

# Orbital angular momentum: the first row is +N when N=M^{0i}.
p0,px,py,pz,ctval=s.symbols('p0 px py pz ctval',real=True)
XX=s.Matrix([ctval,x,y,z]); PP=s.Matrix([p0,px,py,pz])
MM=XX*PP.T-PP*XX.T
NN=s.Matrix([ctval*px-x*p0,ctval*py-y*p0,ctval*pz-z*p0])
LL=s.Matrix([x,y,z]).cross(s.Matrix([px,py,pz]))
MMexpected=s.Matrix([[0,*list(NN)],[-NN[0],0,LL[2],-LL[1]],
                    [-NN[1],-LL[2],0,LL[0]],[-NN[2],LL[1],-LL[0],0]])
matrix_equal('angular-momentum matrix agrees with component definitions',MM,MMexpected)
exact('free-worldline boost component',time*3-5*(2+s.Rational(3,5)*time),-10)
exact('free-worldline invariant mass',5**2-3**2,4**2)
tau=s.symbols('tau',real=True)
traj=s.Matrix([s.Function('X'+str(i))(tau) for i in range(4)])
Pparticle=mass*traj.diff(tau); FF=Pparticle.diff(tau)
Mw=traj*Pparticle.T-Pparticle*traj.T
matrix_equal('angular-momentum derivative equals relativistic torque',Mw.diff(tau),traj*FF.T-FF*traj.T)

acc0,xi,tau0=s.symbols('acc0 xi tau0',positive=True)
ctborn=(c*c/acc0+xi)*s.sinh(acc0*tau0/c)
xborn=(c*c/acc0+xi)*s.cosh(acc0*tau0/c)-c*c/acc0
Jborn=s.Matrix([ctborn,xborn]).jacobian((tau0,xi))
matrix_equal('Born-rigid translational line element',Jborn.T*s.diag(1,-1)*Jborn,
             s.diag(c*c*(1+acc0*xi/c**2)**2,-1))
Uborn=s.Matrix([c*s.cosh(acc0*tau0/c),c*s.sinh(acc0*tau0/c)])
aBorn=Uborn.diff(tau0)/(1+acc0*xi/c**2)
exact('Born-rigid proper acceleration profile',-(aBorn.T*s.diag(1,-1)*aBorn)[0],(acc0/(1+acc0*xi/c**2))**2)
exact('Born reference initial position',xborn.subs(tau0,0),xi)
exact('two-photon system invariant mass squared',4**2-2**2,12)
centroid=(3*(-1+time)+(1-time))/4
exact('two-photon energy centroid',centroid,-s.Rational(1,2)+time/2)
exact('two-photon centroid velocity',s.diff(centroid,time),s.Rational(1,2))
exact('two-photon COM energy 1',2/s.sqrt(3)*3*(1-s.Rational(1,2)),s.sqrt(3))
exact('two-photon COM energy 2',2/s.sqrt(3)*(1+s.Rational(1,2)),s.sqrt(3))
Ws,mA,mB,ps=s.symbols('Ws mA mB ps',positive=True)
penergy=(Ws**2-(mA+mB)**2*c**4)*(Ws**2-(mA-mB)**2*c**4)/(4*Ws**2*c**2)
Ssource=Ws**2/c**2
psource=((Ssource+(mB*mB-mA*mA)*c*c)**2-4*Ssource*mB*mB*c*c)/(4*Ssource)
exact('two-body energy-squared and source momentum-squared conventions',penergy,psource)
Wlow=s.sqrt(ps*ps*c*c+mA*mA*c**4)+s.sqrt(ps*ps*c*c+mB*mB*c**4)
exact('two-body reduced-mass low-momentum expansion',s.series(Wlow,ps,0,4).removeO(),
      (mA+mB)*c*c+ps*ps*(mA+mB)/(2*mA*mB))
exact('equal-mass COM example',penergy.subs({Ws:s.sqrt(8),mA:1,mB:1,c:1}),1)

# Action closes the connection to the relativistic momentum and Lorentz force.
Lfree=-mass*c*c*s.sqrt(1-v2/c**2)
pfree=s.Matrix([s.diff(Lfree,v) for v in vvec])
matrix_equal('relativistic action gives mechanical momentum',pfree,Gv*mass*vvec)
exact('relativistic free Lagrangian gives total energy',vvec.dot(pfree)-Lfree,Gv*mass*c*c)
exact('low-speed free Lagrangian expansion',s.series(-mass*c*c*s.sqrt(1-bs*bs),bs,0,4).removeO(),-mass*c*c+mass*c*c*bs*bs/2)
# Generic potential functions now use laboratory time t, not x0=ct.
tlab=s.symbols('tlab',real=True)
A3=s.Matrix([s.Function('AA'+str(i))(tlab,x,y,z) for i in range(3)])
ph=s.Function('ph')(tlab,x,y,z)
D3=lambda f:s.diff(f,tlab)+sum(v*s.diff(f,coord) for v,coord in zip(vvec,(x,y,z)))+sum(a*s.diff(f,v) for a,v in zip(avec,vvec))
Lc=Lfree+charge*vvec.dot(A3)-charge*ph
ELc=s.Matrix([D3(s.diff(Lc,v))-s.diff(Lc,coord) for v,coord in zip(vvec,(x,y,z))])
EE=s.Matrix([-s.diff(ph,coord)-s.diff(A3[i],tlab) for i,coord in enumerate((x,y,z))])
BB=s.Matrix([s.diff(A3[2],y)-s.diff(A3[1],z),s.diff(A3[0],z)-s.diff(A3[2],x),s.diff(A3[1],x)-s.diff(A3[0],y)])
matrix_equal('charged relativistic Euler equations give Lorentz force',ELc,
             s.Matrix([D3(p) for p in pfree])-charge*(EE+vvec.cross(BB)))
gauge=s.Function('gauge')(tlab,x,y,z)
Anew=A3-s.Matrix([s.diff(gauge,coord) for coord in (x,y,z)])
phnew=ph+s.diff(gauge,tlab)
Lcnew=Lfree+charge*vvec.dot(Anew)-charge*phnew
exact('charged-particle gauge change is a total derivative',Lcnew-Lc,-charge*D3(gauge))

coverage=json.loads((Path(__file__).parent/'coverage.json').read_text())
# Lectures 13 and 14 live in one six-page source file; it is indexed as
# lecture 13, pages 1--6, and the combined file leaves lecture 14 empty.
counts=[4,11,15,17,14,13,12,16,7,22,15,14,6,0,9,12,15,19,16,18,14,19,15,17,18]
expected={(n,p) for n,count in enumerate(counts,1) for p in range(1,count+1)}
truth('all 338 source pages have one distinct coverage record',len(coverage)==338 and
      {(r['lecture'],r['page']) for r in coverage}==expected)
print(f'\nRESULT: {len(checks)} checks passed. No failed assertions.')
