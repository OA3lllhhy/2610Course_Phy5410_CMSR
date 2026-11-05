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


print('PHY5110 Lectures 9--12 independent checks')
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

print(f'\nRESULT: {len(checks)} checks passed. No failed assertions.')
