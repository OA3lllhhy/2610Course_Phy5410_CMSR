"""Check selected Lecture 25 formulas and the two numerical plots."""
import json
from pathlib import Path
import platform
import sympy as s
from vdp_profiles import cycle, figure

checks = []


def check(label, condition):
    assert condition, label
    checks.append(label)
    print("PASS", label)


def exact(label, expression, expected=0):
    error = s.trigsimp(s.simplify(expression-expected))
    check(label, error == 0)


print("PHY5110 audit: Lecture 25")
print(f"Python {platform.python_version()}, SymPy {s.__version__}\n")
t, q, p, phi, psi, nu, u = s.symbols("t q p phi psi nu u", real=True)
m, w, a, b, k, eps, mu, A = s.symbols("m w a b k eps mu A", positive=True)
Q, P = q*s.exp(a*t), p*s.exp(-a*t)
exact("saddle coordinate equation", Q.diff(t), a*Q)
exact("saddle momentum equation", P.diff(t), -a*P)
exact("saddle energy", a*Q*P, a*q*p)
exact("saddle area", s.Matrix([Q, P]).jacobian([q, p]).det(), 1)
qt, pt = w*s.sqrt(m/2)*q, p/s.sqrt(2*m)
exact("rescaled circle", qt**2+pt**2, p**2/(2*m)+m*w**2*q**2/2)
exact("rescaling bracket", qt.diff(q)*pt.diff(p), w/2)
I, J = s.symbols("I J", positive=True)
H = s.Function("H")(I, J)
angles = s.Matrix([phi, psi])+t*s.Matrix([H.diff(I), H.diff(J)])
flow = angles.col_join(s.Matrix([I, J])).jacobian([phi, psi, I, J])
exact("integrable shear preserves volume", flow.det(), 1)
check("phase drift uses the action Hessian", flow[:2, 2:] == t*s.hessian(H, (I, J)))
exact("linear oscillator fails twist condition", s.hessian(w*I+a*J, (I, J)).det())
exact("two turns of first oscillator", w*(4*s.pi/w), 4*s.pi)
exact("three turns of second oscillator", (3*w/2)*(4*s.pi/w), 6*s.pi)
check("distinct rational section samples", len({(3*j) % 2 for j in range(40)}) == 2)
exact("three-frequency resonance", s.Matrix([1,1,-1]).dot([1,s.sqrt(2),1+s.sqrt(2)]))
term = (s.cos(psi)-s.cos(psi+nu*t))/nu
exact("Fourier integral derivative", term.diff(t), s.sin(psi+nu*t))
exact("resonance limit", s.limit(term, nu, 0), t*s.sin(psi))
mode = s.cos(3*phi-2*psi)
exact("conserved momentum combination", -2*mode.diff(phi)-3*mode.diff(psi))
M = s.Matrix([[0, 1/m],[-k, -b/m]])
exact("damped divergence", M.trace(), -b/m)
exact("damped power", s.Matrix([k*q, p/m]).dot(M*s.Matrix([q,p])), -b*(p/m)**2)
for sign in (-1, 1):
    z = (-b+sign*s.sqrt(b**2-4*m*k))/(2*m)
    exact(f"damped root with sign {sign}", m*z**2+b*z+k)

x, v = s.symbols("x v", real=True)
acc = eps/m*(1-x**2)*v-w**2*x
exact("van der Pol divergence", acc.diff(v)+v.diff(x), eps/m*(1-x**2))
exact("van der Pol power", m*v*(acc+w**2*x), eps*(1-x**2)*v**2)
scaled = mu*(1-x**2)*v-x
exact("dimensionless equation", acc.subs({eps:mu*m*w, v:w*v})/w**2, scaled)
F = mu*x*(x**2/3-1)
exact("Lienard damping primitive", F.diff(x), mu*(x**2-1))
exact("positive root of primitive", F.subs(x, s.sqrt(3)))
power = mu*(1-A**2*s.cos(u)**2)*A**2*s.sin(u)**2
rate = mu*A*(1-A**2/4)/2
exact("cycle-averaged power", s.integrate(power, (u,0,2*s.pi))/(2*s.pi), A*rate)
exact("averaged nonzero amplitude", rate.subs(A, 2))
exact("averaged amplitude stability", rate.diff(A).subs(A, 2), -mu)
y = x-x**3/3-v/mu
exact("fast variable", mu*(x-x**3/3-y), v)
exact("slow variable", y.diff(x)*v+y.diff(v)*scaled, x/mu)
for strength in (0.2, 6):
    data, finer = cycle(strength), cycle(strength, 0.001)
    name = f"mu={strength} "
    check(name+"cycle closure", abs(data[0][1]-data[-1][1]) < 2e-6)
    check(name+"period convergence on halving step", abs(data[-1][0]-finer[-1][0]) < 2e-6)
    check(name+"peak convergence on halving step", abs(data[0][1]-finer[0][1]) < 2e-6)
    work = sum((r[0]-l[0])*strength*sum((1-x*x)*v*v for _,x,v in [l,r])/2
               for l,r in zip(data, data[1:]))
    check(name+"cycle work by trapezoidal quadrature", abs(work) < 1e-6)

base = Path(__file__).resolve().parent
chapter = (base.parent/"chapters/lecture25.tex").read_text()
check("printed profiles match integration", figure() in chapter)
items = [r for r in json.loads((base/"coverage.json").read_text()) if r['lecture']==25]
appendix = (base.parent/"chapters/appendices.tex").read_text()
check("Lecture 25 appendix matches page records", all(
    f"L25: {r['page']} & {r['topic']} & {r['location']}\\\\" in appendix for r in items))
print(f"\nRESULT: {len(checks)} checks passed. No failed assertions.")
