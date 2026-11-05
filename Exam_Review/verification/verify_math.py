"""Independent symbolic checks of the review's key algebra. Requires SymPy."""
from pathlib import Path
import sympy as s

lines = []


def check(name, expression):
    value = s.trigsimp(s.simplify(expression))
    assert value == 0, (name, value)
    lines.append(f"PASS: {name}")


beta = s.symbols("beta", real=True)
a0, a1 = s.symbols("a0 a1", real=True)
check("Lorentz invariant by direct substitution",
      ((a0-beta*a1)**2-(a1-beta*a0)**2)/(1-beta**2)-a0**2+a1**2)
g = s.diag(1, -1, -1, -1)
gam = 1/s.sqrt(1-beta**2)
boost = s.Matrix([[gam, -gam*beta, 0, 0], [-gam*beta, gam, 0, 0],
                  [0, 0, 1, 0], [0, 0, 0, 1]])
assert s.simplify(boost.T*g*boost-g) == s.zeros(4)
lines.append("PASS: Lorentz matrix preserves metric")

# Total time derivative on the tangent bundle, keeping partial derivatives clear.
q1, q2, v1, v2, acc1, acc2, t = s.symbols("q1 q2 v1 v2 acc1 acc2 t", real=True)
q = [q1, q2]
vel = [v1, v2]
acc = [acc1, acc2]


def D(expr):
    return s.diff(expr, t) + sum(s.diff(expr, qi)*vi+s.diff(expr, vi)*ai
                                for qi, vi, ai in zip(q, vel, acc))


m1, m2, ell1, ell2, gravity = s.symbols("m1 m2 ell1 ell2 g", positive=True)
delta = q1-q2
T = ((m1+m2)*ell1**2*v1**2/2 + m2*ell2**2*v2**2/2
     + m2*ell1*ell2*v1*v2*s.cos(delta))
V = -(m1+m2)*gravity*ell1*s.cos(q1)-m2*gravity*ell2*s.cos(q2)
L = T-V
expected1 = ((m1+m2)*ell1**2*acc1 + m2*ell1*ell2*s.cos(delta)*acc2
             + m2*ell1*ell2*s.sin(delta)*v2**2
             + (m1+m2)*gravity*ell1*s.sin(q1))
expected2 = (m2*ell2**2*acc2+m2*ell1*ell2*s.cos(delta)*acc1
             -m2*ell1*ell2*s.sin(delta)*v1**2+m2*gravity*ell2*s.sin(q2))
for j, expected in enumerate([expected1, expected2]):
    check(f"Double pendulum equation {j+1}", D(s.diff(L, vel[j]))-s.diff(L, q[j])-expected)

r1 = s.Matrix([ell1*s.sin(q1), -ell1*s.cos(q1)])
r2 = r1+s.Matrix([ell2*s.sin(q2), -ell2*s.cos(q2)])
u1, u2 = r1.applyfunc(D), r2.applyfunc(D)
check("Double pendulum kinetic energy from Cartesian velocities",
      (m1*u1.dot(u1)+m2*u2.dot(u2))/2-T)
H = s.hessian(T, vel)
check("Double pendulum mass matrix determinant",
      H.det()-m2*ell1**2*ell2**2*(m1+m2*s.sin(delta)**2))
energy = T+V
# Off-shell energy identity is stronger than checking one trajectory.
check("Double pendulum off-shell energy identity",
      D(energy)-v1*expected1-v2*expected2)

# Generalized kinetic identity on a moving, nonlinear coordinate map.
moving_r = s.Matrix([t**2+q1*s.cos(q2), q1*s.sin(q2)+t*q2])
moving_v = moving_r.applyfunc(D)
moving_a = moving_v.applyfunc(D)
moving_T = m1*moving_v.dot(moving_v)/2
for j in range(2):
    check(f"Kinetic identity with explicit time dependence, coordinate {j+1}",
          D(s.diff(moving_T, vel[j]))-s.diff(moving_T, q[j])
          -m1*moving_a.dot(moving_r.diff(q[j])))

ap, app = s.symbols("a_prime a_second", real=True)
# Use a(t)=t^3; its acceleration is nonzero and genuinely time dependent.
pend_r = s.Matrix([t**3+ell1*s.sin(q1), -ell1*s.cos(q1)])
pend_v = pend_r.applyfunc(D)
pend_L = m1*pend_v.dot(pend_v)/2+m1*gravity*ell1*s.cos(q1)
check("Moving pivot equation including driving sign",
      D(s.diff(pend_L, v1))-s.diff(pend_L, q1)
      -m1*ell1**2*(acc1+gravity/ell1*s.sin(q1)+6*t/ell1*s.cos(q1)))

c, W, Etot, P, Ein = s.symbols("c W Etot P Ein", positive=True)
check("Fixed target invariant mass expansion",
      (Ein+m2*c**2)**2-(Ein**2-m1**2*c**4)
      -((m1**2+m2**2)*c**4+2*m2*c**2*Ein))
estar1 = (W**2+(m1**2-m2**2)*c**4)/(2*W)
estar2 = (W**2+(m2**2-m1**2)*c**4)/(2*W)
factor = ((W**2-(m1+m2)**2*c**4)*(W**2-(m1-m2)**2*c**4))/(4*W**2)
check("CM energies sum to W", estar1+estar2-W)
check("CM momentum factorization", estar1**2-m1**2*c**4-factor)
check("Both CM particles have equal momentum magnitude",
      estar1**2-m1**2*c**4-estar2**2+m2**2*c**4)
Vcm = c**2*P/Etot
check("CM boost removes total momentum", P-Vcm*Etot/c**2)

# New scattering recipe: check both outgoing boosts before using any numbers.
pstar, theta = s.symbols("pstar theta", real=True)
es3, es4 = s.symbols("es3 es4", positive=True)
eb3 = gam*(es3+beta*c*pstar*s.cos(theta))
eb4 = gam*(es4-beta*c*pstar*s.cos(theta))
pb3 = s.Matrix([gam*(pstar*s.cos(theta)+beta*es3/c), pstar*s.sin(theta), 0])
pb4 = s.Matrix([gam*(-pstar*s.cos(theta)+beta*es4/c), -pstar*s.sin(theta), 0])
check("Recipe inverse boosts conserve total energy", eb3+eb4-gam*(es3+es4))
check("Recipe inverse boosts conserve longitudinal momentum",
      (pb3+pb4)[0]-gam*beta*(es3+es4)/c)
check("Recipe inverse boosts cancel transverse momentum", (pb3+pb4)[1])
check("Recipe inverse boost preserves mass shell particle 3",
      eb3**2-c**2*pb3.dot(pb3)-(es3**2-c**2*pstar**2))
check("Recipe inverse boost preserves mass shell particle 4",
      eb4**2-c**2*pb4.dot(pb4)-(es4**2-c**2*pstar**2))
invariant_W = s.sqrt(Etot**2-c**2*P**2)
check("W equals total energy after the CM boost",
      Etot/invariant_W*(Etot-Vcm*P)-invariant_W)
check("W example lab kinetic energy decomposes into bulk and CM kinetic energy",
      (4-2*s.sqrt(2))+(2*s.sqrt(2)-2)-2)

# Exact example in units m=c=1, theta*=60 degrees.
E3, E4 = s.Rational(5,2), s.Rational(3,2)
p3 = s.Matrix([3/s.sqrt(2), s.sqrt(3)/2, 0])
p4 = s.Matrix([1/s.sqrt(2), -s.sqrt(3)/2, 0])
check("Collision example total energy", E3+E4-4)
check("Collision example longitudinal momentum", (p3+p4)[0]-2*s.sqrt(2))
check("Collision example transverse momentum", (p3+p4)[1])
check("Collision example mass shell particle 3", E3**2-p3.dot(p3)-1)
check("Collision example mass shell particle 4", E4**2-p4.dot(p4)-1)

Lx, Ly, Lz, Nx, Ny, Nz = s.symbols("Lx Ly Lz Nx Ny Nz", real=True)
M = s.Matrix([[0, Nx, Ny, Nz], [-Nx, 0, Lz, -Ly],
              [-Ny, -Lz, 0, Lx], [-Nz, Ly, -Lx, 0]])
assert M.T == -M
lines.append("PASS: Angular momentum tensor antisymmetry")
Mp = boost*M*boost.T
check("Boost mixing of Lz and Ny", Mp[1, 2]-gam*(Lz-beta*Ny))
check("Boost mixing of Ny and Lz", Mp[0, 2]-gam*(Ny-beta*Lz))
lower = g*M*g
check("Lowering a time-space pair", lower[0, 2]+Ny)
check("Lowering a space-space pair", lower[1, 3]+Ly)
rx, ry, rz, px, py, pz, energy_value = s.symbols("rx ry rz px py pz energy", real=True)
rv = s.Matrix([rx, ry, rz])
pv = s.Matrix([px, py, pz])
check("Single-particle orbital tensor additional identity L dot N = 0",
      rv.cross(pv).dot(c*t*pv-energy_value/c*rv))

period, omega, amp = s.symbols("duration omega amplitude", positive=True)
eta = amp*s.sin(s.pi*t/period)
integral = s.integrate((s.diff(eta,t)**2-omega**2*eta**2)/2, (t, 0, period))
check("Stationary action counterexample second-order coefficient",
      integral-amp**2*period/4*(s.pi**2/period**2-omega**2))

lines.append(f"RESULT: {len(lines)} checks passed. No failed assertions.")
report = "\n".join(lines)+"\n"
Path(__file__).with_name("math_checks.txt").write_text(report)
print(report)
