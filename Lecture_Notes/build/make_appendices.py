from pathlib import Path
import re,json
root=Path('.');chap=root/'chapters'
rows={
1:[('Events, frames, coordinate systems, clocks and observers','1.1'),('Inertial frames; centrifugal, Coriolis, Euler and translational terms','1.2'),('Equivalent inertial frames; train, aircraft, ship and Earth qualifications','1.2--1.3'),('Relativity principle and Galilean transformation','1.3')],
2:[('Essentially blank page','No technical content'),('Galilean velocity; Newtonian laws; momentum and kinetic energy','2.1'),('Acceleration invariance; mass assumption','2.1'),('Gravity under a Galilean boost; mass-invariance caution','2.1'),('Electromagnetism title','2.2'),('Maxwell equations and the vacuum wave equation','2.2'),('Conflict between Galilean addition and invariant light speed','2.2'),('Wave operator and Galilean chain rule','2.3'),('Mixed derivatives and noninvariance of the wave operator','2.3'),('Michelson--Morley arm times and leading delay','2.4'),('Rotation, fringe change and phase change','2.4')],
3:[('Demanding Maxwell/wave-operator invariance','3.1.1'),('Linear transformation and moving-origin condition','3.1--3.1.1'),('Coefficient matching and root/sign choices','3.1.1'),('Lorentz transformation summary','3.1'),('Einstein postulates; homogeneity and isotropy','3.1'),('Linearity, null intervals and interval preservation','3.1--3.2'),('Rotation analogy, rapidity and hyperbolic transformation','3.2'),('Final Lorentz transformation','3.1'),('Algebraic proof of invariant interval','3.2'),('Noninvariance of separate distances/times; interval types','3.2, 4.3'),('Two ticks at the same rest-frame position','3.3'),('Time dilation and clock comparison','3.3'),('Proper-time derivation from the interval','3.3'),('Proper rod length and endpoint Lorentz equations','3.4'),('Simultaneous endpoint measurement; length contraction','3.4')],
4:[('Tilted spacetime axes, coordinate grid and rapidity','4.1'),('Clock-tick Lorentz transformation (repeat)','3.3, 4.2'),('Time dilation (repeat)','3.3, 4.2'),('Proper time (repeat)','3.3, 4.2'),('Rest rod and moving length (repeat)','3.4, 4.2'),('Simultaneous endpoint rule (repeat)','3.4, 4.2'),('Spacetime title','4.3'),('Interval-preservation algebra (repeat)','3.2, 4.2'),('Timelike/null/spacelike classification','4.3'),('Light cone and light propagation','4.3'),('Interior of the light cone; causal connection','4.3'),('Past, future, and spacelike elsewhere','4.3'),('Time-ordering title','4.4'),('Ordering question for a timelike event pair','4.4'),('Lorentz transformation preserves causal time order','4.4'),('Spacelike ordering depends on the frame','4.4'),('Spacelike-ordering conclusion','4.4')],
5:[('Frame/particle velocities and the addition question','5.1'),('Differential derivation of velocity addition','5.1'),('Multiplication of collinear boost matrices','5.1'),('Composed velocity and Lorentz factor','5.1'),('Four-vectors title','5.3'),('Four-position and spacetime versus spatial distance','5.2--5.3'),('Spherical-coordinate line element and spatial metric','5.2'),('Minkowski metric and scalar product','5.2'),('Definition and examples of four-vectors','5.3--5.4, 6.3'),('Proper-time four-velocity','5.4'),('Four-momentum, total energy and dynamical-mass terminology','5.4'),('Mass shell and rest energy','5.4'),('Kinetic energy, Newtonian limit and divergent momentum','5.4'),('One-forms, scalar gradient, contraction and d\x27Alembertian','5.3')],
6:[('Four-velocity (repeat)','5.4, 6.1'),('Four-momentum and energy (repeat)','5.4, 6.1'),('Mass shell and rest energy (repeat)','5.4, 6.1'),('Kinetic energy and limiting speed (repeat)','5.4, 6.1'),('Contravariant/covariant components; four-gradient','6.2'),('Raised gradient, contraction, coordinate divergence and wave operator','6.2'),('Force in special relativity title','6.1'),('Four-force, power and spatial three-force components','6.1'),('Four-force orthogonality','6.1'),('Lorentz force, four-potential, Lorenz gauge and source wave equation','6.3--6.4'),('Force in potential components; Faraday tensor definition','6.3--6.4'),('Field tensor matrix; contraction; temporal force','6.3--6.4'),('Electric work and zero magnetic work','6.4')],
7:[('Potential, Lorenz gauge and wave equation (repeat)','6.3, 7.1'),('Field-tensor force construction (repeat)','6.3--6.4, 7.1'),('Tensor matrix and temporal force (repeat)','6.4, 7.1'),('Power and magnetic-work conclusion (repeat)','6.4, 7.1'),('Angular-momentum tensor, matrix and boost components','7.1'),('Derivative of angular momentum; relativistic torque','7.1'),('Conservation; boost components and free motion','7.2'),('Centre-of-mass title','7.3'),('Rest energy; difficulty of relativistic mass-weighted centres','5.4, 7.3'),('Newtonian centre of mass and simultaneity','7.3'),('Action--reaction, fields, and instantaneous rigidity','7.3--7.4'),('Born-rigid acceleration and Herglotz--Noether restriction','7.4')],
8:[('Conserved angular momentum and boost quantities (repeat)','7.2, 8.1'),('Centre-of-mass title','8.1'),('Rest mass and centre-of-mass caveat (repeat)','7.3, 8.1'),('Newtonian centre and relativity of simultaneity (repeat)','7.3, 8.1'),('Action--reaction and rigidity (repeat)','7.3--7.4, 8.1'),('Herglotz--Noether statement (repeat)','7.4, 8.1'),('Centre-of-momentum title','8.3'),('Total momentum, COM definition and system mass','8.3'),('Centre-of-energy title','8.2'),('Total angular momentum and boost components','8.2'),('Energy centroid and its uniform velocity','8.2'),('Collision title','8.4'),('Elastic scattering and opposite COM momenta','8.4'),('Elastic COM momentum magnitudes; energy monotonicity','8.4'),('Invariant momentum and algebra for the magnitude','8.4'),('Final COM momentum formula and lab invariants','8.3--8.4.1')]
}
old=(chap/'appendices_old.tex').read_text()
a=old.index('L9: 1 &');b=old.index(r'\end{longtable}',a)
oldrows=old[a:b]
newrows=[];coverage=[]
for n,items in rows.items():
 for p,(topic,loc) in enumerate(items,1):
  newrows.append(f'L{n}: {p} & {topic} & {loc}'+r'\\')
  coverage.append({'lecture':n,'page':p,'topic':topic,'location':loc})
 newrows.append(r'\midrule')
for line in oldrows.splitlines():
 m=re.match(r'L(\d+): (\d+) & (.*?) & (.*?)\\\\',line)
 if m: coverage.append({'lecture':int(m[1]),'page':int(m[2]),'topic':m[3],'location':m[4]})
assert len(coverage)==160
expected={(n,p) for n,count in enumerate([4,11,15,17,14,13,12,16,7,22,15,14],1) for p in range(1,count+1)}
assert {(r['lecture'],r['page']) for r in coverage}==expected
(root/'verification/coverage.json').write_text(json.dumps(coverage,indent=2)+'\n')
header=r'''\chapter{Source coverage map}
\label{app:coverage}
All 160 original PDF pages were inspected as rendered images. Page numbers below refer to the PDF page index, including title and blank pages. Repeated material is mapped to its consolidated derivation. Section numbers refer to this document.
\small
\begin{longtable}{@{}p{0.12\textwidth}p{0.50\textwidth}p{0.30\textwidth}@{}}
\toprule Source page & Content in the original & Location here\\\midrule\endfirsthead
\toprule Source page & Content in the original & Location here\\\midrule\endhead
\bottomrule\endfoot
'''
newcorr=r'''\chapter{Corrections, conventions, and verification}
\label{app:corrections}
\section{New material: Lectures 1--8}
The reconstruction fixes the following assumptions or conventions explicitly. A differing valid convention is not treated as an error when it is used consistently.
\begin{enumerate}
\item \textbf{L1, pp. 2--3: inertial approximations.} Constant speed is insufficient for inertial motion; direction must also remain fixed. Train, ship, aircraft and Earth-bound frames are approximate inertial examples only at appropriate scales. The four inertial-force terms are supplied with defined signs.
\item \textbf{L2, pp. 2--4: invariance.} Newtonian acceleration is Galilean-invariant, whereas momentum and kinetic energy are frame-dependent. Mass invariance is an input of the Newtonian model, not a result independently proved from an assumed mass-dependent force law.
\item \textbf{L2, pp. 8--9: wave operator.} A single definition $\Box=c^{-2}\partial_t^2-\nabla^2$ is used. The negative operator has the same vacuum zero solutions; the symbol $\Box^2$ is reserved for a fourth-order operator, rather than used for the d'Alembertian itself.
\item \textbf{L2, p. 11: interferometer phase.} The simplified phase shift needs the factor of $\pi$: $\Delta\varphi\simeq4\pi\ell V^2/(\lambda c^2)$. A fringe count and a phase angle differ by $2\pi$, and rotation doubles the single-orientation delay change.
\item \textbf{L3, pp. 2--8: boost derivation.} The scale freedom left by light-cone preservation is fixed using reciprocity and isotropy. Identity continuity selects the physical positive-root boost, rather than independent arbitrary signs for its coefficients.
\item \textbf{L3, pp. 11--15; L4, pp. 2--6: measurements.} Time dilation compares events on one clock worldline; length contraction uses simultaneous endpoints in the measuring frame. Proper time is integrated along the trajectory. No single rest frame or proper-time four-velocity is assigned to a photon.
\item \textbf{L4, pp. 10--17: causal interpretation.} Timelike or null separation permits a causal connection but does not demonstrate an actual cause. Causal ordering is preserved by future-preserving boosts; spacelike coordinate ordering can reverse without reversing a physical signal.
\item \textbf{L5, p. 7: coordinate metric.} The spherical metric follows from a Euclidean coordinate change and does not imply curved physical space. Coordinate chart singularities are stated.
\item \textbf{L5, pp. 9--14; L6, pp. 1--6: four-vectors and mass.} Four-vector status requires a transformation law, not merely four entries. Particle and boost Lorentz factors are distinguished. The symbol $m$ always denotes invariant mass; the source's optional dynamical-mass terminology is replaced by an explicit $\gamma_v$ factor.
\item \textbf{L6, pp. 8--9: relativistic force.} Three-force is $\dd\vect p/\dd t$, four-force is $\dd p^\mu/\dd\tau$, and their spatial components differ by $\gamma_v$. Orthogonality to four-velocity assumes constant invariant mass. The relation between three-force and acceleration is supplied.
\item \textbf{L6, p. 10; L7, p. 1: electromagnetic normalization.} SI definitions of the potential and current require $\Box A^\mu=\mu_0J^\mu$ in Lorenz gauge. The missing $\mu_0$ is restored and checked against Gauss' and Ampere--Maxwell laws; see [R1].
\item \textbf{L6, pp. 10--13; L7, pp. 1--4: Lorentz force.} The three-force $q(\vect E+\vect v\times\vect B)$ remains valid relativistically with $\vect p=\gamma_vm\vect v$. The low-speed restriction applies to replacing momentum by $m\vect v$, not to this field-force expression. Tensor and metric signs are fixed by explicit components.
\item \textbf{L7, p. 5: angular-momentum signs.} The source's stated definition $N_a=M^{0a}=ctp_a-x_aE/c$ is retained; its first matrix row is therefore $+N_a$ and its first column $-N_a$. The source matrix's opposite choice is not combined with the stated definition.
\item \textbf{L7, pp. 7, 10--11; L8, pp. 1, 4--5, 10: conservation.} A complete isolated system includes field contributions when interactions carry energy or momentum. Zero total external force alone does not exclude an external torque. The Newtonian centre of mass does not require rigidity.
\item \textbf{L7, p. 12; L8, p. 6: rigidity.} Instantaneous material response is excluded, but restricted Born-rigid kinematic motions are possible. The explicit translational acceleration profile is derived for a constant-acceleration reference worldline. The rotational Herglotz--Noether theorem is stated, with its domain and external proof reference [R2].
\item \textbf{L8, p. 8: COM and invariant energy.} The COM boost velocity is unique for a timelike total four-momentum, up to coordinate rotations and translations. A nonzero null total momentum has no rest frame. $W$ is the invariant COM energy, not the total energy measured in every frame.
\item \textbf{L8, pp. 14--16: collision algebra.} The momentum magnitude is fixed using energy monotonicity and both mass shells. This document uses $s=c^2P^\mu P_\mu=W^2$ with energy-squared units, explicitly related to the source's momentum-squared $S$. Threshold and positive-energy conditions are imposed before interpreting algebraic roots.
\end{enumerate}
\section{Material retained and harmonized: Lectures 9--12}
'''
a=old.index(r'\begin{enumerate}',old.index(r'\section{Editorial corrections'))
b=old.index(r'\end{enumerate}',a)+len(r'\end{enumerate}')
oldcorr=old[a:b].replace(r'\eta',r'\zeta').replace(r'u_3^*',r'v_3^*')
footer=r'''
\section{Verification and physical continuity}
The accompanying script checks selected exact identities and numerical examples from all twelve lectures, including the original checks of the later chapters. The coverage file contains exactly 160 distinct source-page records. Numerical examples state their unit choices; natural-unit calculations set $c=1$ explicitly. The audit also verifies the field-tensor signs, SI normalization, Born-rigid line element and acceleration, the system-mass and two-body formulas, and the relativistic action supplement.

Across the document, $V$ describes a frame speed, $\vect v$ a particle velocity, $m$ invariant mass, $\gamma_V$ a boost factor, and $\gamma_v$ a particle factor. The scattering ratio is $\zeta$, while $\eta_i$ denotes a path-variation direction. The $+---$ metric, Cartesian four-gradient and SI electromagnetic normalization are common to all relativistic chapters. The Newtonian regime is explicitly reintroduced at Lecture~10, and Section~\ref{sec:relativistic-action} closes the connection from stationary action back to relativistic momentum and electromagnetism.

\chapter{External convention checks}
\label{app:references}
The supplied handwritten PDFs remain the primary sources. The following primary-author references were consulted for specific qualifications; their notation may differ, so the conventions used here are always derived or stated explicitly.

\textbf{[R1]} David Tong, \emph{Electromagnetism and Relativity}, University of Cambridge lecture notes, Sections 5.3--5.5. Used to check SI source normalization and covariance of the electromagnetic force. \url{https://www.damtp.cam.ac.uk/user/tong/em/el4.pdf}

\textbf{[R2]} Ziyang Hu, \emph{A modern view of the classical Herglotz--Noether theorem}, arXiv:1004.1935v3 (2010). The theorem states that rotational Born-rigid flows in Minkowski spacetime are generated by Killing fields. Its full proof is not reproduced in these notes. \url{https://arxiv.org/abs/1004.1935}
'''
(chap/'appendices.tex').write_text(header+'\n'.join(newrows)+'\n'+oldrows+'\\end{longtable}\n\\normalsize\n'+newcorr+oldcorr+'\n'+footer)
print('Coverage rows:',len(coverage))
