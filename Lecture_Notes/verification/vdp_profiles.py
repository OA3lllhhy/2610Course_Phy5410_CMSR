"""Generate the inline van der Pol plots for Lecture 25 using fixed-step RK4."""
from bisect import bisect_left
from math import hypot
from pathlib import Path


def cycle(mu, h=0.002):
    """Capture a period between consecutive maxima after discarding 100 time units."""
    def acceleration(x, v):
        return mu*(1-x*x)*v-x

    x, v = 2., 0.
    curve = []
    for j in range(round(160/h)):
        a = acceleration(x, v)
        v2 = v+h*a/2
        b = acceleration(x+h*v/2, v2)
        v3 = v+h*b/2
        c = acceleration(x+h*v2/2, v3)
        v4 = v+h*c
        d = acceleration(x+h*v3, v4)
        xn = x+h*(v+2*v2+2*v3+v4)/6
        vn = v+h*(a+2*b+2*c+d)/6
        if j*h > 100 and v > 0 >= vn:
            fraction = v/(v-vn)
            peak = ((j+fraction)*h, x+fraction*(xn-x), 0.)
            if curve:
                curve.append(peak)
                t0 = curve[0][0]
                return [(t-t0, q, p) for t, q, p in curve]
            curve.append(peak)
        if curve:
            curve.append(((j+1)*h, xn, vn))
        x, v = xn, vn
    raise RuntimeError("Two maxima were not found")


def points(pairs):
    coords = [f'({a:.4f},{b:.4f})' for a, b in pairs]
    return '\n'.join(' '.join(coords[i:i+6]) for i in range(0, len(coords), 6))


def figure():
    tex = [r'\begin{figure}[H]\centering', r'\begin{tikzpicture}[>=Latex,font=\small]']
    for mu, offset, ymax, color in [(0.2, 0, 2.5, 'teal'), (6, 7.7, 10, 'warm')]:
        data = cycle(mu)
        period = data[-1][0]
        sample = [data[round(i*(len(data)-1)/360)] for i in range(361)]
        # Spread phase samples uniformly along the plotted curve to resolve fast jumps.
        arc = [0.]
        for (_, x0, v0), (_, x1, v1) in zip(data, data[1:]):
            arc.append(arc[-1]+hypot(1.12*(x1-x0), 1.38*(v1-v0)/ymax))
        phase = [data[bisect_left(arc, arc[-1]*(i/360))] for i in range(361)]
        tex += [
            rf'\begin{{scope}}[xshift={offset}cm]',
            rf'\node[navy] at (0,1.96) {{$\mu={mu}\qquad T_u\simeq {period:.2f}$}};',
            r'\fill[lightblue] (-1.12,-1.4) rectangle (1.12,1.4);',
            r"\draw[navy!70,->] (0,-1.45)--(0,1.48) node[right] {$x'$};",
            r'\draw[navy!70,->] (-2.8,0)--(2.82,0) node[right] {$x$};',
            rf'\node[navy,left,font=\scriptsize] at (0,1.38) {{{ymax}}};',
            r'\foreach \a in {-2,2}{\draw[navy] (1.12*\a,0)--++(0,-.07) node[below,xshift=\a*3.8pt,font=\scriptsize,inner sep=1pt] {$\a$};}',
            rf'\draw[{color},thick,line join=round] plot coordinates {{',
            points((1.12*x, 1.38*v/ymax) for t,x,v in phase), '};',
            r'\draw[navy!70,->] (-2.55,-2.45)--(2.84,-2.45) node[right] {$u$};',
            r'\draw[navy!70,->] (-2.55,-3.25)--(-2.55,-1.64) node[left] {$x$};',
            rf'\draw[{color},thick,line join=round] plot coordinates {{',
            points((-2.55+2.55*(i+t/period), -2.45+0.34*x) for i in range(2)
                   for t,x,v in sample), '};',
            r'\end{scope}']
    tex += [r'\end{tikzpicture}',
            r"\caption{Numerical solutions of Eq.~\eqref{eq:vdp-scaled}. Top, phase portraits with $|x|<1$ shaded and different vertical scales. Bottom, two periods in $u$ for each case. $T_u$ is measured between successive maxima after transients.}",
            r'\end{figure}']
    return '\n'.join(tex)


if __name__ == '__main__':
    chapter = Path(__file__).resolve().parents[1]/'chapters/lecture25.tex'
    before, rest = chapter.read_text().split('% Numerical profiles begin\n')
    _, after = rest.split('% Numerical profiles end')
    chapter.write_text(before+'% Numerical profiles begin\n'+figure()+'\n% Numerical profiles end'+after)
