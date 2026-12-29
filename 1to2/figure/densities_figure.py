#!/usr/bin/env python3
"""Draws the limiting densities x/y with 1 <= x/y < 2 as points (x,y) of the plane (Figure 2 of the paper).

usage:  python3 densities_figure.py [--max-y N] [--output NAME]

Every limiting density x/y with y <= N (default 50), where x/y is in lowest terms, is one point.  The color of the point expresses
the number of the graphs in the set F^>_r for r = x/y, that is, the number of the minor-minimal graphs of density greater than r.
This number is computed with ../class_obstructions.py for r < 9/5.  The points with r >= 9/5 are white.  Disks with a magenta outline
are the accumulation points 2-1/j, and small gray dots are the rational numbers that are not limiting densities.

The program writes NAME.tex (a LaTeX file with the figure, for pdflatex) and NAME-numbers.txt (the exact numbers); the default NAME
is densities.  It needs only Python 3."""
import argparse, os, sys
from math import cos, floor, gcd, log, log10, radians, sin
from multiprocessing import Pool
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.dirname(HERE))
from class_obstructions import Q, a, largest_density, number_of_graphs, rows

def kind(r):
    """'acc' for an accumulation point, 'dens' for another limiting density, None for another number; 1 <= r < 2.  This is
    formula (1) of the paper: the limiting densities in [a(k-1), a(k)) are a(k-1) and the numbers a(k) - (2k-t-1)/(kn), where
    0 <= t <= k-1, n = mk+1+t for an integer m >= 1, and n > (2k-t-1)(k-1)."""
    k = floor(1 / (2 - r)) + 1
    if r == a(k - 1): return 'acc'
    for t in range(k):
        n = Q(2 * k - t - 1) / (k * (a(k) - r))
        if n.denominator == 1 and (n - 1 - t) % k == 0 and n >= k + 1 + t and n > (2 * k - t - 1) * (k - 1): return 'dens'
    return None

def number(p):
    """the number of the graphs in F^>_r for r = p[0]/p[1] < 9/5"""
    return p, sum(number_of_graphs(M) for M in rows(Q(*p), False))

# ---------------------------------------------------------------- color scale from light orange to dark brown (OKLCH color space)
SCALE = [(.80, .17, 72), (.70, .19, 60), (.59, .20, 48), (.48, .18, 38), (.36, .14, 31), (.20, .07, 28)]
def color(t):
    """the color (hexadecimal) at the position t of the scale, 0 <= t <= 1"""
    s = t * (len(SCALE) - 1); i = min(int(s), len(SCALE) - 2); L, C, h = [x + (s - i) * (y - x) for x, y in zip(SCALE[i], SCALE[i + 1])]
    while True:
        u, v = C * cos(radians(h)), C * sin(radians(h))
        l, m, z = (L + .3963377774 * u + .2158037573 * v) ** 3, (L - .1055613458 * u - .0638541728 * v) ** 3, (L - .0894841775 * u - 1.291485548 * v) ** 3
        rgb = (4.0767416621 * l - 3.3077115913 * m + .2309699292 * z, -1.2684380046 * l + 2.6097574011 * m - .3413193965 * z, -.0041960863 * l - .7034186147 * m + 1.707614701 * z)
        if all(-1e-4 <= x <= 1.0001 for x in rgb): break
        C -= .002                                   # the color cannot be displayed: decrease the saturation
    gamma = lambda x: 12.92 * x if x <= .0031308 else 1.055 * x ** (1 / 2.4) - .055
    return '%02X%02X%02X' % tuple(round(255 * min(1, max(0, gamma(max(0, x))))) for x in rgb)

# ---------------------------------------------------------------- the LaTeX file
TEX = r'''% The limiting densities x/y with 1 <= x/y < 2 as points (x,y), for y <= @N@, in lowest terms.  This file was written by
% densities_figure.py.  The color of a point expresses the number of the graphs in F^>_r for r = x/y.
\documentclass[11pt,border=4pt]{standalone}
\usepackage{amsmath,amssymb,tikz}
\usetikzlibrary{arrows.meta}
\definecolor{figGray}{RGB}{150,150,150}
\definecolor{figMagenta}{RGB}{228,14,242}
\definecolor{figBack}{RGB}{229,251,255}
\tikzset{
  dens/.style={circle,inner sep=0pt,minimum size=@d1@pt},% limiting density that is not an accumulation point
  acc/.style={circle,draw=figMagenta,line width=@w@pt,inner sep=0pt,minimum size=@d2@pt},% accumulation point
  open dens/.style={circle,fill=white,draw=black!60,line width=0.4pt,inner sep=0pt,minimum size=@d3@pt},% number not computed
  nodens/.style={circle,fill=figGray,inner sep=0pt,minimum size=@d4@pt},% rational number that is not a limiting density
  ray/.style={line width=0.4pt,black!45},
  flabel/.style={font=\footnotesize,inner sep=1.5pt},
}
\begin{document}
\begin{tikzpicture}[x=@u@cm,y=@u@cm]
\fill[figBack] (0,0) -- (@T@,@T@) -- (@TT@,@T@) -- cycle;
% the lines x/y = 1 (belongs to the region) and x/y = 2 (does not belong to the region)
\draw[line width=0.8pt] (0,0) -- (@T@,@T@) node[flabel,above] {$\frac{x}{y}=1$};
\draw[line width=0.8pt,dash pattern=on 3pt off 2pt] (0,0) -- (@TT@,@T@) node[flabel,above] {$\frac{x}{y}=2$};
\foreach \p/\q in {3/2,5/3,7/4,9/5} \draw[ray] (0,0) -- (@T@*\p/\q,@T@) node[flabel,above,black] {$\frac{\p}{\q}$};
% axes
\draw[line width=0.8pt,-{Latex[length=2.2mm]}] (0,0) -- ([xshift=9mm]@TT@,0) node[flabel,right] {$x$};
\draw[line width=0.8pt,-{Latex[length=2.2mm]}] (0,0) -- ([yshift=10mm]0,@T@) node[flabel,above] {$y$};
\foreach \i in {@xticks@} \draw[line width=0.6pt] (\i,0) -- ([yshift=-1.6mm]\i,0) node[flabel,below] {$\i$};
\foreach \i in {@yticks@} \draw[line width=0.6pt] (0,\i) -- ([xshift=-1.6mm]0,\i) node[flabel,left] {$\i$};
\node[flabel,below left] at (0,0) {$0$};
% rational numbers that are not limiting densities
\foreach \x/\y in {%
@other@} \node[nodens] at (\x,\y) {};
% limiting densities that are not accumulation points: at least 9/5, and smaller than 9/5 (with the color)
\foreach \x/\y in {%
@dn@} \node[open dens] at (\x,\y) {};
\foreach \x/\y/\c in {%
@dc@} {\definecolor{num}{HTML}{\c}\node[dens,fill=num] at (\x,\y) {};}
% accumulation points 2-1/j: at least 9/5, and smaller than 9/5 (with the color)
\foreach \x/\y in {%
@an@} \node[acc,fill=white] at (\x,\y) {};
\foreach \x/\y/\c in {%
@ac@} {\definecolor{num}{HTML}{\c}\node[acc,fill=num] at (\x,\y) {};}
% color bar; the height of a number n on the bar is log(1+log10(n))/log(@top@+1) of the whole height
\begin{scope}[x=0.2cm,y=0.2cm,shift={(81,3)}]
\foreach \i/\c in {%
@bar@} {\definecolor{num}{HTML}{\c}\fill[num] (0,@h@*\i) rectangle (2,@h@*\i+@h@+0.03);}
\draw[line width=0.5pt] (0,0) rectangle (2,22);
\foreach \h/\n in {@ticks@} \draw[line width=0.5pt] (2,\h) -- (2.7,\h) node[flabel,right] {$\n$};
\node[flabel,right] at (-1.5,24.6) {Number of graphs in $\mathcal F^{>}_{r}$ for $r=\frac xy$};
\end{scope}
% kinds of points
\begin{scope}[x=0.2cm,y=0.2cm,shift={(41,12)}]
\node[acc,fill=white] at (0,0) {}; \node[flabel,right] at (1.2,0) {accumulation point $a_j=2-\frac1j$};
\definecolor{num}{HTML}{@mid@}\node[dens,fill=num] at (0,-2.9) {}; \node[flabel,right] at (1.2,-2.9) {other limiting density};
\node[nodens] at (0,-5.8) {}; \node[flabel,right] at (1.2,-5.8) {rational number, not a limiting density};
\node[open dens] at (0,-8.7) {}; \node[flabel,right] at (1.2,-8.7) {white: number not computed ($r\geq\frac95$)};
\end{scope}
\end{tikzpicture}
\end{document}
'''

def wrap(L):
    """the items of L, separated by commas, in lines of at most 118 characters"""
    out = ''; line = '  '
    for s in L:
        if len(line) + len(s) > 118: out += line + '%\n'; line = '  '
        line += s + ','
    return out + line.rstrip(',')

def main():
    ap = argparse.ArgumentParser(formatter_class=argparse.RawDescriptionHelpFormatter, description=__doc__)
    ap.add_argument('--max-y', type=int, default=50); ap.add_argument('--output', default='densities'); o = ap.parse_args(); N = o.max_y
    if N < 10: ap.error('N must be at least 10')
    P = {'acc': [], 'dens': [], None: []}
    for y in range(1, N + 1):
        for x in range(y, 2 * y):
            if gcd(x, y) == 1:
                c = kind(Q(x, y)); P[c].append((x, y))
                assert (c is not None) == (largest_density(Q(x, y)) == Q(x, y))             # second computation of the same set
    todo = sorted((p for p in P['acc'] + P['dens'] if Q(*p) < Q(9, 5)), key=lambda p: -Q(*p))
    with Pool(min(12, os.cpu_count() or 1)) as pool: size = dict(pool.imap_unordered(number, todo))
    top = max(200, 100 * -(-len(str(max(size.values()))) // 100)); height = lambda n: log(1 + log10(n)) / log(1 + top)
    point = lambda p: '%d/%d' % p; colored = lambda p: '%d/%d/%s' % (p + (color(height(size[p])),))
    f = min(1, 50 / N); step = 10 * -(-N // 100); step_y = 5 if N <= 50 else step
    v = {'N': N, 'T': N + 1, 'TT': 2 * N + 2, 'u': '%.4f' % (10 / N), 'top': top, 'mid': color(.45), 'h': '%.5f' % (22 / 60),
         'd1': '%.2f' % (4.2 * f), 'd2': '%.2f' % (5.6 * f), 'd3': '%.2f' % (3.6 * f), 'd4': '%.2f' % (1.5 * f), 'w': '%.2f' % (1.1 * f),
         'xticks': ','.join(map(str, range(step, 2 * N + 1, step))), 'yticks': ','.join(map(str, range(step_y, N + 1, step_y))),
         'other': wrap(map(point, P[None])), 'bar': wrap('%d/%s' % (i, color((i + .5) / 60)) for i in range(60)),
         'ticks': ','.join('%.3f/%s' % (22 * log(1 + e) / log(1 + top), '1' if e == 0 else '10' if e == 1 else '10^{%d}' % e) for e in [0, 1, 3, 6, 12, 25, 50, 100, 200, 400, 800] if e <= top)}
    for k, c in (('d', 'dens'), ('a', 'acc')):
        v[k + 'n'] = wrap(point(p) for p in P[c] if p not in size); v[k + 'c'] = wrap(colored(p) for p in P[c] if p in size)
    tex = TEX
    for k in v: tex = tex.replace('@%s@' % k, str(v[k]))
    assert '@' not in tex
    with open(o.output + '.tex', 'w') as g: g.write(tex)
    with open(o.output + '-numbers.txt', 'w') as g:
        g.write('# r = x/y, and the number of the graphs in F^>_r, for all limiting densities 1 <= x/y < 9/5 with y <= %d\n' % N)
        for p in sorted(size, key=lambda p: Q(*p)): g.write('%d/%d %d\n' % (p + (size[p],)))
    print('%d accumulation points, %d other limiting densities, %d other rational numbers; %d numbers computed' % (len(P['acc']), len(P['dens']), len(P[None]), len(size)))
    print('files: %s.tex and %s-numbers.txt' % (o.output, o.output))

if __name__ == '__main__': main()
