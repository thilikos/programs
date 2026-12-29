"""Reads the data of the folder data/ from the LaTeX source of the paper.

usage:  python3 extract_from_paper.py pw2count_arXiv.tex            compares the source with the files of data/
        python3 extract_from_paper.py pw2count_arXiv.tex --write    writes the files of data/

data/obstructions.txt     the 110 obstructions of Figure 3 as lists of edges, read from the drawings
data/two_caterpillar.txt  the 2-caterpillar of Figure 5 as a list of edges, read from the drawing
data/cases.txt            the generating functions of the 82 cases of Section 5, as Python expressions
data/closed_forms.txt     the polynomials in the closed forms of B(x) and of B_u(x) in Section 7
"""
import os
import re
import sys

DATA = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'data')


def argument(text, i):
    """The content of the braces that open at text[i], and the position after them."""
    depth = 0
    for j in range(i, len(text)):
        if text[j] in '{}' and text[j - 1] != '\\':
            depth += 1 if text[j] == '{' else -1
            if depth == 0:
                return text[i + 1:j], j + 1
    raise ValueError('braces do not close')


# ---------------------------------------------------------------------------------------------- drawings

def drawings(source):
    """The TikZ code of every drawing \\pwdeffig{name}{code} of the source."""
    result = {}
    for m in re.finditer(r'\\pwdeffig\{([^{}#]+)\}\{', source):
        result[m.group(1)] = argument(source, m.end() - 1)[0]
    return result


def graph_of_drawing(code, xmin=-1e9, square_vertices=False):
    """The graph of a drawing: the number of vertices and the list of edges.

    Vertices are the disks (\\pwdisks) and, if square_vertices is set, the small filled rectangles. An edge joins two
    consecutive vertices on a drawn line. A point where exactly two lines end and that has no disk is not a vertex:
    the two lines belong to the same edge. Only the part of the drawing to the right of xmin is read."""
    number = r'(-?\d+(?:\.\d+)?)'
    disks = []
    for m in re.finditer(r'\\pwdisks(?:\[[^\]]*\])?\{[^{}]*\}\{([^{}]*)\}', code):
        disks += [tuple(map(float, p.split('/'))) for p in m.group(1).split(',')]
    if square_vertices:
        for m in re.finditer(r'\(%s,%s\) rectangle \(%s,%s\)' % ((number,) * 4), code):
            a, b, c, d = map(float, m.groups())
            if abs(a - c) < 10 and abs(b - d) < 10:
                disks.append(((a + c) / 2, (b + d) / 2))
    lines = []
    for m in re.finditer(r'\\draw(?:\[([^\]]*)\])?([^;]*);', code):
        points = [tuple(map(float, p)) for p in re.findall(r'\(%s,%s\)' % (number, number), m.group(2))]
        if 'white' in (m.group(1) or '') or 'rectangle' in m.group(2):
            continue
        lines.append(points + points[:1] if 'cycle' in m.group(2) else points)
    vertices = []
    for p in disks:
        if p[0] > xmin and all(abs(p[0] - q[0]) + abs(p[1] - q[1]) > 0.8 for q in vertices):
            vertices.append(p)
    lines = [line for line in lines if min(p[0] for p in line) > xmin]
    real = len(vertices)
    for line in lines:                                        # ends of lines without a disk
        for p in (line[0], line[-1]):
            if all(abs(p[0] - q[0]) + abs(p[1] - q[1]) > 0.8 for q in vertices):
                vertices.append(p)
    edges = set()
    for line in lines:
        on_line = []
        for k, (p, q) in enumerate(zip(line, line[1:])):
            length2 = (q[0] - p[0]) ** 2 + (q[1] - p[1]) ** 2
            for i, w in enumerate(vertices):
                position = ((w[0] - p[0]) * (q[0] - p[0]) + (w[1] - p[1]) * (q[1] - p[1])) / length2
                distance = abs((w[0] - p[0]) * (q[1] - p[1]) - (w[1] - p[1]) * (q[0] - p[0])) / length2 ** 0.5
                if -0.02 < position < 1.02 and distance < 0.6:
                    on_line.append((k + position, i))
        order = [i for _, i in sorted(on_line)]
        edges |= {(min(i, j), max(i, j)) for i, j in zip(order, order[1:]) if i != j}
    for x in range(len(vertices) - 1, real - 1, -1):          # remove the points without a disk
        neighbors = [i + j - x for i, j in edges if x in (i, j)]
        if len(neighbors) != 2:
            raise ValueError('a line ends at a point that is not a vertex')
        edges = {e for e in edges if x not in e} | {(min(neighbors), max(neighbors))}
    return real, sorted(edges)


# ------------------------------------------------------------------------------------ generating functions

def expression(formula):
    """Translates a formula of Section 5 into a Python expression.

    Names: S1 for S_1, L_star for L^*, D1_star for D_1^*, F_plus for F^+, half for 1/2; seq_ge1(f), set_ge2(f), ...
    for the operators seq and set with a lower bound on the number of members."""
    t = re.sub(r'\\(seq|mathsf\{\s*set\s*\})_\{\\geq\s*(\d)\}', lambda m: ' @%s%s ' % (
        'q' if m.group(1) == 'seq' else 's', m.group(2)), formula)
    t = re.sub(r'\\seq(?![A-Za-z])', ' @q0 ', t)
    t = re.sub(r'\\mathsf\{\s*set\s*\}', ' @s0 ', t)
    t = re.sub(r'\\(cdot|big|Big|bigl|bigr|left|right|genf|mathsf|,|!|;)(?![A-Za-z])', ' ', t)
    while '\\frac' in t:
        i = t.index('\\frac')
        above, j = argument(t, t.index('{', i))
        below, j = argument(t, t.index('{', j))
        if below.strip() != '2':
            raise ValueError('unexpected fraction')
        t = t[:i] + (' @h ' if above.strip() == '1' else ' @h (' + above + ')') + t[j:]
    t = re.sub(r'[{}\s]', '', t)
    if '\\' in t:
        raise ValueError('unknown command in ' + t)
    tokens = []
    for m in re.finditer(r'@q(\d)|@s(\d)|(@h)|([A-Za-z])((?:_\d|\^\*|\^\+)*)|(\d+)|\^(\d)|([()+-])', t):
        q, s, h, letter, marks, digits, power, sign = m.groups()
        if q:
            tokens.append(('function', 'seq' if q == '0' else 'seq_ge' + q))
        elif s:
            tokens.append(('function', 'set_ge' + s))
        elif h:
            tokens.append(('factor', 'half'))
        elif letter:
            tokens.append(('factor', letter + ''.join(re.findall(r'\d', marks))
                           + ('_star' if '*' in marks else '') + ('_plus' if '+' in marks else '')))
        elif digits:
            tokens.append(('factor', digits))
        elif power:
            tokens.append(('power', '**' + power))
        else:
            tokens.append((sign, sign))
    if sum(m.end() - m.start() for m in re.finditer(
            r'@q\d|@s\d|@h|[A-Za-z](?:_\d|\^\*|\^\+)*|\d+|\^\d|[()+-]', t)) != len(t):
        raise ValueError('cannot read ' + t)
    result, previous = '', None
    for kind, word in tokens:
        if kind in ('factor', 'function', '(') and previous in ('factor', ')', 'power'):
            result += '*'
        result += word
        previous = kind
    return result


def case_name(label):
    """The name of a case as printed, for example I.α.2.1.b."""
    label = re.sub(r'\\(green|magenta|blue|red|bf)(?![A-Za-z])', '', label)
    return re.sub(r'\.+', '.', re.sub(r'[{}\s]', '', label))


def generating_functions(source):
    """The generating functions of the 82 cases, in the order of the paper, and the function Q2 of Subcase II.β."""
    source = re.sub(r'(?<!\\)%[^\n]*', '', source)            # comments
    start = source.index('\\label{sec:bulbs_case_I}')
    middle = source.index('\\label{sec:bulbs_case_II}')
    stop = source.index('\\label{sec:bulbs_converse}')
    cases = {}

    def read(text):
        i = 0
        while True:
            i = text.find('\\removed{', i)
            if i < 0:
                return
            label, i = argument(text, i + len('\\removed'))
            m = re.match(r'\s*:\s*\{?\s*\$([^$]*)\$', text[i:])
            if m:
                cases[case_name(label)] = expression(m.group(1).strip().rstrip('.'))

    read(source[start:middle])
    second = source[middle:stop]
    items = re.findall(r'generating function is \$([^$=]*)=', second[:second.index('\\end{enumerate}')])
    for k, formula in enumerate(items, 1):                    # the six cases of Subcase II.α
        cases['II.α.%d' % k] = expression(formula)
    read(second)
    q2 = re.search(r'\\genf\{Q\}_\{2\}\s*=(.*?)(?:\\\]|\$)', second, re.S).group(1)
    return cases, expression(q2.strip().rstrip('.,'))


def polynomial(text):
    """The coefficients of 1, x, x^2, ... of a polynomial in x that is written in LaTeX."""
    t = re.sub(r'\\\\|[{}\s&.]', '', text)
    coefficients, read = {}, 0
    for m in re.finditer(r'([+-]?)(\d*)(?:(x)(?:\^(\d+))?)?', t):
        if m.group():
            sign, digits, x, power = m.groups()
            coefficients[int(power or 1) if x else 0] = int(sign + (digits or '1'))
            read += len(m.group())
    if read != len(t):
        raise ValueError('cannot read ' + t)
    return [coefficients.get(k, 0) for k in range(max(coefficients) + 1)]


def closed_forms(source):
    """The polynomials p_0, ..., p_10 and p_u of the closed forms of B(x) and of B_u(x)."""
    result = {}
    for k in range(11):
        result['p%d' % k] = polynomial(re.search(r'\np_\{%d\}&=(.*?)(?:\\\\\n|\n\\end)' % k, source, re.S).group(1))
    result['p_u'] = polynomial(re.search(r'\np_\{u\}\(x\)=(.*?)\n\\end', source, re.S).group(1))
    return result


# ------------------------------------------------------------------------------------------------- files

def files(source):
    figures = drawings(source)
    lines = ['# The 110 obstructions of Figure 3: code (vertices, cyclomatic number, index), then the edges.']
    for name, code in figures.items():
        if re.fullmatch(r'\d+-\d+-\d+', name):
            n, edges = graph_of_drawing(code)
            lines.append(name + '\t' + ' '.join('%d-%d' % e for e in edges))
    yield 'obstructions.txt', lines
    n, edges = graph_of_drawing(figures['stairbisa'], xmin=140, square_vertices=True)
    yield 'two_caterpillar.txt', ['# The 2-caterpillar of Figure 5: the edges.', ' '.join('%d-%d' % e for e in edges)]
    cases, q2 = generating_functions(source)
    yield 'cases.txt', ['# The generating functions of the 82 cases of Section 5 (labeled case), read from the paper.',
                        '# Q2 is the function of Subcase II.β that is used in the cases II.β.1.1, II.β.1.2 and II.β.2.',
                        'Q2\t' + q2] + [name + '\t' + f for name, f in cases.items()]
    yield 'closed_forms.txt', ['# The closed forms of Section 7: name of a polynomial, coefficients of 1, x, x^2, ...',
                               '# The numerator of B(x) is the sum of p_k(x) e^(kx), k = 0, ..., 10; the numerator of B_u(x) is p_u(x).'
                               ] + [name + '\t' + ' '.join(map(str, c)) for name, c in closed_forms(source).items()]


if __name__ == '__main__':
    with open(sys.argv[1], encoding='utf-8') as f:
        paper = f.read()
    different = []
    for filename, content in files(paper):
        path = os.path.join(DATA, filename)
        text = '\n'.join(content) + '\n'
        if '--write' in sys.argv:
            with open(path, 'w', encoding='utf-8') as f:
                f.write(text)
        with open(path, encoding='utf-8') as f:
            if f.read() != text:
                different.append(filename)
        print('%-22s %3d lines   %s' % (filename, len(content), 'DIFFERENT' if filename in different else 'equal to the paper'))
    if different:
        sys.exit('These files are different from the data in the paper: ' + ', '.join(different))
    print('OK: the files of data/ contain the data of the paper')
