"""The 110 obstructions of Figure 3 (file data/obstructions.txt)."""
import os
from graphs import graph, isomorphic, number_of_edges


def _read():
    path = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'data', 'obstructions.txt')
    result = {}
    with open(path, encoding='utf-8') as f:
        for line in f:
            if not line.startswith('#'):
                code, edges = line.rstrip('\n').split('\t')
                result[code] = graph([tuple(map(int, e.split('-'))) for e in edges.split()])
    return result


OBSTRUCTIONS = _read()


def obstruction_code(G):
    """The code of the obstruction that is isomorphic to G, or None."""
    for code, H in OBSTRUCTIONS.items():
        if len(H) == len(G) and number_of_edges(H) == number_of_edges(G) and isomorphic(G, H):
            return code
    return None
