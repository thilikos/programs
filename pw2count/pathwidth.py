"""Test of pathwidth (Appendix C, paragraph "Pathwidth").

The computation is done by the C program pathwidth.c, which this module compiles when it is used for the first
time. If there is no C compiler, a Python version of the same algorithm is used; it is much slower.
"""
import ctypes
import os
import subprocess
import sys

_FOLDER = os.path.dirname(os.path.abspath(__file__))
_MASKS = ctypes.c_uint32 * 32


def _load():
    source = os.path.join(_FOLDER, 'pathwidth.c')
    library = os.path.join(_FOLDER, 'libpathwidth.so')
    if not os.path.exists(library) or os.path.getmtime(library) < os.path.getmtime(source):
        temporary = '%s.%d' % (library, os.getpid())          # several programs may start at the same time
        try:
            subprocess.run(['cc', '-O2', '-shared', '-fPIC', '-o', temporary, source], check=True)
            os.replace(temporary, library)
        except (OSError, subprocess.CalledProcessError):
            print('note: pathwidth.c could not be compiled; the slower Python version is used', file=sys.stderr)
            return None
    function = ctypes.CDLL(library).pathwidth_at_most
    function.restype = ctypes.c_int
    return function


_function = _load()


def _python_version(nb, k):
    n = len(nb)
    everything = (1 << n) - 1
    seen, stack = {0}, [0]
    while stack:
        S = stack.pop()
        if S == everything:
            return True
        for v in range(n):
            T = S | 1 << v
            if T not in seen and sum(1 for u in range(n) if T >> u & 1 and nb[u] & ~T) <= k:
                seen.add(T)
                stack.append(T)
    return False


def masks_pathwidth_at_most(nb, k):
    """True if the graph has pathwidth at most k. The vertices are 0, ..., len(nb)-1 (at most 23 vertices),
    and bit j of nb[i] is 1 if and only if i and j are adjacent."""
    if len(nb) > 23:
        raise ValueError('the test of pathwidth is for graphs with at most 23 vertices')
    if _function is None:
        return _python_version(nb, k)
    return _function(len(nb), _MASKS(*nb), k) == 1


if __name__ == '__main__':
    # the complete graph with n vertices has pathwidth n-1, a cycle has pathwidth 2, a path has pathwidth 1
    for n in range(3, 9):
        complete = [(1 << n) - 1 - (1 << v) for v in range(n)]
        cycle = [1 << (v + 1) % n | 1 << (v - 1) % n for v in range(n)]
        path = [(1 << v + 1 if v < n - 1 else 0) | (1 << v - 1 if v else 0) for v in range(n)]
        for nb, value in ((complete, n - 1), (cycle, 2), (path, 1)):
            for test in (masks_pathwidth_at_most, _python_version):
                assert test(nb, value) and not test(nb, value - 1)
    print('OK: %s of the test of pathwidth' % ('C version and Python version' if _function else 'Python version'))
