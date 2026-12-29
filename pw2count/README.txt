Programs for the computer checks of the paper

    Structure and Enumeration of Graphs of Pathwidth at Most Two
    by Marc Noy, Juanjo Rué, and Dimitrios M. Thilikos
    arXiv:2612.42437, https://arxiv.org/abs/2612.42437

The page of these programs is https://www.lirmm.fr/~thilikosto/data/programs_pw2count/

These programs repeat the computer checks that Appendix C of the paper describes, and the
computation of the closed forms in Appendix B. If a program finds no error, the last line of its
output starts with "OK". Otherwise the program stops with an error message that names the statement
or the case that fails.

The numbers of sections, lemmas, tables, and figures in the programs are the numbers in the first
version of the paper on arXiv, arXiv:2612.42437v1.


WHAT IS NEEDED

  * Python 3.9 or a later version. Except for closed_forms.py and constants.py, the programs use
    only the standard library of Python.
  * A C compiler with the name cc. The test of pathwidth is a C program (pathwidth.c). The first
    program that uses this test compiles it and writes the file libpathwidth.so into this
    directory. If there is no C compiler, the programs use a Python version of the same test, which
    is much slower.
  * The Python package sympy for closed_forms.py, and the Python package mpmath for constants.py.
    The following command installs them:  python3 -m pip install sympy mpmath

The programs were tested on macOS with Python 3.9 and Python 3.14. The times in the next section
were measured on a computer with 16 processors. Most of the programs use all processors, so the
times are longer on a computer with fewer processors.


THE PROGRAMS, IN THE ORDER OF THE PARAGRAPHS OF APPENDIX C

The first lines of each program describe in detail what the program checks. The directory output/
contains the output of each of the following commands.

Pathwidth

    python3 pathwidth.py                          1 second
        tests the C version and the Python version of the test of pathwidth on complete graphs,
        cycles, and paths.

Obstructions

    python3 extract_from_paper.py pw2count_arXiv.tex    1 second
        reads the 110 graphs of Figure 3 from the drawings in the LaTeX source of the paper, and
        compares them with the file data/obstructions.txt. It does the same with the 2-caterpillar
        of Figure 5, with the generating functions of the 82 cases, and with the closed forms of
        Section 7. The LaTeX source pw2count_arXiv.tex is not in this directory. It is in the
        archive https://arxiv.org/src/2612.42437v1 of the source of the paper.
    python3 check_obstructions.py                 1 second
        checks that each of the 110 graphs has pathwidth three, and that every graph obtained from
        it by deleting or contracting one edge has pathwidth at most two. It also checks the ten
        graphs in the proof of Lemma 11 and the twenty graphs in the proof of Lemma 13.

Connected graphs with few vertices

    python3 check_small_graphs.py                 4 seconds
        checks the statements of Section 3 on all 41278 connected graphs of pathwidth at most two
        with 2, ..., 10 vertices.

Gluing

    python3 check_gluing.py                       2 seconds
        checks Lemma 26 on 2977 random graphs.
    python3 check_sequences.py                    7 seconds
        glues the pieces of each of the 191305 sequences of abstract stems and abstract bulbs with
        at most nine vertices in total, and compares the numbers of the 2-graphs with the
        coefficients of the generating functions W^(k+1) B^k.

Basic objects

    python3 check_basic_objects.py                1 second
        compares the numbers of the basic objects with at most seven vertices, and of the abstract
        stems with at most eight vertices, with the coefficients of the series of Tables 5 and 6.

Bulbs

    python3 check_bulbs.py                        5 seconds
        generates all abstract bulbs with at most seven non-pole vertices. It checks their numbers,
        the observations of Section 4, the classification into 82 cases, the generating function of
        each case, and Lemma 31 (the choices of the B-paths).
    python3 check_bulbs.py 8                      45 seconds
        does the same with at most eight non-pole vertices.
    python3 check_minors.py                       1 second
        checks that the graphs H^triangle in the proofs of five observations of Section 4 contain
        the stated obstructions as minors. It also checks the example at the end of Section 4.
    python3 check_random_structures.py            1 second
        builds 100 random structures for each of the 82 cases, and checks that each of them is an
        abstract bulb that belongs to the case in which it was built.
    python3 check_random_structures.py all        45 seconds
        does the same with the 738000 random structures of Appendix C.
    python3 b_paths.py                            5 seconds
        tests the dynamic program that computes the B-paths of large bulbs: for all bulbs with at
        most seven non-pole vertices, it compares the result with the set of all cycles of the
        central block through the two poles.

Preliminaries

    python3 check_preliminaries.py                1 second
        tests the construction in the proof of Lemma 8 (minors of subdivided ladders) on 6000 random
        graphs, and computes the smallest r such that the 2-caterpillar of Figure 5 is a minor of the
        subdivided ladder L_r.

Numerical values

    python3 constants.py                          3 seconds
        computes the numerical values of Sections 7 and 8.

Appendix B

    python3 closed_forms.py                       1 second
        computes the closed forms of B(x) and of B_u(x) with exact arithmetic, and compares them
        with the closed forms of Section 7.

Some programs check more than Appendix C states. For example, check_bulbs.py 8 also compares the
numbers of isomorphism classes of abstract bulbs with eight non-pole vertices, and check_gluing.py
also compares the stems and the ends. The random graphs of check_gluing.py and of
check_preliminaries.py are not the graphs of the computation that Appendix C describes, but their
number is the same.


THE OTHER FILES

    graphs.py               graphs, their blocks and their isomorphisms
    canonical.py            canonical forms; generation of graphs, one vertex at a time
    generation.py           all small connected graphs, abstract stems, and abstract bulbs
    decomposition.py        the objects of Section 3: extremes, bulbs, stems, ends, and enhancements
    classification.py       the objects of Section 4, and the 82 cases of Section 5
    random_structures.py    random structures counted in the 82 cases
    layouts.py              the layouts of Subsection 5.6
    series.py               power series in two variables; the generating functions of the paper
    obstructions.py         the 110 graphs of Figure 3

    data/obstructions.txt       the 110 graphs of Figure 3, as lists of edges
    data/two_caterpillar.txt    the 2-caterpillar of Figure 5, as a list of edges
    data/cases.txt              the generating functions of the 82 cases, read from the paper
    data/cases_unlabeled.txt    the functions of the eight cases that change in the unlabeled case
    data/closed_forms.txt       the polynomials in the closed forms of Section 7

    figure/obstructions.pdf     Figure 3 of the paper, the 110 obstructions
    figure/obstructions.tex     the LaTeX source of this figure, with one drawing for each obstruction

    LICENSE                     the license of the programs (MIT license)

The modules graphs.py, canonical.py, generation.py and series.py can also be started as programs.
The first two test themselves. The other two print numbers of graphs, abstract stems, and
abstract bulbs.

The connected graphs of pathwidth at most two with at most ten vertices that generation.py generates
were compared with the graphs that the program geng of the package nauty (by B. D. McKay and
A. Piperno) generates. The two sets contain the same isomorphism classes.
