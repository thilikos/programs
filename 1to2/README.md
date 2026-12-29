# Programs for the paper "Obstructions for Minor-Closed Classes of Limiting Densities Below Two"

This directory contains the programs that belong to the paper "Obstructions for Minor-Closed Classes of Limiting Densities Below Two" by Antonios Kominatos, Reem Mahmoud, and Dimitrios M. Thilikos. The numbers of the theorems, sections, figures, and tables of the paper refer to its version of 28 December 2026.

| Program | What it computes | Place in the paper |
|---|---|---|
| `class_obstructions.py` | the class obstructions for a given limiting density below two | Theorem 1.2, Theorem 5.7, and Figure 2 |
| `three_halves/enumerate_three_halves.py` | the 227 minor-minimal graphs of density greater than 3/2 | Section 5.3 and Table 5 |
| `fans/fan_obstructions.py` | the minor-minimal graphs outside the class of all minors of fans | Theorem A.19 |
| `figure/densities_figure.py` | the figure of the limiting densities, and the numbers behind its colors | Figure 2 |

Section 1 explains the first program, and Sections 5, 6, and 7 explain the other three programs. Section 2 describes all files. Section 3 contains the mathematics behind the first program, with proofs. Section 4 describes the tests. Section 8 contains a table of results.

The programs and this documentation are published under the MIT License. The text of the license is in the file `LICENSE.txt`.

## Definitions

All graphs are finite, and they have no loops and no parallel edges. A graph class is *minor-closed* if it contains all minors of its members. Let $`\mathcal G`$ be an infinite minor-closed class that does not contain all graphs, and let $`\mathsf{ex}(\mathcal G,n)`$ be the maximum number of edges of a graph in $`\mathcal G`$ with $`n`$ vertices. The *limiting density* of $`\mathcal G`$ is the limit of $`\mathsf{ex}(\mathcal G,n)/n`$ if $`n`$ tends to infinity.

Let $`r`$ be a real number. We consider the property "the limiting density is at most $`r`$" and the property "the limiting density is smaller than $`r`$". The finite minor-closed classes have both properties. A *class obstruction* of such a property is an inclusion-minimal minor-closed class that does not have the property. A minor-closed class has the property if and only if it contains no class obstruction of the property.

By Theorem 1.2 of the paper, each class obstruction that the program `class_obstructions.py` describes is the class of all minors of the members of a sequence of graphs. The following sequences occur, where $`k=1,2,3,\dots`$:

- the *packing* $`k\cdot F`$ consists of $`k`$ disjoint copies of a graph $`F`$;
- the *daisy* $`\mathscr D_k(T,x)`$ consists of $`k`$ copies of a graph $`T`$ that have only the vertex $`x`$ in common;
- the *chain* $`\mathscr C_k(T;x,y)`$ consists of $`k`$ copies of a graph $`T`$ in a row, where the vertex $`y`$ of each copy is identified with the vertex $`x`$ of the next copy;
- the *$`k`$-diamond* $`\mathscr M_k`$ consists of two adjacent vertices and $`k`$ vertices that are adjacent to both of them;
- the *fan* $`\mathscr F_k`$ consists of a path with $`k`$ vertices and one vertex that is adjacent to all vertices of the path.

In the daisies and the chains, the graph $`T`$ is a 2-tree or $`K_4`$. A *2-tree* is a graph that is obtained from $`K_2`$ by repeatedly adding a new vertex that is adjacent to exactly the two endpoints of an existing edge.

The *density* of a graph is the number of its edges divided by the number of its vertices. Let $`\mathcal F^{>}_{r}`$ be the set of the graphs $`F`$ such that $`F`$ has density greater than $`r`$ and every proper minor of $`F`$ with at least one vertex has density at most $`r`$. Let $`\mathcal F^{\geq}_{r}`$ be the set of the graphs $`F`$ such that $`F`$ has density at least $`r`$ and every proper minor of $`F`$ with at least one vertex has density smaller than $`r`$. The graphs $`F`$ of the packings are the graphs in $`\mathcal F^{>}_{r}`$ for the property "at most $`r`$", and the graphs in $`\mathcal F^{\geq}_{r}`$ for the property "smaller than $`r`$".

For example, the property "the limiting density is at most 1" has four class obstructions. They are defined by the packings of the diamond (the graph $`K_4`$ without one edge), the packings of the bow tie (two triangles with exactly one common vertex), the daisies of the triangle, and the $`k`$-diamonds.

The number $`a_j=2-\frac1j`$, for $`j\geq1`$, is the $`j`$-th smallest accumulation point of the set of the limiting densities, and $`a_0=0`$.

## 1. How to use the program `class_obstructions.py`

The input is a rational number $`r`$. The output is a description of all sequences of graphs that define the class obstructions of the property "the limiting density is at most $`r`$" or, with the option `--strict`, of the property "the limiting density is smaller than $`r`$". The program needs Python 3.10 or a later version, and the files `blocks.txt` and `strict_two.txt`. It needs no other package.

```
python3 class_obstructions.py 3/2                  # limiting density at most 3/2
python3 class_obstructions.py 3/2 --strict         # limiting density smaller than 3/2
python3 class_obstructions.py 3/2 --graphs F.txt   # also writes the 227 graphs F to F.txt
python3 class_obstructions.py 3/2 --graphs F.g6    # the same graphs in the graph6 format
python3 class_obstructions.py 7/4 --limit 200      # prints up to 200 daisies
```

For example, the command `python3 class_obstructions.py 1` prints the following text, where we have broken the long lines.

```
Property: the limiting density is <= 1.
Every class obstruction is the class of all minors of the members (k = 1, 2, 3, ...) of one of
   the following sequences of graphs.
Theorem 1.2.i applies with j = 2 (1 <= 1 < 3/2).

1. PACKINGS k*F: k disjoint copies of a connected graph F with density > 1, all of whose proper
   minors have density <= 1.
   F is any connected graph whose blocks are given by one row of this table; the blocks can be
      glued at any vertices.

   vertices  edges       graphs F   blocks of F
          4      5              1   1 x D (diamond)
          5      6              1   2 x K_3
                                2   total
   Names of the blocks:
     K_3          the triangle
     D (diamond)  K_4 without one edge

2. DAISIES D_k(T,x): k copies of T that have only the vertex x in common, where T is a 2-tree
   with 3 vertices.
   Number of choices of (T,x): 1
   T = K_3, edges 1-2 1-3 2-3;  x = 1

3. k-DIAMONDS M_k: two adjacent vertices, and k vertices that are adjacent to both of them.

Number of class obstructions: 4
```

**The input.** The input can be every rational number $`r`$ with $`0\le r<2`$, and also $`r=2`$ together with `--strict`. If $`r`$ is not a limiting density, then the program first replaces $`r`$ by the largest limiting density that is smaller than $`r`$ (Theorem 5.7 of the paper), and prints this limiting density. If $`r`$ is not an accumulation point, then the property "smaller than $`r`$" is equal to the property "at most $`r'`$", where $`r'`$ is the largest limiting density that is smaller than $`r`$. In this case, the program with the option `--strict` uses $`r'`$ and prints it.

**The output.** The output has one part for each kind of sequence: the packings $`k\cdot F`$, the daisies $`\mathscr D_k(T,x)`$, the chains $`\mathscr C_k(T;x,y)`$, the $`k`$-diamonds $`\mathscr M_k`$, the $`K_4`$-daisies, and, for the strict threshold 2, the $`K_4`$-chains and the fans. The number of the daisies and the number of the chains are always printed. The daisies and the chains themselves are printed if there are at most 60 of them.

**The graphs $`F`$ of the packings.** The set $`\mathcal F^{>}_{r}`$ (for `--strict`, $`\mathcal F^{\geq}_{r}`$) can be very large: it has 227 graphs for $`r=3/2`$, 5703589 graphs for $`r=5/3`$, and 189032523518352 graphs for $`r=7/4`$. So the program describes this set by a table. Each row of the table is a multiset of blocks. A connected graph belongs to $`\mathcal F^{>}_{r}`$ if and only if the multiset of its blocks is a row of the table (Theorem 1 below). It does not matter at which vertices the blocks are joined.

**The files with the graphs $`F`$.** The option `--graphs FILE` writes all graphs $`F`$ to a file, one graph per line. If the name of the file ends with `.txt`, then each line contains the edges of the graph. Otherwise, the graph6 format is used. The program writes no file if there are more than 20000 graphs $`F`$. The option `--limit N` replaces the numbers 20000 and 60 by $`N`$. For example, the 47165 graphs for $`r=19/12`$ need 5 seconds and `--limit 50000`.

**For which $`r`$ the description is complete.** The description is complete for $`r<9/5`$, for $`r=9/5`$ with `--strict`, and for $`r=2`$ with `--strict`. For the other values with $`9/5\le r<2`$, the daisies, the chains, the $`k`$-diamonds, and the $`K_4`$-daisies are complete, but the program does not compute the graphs $`F`$. For these values, the program prints the definition of the set of the graphs $`F`$ and the bound of Theorem 3.11 of the paper on the number of vertices of these graphs.

**Running time.** The program needs less than one second for most values of $`r`$. For values slightly below an accumulation point, the graphs $`F`$ have many vertices, and the program needs more time: 23 seconds for $`r=1.749`$, and 74 seconds for $`r=1.799`$.

## 2. The files

| File | Content |
|---|---|
| `index.html` | the web page of the programs (not contained in the archive) |
| `densities-below-two-programs.zip` | an archive with all other files of this table |
| `documentation.pdf` | this documentation |
| `README.md` | the same text in the Markdown format |
| `LICENSE.txt` | the text of the MIT License |
| `class_obstructions.py` | the main program |
| `blocks.txt` | the blocks that are not 2-trees (Theorem 2 below), in the graph6 format, with their numbers $`M_k`$ and their cycle indices |
| `strict_two.txt` | the 20 graphs in $`\mathcal F^{\geq}_{2}`$ (Appendix B of the paper), in the graph6 format |
| `checks/tests.py` | the tests of the main program (5 seconds) |
| `checks/build_blocks.py` | builds `blocks.txt` again and compares the result with `blocks.txt` (2 seconds) |
| `checks/blocks.c`, `checks/minimal.c` | two exhaustive searches that the two scripts above use |
| `three_halves/enumerate_three_halves.py` | the enumeration of the 227 graphs in $`\mathcal F^{>}_{3/2}`$ (5 seconds) |
| `three_halves/filter_graph6.c` | the first step of this enumeration |
| `three_halves/three_halves.g6` | the 227 graphs, in the graph6 format |
| `fans/fan_obstructions.py` | the computer check for Theorem A.19 of the paper (1 second) |
| `figure/densities_figure.py` | draws the figure of the limiting densities (4 seconds) |
| `figure/densities.tex`, `figure/densities.pdf`, `figure/densities.png` | the figure |
| `figure/densities-numbers.txt` | the 189 numbers behind the colors of the figure |

The running times are for a computer with 16 processor cores. All programs need Python 3.10 or a later version. The scripts in `checks/`, `three_halves/`, and `fans/` also need the programs `geng` and `labelg` of the package nauty (<https://users.cecs.anu.edu.au/~bdm/nauty/>), and the scripts in `checks/` and `three_halves/` need a C compiler with the name `cc` (GCC or Clang).

## 3. The mathematics behind the program

This section states and proves the facts behind the table of blocks. Theorems 1, 3, and 4 are also in Appendix D of the paper (Theorem D.2, Theorem D.9, and Theorem D.4), where the proof of Theorem 4 is shorter. The paper writes $`\mathsf{exc}_r`$ for $`w`$, $`\mathsf{loss}_r`$ for the gap $`g`$, $`k(r)`$ for $`j`$, and $`w(r)`$ for $`\sigma`$. Theorem 2 is not in the paper. It depends on computer searches, which are described in Section 3.3.

**Notation.** Let $`r\ge0`$ be a rational number. For a connected graph $`H`$ with $`n(H)`$ vertices and $`m(H)`$ edges, let
```math
w(H)=m(H)-r\,(n(H)-1).
```
Then $`w(K_1)=0`$. The density $`m(H)/n(H)`$ is greater than $`r`$ if and only if $`w(H)>r`$, and it is at least $`r`$ if and only if $`w(H)\ge r`$. If $`H`$ has the blocks $`B_1,\dots,B_t`$, then $`w(H)=w(B_1)+\dots+w(B_t)`$, because $`m(H)`$ and $`n(H)-1`$ are sums over the blocks. For a block $`B`$, that is, for $`B=K_2`$ or a 2-connected graph $`B`$, let
```math
g(B)=w(B)-\max\{w(H)\mid H\text{ is a connected proper minor of }B\}.
```
We call $`g(B)`$ the *gap* of $`B`$.

### 3.1 The block criterion

**Theorem 1.** Let $`F`$ be a connected graph with blocks $`B_1,\dots,B_t`$, where $`t\ge1`$, let $`W=w(B_1)+\dots+w(B_t)`$, and let $`g=\min_i g(B_i)`$. Then

- $`F\in\mathcal F^{>}_{r}`$ if and only if $`W>r`$ and $`W-g\le r`$;
- $`F\in\mathcal F^{\geq}_{r}`$ if and only if $`W\ge r`$ and $`W-g\lt r`$.

*Proof.* We prove the first statement. The proof of the second statement is the same, with $`\geq r`$ and $`\lt r`$ in the place of $`>r`$ and $`\leq r`$. A graph has a component whose density is at least the density of the graph. So $`F\in\mathcal F^{>}_{r}`$ if and only if $`w(F)>r`$ and every connected proper minor $`H`$ of $`F`$ satisfies $`w(H)\le r`$. By definition, $`w(F)=W`$.

*(a) There is a connected proper minor $`H`$ of $`F`$ with $`w(H)=W-g`$.* Choose $`i`$ with $`g(B_i)=g`$, and let $`H_i`$ be a connected proper minor of $`B_i`$ with $`w(H_i)=w(B_i)-g`$. As $`B_i`$ is connected, $`H_i`$ has a model in $`B_i`$ whose branch sets cover all vertices of $`B_i`$. So $`H_i`$ is obtained from $`B_i`$ by contractions and deletions of edges only. The same operations in $`F`$ change only the block $`B_i`$, and every other block of $`F`$ has at most one vertex in common with $`B_i`$. So the result $`H`$ is connected, and $`w(H)=W-w(B_i)+w(H_i)=W-g`$.

*(b) If $`g\geq0`$, then every connected proper minor $`H`$ of $`F`$ satisfies $`w(H)\le W-g`$.* As in (a), $`H`$ is obtained from $`F`$ by contractions and deletions of edges only. Loops and parallel edges appear only between vertices of the same block. So $`H`$ is obtained by joining graphs $`H_1,\dots,H_t`$ in the same tree-like way as $`F`$ is obtained by joining $`B_1,\dots,B_t`$, where $`H_i`$ is obtained from $`B_i`$ by contractions and deletions. As $`H`$ is connected, every $`H_i`$ is connected. Let $`I`$ be the set of the indices $`i`$ for which $`H_i`$ is a proper minor of $`B_i`$. The set $`I`$ is not empty, because $`H`$ is a proper minor of $`F`$. So $`w(H)=\sum_iw(H_i)\le W-\sum_{i\in I}g(B_i)\le W-g`$.

Suppose that $`F\in\mathcal F^{>}_{r}`$. Then $`W>r`$, and $`W-g\le r`$ by (a). Conversely, suppose that $`W>r`$ and $`W-g\le r`$. Then $`g>0`$, so (b) applies, and every connected proper minor $`H`$ of $`F`$ satisfies $`w(H)\le W-g\le r`$. Hence, $`F\in\mathcal F^{>}_{r}`$. ∎

For a block $`B`$ with $`n`$ vertices and $`m`$ edges, let $`M_k`$ be the maximum number of edges of a connected proper minor of $`B`$ with $`k`$ vertices, for $`1\le k\le n`$. For $`B=K_2`$, we set $`M_2=0`$, because $`K_2`$ has no connected proper minor with two vertices. The numbers $`M_1,\dots,M_n`$ determine $`g(B)`$ for every $`r`$. We say that $`B`$ is *critical* for $`r`$ if $`g(B)>0`$ and every connected proper minor $`H`$ of $`B`$ satisfies $`w(H)\le r`$. By Theorem 1, every block of a graph in $`\mathcal F^{>}_{r}\cup\mathcal F^{\geq}_{r}`$ is critical for $`r`$. For $`\mathcal F^{\geq}_{r}`$, we even have $`w(H)\lt r`$ for every connected proper minor $`H`$ of the block. The block $`B`$ is critical for $`r`$ if and only if
```math
\max_{k}\frac{M_k}{k}\le r<\min_{k\lt n}\frac{m-M_k}{n-k}.
```

If $`r<1`$, then the only critical blocks are $`K_2`$ and $`K_3`$. Indeed, a 2-connected graph other than $`K_3`$ has $`K_3`$ as a proper minor, and $`w(K_3)=3-2r>r`$.

### 3.2 Critical blocks for $`1\le r<2`$

In this section, $`1\le r<2`$, and $`B`$ is a critical block with $`n\ge3`$ vertices and $`m`$ edges. Let $`\varepsilon=2-r`$ and $`C(B)=m-(2n-3)`$. For a connected graph $`H`$ with $`n(H)`$ vertices, let $`C(H)=m(H)-(2n(H)-3)`$, so that $`w(H)=\varepsilon(n(H)-1)-1+C(H)`$. As $`B`$ is critical, every connected proper minor $`H`$ of $`B`$ satisfies
```math
\text{(1)}\quad \varepsilon\,n(H)\le 3-C(H),\qquad\qquad \text{(2)}\quad C(H)-C(B)<\varepsilon\,(n-n(H)).
```
Inequality (1) means $`w(H)\le r`$, and inequality (2) means $`w(H)\lt w(B)`$.

**Lemma 1.** Every edge of $`B`$ lies in a triangle.

*Proof.* Suppose that an edge $`e`$ lies in no triangle. The contraction of $`e`$ gives a connected proper minor $`H`$ with $`n-1`$ vertices and $`m-1`$ edges. So $`w(H)=w(B)-1+r\ge w(B)`$, a contradiction to $`g(B)>0`$. ∎

**The family $`\mathcal K`$.** Let $`\mathcal K`$ be the smallest family of subsets of $`V(B)`$ with the following three properties.

1. $`\{u,v\}\in\mathcal K`$ for every edge $`uv`$ of $`B`$.
2. If $`X\in\mathcal K`$, and $`v\notin X`$ has at least two neighbors in $`X`$, then $`X\cup\{v\}\in\mathcal K`$.
3. If $`X,Y\in\mathcal K`$ and $`|X\cap Y|=2`$, then $`X\cup Y\in\mathcal K`$.

For $`X\in\mathcal K`$, the graph $`B[X]`$ is connected. We write $`C(X)=C(B[X])`$ and $`w(X)=w(B[X])`$. In property 1, $`C(\{u,v\})=0`$. In property 2, $`C(X\cup\{v\})\ge C(X)`$. In property 3, $`C(X\cup Y)\ge C(X)+C(Y)`$, because $`B[X\cap Y]`$ has at most one edge. So $`C(X)\ge0`$ for every $`X\in\mathcal K`$.

**Lemma 2.** If $`X`$ is an inclusion-maximal member of $`\mathcal K`$, and $`K\in\mathcal K`$ is not a subset of $`X`$, then $`|K\cap X|\le1`$.

*Proof.* We use induction on the construction of $`K`$. If $`K`$ is an edge, then the lemma holds. Suppose that $`K=K'\cup\{v\}`$ by property 2. If $`K'\subseteq X`$, then $`v\notin X`$ has two neighbors in $`X`$, and $`X\cup\{v\}\in\mathcal K`$, a contradiction to the maximality of $`X`$. So $`|K'\cap X|\le1`$ by induction, and $`|K\cap X|\le2`$. Suppose that $`K=K'\cup K''`$ by property 3. If $`K'\subseteq X`$, then $`K''\not\subseteq X`$ and $`|K''\cap X|\ge|K''\cap K'|=2`$, a contradiction to the induction hypothesis for $`K''`$. By symmetry, neither $`K'`$ nor $`K''`$ is a subset of $`X`$. So $`|K\cap X|\le 1+1=2`$ by induction. In both cases, if $`|K\cap X|=2`$, then $`K\cup X\in\mathcal K`$ by property 3, a contradiction to the maximality of $`X`$. ∎

**Lemma 3.** $`V(B)\in\mathcal K`$. So $`C(B)\ge0`$, that is, $`m\ge2n-3`$.

*Proof.* Let $`X_1,\dots,X_s`$ be the inclusion-maximal members of $`\mathcal K`$. Every edge of $`B`$ is a subset of some $`X_i`$. By Lemma 2, two of these sets have at most one common vertex. If $`s=1`$, then $`X_1=V(B)`$, and the lemma holds. Suppose that $`s\ge2`$. Then $`X_i\neq V(B)`$ for every $`i`$. By the maximality of $`X_i`$ and property 2, every vertex outside $`X_i`$ has at most one neighbor in $`X_i`$. So the contraction of $`X_i`$ to one vertex gives no parallel edges, and it gives a proper minor $`B/X_i`$ with $`w(B/X_i)=w(B)-w(X_i)`$. As $`g(B)>0`$, we obtain $`w(X_i)>0`$.

Let $`I`$ be the bipartite graph with vertex set $`V(B)\cup\{X_1,\dots,X_s\}`$ in which $`v\in V(B)`$ is adjacent to $`X_i`$ if $`v\in X_i`$. The graph $`I`$ is connected, because $`B`$ is connected. As $`s\geq2`$, some vertex of $`B`$ belongs to two of the sets. If $`I`$ were a tree, then this vertex would be a cut vertex of $`B`$, but $`B`$ is 2-connected. So $`I`$ has a cycle. Let $`Q_0,\dots,Q_\ell`$ be the sets on a shortest cycle of $`I`$, in cyclic order. We have $`\ell\ge2`$, because two of the sets have at most one common vertex. As the cycle is shortest, two consecutive sets have exactly one common vertex, these $`\ell+1`$ vertices are different, and two sets that are not consecutive are disjoint. Let $`H_0`$ be the union of the graphs $`B[Q_0],\dots,B[Q_\ell]`$. Then $`n(H_0)=\sum_i(|Q_i|-1)`$, and
```math
w(H_0)=\sum_{i=0}^{\ell}w(Q_i)+r>r.
```
If $`H_0\ne B`$, then $`H_0`$ is a connected proper minor of $`B`$ with $`w(H_0)>r`$, a contradiction. If $`H_0=B`$, then $`w(B/Q_0)=\sum_{i\ge1}w(Q_i)+r>r`$, a contradiction. ∎

**Lemma 4.** We have $`\varepsilon(n-1)\le r+2-C(B)`$. If some edge of $`B`$ lies in exactly one triangle, then $`\varepsilon(n-2)\le r+1-C(B)`$.

*Proof.* The deletion of an edge gives a connected proper minor $`H`$ with $`w(H)=w(B)-1`$. So $`w(B)\le r+1`$, which is the first inequality. The contraction of an edge that lies in exactly one triangle gives a proper minor $`H`$ with $`w(H)=w(B)-2+r`$. So $`w(B)\le2`$, which is the second inequality. ∎

**Lemma 5.** Suppose that $`C(B)=0`$ and that $`B`$ is not a 2-tree. Then $`B`$ is the union of three 2-trees $`L`$, $`P`$, and $`P'`$ such that $`V(L)\cap V(P)=\{x\}`$, $`V(L)\cap V(P')=\{y\}`$, and $`V(P)\cap V(P')=\{v\}`$, where $`x`$ and $`y`$ are not adjacent, $`vx`$ is an edge of $`P`$, and $`vy`$ is an edge of $`P'`$. In addition,
```math
\varepsilon(|P|-1)>1,\quad \varepsilon(|P'|-1)>1,\quad \varepsilon(|L|+|P|-2)\le2,\quad\text{and}\quad\varepsilon(|L|+|P'|-2)\le2,
```
where $`|L|`$, $`|P|`$, and $`|P'|`$ are the numbers of vertices. If $`B`$ is a block of a graph in $`\mathcal F^{\geq}_{r}`$, then the last two inequalities are strict.

*Proof.* By Lemma 3, the set $`V(B)`$ is constructed by properties 1 to 3. As $`C(B)=0`$, every set $`X`$ in this construction satisfies $`C(X)=0`$. So, in every application of property 2, the vertex $`v`$ has exactly two neighbors in $`X`$. In every application of property 3, the two vertices of $`X\cap Y`$ are adjacent, and no edge joins $`X\setminus Y`$ and $`Y\setminus X`$. By induction on the construction, every set $`K`$ in the construction satisfies

(3) every $`X\subseteq K`$ with $`|X|\ge2`$ induces at most $`2|X|-3`$ edges.

Indeed, a new vertex $`v`$ of property 2 adds at most two edges to an induced subgraph. In property 3, the two parts of $`K`$ share one edge and its two endpoints. So the bounds $`2a-3`$ and $`2b-3`$ for the two parts of a set $`X`$ that contains both endpoints give the bound $`(2a-3)+(2b-3)-1=2(a+b-2)-3`$ for $`X`$. If $`X`$ contains at most one of the two endpoints, then the bound for $`X`$ follows in the same way, and it is not attained if both parts have at least two vertices.

Let $`K`$ be a set in the construction. A *piece* of $`K`$ is an inclusion-maximal subset of $`K`$ with at least two vertices that induces a 2-tree, where $`K_2`$ is a 2-tree. Two different pieces of $`K`$ have at most one common vertex. Indeed, suppose that the pieces $`Q`$ and $`Q'`$ have at least two common vertices. By (3), the sets $`Q\cap Q'`$ and $`Q\cup Q'`$ induce exactly $`2|Q\cap Q'|-3`$ and $`2|Q\cup Q'|-3`$ edges, and no edge joins $`Q\setminus Q'`$ and $`Q'\setminus Q`$. A subgraph of a 2-tree with $`k\ge2`$ vertices and $`2k-3`$ edges is a 2-tree, so $`Q\cap Q'`$ induces a 2-tree $`J`$. Let $`Z`$ be a component of $`B[Q\setminus Q']`$. If $`Z`$ has two non-adjacent neighbors in $`J`$, or at least three neighbors in $`J`$, then the contraction of $`Z`$ into $`J`$ (to an edge between the two neighbors, or to one vertex with three neighbors) gives a minor of the 2-tree $`B[Q]`$ with $`k`$ vertices and more than $`2k-3`$ edges, a contradiction. So the neighbors of $`Z`$ in $`J`$ are the endpoints of an edge or one vertex, and one vertex is impossible because $`B[Q]`$ is 2-connected. The same holds for $`Q'`$. So $`B[Q\cup Q']`$ is obtained by joining 2-trees along edges, and it is a 2-tree, a contradiction to the maximality of $`Q`$.

Let $`s(K)`$ be the number of pieces of $`K`$. For a piece $`Q`$ of $`K`$, let $`\tau_K(Q)`$ be the number of vertices of $`K\setminus Q`$ with two neighbors in $`Q`$. By (3), no vertex outside $`Q`$ has more than two neighbors in $`Q`$. Let $`t(K)`$ be the number of pieces $`Q`$ of $`K`$ with $`\tau_K(Q)=0`$.

*Claim.* The number $`s(K)`$ is odd. If $`s(K)=1`$, then $`t(K)=1`$. If $`s(K)=3`$, then $`t(K)=2`$, and $`K`$ has the structure in the lemma. If $`s(K)\ge5`$, then $`t(K)\ge3`$.

*Proof of the claim.* We use induction on the construction. For an edge, $`s=t=1`$.

*Property 2, the two neighbors $`q`$ and $`q'`$ of $`v`$ in $`X`$ are adjacent.* The vertex $`v`$ is added to the piece that contains $`q`$ and $`q'`$. The numbers $`s`$, $`t`$, and $`\tau`$ do not change, and the structure in the lemma is preserved.

*Property 2, $`q`$ and $`q'`$ are not adjacent.* No triangle contains $`v`$. So $`\{v,q\}`$ and $`\{v,q'\}`$ are two new pieces, and their numbers $`\tau`$ are 0. The number $`\tau`$ changes only for a piece that contains both $`q`$ and $`q'`$, and there is at most one such piece. So $`s`$ increases by 2. If $`s(X)=1`$, then we obtain the structure in the lemma, with $`L=B[X]`$, and $`t=2`$. If $`s(X)\ge3`$, then $`t(X)\ge2`$, so $`t(K)\ge(2-1)+2=3`$.

*Property 3.* Let $`K=X\cup Y`$, let $`Q`$ be the piece of $`X`$ that contains $`X\cap Y`$, and let $`Q'`$ be the piece of $`Y`$ that contains $`X\cap Y`$. Then $`Q\cup Q'`$ is a piece of $`K`$ with $`\tau_K(Q\cup Q')=\tau_X(Q)+\tau_Y(Q')`$. The other pieces of $`X`$ and $`Y`$ are pieces of $`K`$, with the same numbers $`\tau`$. So $`s(K)=s(X)+s(Y)-1`$. If $`s(Y)=1`$, then $`s(K)=s(X)`$ and $`t(K)=t(X)`$, and the structure in the lemma is preserved. The case $`s(X)=1`$ is symmetric. If $`s(X)\ge3`$ and $`s(Y)\ge3`$, then $`t(X)\ge2`$ and $`t(Y)\ge2`$. If $`\tau_X(Q)=\tau_Y(Q')=0`$, then $`t(K)=t(X)+t(Y)-1\ge3`$. Otherwise, at most one of $`Q`$ and $`Q'`$ has $`\tau=0`$, and $`t(K)\ge t(X)+t(Y)-1\ge3`$. This proves the claim. ∎

We apply the claim to $`K=V(B)`$. As $`B`$ is not a 2-tree, $`s=s(V(B))\ge3`$. Let $`Q`$ be a piece with $`\tau(Q)=0`$. The contraction of $`Q`$ to one vertex gives no parallel edges. So it gives a proper minor $`H`$ with $`n-|Q|+1`$ vertices and $`m-(2|Q|-3)`$ edges, and $`C(H)=1`$. By (2) and (1),

(4) $`\varepsilon(|Q|-1)>1`$ and $`\varepsilon(n-|Q|+1)\le2`$.

Suppose that $`s\ge5`$. Then three pieces $`Q_1`$, $`Q_2`$, and $`Q_3`$ satisfy (4). As two pieces have at most one common vertex, $`n\ge|Q_1|+|Q_2|+|Q_3|-3`$. So $`\varepsilon(n-|Q_1|+1)\ge\varepsilon(|Q_2|-1)+\varepsilon(|Q_3|-1)>2`$, a contradiction to (4). Hence, $`s=3`$, and $`B`$ has the structure in the lemma, with $`n=|L|+|P|+|P'|-3`$ and $`\tau(P)=\tau(P')=0`$. The inequalities of the lemma are (4) for $`Q=P`$ and for $`Q=P'`$. If $`B`$ is a block of a graph in $`\mathcal F^{\geq}_{r}`$, then $`w(H)\lt r`$ in the place of $`w(H)\leq r`$, so inequality (1) is strict. ∎

Let $`S(l,p,q)`$ be the set of the graphs with the structure of Lemma 5 and with $`|L|=l`$, $`|P|=p`$, and $`|P'|=q`$, where $`p\leq q`$.

**Theorem 2.** Let $`1\le r<9/5`$, and let $`B`$ be a block of a graph in $`\mathcal F^{>}_{r}`$ or in $`\mathcal F^{\geq}_{r}`$, or let $`r=9/5`$, and let $`B`$ be a block of a graph in $`\mathcal F^{\geq}_{9/5}`$. Then $`B`$ is $`K_2`$, a 2-tree, a graph in `blocks.txt`, or a graph in one of the sets $`S(4,5,5)`$ (55 graphs, only for $`r\ge12/7`$), $`S(4,6,6)`$ (780 graphs, only for $`r\ge7/4`$), $`S(4,6,7)`$ (6240 graphs), $`S(5,6,6)`$ (3081 graphs), and $`S(4,7,7)`$ (12880 graphs), the last three only for $`r\ge16/9`$.

*Proof.* Suppose that $`B\neq K_2`$. By Lemma 3, $`C(B)\geq0`$.

*Case 1: $`C(B)=0`$.* By Lemma 5, $`B`$ is a 2-tree or $`B\in S(l,p,q)`$. Let $`B\in S(l,p,q)`$, and let $`z=1/\varepsilon`$. As $`x`$ and $`y`$ are not adjacent, $`l\ge4`$. The inequalities of Lemma 5 are $`p-1>z`$, $`q-1>z`$, $`(l-1)+(p-1)\le2z`$, and $`(l-1)+(q-1)\le2z`$. So $`l-1\lt z`$, and hence $`z>3`$. If $`r<9/5`$, then $`z<5`$. For $`l=4`$ we obtain $`z\lt p-1\le q-1\le 2z-3`$. This gives $`(p,q)=(5,5)`$ for $`7/2\le z<4`$, that is, for $`12/7\leq r<7/4`$; $`(p,q)=(6,6)`$ for $`4\le z<5`$, that is, for $`r\geq7/4`$; and also $`(6,7)`$ and $`(7,7)`$ for $`9/2\le z<5`$, that is, for $`r\geq16/9`$. For $`l=5`$ we obtain $`z\lt p-1\le q-1\le2z-4`$, which gives $`(6,6)`$ for $`9/2\le z<5`$. For $`l\ge6`$ we obtain $`z>5`$, a contradiction. If $`r=9/5`$, then $`z=5`$, and the inequalities $`(l-1)+(p-1)<10`$ and $`(l-1)+(q-1)<10`$ are strict. The inequality $`p-1>5`$ gives $`p\geq7`$ and $`q\geq7`$, so $`(l,p,q)=(4,7,7)`$.

*Case 2: $`C(B)\ge1`$.* We have $`\varepsilon>1/5`$ and $`r<9/5`$, or $`\varepsilon=1/5`$ and the inequalities of Lemma 4 are strict. So Lemma 4 gives the following. If $`C(B)=1`$, then $`n\le14`$, and $`n\le10`$ if some edge lies in exactly one triangle. If $`C(B)=2`$, then $`n\le9`$. If $`C(B)\geq3`$, then $`n\le4`$, which is impossible, because a graph with four vertices has at most six edges. By Lemma 1, every edge lies in a triangle. So, if $`n\geq11`$, then $`C(B)=1`$, and every edge lies in at least two triangles. The searches of Section 3.3 finish the proof. ∎

### 3.3 The computer searches

The program `checks/blocks.c` reads 2-connected graphs, computes the numbers $`M_1,\dots,M_n`$ by all sequences of contractions, and prints the graphs that are critical for some $`r`$. The graphs were generated with `geng`.

| Vertices | Edges | Graphs read | Critical for some $`r<9/5`$ and not 2-trees |
|---|---|---|---|
| $`n\leq9`$ | all numbers of edges | all 2-connected graphs | the graphs with at most 9 vertices in `blocks.txt` |
| 10 | 18 | 317364 | 3670 (class `W10` in `blocks.txt`) |
| 11 | 20 | 7197026 | none |
| 12 | 22 | 5707344, minimum degree at least 3 | none in which every edge lies in at least two triangles |
| 13 | 24 | 122326826, minimum degree at least 3 | none in which every edge lies in at least two triangles |
| 14 | 26 | 2912707525, minimum degree at least 3 | none in which every edge lies in at least two triangles |

If every edge of a 2-connected graph lies in at least two triangles, then the minimum degree is at least 3. So the last three rows are sufficient for the proof of Theorem 2. For example, the row for $`n=12`$ is computed by

```
cc -O2 -o blocks checks/blocks.c
geng -Cd3 12 22:22 | ./blocks 2
```

The argument of `blocks` is the minimum number of triangles that contain an edge. The script `checks/build_blocks.py` repeats the searches that produce `blocks.txt`; it does not repeat the searches for $`n\geq11`$.

Two searches also test Lemma 3 and Lemma 5. For $`n=10`$ and 17 edges, the critical blocks are exactly the 529 2-trees with 10 vertices. For $`n=11`$ and 19 edges, they are exactly the 2171 2-trees with 11 vertices and the 55 graphs in $`S(4,5,5)`$. All graphs in the five sets $`S(l,p,q)`$ of Theorem 2 were tested with `blocks.c`. All graphs in the same set have the same numbers $`M_k`$.

### 3.4 The number of the graphs $`F`$

For every type $`t`$ of blocks, let $`Z_t(p_1,p_2,\dots)`$ be the sum of the cycle indices of the automorphism groups of the blocks of type $`t`$, and let $`Z_t'=\partial Z_t/\partial p_1`$. Let $`x_t`$ be a variable for each type $`t`$. For a power series $`R`$ in the variables $`x_t`$, let $`Z_t[R]`$ be the power series that we obtain if we replace every $`p_i`$ by $`R(x_1^i,x_2^i,\dots)`$. The generating function $`R`$ of the connected graphs with one root vertex, where the exponent of $`x_t`$ is the number of blocks of type $`t`$, satisfies
```math
R=\exp\Big(\sum_{k\ge1}\frac1k\sum_tx_t^k\,Z_t'[R](x_1^k,x_2^k,\dots)\Big).
```
The generating function of the connected graphs without a root is
```math
R+\sum_tx_t\,Z_t[R]-R\sum_tx_t\,Z_t'[R].
```
This is the dissimilarity formula for the tree of blocks and cut vertices: the number of orbits of vertices, plus the number of orbits of blocks, minus the number of orbits of pairs of a block and a vertex of this block, is 1. The numbers in the table of the program are coefficients of this power series. With the option `--graphs`, the program also constructs all graphs and checks that the two numbers are equal.

### 3.5 The members whose blocks are 2-trees, and the largest members

In this section, $`1\le r<2`$, $`\varepsilon=2-r`$, and $`j`$ is the integer with $`a_{j-1}\le r\lt a_j`$. So $`j\ge2`$ and $`\frac1j<\varepsilon\le\frac1{j-1}`$. Let $`\sigma=j\varepsilon-1`$. Then $`0<\sigma\le\varepsilon`$ and $`\sigma\le\frac1{j-1}`$. The results of this section hold for all these $`r`$, also for $`r\ge9/5`$, and their proofs do not use a computer.

A $`K_4`$-minor-free block with $`n\ge3`$ vertices has at most $`2n-3`$ edges, with equality only for 2-trees. So, by Lemma 3, every block of a $`K_4`$-minor-free graph in $`\mathcal F^{>}_{r}`$ is a 2-tree. ($`K_2`$ is not critical, because $`w(K_2)=1-r\le0=w(K_1)`$.)

**Theorem 3.** Let $`F`$ be a connected graph with $`n`$ vertices whose blocks are 2-trees with $`b_1\le b_2\le\dots\le b_t`$ vertices, where $`b_1\ge3`$. Then $`F\in\mathcal F^{>}_{r}`$ if and only if $`b_1\ge j+1`$, $`\varepsilon n>t+2`$, and

- $`\varepsilon(n-j)\le t+1`$, if $`b_1=j+1`$;
- $`\varepsilon(n-1)\le t+2`$, if $`b_1\ge j+2`$.

If $`r=a_{j-1}`$, then these conditions hold if and only if $`b_1\geq j+1`$ and $`\sum_i(b_i-j)=2(j-1)`$. So, for $`r=a_{j-1}`$, the possible sequences $`(b_1-j,\dots,b_t-j)`$ are the partitions of the integer $`2(j-1)`$.

*Proof.* Let $`T`$ be a 2-tree with $`b\ge3`$ vertices. Then $`w(T)=\varepsilon(b-1)-1`$. A connected proper minor of $`T`$ with $`k`$ vertices has at most $`2k-3`$ edges if $`2\le k\lt b`$, and equality is possible. It has at most $`2b-4`$ edges if $`k=b`$, and no edges if $`k=1`$. As $`\varepsilon\leq1`$, we obtain $`g(T)=\min\{\varepsilon,\ \varepsilon(b-1)-1\}`$. We have $`g(T)>0`$ if and only if $`b-1>1/\varepsilon`$, that is, $`b\ge j+1`$. For $`b=j+1`$, $`g(T)=\sigma`$. For $`b\ge j+2`$, $`g(T)=\varepsilon`$, because $`b-2\ge j>1/\varepsilon`$. By Theorem 1, $`F\in\mathcal F^{>}_{r}`$ if and only if $`W=\varepsilon(n-1)-t>2-\varepsilon`$ and $`W-g(T_1)\le2-\varepsilon`$, where $`T_1`$ is a block with $`b_1`$ vertices. These two inequalities are the conditions of the theorem.

If $`r=a_{j-1}`$, then $`\varepsilon=\frac1{j-1}`$ and $`\sigma=\varepsilon`$. So the two conditions in the theorem coincide, and they say that $`(j-1)(t+2)\lt n\le(j-1)(t+2)+1`$. So $`n-1=(j-1)(t+2)`$. As $`n-1=\sum_i(b_i-1)`$, this means that $`\sum_i(b_i-j)=2(j-1)`$. ∎

**Theorem 4.** The maximum number of vertices of a graph in $`\mathcal F^{>}_{r}`$ is $`j\lfloor r/\sigma\rfloor+j+1`$, and the maximum number of vertices of a graph in $`\mathcal F^{\geq}_{r}`$ is $`j\lceil r/\sigma\rceil+1`$. Every connected graph with $`\lfloor r/\sigma\rfloor+1`$ blocks (for $`\mathcal F^{\geq}_{r}`$, $`\lceil r/\sigma\rceil`$ blocks), all of which are 2-trees with $`j+1`$ vertices, attains this maximum.

*Proof.* Let $`F`$ be a connected graph with $`t`$ blocks, all of which are 2-trees with $`j+1`$ vertices. Then $`n(F)=tj+1`$, $`W=t\sigma`$, and $`g=\sigma`$. By Theorem 1, $`F\in\mathcal F^{>}_{r}`$ if and only if $`(t-1)\sigma\le r\lt t\sigma`$, that is, $`t=\lfloor r/\sigma\rfloor+1`$. In the same way, $`F\in\mathcal F^{\geq}_{r}`$ if and only if $`t=\lceil r/\sigma\rceil`$. It remains to prove the upper bounds. Let $`F\in\mathcal F^{>}_{r}`$ or $`F\in\mathcal F^{\geq}_{r}`$, and let $`N=n(F)-1`$.

For a block $`B`$ of $`F`$, let $`a=n(B)-1`$ and $`s(B)=w(B)-\frac{\sigma}ja`$. As $`\varepsilon=\frac{\sigma+1}j`$, we have $`s(B)=\frac aj-1+C(B)`$. If $`C(B)\ge1`$, then $`s(B)\ge\frac aj`$. Let $`C(B)=0`$. As $`w(B)>0`$, we have $`a>1/\varepsilon`$, so $`a\ge j`$. If $`B`$ is not a 2-tree, then $`a>j`$ by Lemma 5. So $`s(B)=0`$ if $`B`$ is a 2-tree with $`j+1`$ vertices, and $`s(B)\ge\frac1j`$ otherwise. By Theorem 1,

(5) $`\frac\sigma jN+\sum_Bs(B)=W\le r+g`$, and this inequality is strict if $`F\in\mathcal F^{\geq}_{r}`$.

Let $`\varphi=r/\sigma-\lfloor r/\sigma\rfloor`$ and $`\psi=\lceil r/\sigma\rceil-r/\sigma`$. These numbers are in $`[0,1)`$.

*Case 1: all blocks are 2-trees with $`j+1`$ vertices.* This case is done above.

*Case 2: not all, but at least one of the blocks is a 2-tree with $`j+1`$ vertices.* Then $`g\le\sigma`$ and $`\sum_Bs(B)\ge\frac1j`$. By (5), $`N\le\frac{jr}\sigma+j-\frac1\sigma`$. As $`\frac1\sigma\ge j-1`$, we obtain $`N\le j\lfloor r/\sigma\rfloor+j\varphi+1\lt j\lfloor r/\sigma\rfloor+j+1`$. For $`F\in\mathcal F^{\geq}_{r}`$, we obtain $`N\lt j\lceil r/\sigma\rceil-j\psi+1\le j\lceil r/\sigma\rceil+1`$.

*Case 3: no block is a 2-tree with $`j+1`$ vertices, and $`C(B)=0`$ for some block $`B`$.* We show that some edge of $`B`$ lies in exactly one triangle. If $`B`$ is a 2-tree, then this holds for the edges at a vertex of degree 2. Otherwise, let $`P`$, $`x`$, and $`v`$ be as in Lemma 5. The inequalities of Lemma 5 and $`|L|\ge4`$ give $`3\varepsilon\le\varepsilon(|L|-1)<1`$, so $`|P|\ge5`$. So $`P`$ has two non-adjacent vertices of degree 2. As $`x`$ and $`v`$ are adjacent, one of these two vertices is not in $`\{x,v\}`$, and it also has degree 2 in $`B`$. The edges at this vertex lie in exactly one triangle of $`B`$. The contraction of such an edge deletes one vertex and two edges, so $`g\le g(B)\le2-r=\varepsilon`$. By (5) and $`r+\varepsilon=2`$, we obtain $`N\le\frac j\sigma(r+\varepsilon-\frac1j)=\frac{jr}\sigma+\frac{j\varepsilon-1}\sigma=\frac{jr}\sigma+1`$. As in Case 2, $`N\lt j\lfloor r/\sigma\rfloor+j+1`$, and for $`F\in\mathcal F^{\geq}_{r}`$ we have $`N\lt j\lceil r/\sigma\rceil+1`$.

*Case 4: $`C(B)\ge1`$ for every block $`B`$.* The deletion of an edge gives $`g\le1`$. As $`W\ge\varepsilon N`$, we obtain $`\varepsilon N\le r+1=3-\varepsilon`$, so $`N\le\frac3\varepsilon-1<3j-1`$. The number $`r/\sigma=\frac{2-\varepsilon}{j\varepsilon-1}`$ decreases if $`\varepsilon`$ increases, and it is $`2j-3`$ for $`\varepsilon=\frac1{j-1}`$. So $`r/\sigma\ge2j-3`$. For $`\mathcal F^{>}_{r}`$, the claimed bound on $`N`$ is at least $`j(2j-2)`$. This is at least $`3j-1`$ if $`j\ge3`$, and for $`j=2`$ it is $`4`$, while $`N<5`$. For $`\mathcal F^{\geq}_{r}`$, the claimed bound on $`N`$ is at least $`j(2j-3)`$, which is at least $`3j-1`$ if $`j\ge3`$. Let $`j=2`$. If $`\varepsilon=1`$, then $`N<\frac3\varepsilon-1=2`$, which is impossible, because a block with $`C(B)\ge1`$ has at least four vertices. If $`\varepsilon<1`$, then $`r/\sigma>1`$, so the claimed bound is at least $`4`$, while $`N<5`$.

In all cases, $`N`$ is an integer, and the bounds of the theorem follow. ∎

For $`r=a_{j-1}`$, we have $`r/\sigma=2j-3`$. So the maximum is $`2j(j-1)+1`$ for $`\mathcal F^{>}_{a_{j-1}}`$, and $`j(2j-3)+1`$ for $`\mathcal F^{\geq}_{a_{j-1}}`$. Theorem 3.11 of the paper gives the upper bounds $`\lfloor\frac{3j-1}{\sigma}\rfloor`$ and $`\lceil\frac{3j-1}\sigma\rceil-1`$. For example, the largest graphs in $`\mathcal F^{>}_{3/2}`$ have 13 vertices, and the bound of Theorem 3.11 is 16.

## 4. The tests

The command `python3 checks/tests.py` compares the program with

- the numbers that are printed in the paper: 1, 2, 3, 7, 9, 21, 32, and 227 graphs in $`\mathcal F^{>}_{r}`$ for $`r=0,1,6/5,5/4,9/7,4/3,15/11,3/2`$, 1 and 30 graphs in $`\mathcal F^{\geq}_{r}`$ for $`r=1,3/2`$, and the numbers of 2-trees, daisies, and chains for $`j\le10`$;
- the definition of the set of the limiting densities, for all rational numbers below $`9/5`$ with denominator at most 30;
- the formula of Theorem 4 for the maximum number of vertices, and the partitions of Theorem 3;
- an exhaustive search over all connected graphs with at most 10 vertices, for 25 thresholds. This search tests all contractions and does not use blocks. The two sets of graphs are equal in all cases. For two pairs of a threshold and a number of vertices, only the numbers of graphs are compared.

The enumeration of Section 5 is another test: it finds the 227 graphs in $`\mathcal F^{>}_{3/2}`$ without the use of blocks.

## 5. The 227 graphs for the threshold 3/2

The program `three_halves/enumerate_three_halves.py` finds all graphs in $`\mathcal F^{>}_{3/2}`$, up to isomorphism. Section 5.3 of the paper proves that every graph in this set has 5, 7, 9, 11, or 13 vertices and that a graph with $`n`$ vertices in this set has $`\lfloor 3n/2\rfloor+1`$ edges. The program generates all connected graphs with these numbers of vertices and edges and with minimum degree at least two. Then it works in two steps.

1. It keeps the graphs in which every edge lies in a triangle and every proper induced subgraph has density at most $`3/2`$. Every graph in $`\mathcal F^{>}_{3/2}`$ has these two properties and has minimum degree at least two.
2. For each remaining graph, it tests whether some proper minor has density greater than $`3/2`$.

*Why the graphs have these properties.* Let $`F\in\mathcal F^{>}_{3/2}`$ have $`n`$ vertices and $`m`$ edges. Then $`n`$ is odd, and $`m=\frac{3n+1}2`$. If we delete a vertex of degree $`d`$, then we obtain a graph with $`n-1`$ vertices and $`m-d`$ edges. Its density is at most $`3/2`$, so $`m-d\le\frac32(n-1)`$, that is, $`d\geq2`$. If we contract an edge that lies in no triangle, then we obtain a graph with $`n-1`$ vertices and $`m-1`$ edges. Its density is greater than $`3/2`$, because $`m-1=\frac32(n-1)+1`$. This is a contradiction. An induced subgraph is a minor, so the last property follows from the definition of $`\mathcal F^{>}_{3/2}`$.

*Why step 2 needs no deletion of edges.* The deletion of one edge of a graph with $`n`$ vertices and $`\lfloor 3n/2\rfloor+1`$ edges gives a graph of density at most $`3/2`$. If a proper minor with fewer than $`n`$ vertices has density greater than $`3/2`$, then a minor with the same number of vertices that is obtained only by deletions of vertices and contractions of edges has at least this density. So the program tests only the graphs that are obtained by deleting vertices and contracting edges.

| Vertices | Edges | Graphs after step 1 | Graphs after step 2 |
|---|---|---|---|
| 5 | 8 | 2 | 2 |
| 7 | 11 | 15 | 14 |
| 9 | 14 | 52 | 47 |
| 11 | 17 | 143 | 87 |
| 13 | 20 | 323 | 77 |

The sum of the last column is 227. The file `three_halves/three_halves.g6` contains these graphs, one graph per line.

## 6. The minor-minimal graphs outside the class of the minors of fans

Theorem A.19 of the paper says that there are exactly ten minor-minimal graphs outside the class of all minors of fans. These graphs are called $`H_1,\dots,H_{10}`$. The program `fans/fan_obstructions.py` checks that each of the ten graphs has this property, and that no other graph with at most nine vertices has it.

The program uses Lemma A.18 of the paper: a graph $`G`$ is a minor of a fan if and only if $`G`$ is a linear forest, or $`G`$ has a vertex $`v`$ such that $`G-v`$ is empty or a linear forest. A *linear forest* is a graph whose connected components are paths. A graph is minor-minimal outside the class if it does not belong to the class, but every graph that is obtained by the deletion of one vertex, the deletion of one edge, or the contraction of one edge belongs to the class. It is sufficient to test the graphs without isolated vertices: if $`v`$ is an isolated vertex of $`G`$ and $`G-v`$ is a minor of a fan, then $`G`$ is a minor of a larger fan.

The option `--max-n N` replaces the number nine by $`N`$. The proof of Theorem A.19 shows without a computer that there is no other graph with this property, also with more vertices.

## 7. The figure of the limiting densities

The program `figure/densities_figure.py` draws every limiting density $`\frac xy`$ with $`1\le\frac xy<2`$ and $`y\le50`$, where $`\frac xy`$ is in lowest terms, as the point $`(x,y)`$ of the plane. The color of the point expresses the number of the graphs in $`\mathcal F^{>}_{r}`$ for $`r=\frac xy`$. This number is computed with `class_obstructions.py` for $`r<9/5`$. The points with $`r\ge9/5`$ are white.

```
cd figure
python3 densities_figure.py                             # writes densities.tex and densities-numbers.txt
python3 densities_figure.py --max-y 60 --output d60     # all points with y <= 60
pdflatex densities.tex                                  # needs LaTeX with the package TikZ
```

The numbers go from 2, for $`r=1`$, to about $`1.9\cdot10^{194}`$, for $`r=\frac{88}{49}`$. The height of a number $`n`$ on the color bar is proportional to $`\log(1+\log_{10}n)`$.

![The limiting densities as points of the plane](figure/densities.pdf)

## 8. Results for some thresholds

The third column of the table contains the number of the graphs $`F`$ of the packings. The fourth column contains the number of the other class obstructions: the daisies, the chains, the $`k`$-diamonds, the $`K_4`$-daisies, and, for "smaller than 2", the $`K_4`$-chains and the fans.

| Property | $`j`$ | Graphs $`F`$ | Other class obstructions | All class obstructions |
|---|---|---|---|---|
| smaller than 1 | 1 | 1 | 2 | 3 |
| at most 1 | 2 | 2 | 2 | 4 |
| at most 6/5 | 2 | 3 | 2 | 5 |
| at most 5/4 | 2 | 7 | 2 | 9 |
| at most 4/3 | 2 | 21 | 2 | 23 |
| smaller than 3/2 | 2 | 30 | 3 | 33 |
| at most 3/2 | 3 | 227 | 3 | 230 |
| at most 8/5 | 3 | 3467869 | 3 | 3467872 |
| smaller than 5/3 | 3 | 190299 | 6 | 190305 |
| at most 5/3 | 4 | 5703589 | 7 | 5703596 |
| smaller than 7/4 | 4 | 1421217248258 | 16 | 1421217248274 |
| at most 7/4 | 5 | 189032523518352 | 18 | 189032523518370 |
| smaller than 9/5 | 5 | 10263795451635023421341 | 54 | 10263795451635023421395 |
| smaller than 2 | none | 20 | 4 | 24 |

For the property "at most $`r`$" with $`a_{j-1}\leq r\lt a_j`$, the number of the other class obstructions depends only on $`j`$. The number of the graphs $`F`$ increases quickly if $`r`$ approaches $`a_j`$. For example, it is about $`4.4\cdot10^{38}`$ for $`r=\frac{73}{49}`$, and it is 227 for $`r=\frac32`$.
