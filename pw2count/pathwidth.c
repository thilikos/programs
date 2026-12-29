/* Pathwidth of small graphs (Appendix C, paragraph "Pathwidth").

   pathwidth_at_most(n, nb, k) returns 1 if the graph has pathwidth at most k, and 0 otherwise.
   The vertices are 0, ..., n-1 with n <= 23, and bit j of nb[i] is 1 if and only if i and j are adjacent.

   The program builds the sets S of vertices that can be obtained from the empty set by adding one vertex
   at a time, so that after each step at most k vertices of the current set have a neighbor outside this set.
   By Proposition 3, the pathwidth is at most k if and only if the set of all vertices is one of these sets. */

#include <stdint.h>
#include <string.h>

#define MAXN 23
static unsigned char seen[1 << MAXN];
static uint32_t stack[1 << MAXN];

int pathwidth_at_most(int n, const uint32_t *nb, int k)
{
    uint32_t all = (1u << n) - 1;
    int size = 0;
    if (n > MAXN) return -1;
    memset(seen, 0, (size_t)1 << n);
    stack[size++] = 0;
    seen[0] = 1;
    while (size) {
        uint32_t S = stack[--size];
        if (S == all) return 1;
        for (int v = 0; v < n; v++) {
            uint32_t T = S | (1u << v);
            if (T == S || seen[T]) continue;
            int border = 0;                       /* number of vertices of T with a neighbor outside T */
            for (int u = 0; u < n && border <= k; u++)
                if ((T >> u & 1) && (nb[u] & ~T)) border++;
            if (border <= k) { seen[T] = 1; stack[size++] = T; }
        }
    }
    return 0;
}
