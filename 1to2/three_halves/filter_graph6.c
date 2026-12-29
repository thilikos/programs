#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static unsigned popcount(unsigned value)
{
    return (unsigned)__builtin_popcount(value);
}

int main(void)
{
    char line[128];
    unsigned long long input_count = 0;
    unsigned long long triangle_count = 0;
    unsigned long long subset_count = 0;

    while (fgets(line, sizeof(line), stdin) != NULL) {
        size_t length = strcspn(line, "\r\n");
        line[length] = '\0';
        if (length == 0) {
            continue;
        }

        unsigned n = (unsigned char)line[0] - 63U;
        if (n == 0 || n > 13 || length < 1 + (n * (n - 1) / 2 + 5) / 6) {
            fprintf(stderr, "Invalid graph6 record\n");
            return 2;
        }
        ++input_count;

        uint16_t adjacent[13] = {0};
        unsigned bit_index = 0;
        for (unsigned j = 1; j < n; ++j) {
            for (unsigned i = 0; i < j; ++i, ++bit_index) {
                unsigned char value = (unsigned char)line[1 + bit_index / 6] - 63U;
                if ((value >> (5 - bit_index % 6)) & 1U) {
                    adjacent[i] |= (uint16_t)(1U << j);
                    adjacent[j] |= (uint16_t)(1U << i);
                }
            }
        }

        unsigned full = (1U << n) - 1U;
        int keep = 1;
        for (unsigned v = 0; v < n; ++v) {
            if (popcount(adjacent[v]) < 2) {
                keep = 0;
                break;
            }
        }
        if (!keep) {
            continue;
        }

        for (unsigned u = 0; u < n && keep; ++u) {
            for (unsigned v = u + 1; v < n; ++v) {
                if ((adjacent[u] & (1U << v)) != 0 &&
                    (adjacent[u] & adjacent[v]) == 0) {
                    keep = 0;
                    break;
                }
            }
        }
        if (!keep) {
            continue;
        }
        ++triangle_count;

        unsigned char edges[1U << 13] = {0};
        for (unsigned mask = 1; mask <= full; ++mask) {
            unsigned v = (unsigned)__builtin_ctz(mask);
            unsigned rest = mask & (mask - 1U);
            edges[mask] = (unsigned char)(edges[rest] +
                                           popcount(adjacent[v] & rest));
            if (mask != full &&
                2U * edges[mask] > 3U * popcount(mask)) {
                keep = 0;
                break;
            }
        }
        if (keep) {
            ++subset_count;
            puts(line);
        }
    }

    fprintf(stderr, "Candidates: %llu; degree/triangle filters: %llu; "
                    "proper-subgraph filter: %llu\n",
            input_count, triangle_count, subset_count);
    return 0;
}
