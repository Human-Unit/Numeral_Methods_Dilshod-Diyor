#include "slae.h"

#include <stdio.h>

// Prints the first k elements of a matrix row, then the last one if it was not
// printed yet. "..." appears only when columns k..n-2 are really skipped.
static void print_row(const double *row, double bi, int n, int k)
{
    for (int j = 0; j < k; ++j) {
        printf(" %10.3g", row[j]);
    }
    if (k < n) {
        if (k < n - 1) {
            printf(" %10s", "...");
        }
        printf(" %10.3g", row[n - 1]);
    }
    printf(" | %10.3g\n", bi);
}

void print_matrix(const double *a, const double *b, int n, int m)
{
    int k = (m < n) ? m : n;
    for (int i = 0; i < k; ++i) {
        print_row(a + i * n, b[i], n, k);
    }
    if (k < n) {
        if (k < n - 1) {
            printf(" %10s\n", "...");
        }
        print_row(a + (n - 1) * n, b[n - 1], n, k);
    }
}

void print_vector(const double *v, int n, int m)
{
    int k = (m < n) ? m : n;
    for (int i = 0; i < k; ++i) {
        printf(" [%d] %14.6e\n", i, v[i]);
    }
    if (k < n) {
        if (k < n - 1) {
            printf(" ...\n");
        }
        printf(" [%d] %14.6e\n", n - 1, v[n - 1]);
    }
}
