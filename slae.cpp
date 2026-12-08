#include "slae.h"

#include <limits.h>
#include <math.h>

enum pivot_mode { no_pivot, column_pivot, row_pivot, full_pivot };

static int solve_gauss(double *a, double *b, double *x, int *perm, int n,
                       pivot_mode mode)
{
    if (n <= 0 || n > INT_MAX / n) {
        return -1;
    }

    double scale = 0.0;
    for (int i = 0; i < n * n; ++i) {
        double value = fabs(a[i]);
        if (!isfinite(value)) {
            return -1;
        }
        if (value > scale) {
            scale = value;
        }
    }
    if (scale == 0.0) {
        return -1;
    }
    if (perm != nullptr) {
        for (int i = 0; i < n; ++i) {
            perm[i] = i;
        }
    }

    for (int k = 0; k < n; ++k) {
        int row = k;
        int col = k;
        double best = fabs(a[k * n + k]);
        if (mode != no_pivot) {
            int row_end = (mode == column_pivot || mode == full_pivot) ? n : k + 1;
            int col_end = (mode == row_pivot || mode == full_pivot) ? n : k + 1;
            for (int i = k; i < row_end; ++i) {
                for (int j = k; j < col_end; ++j) {
                    double value = fabs(a[i * n + j]);
                    if (value > best) {
                        best = value;
                        row = i;
                        col = j;
                    }
                }
            }
        }
        if (best / scale <= EPS) {
            return -1;
        }

        if (row != k) {
            for (int j = k; j < n; ++j) {
                double temp = a[k * n + j];
                a[k * n + j] = a[row * n + j];
                a[row * n + j] = temp;
            }
            double temp = b[k];
            b[k] = b[row];
            b[row] = temp;
        }
        if (col != k) {
            for (int i = 0; i < n; ++i) {
                double temp = a[i * n + k];
                a[i * n + k] = a[i * n + col];
                a[i * n + col] = temp;
            }
            int temp = perm[k];
            perm[k] = perm[col];
            perm[col] = temp;
        }

        double *pivot_row = a + k * n;
        for (int i = k + 1; i < n; ++i) {
            double *current_row = a + i * n;
            if (current_row[k] == 0.0) {
                continue;
            }
            double factor = current_row[k] / pivot_row[k];
            current_row[k] = 0.0;
            for (int j = k + 1; j < n; ++j) {
                current_row[j] -= factor * pivot_row[j];
                if (!isfinite(current_row[j])) {
                    return -1;
                }
            }
            b[i] -= factor * b[k];
            if (!isfinite(b[i])) {
                return -1;
            }
        }
    }

    for (int i = n - 1; i >= 0; --i) {
        double value = b[i];
        for (int j = i + 1; j < n; ++j) {
            value -= a[i * n + j] * x[perm == nullptr ? j : perm[j]];
        }
        value /= a[i * n + i];
        if (!isfinite(value)) {
            return -1;
        }
        // Column swaps change which original unknown belongs to each position.
        x[perm == nullptr ? i : perm[i]] = value;
    }
    return 0;
}

int gauss(double *a, double *b, double *x, int n)
{
    return solve_gauss(a, b, x, nullptr, n, no_pivot);
}

int gauss_col(double *a, double *b, double *x, int n)
{
    return solve_gauss(a, b, x, nullptr, n, column_pivot);
}

int gauss_row(double *a, double *b, double *x, int *perm, int n)
{
    return solve_gauss(a, b, x, perm, n, row_pivot);
}

int gauss_full(double *a, double *b, double *x, int *perm, int n)
{
    return solve_gauss(a, b, x, perm, n, full_pivot);
}
