#include "slae.h"

#include <limits.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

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

static int read_values(FILE *stream, double *v, int n)
{
    char token[2048];
    for (int i = 0; i < n; ++i) {
        if (fscanf(stream, "%2047s", token) != 1) {
            return -1;
        }
        // Check the full token, including the exponent and any suffix.
        char *end;
        double value = strtod(token, &end);
        if (end == token || *end != '\0' || end == token + sizeof(token) - 1 ||
            !isfinite(value)) {
            return -1;
        }
        v[i] = value;
    }
    return 0;
}

int fill_up_keyboard(double *a, double *b, int n)
{
    if (n <= 0 || n > INT_MAX / n) {
        return -1;
    }
    if (read_values(stdin, a, n * n) != 0) {
        return -1;
    }
    return read_values(stdin, b, n);
}

int fill_up_file(double *a, double *b, int n, const char *filename)
{
    if (n <= 0 || n > INT_MAX / n) {
        return -1;
    }
    FILE *file = fopen(filename, "r");
    if (file == NULL) {
        return -1;
    }

    // Read the header as text so an out-of-range integer is rejected safely.
    char header[32];
    if (fscanf(file, "%31s", header) != 1) {
        fclose(file);
        return -1;
    }
    char *end;
    long file_n = strtol(header, &end, 10);
    if (file_n != n || *end != '\0' || end == header + sizeof(header) - 1) {
        fclose(file);
        return -1;
    }

    int result = 0;
    for (int i = 0; i < n; ++i) {
        if (read_values(file, a + i * n, n) != 0 ||
            read_values(file, b + i, 1) != 0) {
            result = -1;
            break;
        }
    }
    fclose(file);
    return result;
}

void fill_up_random(double *a, double *b, int n)
{
    for (int i = 0; i < n; ++i) {
        double sum = 0.0;
        for (int j = 0; j < n; ++j) {
            double value = rand() % 21 - 10;
            a[i * n + j] = value;
            sum += (j % 2 ? -value : value);
        }
        b[i] = sum;
    }
}

void fill_up_func(double *a, double *b, int n)
{
    for (int i = 0; i < n; ++i) {
        double sum = 0.0;
        for (int j = 0; j < n; ++j) {
            double value = 1.0 / (1.0 + i + j);
            a[i * n + j] = value;
            sum += (j % 2 ? -value : value);
        }
        b[i] = sum;
    }
}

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
