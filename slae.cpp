#include "slae.h"

#include <float.h>
#include <limits.h>
#include <math.h>
#include <stdlib.h>

enum pivot_mode { no_pivot, column_pivot, row_pivot, full_pivot };

static int solve_gauss(double *a, double *b, double *x, int *perm, int n,
                       pivot_mode mode)
{
    if (n < 1 || n > MAX_N) {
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
        switch (mode) {
        case no_pivot:
            break;
        case column_pivot:
            for (int i = k + 1; i < n; ++i) {
                double value = fabs(a[i * n + k]);
                if (value > best) {
                    best = value;
                    row = i;
                }
            }
            break;
        case row_pivot:
            for (int j = k + 1; j < n; ++j) {
                double value = fabs(a[k * n + j]);
                if (value > best) {
                    best = value;
                    col = j;
                }
            }
            break;
        case full_pivot:
            for (int i = k; i < n; ++i) {
                for (int j = k; j < n; ++j) {
                    double value = fabs(a[i * n + j]);
                    if (value > best) {
                        best = value;
                        row = i;
                        col = j;
                    }
                }
            }
            break;
        }
        if (!isfinite(best) || best / scale <= EPS) {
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

        double pivot = a[k * n + k];
        for (int i = k + 1; i < n; ++i) {
            if (a[i * n + k] == 0.0) {
                continue;
            }
            double factor = a[i * n + k] / pivot;
            if (!isfinite(factor)) {
                return -1;
            }
            a[i * n + k] = 0.0;
            for (int j = k + 1; j < n; ++j) {
                a[i * n + j] -= factor * a[k * n + j];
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
            int col = j;
            if (perm != nullptr) {
                col = perm[j];
            }
            value -= a[i * n + j] * x[col];
        }
        value /= a[i * n + i];
        if (!isfinite(value)) {
            return -1;
        }
        int col = i;
        if (perm != nullptr) {
            col = perm[i];
        }
        x[col] = value;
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

int read_int(FILE *file, int *value)
{
    char s[32];
    if (fscanf(file, "%31s", s) != 1) {
        return -1;
    }
    char *end;
    long long x = strtoll(s, &end, 10);
    if (end == s || *end != '\0' || end == s + 31 || x < INT_MIN || x > INT_MAX) {
        return -1;
    }
    *value = (int)x;
    return 0;
}

static int read_values(FILE *file, double *v, int n)
{
    char s[2048];
    for (int i = 0; i < n; ++i) {
        if (fscanf(file, "%2047s", s) != 1) {
            return -1;
        }
        char *end;
        double x = strtod(s, &end);
        if (end == s || *end != '\0' || end == s + 2047 || !isfinite(x)) {
            return -1;
        }
        v[i] = x;
    }
    return 0;
}

int fill_up_keyboard(double *a, double *b, int n)
{
    if (n < 1 || n > MAX_N) {
        return -1;
    }
    if (read_values(stdin, a, n * n) != 0) {
        return -1;
    }
    return read_values(stdin, b, n);
}

int fill_up_file(double *a, double *b, int n, const char *filename)
{
    if (n < 1 || n > MAX_N) {
        return -1;
    }
    FILE *file = fopen(filename, "r");
    if (file == NULL) {
        return -1;
    }

    int file_n;
    if (read_int(file, &file_n) != 0 || file_n != n) {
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

void calc_residual(const double *a, const double *x, const double *b, double *r, int n)
{
    for (int i = 0; i < n; ++i) {
        long double sum = 0.0;
        for (int j = 0; j < n; ++j) {
            sum += (long double)a[i * n + j] * x[j];
        }
        r[i] = (double)(sum - b[i]);
    }
}

void calc_error(const double *x, double *e, int n)
{
    for (int i = 0; i < n; ++i) {
        e[i] = (i % 2 ? -1.0 : 1.0) - x[i];
    }
}

double norm_l2(const double *v, int n)
{
    double norm = 0.0;
    for (int i = 0; i < n; ++i) {
        norm = hypot(norm, v[i]);
    }
    return norm;
}

double norm_l1(const double *v, int n)
{
    double norm = 0.0;
    for (int i = 0; i < n; ++i) {
        norm += fabs(v[i]);
    }
    return norm;
}

double norm_inf(const double *v, int n)
{
    double norm = 0.0;
    for (int i = 0; i < n; ++i) {
        double value = fabs(v[i]);
        if (isnan(value)) {
            return value;
        }
        if (value > norm) {
            norm = value;
        }
    }
    return norm;
}

double mean_abs(const double *v, int n)
{
    return norm_l1(v, n) / n;
}

int chebyshev(const double *a, const double *b, double *x, double *tmp,
              int n, int *iterations)
{
    const int max_iterations = 2000;
    const int p = 8;
    static const int order[p] = {0, 7, 3, 4, 1, 6, 2, 5};
    const double pi = acos(-1.0);
    *iterations = 0;
    if (n < 1 || n > MAX_N) {
        return CHEBYSHEV_INAPPLICABLE;
    }

    double m = INFINITY;
    double M = 0.0;
    for (int i = 0; i < n; ++i) {
        double radius = 0.0;
        for (int j = 0; j < n; ++j) {
            double value = a[i * n + j];
            double other = a[j * n + i];
            if (!isfinite(value) || !isfinite(other)) {
                return CHEBYSHEV_NUMERIC_ERROR;
            }
            if (value != other) {
                return CHEBYSHEV_INAPPLICABLE;
            }
            if (j != i) {
                radius += fabs(value);
            }
        }
        // Allow for rounding in the sum when the lower bound is close to zero.
        radius += n * DBL_EPSILON * radius;
        double low = a[i * n + i] - radius;
        double high = a[i * n + i] + radius;
        if (!isfinite(low) || !isfinite(high)) {
            return CHEBYSHEV_NUMERIC_ERROR;
        }
        if (low <= 0.0) {
            return CHEBYSHEV_INAPPLICABLE;
        }
        if (low < m) {
            m = low;
        }
        if (high > M) {
            M = high;
        }
        x[i] = 0.0;
    }

    double norm_b = norm_inf(b, n);
    if (!isfinite(norm_b)) {
        return CHEBYSHEV_NUMERIC_ERROR;
    }
    double tolerance = 1.e-14 + 1.e-10 * norm_b;
    for (int step = 0; ; ++step) {
        calc_residual(a, x, b, tmp, n);
        double norm_r = norm_inf(tmp, n);
        if (!isfinite(norm_r)) {
            return CHEBYSHEV_NUMERIC_ERROR;
        }
        if (norm_r <= tolerance) {
            return CHEBYSHEV_CONVERGED;
        }
        if (step == max_iterations) {
            return CHEBYSHEV_NO_CONVERGENCE;
        }

        int k = order[step % p];
        double s = sin((2 * k + 1) * pi / (4 * p));
        // Dividing by 1/tau avoids overflow when tau itself is very large.
        double inv_tau = m + (M - m) * (s * s);
        for (int i = 0; i < n; ++i) {
            x[i] -= tmp[i] / inv_tau;
            if (!isfinite(x[i])) {
                return CHEBYSHEV_NUMERIC_ERROR;
            }
        }
        ++*iterations;
    }
}
