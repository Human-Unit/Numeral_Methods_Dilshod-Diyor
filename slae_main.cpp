#include "slae.h"

#include <errno.h>
#include <limits.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static int read_int(FILE *stream, int *value)
{
    char token[32];
    if (fscanf(stream, "%31s", token) != 1) {
        return -1;
    }
    char *end;
    errno = 0;
    long number = strtol(token, &end, 10);
    if (end == token || *end != '\0' || end == token + sizeof(token) - 1 ||
        errno == ERANGE || number < INT_MIN || number > INT_MAX) {
        return -1;
    }
    *value = (int)number;
    return 0;
}

int main(int argc, char **argv)
{
    if (argc > 2) {
        fprintf(stderr, "Usage: slae [input_file]\n");
        return 1;
    }
    const char *filename = argc == 2 ? argv[1] : "data.txt";

    int input;
    printf("Input: 0 keyboard, 1 file, 2 random, 3 Hilbert\n");
    if (read_int(stdin, &input) != 0 || input < 0 || input > 3) {
        fprintf(stderr, "Invalid input mode.\n");
        return 1;
    }

    int n;
    if (input == 1) {
        FILE *file = fopen(filename, "r");
        if (file == NULL) {
            fprintf(stderr, "Cannot open %s.\n", filename);
            return 1;
        }
        int read_status = read_int(file, &n);
        fclose(file);
        if (read_status != 0) {
            fprintf(stderr, "Invalid dimension in %s.\n", filename);
            return 1;
        }
    } else {
        printf("Dimension n:\n");
        if (read_int(stdin, &n) != 0) {
            fprintf(stderr, "Invalid dimension.\n");
            return 1;
        }
    }
    if (n <= 0 || n > INT_MAX / n) {
        fprintf(stderr, "Dimension is outside the supported range.\n");
        return 1;
    }

    size_t dimension = (size_t)n;
    size_t limit = SIZE_MAX / sizeof(double);
    if (dimension > limit / 4 || dimension > SIZE_MAX / sizeof(int)) {
        fprintf(stderr, "System is too large for this platform.\n");
        return 1;
    }
    size_t vectors = 4 * dimension;
    if (dimension > ((limit - vectors) / 2) / dimension) {
        fprintf(stderr, "System is too large for this platform.\n");
        return 1;
    }
    size_t nn = dimension * dimension;
    double *a = (double *)malloc((2 * nn + vectors) * sizeof(double));
    int *perm = (int *)malloc(dimension * sizeof(int));
    if (a == NULL || perm == NULL) {
        fprintf(stderr, "Cannot allocate memory for the system.\n");
        free(perm);
        free(a);
        return 1;
    }
    double *b = a + nn;
    double *a_saved = b + n;
    double *b_saved = a_saved + nn;
    double *x = b_saved + n;
#if defined(SLAE_WITH_METRICS) || defined(SLAE_WITH_CHEBYSHEV)
    double *tmp = x + n;
#endif

    int status = 0;
    switch (input) {
    case 0:
        printf("Enter %d coefficients of A, then %d entries of b:\n", (int)nn, n);
        status = fill_up_keyboard(a, b, n);
        break;
    case 1:
        status = fill_up_file(a, b, n, filename);
        break;
    case 2:
        srand((unsigned)time(NULL));
        fill_up_random(a, b, n);
        break;
    case 3:
        fill_up_func(a, b, n);
        break;
    }
    if (status != 0) {
        fprintf(stderr, "Invalid or incomplete matrix data.\n");
        free(perm);
        free(a);
        return 1;
    }

    int m;
    printf("Rows and columns to display:\n");
    if (read_int(stdin, &m) != 0 || m <= 0) {
        fprintf(stderr, "Invalid display size.\n");
        free(perm);
        free(a);
        return 1;
    }
    printf("A | b\n");
    print_matrix(a, b, n, m);

    const char *methods[] = {"Gauss", "Gauss (column pivot)", "Gauss (row pivot)",
                             "Gauss (full pivot)", "Chebyshev acceleration"};
    printf("Method: 0 compare all\n");
    for (int i = 0; i < 5; ++i) {
        printf("%d %s\n", i + 1, methods[i]);
    }
    int selected;
    if (read_int(stdin, &selected) != 0 || selected < 0 || selected > 5) {
        fprintf(stderr, "Invalid method.\n");
        free(perm);
        free(a);
        return 1;
    }

    size_t system_bytes = (nn + dimension) * sizeof(double);
    memcpy(a_saved, a, system_bytes);
    int first = selected == 0 ? 1 : selected;
    int last = selected == 0 ? 5 : selected;
    int result = 2;
    for (int method = first; method <= last; ++method) {
        printf("\n%s\n", methods[method - 1]);
#ifndef SLAE_WITH_CHEBYSHEV
        if (method == 5) {
            printf("Status: unavailable. Chebyshev implementation is pending.\n");
            continue;
        }
#endif
        if (method <= 4) {
            memcpy(a, a_saved, system_bytes);
        }
#ifdef SLAE_WITH_CHEBYSHEV
        int iterations = 0;
#endif
        clock_t start = clock();
        switch (method) {
        case 1: status = gauss(a, b, x, n); break;
        case 2: status = gauss_col(a, b, x, n); break;
        case 3: status = gauss_row(a, b, x, perm, n); break;
        case 4: status = gauss_full(a, b, x, perm, n); break;
#ifdef SLAE_WITH_CHEBYSHEV
        case 5: status = chebyshev(a_saved, b_saved, x, tmp, n, &iterations); break;
#endif
        }
        clock_t finish = clock();
        if (start != (clock_t)-1 && finish != (clock_t)-1) {
            printf("Time: %.6f s\n", (double)(finish - start) / CLOCKS_PER_SEC);
        }
#ifdef SLAE_WITH_CHEBYSHEV
        if (method == 5) {
            printf("Iterations: %d\n", iterations);
        }
#endif
        if (status != 0) {
            if (method <= 4) {
                printf("Status: failed. Pivot too small or non-finite arithmetic.\n");
            } else if (status == CHEBYSHEV_INAPPLICABLE) {
                printf("Status: inapplicable. Symmetry and a positive spectral bound are required.\n");
            } else if (status == CHEBYSHEV_NO_CONVERGENCE) {
                printf("Status: did not converge. Iteration limit reached.\n");
            } else {
                printf("Status: failed. Non-finite arithmetic.\n");
            }
            continue;
        }

        result = 0;
        printf("Status: solved\n");
        printf("Solution x\n");
        print_vector(x, n, m);
#ifdef SLAE_WITH_METRICS
        calc_residual(a_saved, x, b_saved, tmp, n);
        printf("Residual A*x - b\n");
        print_vector(tmp, n, m);
        printf("L2: %.6e, L1: %.6e, Linf: %.6e, mean abs: %.6e\n",
               norm_l2(tmp, n), norm_l1(tmp, n), norm_inf(tmp, n), mean_abs(tmp, n));
        if (input >= 2) {
            calc_error(x, tmp, n);
            printf("Error x_exact - x\n");
            print_vector(tmp, n, m);
            printf("Error Linf: %.6e\n", norm_inf(tmp, n));
        }
#else
        printf("Residual and error: metrics implementation is pending.\n");
#endif
    }

    free(perm);
    free(a);
    return result;
}
