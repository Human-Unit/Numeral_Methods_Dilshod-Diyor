#include "slae.h"

#include <stdlib.h>
#include <string.h>
#include <time.h>

int main()
{
    int input;
    printf("Input: 0 keyboard, 1 file, 2 random, 3 Hilbert\n");
    if (read_int(stdin, &input) != 0 || input < 0 || input > 3) {
        fprintf(stderr, "Invalid input mode.\n");
        return 1;
    }

    int n;
    if (input == 1) {
        FILE *file = fopen("data.txt", "r");
        if (file == NULL) {
            fprintf(stderr, "Cannot open data.txt.\n");
            return 1;
        }
        int read_status = read_int(file, &n);
        fclose(file);
        if (read_status != 0) {
            fprintf(stderr, "Invalid dimension in data.txt.\n");
            return 1;
        }
    } else {
        printf("Dimension n (1-%d):\n", MAX_N);
        if (read_int(stdin, &n) != 0) {
            fprintf(stderr, "Invalid dimension.\n");
            return 1;
        }
    }
    if (n < 1 || n > MAX_N) {
        fprintf(stderr, "Dimension is outside the supported range 1-%d.\n", MAX_N);
        return 1;
    }

    int nn = n * n;
    double *a = (double *)malloc((2 * nn + 4 * n) * sizeof(double));
    int *perm = (int *)malloc(n * sizeof(int));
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
    double *tmp = x + n;

    int status = 0;
    switch (input) {
    case 0:
        printf("Enter %d coefficients of A, then %d entries of b:\n", nn, n);
        status = fill_up_keyboard(a, b, n);
        break;
    case 1:
        status = fill_up_file(a, b, n, "data.txt");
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

    size_t system_bytes = (nn + n) * sizeof(double);
    memcpy(a_saved, a, system_bytes);
    int first = selected;
    int last = selected;
    if (selected == 0) {
        first = 1;
        last = 5;
    }
    int result = 2;
    for (int method = first; method <= last; ++method) {
        printf("\n%s\n", methods[method - 1]);
        if (method <= 4) {
            memcpy(a, a_saved, system_bytes);
        }
        int iterations = 0;
        clock_t start = clock();
        switch (method) {
        case 1: status = solve_gauss(a, b, x, nullptr, n, no_pivot); break;
        case 2: status = solve_gauss(a, b, x, nullptr, n, column_pivot); break;
        case 3: status = solve_gauss(a, b, x, perm, n, row_pivot); break;
        case 4: status = solve_gauss(a, b, x, perm, n, full_pivot); break;
        case 5: status = chebyshev(a_saved, b_saved, x, tmp, n, &iterations); break;
        }
        printf("Time: %.6f s\n", (double)(clock() - start) / CLOCKS_PER_SEC);
        if (method == 5) {
            printf("Iterations: %d\n", iterations);
        }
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
    }

    free(perm);
    free(a);
    return result;
}
