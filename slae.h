#ifndef SLAE_H
#define SLAE_H

#include <stdio.h>

#define EPS 1.e-14
#define MAX_N 1000

int read_int(FILE *file, int *value);
int fill_up_keyboard(double *a, double *b, int n);
int fill_up_file(double *a, double *b, int n, const char *filename);
void fill_up_random(double *a, double *b, int n);
void fill_up_func(double *a, double *b, int n);
void print_matrix(const double *a, const double *b, int n, int m);
void print_vector(const double *v, int n, int m);

int gauss(double *a, double *b, double *x, int n);
int gauss_col(double *a, double *b, double *x, int n);
int gauss_row(double *a, double *b, double *x, int *perm, int n);
int gauss_full(double *a, double *b, double *x, int *perm, int n);

enum chebyshev_status {
    CHEBYSHEV_CONVERGED = 0,
    CHEBYSHEV_INAPPLICABLE = -1,
    CHEBYSHEV_NO_CONVERGENCE = -2,
    CHEBYSHEV_NUMERIC_ERROR = -3
};

int chebyshev(const double *a, const double *b, double *x, double *tmp,
              int n, int *iterations);

void calc_residual(const double *a, const double *x,
                   const double *b, double *r, int n);
void calc_error(const double *x, double *e, int n);
double norm_l2(const double *v, int n);
double norm_l1(const double *v, int n);
double norm_inf(const double *v, int n);
double mean_abs(const double *v, int n);

#endif
