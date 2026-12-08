#include "slae.h"

#include <limits.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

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
