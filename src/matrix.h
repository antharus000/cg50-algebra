/*
 * matrix: square matrices up to 4 x 4 whose entries are expressions (numbers, parameters, x).
 * Determinant by permutations, adjugate, characteristic polynomial. No device headers.
 */
#ifndef MATRIX_H
#define MATRIX_H

#include "expr.h"

#define MAT_MAX 4

typedef struct {
    int n;
    eref a[MAT_MAX][MAT_MAX];
} matrix;

eref mat_det(const matrix *m);                 /* expanded */
int mat_adjugate(const matrix *m, matrix *adj); /* entries expanded; 0 on error */
eref mat_charpoly(const matrix *m);            /* monic polynomial in x: det(xI - A) */

#endif
