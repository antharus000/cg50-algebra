/*
 * calc: the add-in's operations, each from text inputs to result and working lines.
 * Text is in the font's glyph bytes (root, pi, dot, squared); no device headers, so the host
 * tests run exactly what the device runs. Every line is at most CALC_LEN - 1 bytes; the screen
 * wraps long ones.
 */
#ifndef CALC_H
#define CALC_H

#define CALC_LINES 20
#define CALC_STEPS 16
#define CALC_LEN 110

enum {
    OP_DIFF,    /* n = order 1..4 */
    OP_INTEG,
    OP_DEFINT,  /* a, b */
    OP_EXACT,   /* expr is the decimal */
    OP_STAT,    /* window a..b, default -10..10 */
    OP_TANGENT, /* a */
    OP_LIMIT,   /* a, or inf / -inf */
    OP_SERIES,  /* about a (default 0), n terms */
    OP_AREA,    /* a, b; expr2 optional second curve */
    OP_VOLUME,  /* a, b */
    OP_EXPAND,
    OP_FACTOR,
    OP_PFRAC,
    OP_SIMPLIFY,
    OP_EVAL,    /* a */
    OP_ROOTS,   /* expr may be an equation lhs=rhs; a: the unknown (default x) */
    OP_RELATED, /* n: relation 1..REL_COUNT, a: its value, b: the unknown to find */
    OP_MDET,    /* the matrix tools take calc_matrix, not calc_run */
    OP_MINV,
    OP_MSING,
    OP_MEIG,
    OP_COUNT
};

typedef struct {
    int ok; /* 0 if the first line is an error message */
    int graphable; /* the Graph tab makes sense for this result */
    int nlines;
    char line[CALC_LINES][CALC_LEN];
    int nsteps;
    char step[CALC_STEPS][CALC_LEN];
} calc_result;

const char *calc_op_name(int op);
int calc_is_matrix(int op);
const char *calc_relation_name(int type); /* for the hint line; REL_COUNT relations */
/* Which inputs an operation reads: bit 0 expr2, bit 1 a, bit 2 b, bit 3 n. */
int calc_op_inputs(int op);

/*
 * A square matrix of n x n entries (n 2..4), cells in row order, each a text expression that may use
 * parameters (letters); empty means 0. unknown is the letter to solve for, or empty for the first one.
 */
void calc_matrix(int op, int n, const char *const *cells, const char *unknown, calc_result *out);

void calc_run(int op, const char *expr, const char *expr2, const char *pa, const char *pb, int n, calc_result *out);

#endif
