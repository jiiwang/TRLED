#include "trled.h"

#include <math.h>
#include <stdlib.h>
#include <string.h>

static int failures;
static const double sentinel = -987654321.25;

#define CHECK(condition, message) do { \
    if (!(condition)) { fprintf(stderr, "FAIL: %s (line %d)\n", message, __LINE__); ++failures; } \
} while (0)

typedef struct {
    int kind;
    int calls;
    int bad_dimensions;
    int emit_nan;
    double spectrum[160];
} problem;

static double eigenvalue(const problem *p, int index)
{
    if (p->kind == 2) return 1 + index / 3;
    if (p->kind == 3) return index - 40;
    if (p->kind == 4) return p->spectrum[index];
    return index + 1;
}

static void original_operator(const int n, const int ncol,
                               const double *x, const int ldx,
                               double *y, const int ldy, void *param)
{
    problem *p = param;
    ++p->calls;
    if (ldx < n || ldy < n) p->bad_dimensions = 1;
    for (int col = 0; col < ncol; ++col) {
        const double *input = x + (size_t)col * ldx;
        double *output = y + (size_t)col * ldy;
        for (int i = 0; i < n; ++i)
            output[i] = p->emit_nan ? NAN : eigenvalue(p, i) * input[i];
        if (p->kind == 1) {
            const double c = cos(0.37), s = sin(0.37);
            for (int i = 0; i + 1 < n; i += 2) {
                double a = i + 1, b = i + 2;
                output[i] = (a*c*c + b*s*s)*input[i] + (a-b)*c*s*input[i+1];
                output[i+1] = (a-b)*c*s*input[i] + (a*s*s + b*c*c)*input[i+1];
            }
        }
        if (p->kind == 4) {
            int width = (int)sqrt(n);
            for (int i = 0; i < n; ++i) {
                output[i] = 4 * input[i];
                if (i % width) output[i] -= input[i-1];
                if (i % width != width-1) output[i] -= input[i+1];
                if (i >= width) output[i] -= input[i-width];
                if (i < n-width) output[i] -= input[i+width];
            }
        }
    }
}

/* Independent checks use the original operator and all returned vectors,
 * including vector pairs belonging to different deflation batches. */
static void verify_result(problem *p, int n, int wanted, int returned, int lde,
                            const double *values, const double *vectors,
                            const double *returned_residuals, double tolerance)
{
    double *av = calloc((size_t)n, sizeof(double));
    CHECK(av != NULL, "verification allocation");
    if (!av) return;
    double norm = fabs(eigenvalue(p, 0));
    double last = fabs(eigenvalue(p, n - 1));
    if (last > norm) norm = last;
    if (norm == 0) norm = 1;
    for (int k = 0; k < returned; ++k) {
        const double *v = vectors + (size_t)k * lde;
        if (k < wanted) {
            if (fabs(values[k] - eigenvalue(p, k)) >= 1e-5)
                fprintf(stderr, "kind=%d pair=%d got=%.12g expected=%.12g\n", p->kind, k+1, values[k], eigenvalue(p, k));
            CHECK(fabs(values[k] - eigenvalue(p, k)) < 1e-5, "known smallest eigenvalue, with multiplicity");
        }
        original_operator(n, 1, v, lde, av, n, p);
        double sum = 0;
        for (int i = 0; i < n; ++i) {
            double residual = av[i] - values[k] * v[i];
            sum += residual * residual;
        }
        double absolute = sqrt(sum);
        CHECK(absolute / norm <= 1.01 * tolerance, "independent original-matrix relative residual");
        if (returned_residuals)
            CHECK(fabs(absolute - returned_residuals[k]) <= 1e-12 * (1 + absolute), "returned absolute residual matches independent calculation");
        for (int j = 0; j <= k; ++j) {
            const double *u = vectors + (size_t)j * lde;
            double dot = 0;
            for (int i = 0; i < n; ++i) dot += u[i] * v[i];
            CHECK(fabs(dot - (j == k ? 1 : 0)) < 2e-6, "global orthogonality, including cross-batch pairs");
        }
    }
    free(av);
}

static int compare_doubles(const void *a, const void *b)
{
    double x = *(const double *)a, y = *(const double *)b;
    return (x > y) - (x < y);
}

static void run_case_with_budget(const char *label, int kind, int n, int wanted,
                       int ndf, int basis, int padding, int workspace_mode,
                       int repetitions, int maxmv)
{
    const int lde = n + padding, capacity = wanted + 3;
    int lwrk = workspace_mode == 0 ? 0 : workspace_mode == 1 ? wanted :
               workspace_mode == 2 ? 3 : 8192;
    size_t vector_count = (size_t)lde * capacity;
    double *value_storage = malloc((size_t)(capacity + 2) * sizeof(double));
    double *vector_storage = malloc((vector_count + 2) * sizeof(double));
    double *work_storage = malloc((size_t)(lwrk + 2) * sizeof(double));
    CHECK(value_storage && vector_storage && work_storage, "test storage allocation");
    if (!value_storage || !vector_storage || !work_storage) goto cleanup;
    double *values = value_storage + 1, *vectors = vector_storage + 1;
    double *work = lwrk > 0 ? work_storage + 1 : NULL;
    problem p = {.kind = kind};
    if (kind == 4) {
        int width = (int)sqrt(n), index = 0;
        double pi = acos(-1);
        for (int i = 1; i <= width; ++i)
            for (int j = 1; j <= width; ++j)
                p.spectrum[index++] = 4 - 2*cos(i*pi/(width+1)) - 2*cos(j*pi/(width+1));
        qsort(p.spectrum, (size_t)n, sizeof(double), compare_doubles);
    }
    for (int repeat = 0; repeat < repetitions; ++repeat) {
        for (int i = 0; i < capacity + 2; ++i) value_storage[i] = sentinel;
        for (size_t i = 0; i < vector_count + 2; ++i) vector_storage[i] = sentinel;
        for (int i = 0; i < lwrk + 2; ++i) work_storage[i] = sentinel;
        trl_info info;
        trled_init_info(&info, n, wanted, ndf, basis, 1e-8, maxmv);
        CHECK(info.stat == 0, "initializer success");
        info.mvparam = &p;
        trled(original_operator, &info, ndf, n, capacity, values, vectors,
                  lde, lwrk, work);
        if (info.stat != 0)
            fprintf(stderr, "%s: status=%d (%s), nec=%d\n", label,
                      info.stat, trled_status_string(info.stat), info.nec);
        CHECK(info.stat == 0 && info.nec >= wanted && info.nec <= capacity,
              "complete factorization (extra converged pairs kept while storage permits)");
        CHECK(info.ned == wanted && info.mvparam == &p, "caller configuration preserved");
        CHECK(info.matvec > 0 && p.calls > info.matvec, "solver counters and separate original-matrix checks");
        CHECK(!p.bad_dimensions, "callback leading dimensions are valid");
        const int returned = info.nec;
        if (info.stat == 0 && returned >= wanted)
            verify_result(&p, n, wanted, returned, lde, values, vectors,
                              lwrk >= returned ? work : NULL, info.tol);
        CHECK(value_storage[0] == sentinel && value_storage[capacity+1] == sentinel, "eigenvalue boundary canaries");
        CHECK(vector_storage[0] == sentinel && vector_storage[vector_count+1] == sentinel, "eigenvector boundary canaries");
        CHECK(work_storage[0] == sentinel && work_storage[lwrk+1] == sentinel, "workspace boundary canaries");
        for (int col = 0; col < capacity; ++col) {
            if (col >= returned) CHECK(values[col] == sentinel, "unused eigenvalue slots untouched");
            for (int row = 0; row < lde; ++row)
                if (row >= n || col >= returned)
                    CHECK(vectors[(size_t)col*lde+row] == sentinel, "leading-dimension padding and unused columns untouched");
        }
    }
    printf("checked %s (%d call%s)\n", label, repetitions, repetitions == 1 ? "" : "s");
cleanup:
    free(work_storage); free(vector_storage); free(value_storage);
}

static void run_case(const char *label, int kind, int n, int wanted,
                       int ndf, int basis, int padding, int workspace_mode,
                       int repetitions)
{
    run_case_with_budget(label, kind, n, wanted, ndf, basis, padding,
                            workspace_mode, repetitions, 200000);
}

static void invalid_inputs(void)
{
    double values[12], vectors[96 * 12], work[12];
    trl_info info;
    problem p = {0};
#define INIT() do { trled_init_info(&info, 96, 12, 3, 20, 1e-8, 10000); info.mvparam = &p; } while (0)
    INIT(); trled(original_operator, &info, 0, 96, 12, values, vectors, 96, 12, work);
    CHECK(info.stat == TRLED_INVALID_ARGUMENT && info.nec == 0, "reject zero batches");
    INIT(); trled(original_operator, &info, 3, 96, 11, values, vectors, 96, 12, work);
    CHECK(info.stat == TRLED_INVALID_ARGUMENT, "reject insufficient output capacity");
    INIT(); trled(original_operator, &info, 3, 96, 12, values, vectors, 95, 12, work);
    CHECK(info.stat == TRLED_INVALID_ARGUMENT, "reject invalid leading dimension");
    INIT(); trled(original_operator, &info, 3, 96, 12, values, vectors, 96, 12, NULL);
    CHECK(info.stat == TRLED_INVALID_ARGUMENT, "reject NULL positive workspace");
    INIT(); trled(NULL, &info, 3, 96, 12, values, vectors, 96, 0, NULL);
    CHECK(info.stat == TRLED_INVALID_ARGUMENT, "reject NULL operator");
    INIT(); trled(original_operator, &info, 3, 96, 12, values, vectors, 96, 12, values);
    CHECK(info.stat == TRLED_INVALID_ARGUMENT, "reject overlapping arrays");
    INIT(); info.lohi = 1; trled(original_operator, &info, 3, 96, 12, values, vectors, 96, 0, NULL);
    CHECK(info.stat == TRLED_UNSUPPORTED, "reject unsupported spectrum direction");
    INIT(); info.npes = 2; trled(original_operator, &info, 3, 96, 12, values, vectors, 96, 0, NULL);
    CHECK(info.stat == TRLED_UNSUPPORTED, "reject unsupported distributed execution");
    INIT(); info.tol = NAN; trled(original_operator, &info, 3, 96, 12, values, vectors, 96, 0, NULL);
    CHECK(info.stat == TRLED_INVALID_ARGUMENT, "reject NaN tolerance");
    INIT(); info.maxmv = 1; trled(original_operator, &info, 3, 96, 12, values, vectors, 96, 12, work);
    CHECK(info.stat != 0 && info.nec < 12, "exhausted budget cannot report success");
    INIT(); p.emit_nan = 1; info.maxmv = 20;
    trled(original_operator, &info, 3, 96, 12, values, vectors, 96, 0, NULL);
    CHECK(info.stat == TRLED_NONFINITE_RESULT, "reject nonfinite operator output");
    p.emit_nan = 0;
    trled_init_info(&info, 100000, 1, 1, 50000, 1e-8, 1000);
    CHECK(info.stat == TRLED_SIZE_OVERFLOW, "initializer rejects legacy index overflow");
    trled_init_info(&info, 100000, 1, 1, 10, 1e-8, 1000);
    info.maxlan = 50000;
    trled(original_operator, &info, 1, 100000, 1, values, vectors, 100000, 0, NULL);
    CHECK(info.stat == TRLED_SIZE_OVERFLOW, "reject legacy signed-int workspace overflow before allocation");
    trled_init_info(&info, 96, 0, 1, 0, 0, 0);
    trled(NULL, &info, 1, 96, 0, NULL, NULL, 96, 0, NULL);
    CHECK(info.stat == 0 && info.nec == 0, "zero-target no-op");
    trled_init_info(&info, 96, 12, 13, 0, 0, 0);
    CHECK(info.stat == TRLED_INVALID_ARGUMENT, "initializer rejects too many nominal batches");
    trled_init_info(&info, 96, 12, 3, 4, 0, 0);
    CHECK(info.stat == TRLED_INVALID_ARGUMENT, "initializer rejects undersized explicit basis");
    CHECK(strcmp(trled_status_string(0), "success") == 0, "status description");
    printf("checked invalid inputs, no-op, nonfinite output and iteration failure\n");
#undef INIT
}

int main(void)
{
    run_case("nondivisible target 17/3", 0, 160, 17, 3, 30, 0, 1, 1);
    run_case("single batch, no workspace", 0, 128, 8, 1, 30, 0, 0, 1);
    run_case("nominal one-pair batches", 0, 64, 7, 7, 16, 0, 1, 1);
    run_case("rotated symmetric operator, padded output", 1, 96, 13, 4, 28, 7, 3, 1);
    run_case("repeated eigenvalues", 2, 120, 12, 3, 40, 3, 1, 1);
    run_case("multiplicity crossing a target boundary", 2, 120, 10, 3, 40, 2, 1, 1);
    run_case("indefinite symmetric operator", 3, 80, 9, 3, 24, 0, 1, 1);
    run_case("2D Laplacian with analytic spectrum", 4, 100, 12, 3, 40, 3, 1, 1);
    run_case("short workspace", 0, 96, 11, 3, 24, 2, 2, 1);
    run_case("repeated calls and automatic basis", 1, 64, 9, 3, 0, 4, 1, 20);
    run_case_with_budget("larger target with automatic basis", 0, 512, 96, 2, 128,
                            3, 1, 1, 1000);
    /* Verify opt-in all-ones starting vector (info.guess = 0) for legacy
     * driver reproduction on a non-degenerate spectrum. */
    {
        const int n = 96, wanted = 12, ndf = 3;
        double vals[15], vecs[96 * 15], wrk[15];
        problem p = {.kind = 1};
        trl_info info;
        trled_init_info(&info, n, wanted, ndf, 24, 1e-8, 200000);
        info.guess = 0;
        info.mvparam = &p;
        trled(original_operator, &info, ndf, n, 15, vals, vecs, n, 15, wrk);
        CHECK(info.stat == 0 && info.nec >= wanted && info.nec <= 15,
              "all-ones starting vector converges on simple spectrum");
        if (info.stat == 0 && info.nec >= wanted)
            verify_result(&p, n, wanted, info.nec, n, vals, vecs, wrk, info.tol);
        printf("checked opt-in all-ones starting vector (1 call)\n");
    }
    invalid_inputs();
    if (failures) fprintf(stderr, "%d check(s) failed\n", failures);
    else printf("ALL TESTS PASSED\n");
    return failures ? EXIT_FAILURE : EXIT_SUCCESS;
}
