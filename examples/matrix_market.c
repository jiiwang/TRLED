#include "trled.h"
#include "mm_reader.h"

#include <errno.h>
#include <limits.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#include <time.h>

typedef struct {
    csr_matrix matrix;
    unsigned long long applications;
    double progress_interval, started, last_progress;
} matrix_operator;

static double monotonic_seconds(void)
{
    struct timespec now;
    if (clock_gettime(CLOCK_MONOTONIC, &now) != 0) {
        perror("clock_gettime");
        exit(EXIT_FAILURE);
    }
    return (double)now.tv_sec + (double)now.tv_nsec * 1e-9;
}

static void multiply(const int n, const int ncol, const double *x,
                       const int ldx, double *y, const int ldy, void *param)
{
    matrix_operator *op = param;
    const csr_matrix *a = &op->matrix;
    for (int k = 0; k < ncol; ++k) {
        const double *input = x + (size_t)k * ldx;
        double *output = y + (size_t)k * ldy;
        for (int i = 0; i < n; ++i) {
            double sum = 0;
            for (size_t j = a->row[i]; j < a->row[i + 1]; ++j)
                sum += a->value[j] * input[a->col[j]];
            output[i] = sum;
        }
    }
    op->applications += (unsigned int)ncol;
    if (op->progress_interval > 0) {
        double now = monotonic_seconds();
        if (now - op->last_progress >= op->progress_interval) {
            printf("Progress: elapsed=%.1f s, original-operator applications=%llu "
                   "(includes residual checks; not a convergence percentage)\n",
                   now - op->started, op->applications);
            op->last_progress = now;
        }
    }
}

static int positive_integer(const char *text, int allow_zero, int *value)
{
    errno = 0;
    char *end;
    long parsed = strtol(text, &end, 10);
    if (errno || end == text || *end || parsed < (allow_zero ? 0 : 1) || parsed > INT_MAX)
        return 0;
    *value = (int)parsed;
    return 1;
}

static int real_number(const char *text, double *value)
{
    errno = 0;
    char *end;
    double parsed = strtod(text, &end);
    if (errno || end == text || *end || !isfinite(parsed)) return 0;
    *value = parsed;
    return 1;
}

static void usage(FILE *stream)
{
    fprintf(stream,
        "TRLED: serial real symmetric smallest-eigenpair solver\n"
        "Usage: trled --filename MATRIX.mtx --ned COUNT [options]\n"
        "  --ndf COUNT                Nominal batches (default 2)\n"
        "  --maxlan SIZE              Absolute per-batch basis dimension (default automatic)\n"
        "  --tol VALUE                Relative residual tolerance (default 1e-8)\n"
        "  --maxmv COUNT              Total backend operator budget (default automatic)\n"
        "  --progress-seconds VALUE   Progress reporting interval; 0 disables (default 60)\n"
        "  --eigenvalues FILE         Write index, eigenvalue, absolute/relative residual CSV\n"
        "  --eigenvectors FILE        Write column-major native-endian double vectors\n"
        "  --dry-run                  Read matrix and validate sizing without solving\n"
        "  --help                     Show this help\n"
        "Additional small solves check the smallest retained set after the nominal batches.\n");
}

static char *normalized_destination(const char *path)
{
    char *copy = strdup(path);
    if (!copy) return NULL;
    char *slash = strrchr(copy, '/');
    const char *base = strrchr(path, '/');
    base = base ? base + 1 : path;
    const char *parent = ".";
    if (slash) {
        *slash = '\0';
        parent = slash == copy ? "/" : copy;
    }
    char *directory = realpath(parent, NULL);
    free(copy);
    if (!directory) return NULL;
    size_t dlen = strlen(directory), blen = strlen(base);
    if (dlen > SIZE_MAX - blen - 2) { free(directory); return NULL; }
    char *full = malloc(dlen + blen + 2);
    if (full) snprintf(full, dlen + blen + 2, "%s/%s", directory, base);
    free(directory);
    return full;
}

static int same_file(const char *a, const char *b)
{
    if (!a || !b) return 0;
    if (!strcmp(a, b)) return 1;
    struct stat left, right;
    if (stat(a, &left) == 0 && stat(b, &right) == 0 &&
        left.st_dev == right.st_dev && left.st_ino == right.st_ino) return 1;
    /* Resolve parent directories even when neither destination exists yet. */
    char *aa = normalized_destination(a), *bb = normalized_destination(b);
    int same_or_invalid = !aa || !bb || !strcmp(aa, bb);
    free(aa); free(bb);
    return same_or_invalid;
}

static int save_values(const char *filename, const trl_info *info,
                         const double *values, const double *residuals)
{
    FILE *file = fopen(filename, "w");
    if (!file) { perror(filename); return 0; }
    int ok = fprintf(file, "index,eigenvalue,absolute_residual,relative_residual\n") >= 0;
    for (int i = 0; i < info->nec && ok; ++i)
        ok = fprintf(file, "%d,%.17g,%.17g,%.17g\n", i + 1, values[i],
                     residuals[i], residuals[i] / info->anrm) >= 0;
    if (fclose(file) != 0) ok = 0;
    if (!ok) fprintf(stderr, "Could not finish writing eigenvalue CSV: %s\n", filename);
    return ok;
}

int main(int argc, char **argv)
{
    setvbuf(stdout, NULL, _IOLBF, 0);
    const char *filename = NULL, *values_file = NULL, *vectors_file = NULL;
    int wanted = -1, ndf = 2, maxlan = 0, maxmv = 0, dry_run = 0;
    double tolerance = 1e-8, progress_interval = 60;
    for (int i = 1; i < argc; ++i) {
        const char *key = argv[i];
        if (!strcmp(key, "--help")) { usage(stdout); return EXIT_SUCCESS; }
        if (!strcmp(key, "--dry-run")) { dry_run = 1; continue; }
        if (i + 1 == argc) { fprintf(stderr, "Missing value for %s\n", key); return 2; }
        const char *value = argv[++i];
        int valid = 1;
        if (!strcmp(key, "--filename")) filename = value;
        else if (!strcmp(key, "--eigenvalues")) values_file = value;
        else if (!strcmp(key, "--eigenvectors")) vectors_file = value;
        else if (!strcmp(key, "--ned")) valid = positive_integer(value, 0, &wanted);
        else if (!strcmp(key, "--ndf")) valid = positive_integer(value, 0, &ndf);
        else if (!strcmp(key, "--maxlan")) valid = positive_integer(value, 1, &maxlan);
        else if (!strcmp(key, "--maxmv")) valid = positive_integer(value, 1, &maxmv);
        else if (!strcmp(key, "--tol")) valid = real_number(value, &tolerance);
        else if (!strcmp(key, "--progress-seconds"))
            valid = real_number(value, &progress_interval) && progress_interval >= 0;
        else { fprintf(stderr, "Unknown option: %s\n", key); usage(stderr); return 2; }
        if (!valid) { fprintf(stderr, "Invalid value for %s: %s\n", key, value); return 2; }
    }
    if (!filename || wanted < 0) { usage(stderr); return 2; }
    /* Do not permit output options to truncate the input or each other. */
    if (same_file(values_file, filename) || same_file(vectors_file, filename) ||
        same_file(values_file, vectors_file)) {
        fprintf(stderr, "Matrix and result paths must be distinct, with existing accessible parent directories\n");
        return 2;
    }
    double load_started = monotonic_seconds();
    matrix_operator op = {0};
    char error[256];
    if (!read_symmetric_matrix(filename, &op.matrix, error, sizeof(error))) {
        fprintf(stderr, "Matrix error: %s (%s)\n", error, filename);
        return 2;
    }
    const int n = op.matrix.n;
    trl_info info;
    trled_init_info(&info, n, wanted, ndf, maxlan, tolerance, maxmv);
    if (info.stat != TRLED_SUCCESS) {
        fprintf(stderr, "Initialization failed: %s (%d)\n", trled_status_string(info.stat), info.stat);
        free_csr_matrix(&op.matrix);
        return 2;
    }
    printf("TRLED thesis C interface; serial real symmetric operator\n");
    printf("Matrix: %s\nDimension: %d\nExpanded CSR nonzeros: %zu\n", filename, n, op.matrix.nnz);
    printf("Input format: %s\n", op.matrix.legacy_format ?
           "legacy headerless symmetric coordinate triangle" : "Matrix Market coordinate");
    printf("Requested eigenpairs: %d\nNominal batches: %d\nMaximum basis dimension: %d\n",
           wanted, ndf, info.maxlan);
    printf("Tolerance: %.17g\nBackend matvec budget: %d\nMatrix load wall time: %.6f s\n",
           info.tol, info.maxmv, monotonic_seconds() - load_started);
    printf("Retained-vector storage: %.3f GiB\n", (double)n * wanted * sizeof(double) / 1073741824.0);
    printf("Additional active-basis/workspace planning allowance: %.3f GiB "
           "(not a measured peak; excludes CSR, BLAS and OS)\n",
           ((double)n * (info.maxlan + 1.0) +
            (double)info.maxlan * (info.maxlan + 10.0)) * sizeof(double) / 1073741824.0);
    if (dry_run) {
        printf("Dry run complete; no eigensolver was started.\n");
        free_csr_matrix(&op.matrix);
        return EXIT_SUCCESS;
    }
    size_t count = (size_t)n * (size_t)wanted;
    if ((wanted && count / (size_t)wanted != (size_t)n) || count > SIZE_MAX / sizeof(double)) {
        fprintf(stderr, "Eigenvector storage size overflow\n");
        free_csr_matrix(&op.matrix);
        return 2;
    }
    double *values = calloc(wanted ? (size_t)wanted : 1, sizeof(double));
    double *vectors = malloc((count ? count : 1) * sizeof(double));
    double *residuals = calloc(wanted ? (size_t)wanted : 1, sizeof(double));
    if (!values || !vectors || !residuals) {
        fprintf(stderr, "Cannot allocate eigenpair output storage\n");
        free(values); free(vectors); free(residuals); free_csr_matrix(&op.matrix);
        return 2;
    }
    op.started = op.last_progress = monotonic_seconds();
    op.progress_interval = progress_interval;
    info.mvparam = &op;
    printf("Starting solve; progress lines report work, not converged eigenpair counts.\n");
    trled(multiply, &info, ndf, n, wanted, values, vectors, n, wanted, residuals);
    double wall = monotonic_seconds() - op.started;
    printf("Status: %d (%s)\nComputed eigenpairs: %d\n", info.stat,
           trled_status_string(info.stat), info.nec);
    printf("Solve wall time: %.6f s\nBackend restart loops: %d\nBackend matvecs: %d\n",
           wall, info.nloop, info.matvec);
    printf("Backend timing (s): mv=%.6f reorth=%.6f restart=%.6f total=%.6f\n",
           info.tick_o, info.tick_h, info.tick_r, info.tick_t);
    printf("Backend timings exclude adapter checks; use solve wall time for end-to-end elapsed time.\n");
    double maximum = 0;
    for (int i = 0; i < info.nec; ++i) {
        double relative = residuals[i] / info.anrm;
        if (relative > maximum) maximum = relative;
    }
    printf("Maximum original-operator relative residual: %.17g\n", maximum);
    int ok = info.stat == TRLED_SUCCESS && info.nec == wanted;
    if (info.stat != TRLED_SUCCESS)
        fprintf(stderr, "Solver failed: %s (%d); %d verified pairs retained\n",
                trled_status_string(info.stat), info.stat, info.nec);
    if (values_file && !save_values(values_file, &info, values, residuals)) ok = 0;
    if (vectors_file) {
        FILE *file = fopen(vectors_file, "wb");
        if (!file) { perror(vectors_file); ok = 0; }
        else {
            size_t expected = (size_t)n * (size_t)info.nec;
            int complete = fwrite(vectors, sizeof(double), expected, file) == expected;
            if (fclose(file) != 0) complete = 0;
            if (!complete) { fprintf(stderr, "Could not finish writing eigenvectors\n"); ok = 0; }
        }
    }
    free(residuals); free(vectors); free(values); free_csr_matrix(&op.matrix);
    return ok ? EXIT_SUCCESS : EXIT_FAILURE;
}
