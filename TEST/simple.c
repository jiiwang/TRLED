#include "trled.h"
#include <math.h>
#include <stdlib.h>

typedef struct { double offset; } diagonal_context;

static void diagonal(const int nrow, const int ncol,
                      const double *x, const int ldx,
                      double *y, const int ldy, void *param)
{
    const diagonal_context *context = param;
    for (int j = 0; j < ncol; ++j)
        for (int i = 0; i < nrow; ++i)
            y[(size_t)j * ldy + i] = (i + context->offset) * x[(size_t)j * ldx + i];
}

int main(void)
{
    const int n = 10000, wanted = 20, ndf = 2;
    double *values = calloc((size_t)wanted, sizeof(double));
    double *vectors = calloc((size_t)n * wanted, sizeof(double));
    double *residuals = calloc((size_t)wanted, sizeof(double));
    if (!values || !vectors || !residuals) {
        free(residuals); free(vectors); free(values);
        return EXIT_FAILURE;
    }
    diagonal_context context = {1};
    trl_info info;
    trled_init_info(&info, n, wanted, ndf, 30, 1e-8, 200000);
    info.mvparam = &context;
    trled(diagonal, &info, ndf, n, wanted, values, vectors, n,
              wanted, residuals);
    printf("status=%d (%s), converged=%d/%d, basis=%d\n",
             info.stat, trled_status_string(info.stat), info.nec, wanted, info.maxlan);
    double maximum = 0;
    for (int i = 0; i < info.nec; ++i) {
        double relative = residuals[i] / info.anrm;
        if (relative > maximum) maximum = relative;
        printf("%3d  lambda=% .12g  relative_residual=%.3e\n", i + 1, values[i], relative);
    }
    printf("max_relative_residual=%.3e, matvecs=%d, subsolver_wall=%.6f s\n",
             maximum, info.matvec, info.tick_t);
    int success = info.stat == TRLED_SUCCESS && info.nec == wanted;
    free(residuals); free(vectors); free(values);
    return success ? EXIT_SUCCESS : EXIT_FAILURE;
}
