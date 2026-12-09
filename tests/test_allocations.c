/* Link with a separate trled.c object compiled using
 * -Dmalloc=trled_test_malloc -Dcalloc=trled_test_calloc -Dfree=trled_test_free.
 * Only adapter allocations are intercepted; backend and caller storage use
 * their usual allocators. No large allocation or real memory pressure is used.
 */
#include "trled.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>

static void *live[32];
static int allocations, fail_at, outstanding, failures;
static const double sentinel = -987654321.25;

#define CHECK(condition, message) do { \
    if (!(condition)) { fprintf(stderr, "FAIL: %s (line %d)\n", message, __LINE__); ++failures; } \
} while (0)

static void *remember(void *pointer)
{
    if (!pointer) return NULL;
    for (size_t i = 0; i < sizeof(live) / sizeof(live[0]); ++i) {
        if (!live[i]) {
            live[i] = pointer;
            ++outstanding;
            return pointer;
        }
    }
    fprintf(stderr, "allocation tracking capacity exceeded\n");
    abort();
}

void *trled_test_malloc(size_t size)
{
    if (++allocations == fail_at) return NULL;
    return remember(malloc(size));
}

void *trled_test_calloc(size_t count, size_t size)
{
    if (++allocations == fail_at) return NULL;
    return remember(calloc(count, size));
}

void trled_test_free(void *pointer)
{
    if (!pointer) return;
    for (size_t i = 0; i < sizeof(live) / sizeof(live[0]); ++i) {
        if (live[i] == pointer) {
            live[i] = NULL;
            --outstanding;
            free(pointer);
            return;
        }
    }
    fprintf(stderr, "attempted to free an unowned or already freed pointer\n");
    abort();
}

static void diagonal(const int n, const int ncol, const double *x,
                        const int ldx, double *y, const int ldy, void *param)
{
    (void)param;
    for (int j = 0; j < ncol; ++j)
        for (int i = 0; i < n; ++i)
            y[(size_t)j * ldy + i] = (i + 1) * x[(size_t)j * ldx + i];
}

int main(void)
{
    const int n = 512, wanted = 96, capacity = wanted + 1, lde = n + 3;
    size_t count = (size_t)lde * capacity;
    double *values = malloc((size_t)capacity * sizeof(double));
    double *vectors = malloc(count * sizeof(double));
    double *residuals = malloc((size_t)wanted * sizeof(double));
    if (!values || !vectors || !residuals) {
        free(values); free(vectors); free(residuals);
        return EXIT_FAILURE;
    }
    /* The final two failures occur only after the requested output is full:
     * releasing the large batch basis before the probe must remain safe when
     * either of the replacement allocations fails. */
    for (int failure = 1; failure <= 9; ++failure) {
        for (int i = 0; i < capacity; ++i) values[i] = sentinel;
        for (size_t i = 0; i < count; ++i) vectors[i] = sentinel;
        for (int i = 0; i < wanted; ++i) residuals[i] = sentinel;
        allocations = 0;
        fail_at = failure;
        trl_info info;
        trled_init_info(&info, n, wanted, 2, 128, 1e-8, 1000);
        CHECK(info.stat == TRLED_SUCCESS, "valid fault-test initialization");
        trled(diagonal, &info, 2, n, capacity, values, vectors, lde,
                  wanted, residuals);
        CHECK(allocations >= failure, "requested allocation failure was reached");
        CHECK(info.stat == TRLED_ALLOCATION_FAILURE, "allocation failure reported");
        CHECK(outstanding == 0, "all adapter allocations released on failure");
        CHECK(info.nec == (failure <= 7 ? 0 : wanted), "verified output count on failure");
        for (int col = 0; col < capacity; ++col) {
            if (col >= info.nec)
                CHECK(values[col] == sentinel, "unused caller eigenvalues unchanged");
            for (int row = 0; row < lde; ++row)
                if (row >= n || col >= info.nec)
                    CHECK(vectors[(size_t)col * lde + row] == sentinel,
                              "caller padding and unused columns unchanged");
        }
        for (int k = 0; k < info.nec; ++k) {
            double norm = 0;
            for (int i = 0; i < n; ++i) {
                double residual = (i + 1 - values[k]) * vectors[(size_t)k * lde + i];
                norm += residual * residual;
            }
            norm = sqrt(norm);
            CHECK(norm / info.anrm <= info.tol, "partial results pass original residual check");
            CHECK(fabs(norm - residuals[k]) < 1e-11,
                      "partial result residual array survives allocation failure");
        }
    }
    free(values); free(vectors); free(residuals);
    if (failures) fprintf(stderr, "%d allocation checks failed\n", failures);
    else printf("ALLOCATION TESTS PASSED: initial buffers and final-probe allocation failures\n");
    return failures ? EXIT_FAILURE : EXIT_SUCCESS;
}
