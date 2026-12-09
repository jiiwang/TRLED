#include "trled.h"

#include <float.h>
#include <limits.h>
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

/* The existing nuTRLan BLAS adapters; no new BLAS ABI is introduced. */
extern void trl_dgemv(char *, int, int, double, double *, int,
                       double *, int, double, double *, int);

typedef struct {
    trl_matvec original;
    void *original_param;
    double *vectors;
    int ldv;
    int count;
    double *shifts;
    double *coefficients;
    int nonfinite;
} shifted_operator;

typedef struct { double value; int source; } eigen_entry;

static int compare_entries(const void *a, const void *b)
{
    const eigen_entry *x = a, *y = b;
    if (x->value < y->value) return -1;
    if (x->value > y->value) return 1;
    return (x->source > y->source) - (x->source < y->source);
}

static void sort_outputs(int count, int nrow, int lde, double *values,
                          double *vectors, double *residuals,
                          eigen_entry *order, double *scratch)
{
    for (int i = 0; i < count; ++i) {
        order[i].value = values[i];
        order[i].source = i;
    }
    qsort(order, (size_t)count, sizeof(*order), compare_entries);
    for (int i = 0; i < count; ++i) {
        if (order[i].source == i) continue;
        double saved_value = values[i], saved_residual = residuals[i];
        memcpy(scratch, vectors + (size_t)i * lde, (size_t)nrow * sizeof(double));
        int destination = i;
        while (order[destination].source != i) {
            int source = order[destination].source;
            values[destination] = values[source];
            residuals[destination] = residuals[source];
            memcpy(vectors + (size_t)destination * lde,
                       vectors + (size_t)source * lde, (size_t)nrow * sizeof(double));
            order[destination].source = destination;
            destination = source;
        }
        values[destination] = saved_value;
        residuals[destination] = saved_residual;
        memcpy(vectors + (size_t)destination * lde, scratch, (size_t)nrow * sizeof(double));
        order[destination].source = destination;
    }
}

static int ceil_div(int n, int d)
{
    return n / d + (n % d != 0);
}

static int array_size(size_t rows, size_t columns, size_t *bytes)
{
    if (columns != 0 && rows > SIZE_MAX / columns)
        return 0;
    size_t count = rows * columns;
    if (count > SIZE_MAX / sizeof(double))
        return 0;
    *bytes = count * sizeof(double);
    return 1;
}

static int overlap(const void *a, size_t asize, const void *b, size_t bsize)
{
    if (!a || !b || asize == 0 || bsize == 0)
        return 0;
    uintptr_t aa = (uintptr_t)a, bb = (uintptr_t)b;
    if (asize > UINTPTR_MAX - aa || bsize > UINTPTR_MAX - bb)
        return 1;
    return aa < bb + bsize && bb < aa + asize;
}

static int basis_size(int n, int target, int requested)
{
    int minimum = target > n - 3 ? n : target + 3;
    if (minimum < 5)
        minimum = 5;
    if (requested == 0) {
        long long preferred = 2LL * target;
        if (preferred < minimum)
            preferred = minimum;
        return preferred > n ? n : (int)preferred;
    }
    return requested >= minimum && requested <= n ? requested : -1;
}

static int add_counter(int a, int b)
{
    return b > INT_MAX - a ? INT_MAX : a + b;
}

static void clear_statistics(trl_info *info)
{
    info->nec = 0;
    info->stat = TRLED_SUCCESS;
    info->matvec = info->nloop = info->north = info->nrand = 0;
    info->tick_t = info->tick_o = info->tick_h = info->tick_r = 0;
    info->anrm = 0;
}

static void add_statistics(trl_info *info, const trl_info *batch)
{
    info->matvec = add_counter(info->matvec, batch->matvec);
    info->nloop = add_counter(info->nloop, batch->nloop);
    info->north = add_counter(info->north, batch->north);
    info->nrand = add_counter(info->nrand, batch->nrand);
    info->tick_t += batch->tick_t;
    info->tick_o += batch->tick_o;
    info->tick_h += batch->tick_h;
    info->tick_r += batch->tick_r;
}

static void apply_shifted(const int nrow, const int ncol,
                           const double *x, const int ldx,
                           double *y, const int ldy, void *param)
{
    shifted_operator *state = param;
    state->original(nrow, ncol, x, ldx, y, ldy, state->original_param);
    for (int col = 0; col < ncol; ++col) {
        double *result = y + (size_t)col * ldy;
        for (int i = 0; i < nrow; ++i) {
            if (!isfinite(result[i])) {
                state->nonfinite = 1;
                /* Let the backend return without passing NaNs to LAPACK. */
                result[i] = 0;
            }
        }
        if (state->count == 0)
            continue;
        char trans = 'T', normal = 'N';
        trl_dgemv(&trans, nrow, state->count, 1, state->vectors,
                    state->ldv, (double *)(x + (size_t)col * ldx), 1,
                    0, state->coefficients, 1);
        for (int k = 0; k < state->count; ++k)
            state->coefficients[k] *= state->shifts[k];
        trl_dgemv(&normal, nrow, state->count, 1, state->vectors,
                    state->ldv, state->coefficients, 1, 1, result, 1);
        for (int i = 0; i < nrow; ++i) {
            if (!isfinite(result[i])) {
                state->nonfinite = 1;
                result[i] = 0;
            }
        }
    }
}

static double residual_norm(trl_matvec op, void *param, int n,
                              const double *vector, double value,
                              double *scratch)
{
    op(n, 1, vector, n, scratch, n, param);
    double scale = 0, sum = 1;
    for (int i = 0; i < n; ++i) {
        double component = scratch[i] - value * vector[i];
        if (!isfinite(vector[i]) || !isfinite(component))
            return NAN;
        double magnitude = fabs(component);
        if (magnitude == 0)
            continue;
        if (scale < magnitude) {
            double ratio = scale / magnitude;
            sum = 1 + sum * ratio * ratio;
            scale = magnitude;
        } else {
            double ratio = magnitude / scale;
            sum += ratio * ratio;
        }
    }
    return scale == 0 ? 0 : scale * sqrt(sum);
}

static void initial_vector(double *vector, int n, unsigned int sequence)
{
    uint64_t state = UINT64_C(0x9e3779b97f4a7c15) ^ (uint64_t)n ^
                       ((uint64_t)sequence * UINT64_C(0xd1b54a32d192ed03));
    for (int i = 0; i < n; ++i) {
        state ^= state >> 12;
        state ^= state << 25;
        state ^= state >> 27;
        uint64_t value = state * UINT64_C(2685821657736338717);
        vector[i] = (double)(value >> 11) * 0x1.0p-53 - 0.5;
    }
}

void trled_init_info(trl_info *info, int nrow, int ned, int ndf,
                     int maxlan, double tol, int maxmv)
{
    if (!info)
        return;
    memset(info, 0, sizeof(*info));
    info->stat = TRLED_INVALID_ARGUMENT;
    if (nrow < 10 || ned < 0 || ned > nrow || ndf < 1 ||
        (ned > 0 && ndf > ned) || maxlan < 0 || maxmv < 0 ||
        !isfinite(tol) || tol < 0 || tol >= 1)
        return;
    int batch = ned == 0 ? 1 : ceil_div(ned, ndf);
    int basis = basis_size(nrow, batch, maxlan);
    if (basis < 0)
        return;
    if (basis >= INT_MAX || (long long)basis * (basis + 10LL) > INT_MAX ||
        nrow > INT_MAX - 7 || (long long)nrow * (basis + 1LL) > INT_MAX) {
        info->stat = TRLED_SIZE_OVERFLOW;
        return;
    }
    if (tol == 0)
        tol = 1e-8;
    if (tol < DBL_EPSILON)
        return;
    if (maxmv == 0) {
        long long automatic = (long long)nrow * (ned > 0 ? ned : 1);
        if (automatic < 1000)
            automatic = 1000;
        maxmv = automatic > INT_MAX ? INT_MAX : (int)automatic;
    }
    trl_init_info(info, nrow, basis, -1, batch, tol, 1, maxmv, -1);
    info->maxlan = basis;
    info->ned = ned;
}

void trled(trl_matvec op, trl_info *info, int ndf,
           int nrow, int mev, double *eval, double *evec,
           int lde, int lwrk, double *wrk)
{
    if (!info)
        return;
    const trl_info settings = *info;
    clear_statistics(info);
    const int total = settings.ned;
    info->stat = TRLED_INVALID_ARGUMENT;
    if (ndf < 1 || total < 0 || total > nrow || nrow < 10 || mev < total ||
        lde < nrow || settings.nloc != nrow || !isfinite(settings.tol) ||
        settings.tol < DBL_EPSILON || settings.tol >= 1 ||
        (lwrk > 0 && !wrk))
        return;
    if (settings.lohi != -1 || settings.npes != 1 || settings.ntot != nrow ||
        settings.use_mpk || settings.cpflag != 0) {
        info->stat = TRLED_UNSUPPORTED;
        return;
    }
    if (total == 0) {
        info->stat = TRLED_SUCCESS;
        return;
    }
    if (!op || !eval || !evec || ndf > total || settings.maxmv <= 0)
        return;

    const int nominal = ceil_div(total, ndf);
    const int basis = basis_size(nrow, nominal, settings.maxlan);
    if (basis < 0)
        return;
    /* The unchanged backend uses signed-int workspace index products. */
    if (basis >= INT_MAX || (long long)basis * (basis + 10LL) > INT_MAX ||
        nrow > INT_MAX - 7) {
        info->stat = TRLED_SIZE_OVERFLOW;
        return;
    }
    int local_capacity = basis + 1;
    int current_basis = basis;
    size_t output_bytes, value_bytes, workspace_bytes, local_bytes;
    if (mev < 0 || !array_size((size_t)lde, (size_t)mev, &output_bytes) ||
        !array_size((size_t)mev, 1, &value_bytes) ||
        !array_size(lwrk > 0 ? (size_t)lwrk : 0, 1, &workspace_bytes) ||
        !array_size((size_t)nrow, (size_t)local_capacity, &local_bytes) ||
        local_bytes / sizeof(double) > INT_MAX) {
        info->stat = TRLED_SIZE_OVERFLOW;
        return;
    }
    if (overlap(eval, value_bytes, evec, output_bytes) ||
        overlap(eval, value_bytes, wrk, workspace_bytes) ||
        overlap(evec, output_bytes, wrk, workspace_bytes))
        return;

    /* Only the first column is an input to nuTRLan. Leave unused basis
     * storage untouched rather than committing the entire virtual buffer. */
    double *local_vectors = malloc(local_bytes);
    double *local_values = calloc((size_t)local_capacity, sizeof(double));
    double *residuals = calloc((size_t)total, sizeof(double));
    double *shifts = calloc((size_t)total, sizeof(double));
    double *coefficients = calloc((size_t)total, sizeof(double));
    double *scratch = calloc((size_t)nrow, sizeof(double));
    eigen_entry *order = calloc((size_t)total, sizeof(*order));
    if (!local_vectors || !local_values || !residuals || !shifts ||
        !coefficients || !scratch || !order) {
        info->stat = TRLED_ALLOCATION_FAILURE;
        goto cleanup;
    }

    shifted_operator state = {op, settings.mvparam, evec, lde, 0,
                               shifts, coefficients, 0};
    double scale = 0, anchor = 0, dummy_workspace = 0;
    double inner_tolerance = settings.tol / 8;
    if (inner_tolerance < DBL_EPSILON)
        inner_tolerance = DBL_EPSILON;
    info->maxlan = basis;
    info->stat = TRLED_SUCCESS;
    int spectrum_verified = 0;
    unsigned int sequence = 0;

    while (info->nec < total || !spectrum_verified) {
        if (info->nec == nrow) break;
        int remaining = total - info->nec;
        int probe_target = nominal < 3 ? nominal : 3;
        if (probe_target > nrow - total)
            probe_target = nrow - total;
        int wanted = remaining == 0 ? probe_target : remaining < nominal ? remaining : nominal;
        if (remaining == 0 && current_basis > 64) {
            /* A few smallest unrepresented pairs are enough for the final
             * comparison. Using up to three improves the legacy backend's
             * behavior near repeated eigenvalues over a one-pair solve.
             * Release the large batch basis before allocating a small probe
             * basis, especially while the output is now full. */
            free(local_vectors);
            free(local_values);
            local_vectors = NULL;
            local_values = NULL;
            current_basis = 64;
            local_capacity = current_basis + 1;
            if (!array_size((size_t)nrow, (size_t)local_capacity, &local_bytes)) {
                info->stat = TRLED_SIZE_OVERFLOW;
                break;
            }
            local_vectors = malloc(local_bytes);
            local_values = calloc((size_t)local_capacity, sizeof(double));
            if (!local_vectors || !local_values) {
                info->stat = TRLED_ALLOCATION_FAILURE;
                break;
            }
        }
        int budget = settings.maxmv - info->matvec;
        if (budget <= 0) {
            info->stat = TRLED_NO_CONVERGENCE;
            break;
        }
        trl_info batch;
        memset(&batch, 0, sizeof(batch));
        trl_init_info(&batch, nrow, current_basis, -1, wanted, inner_tolerance,
                        settings.restart, budget, -1);
        batch.maxlan = current_basis;
        batch.gap = settings.gap;
        batch.verbose = settings.verbose;
        batch.mvparam = &state;
        memset(local_values, 0, (size_t)local_capacity * sizeof(double));
        initial_vector(local_vectors, nrow, ++sequence);
        /* Fail cleanly before entering the legacy solver for an invalid op. */
        double probe = residual_norm(op, settings.mvparam, nrow,
                                        local_vectors, 0, scratch);
        if (!isfinite(probe)) {
            info->stat = TRLED_NONFINITE_RESULT;
            break;
        }
        batch.guess = 1;
        state.count = info->nec;
        trlan(apply_shifted, &batch, nrow, local_capacity,
                 local_values, local_vectors, nrow,
                 lwrk > 0 ? lwrk : 0, lwrk > 0 ? wrk : &dummy_workspace);
        add_statistics(info, &batch);
        if (batch.maxlan > info->maxlan)
            info->maxlan = batch.maxlan;
        if (state.nonfinite) {
            info->stat = TRLED_NONFINITE_RESULT;
            break;
        }
        if (batch.stat != 0) {
            info->stat = batch.stat;
            break;
        }
        if (batch.nec <= 0) {
            info->stat = TRLED_NO_CONVERGENCE;
            break;
        }
        if (batch.nec > local_capacity) {
            info->stat = TRLED_NONFINITE_RESULT;
            break;
        }
        if (scale == 0) {
            if (!isfinite(batch.anrm) || batch.anrm < 0 ||
                !isfinite(local_values[0])) {
                info->stat = TRLED_NONFINITE_RESULT;
                break;
            }
            scale = batch.anrm > 0 ? batch.anrm : 1;
            info->anrm = scale;
            anchor = local_values[0] + scale;
            if (!isfinite(anchor)) {
                info->stat = TRLED_NONFINITE_RESULT;
                break;
            }
        }
        for (int k = 0; k < batch.nec; ++k) {
            double value = local_values[k];
            if (!isfinite(value)) {
                info->stat = TRLED_NONFINITE_RESULT;
                break;
            }
            int index = info->nec;
            if (info->nec == total) {
                index = 0;
                for (int j = 1; j < total; ++j)
                    if (eval[j] > eval[index]) index = j;
                double comparison_tolerance = settings.tol * scale;
                if (value >= eval[index] - comparison_tolerance) {
                    /* Under the backend's smallest-Ritz-pair contract, no
                     * lower unrepresented pair remains. Removed candidates
                     * are always >= the current largest retained value. */
                    if (remaining == 0 && batch.nec >= wanted)
                        spectrum_verified = 1;
                    break;
                }
            }
            double *vector = local_vectors + (size_t)k * nrow;
            double residual = residual_norm(op, settings.mvparam, nrow,
                                               vector, value, scratch);
            if (!isfinite(value) || !isfinite(residual)) {
                info->stat = TRLED_NONFINITE_RESULT;
                break;
            }
            if (residual / scale > settings.tol) {
                info->stat = TRLED_RESIDUAL_FAILURE;
                break;
            }
            double shift = anchor - value;
            if (!isfinite(shift)) {
                info->stat = TRLED_NONFINITE_RESULT;
                break;
            }
            memcpy(evec + (size_t)index * lde, vector,
                       (size_t)nrow * sizeof(double));
            eval[index] = value;
            residuals[index] = residual;
            shifts[index] = shift;
            if (info->nec < total) ++info->nec;
        }
        if (info->stat != TRLED_SUCCESS)
            break;
        if (batch.nec < wanted) {
            info->stat = TRLED_NO_CONVERGENCE;
            break;
        }
    }

cleanup:
    if (order && scratch && residuals && info->nec > 1)
        sort_outputs(info->nec, nrow, lde, eval, evec, residuals, order, scratch);
    if (residuals && wrk && lwrk >= info->nec && info->nec > 0)
        memcpy(wrk, residuals, (size_t)info->nec * sizeof(double));
    free(scratch);
    free(order);
    free(coefficients);
    free(shifts);
    free(residuals);
    free(local_values);
    free(local_vectors);
}

const char *trled_status_string(int status)
{
    switch (status) {
    case TRLED_SUCCESS: return "success";
    case TRLED_INVALID_ARGUMENT: return "invalid argument";
    case TRLED_ALLOCATION_FAILURE: return "allocation failure";
    case TRLED_NO_CONVERGENCE: return "iteration budget exhausted or incomplete convergence";
    case TRLED_NONFINITE_RESULT: return "nonfinite operator output or result";
    case TRLED_RESIDUAL_FAILURE: return "original-operator residual exceeds tolerance";
    case TRLED_SIZE_OVERFLOW: return "size exceeds wrapper or legacy-backend index limits";
    case TRLED_UNSUPPORTED: return "unsupported mode (requires serial, smallest eigenpairs, no MPK/checkpoints)";
    default: return "nuTRLan backend error";
    }
}
