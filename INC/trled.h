#ifndef TRLED_INTERFACE_H
#define TRLED_INTERFACE_H

#include <stdio.h>

#ifdef __cplusplus
extern "C" {
#endif
#include "trlan.h"

#ifdef TRL_FORTRAN_COMPATIBLE
#error "This TRLED interface requires the C trl_matvec callback with mvparam."
#endif

enum trled_status {
    TRLED_SUCCESS = 0,
    TRLED_INVALID_ARGUMENT = -1000,
    TRLED_ALLOCATION_FAILURE = -1001,
    TRLED_NO_CONVERGENCE = -1002,
    TRLED_NONFINITE_RESULT = -1003,
    TRLED_RESIDUAL_FAILURE = -1004,
    TRLED_SIZE_OVERFLOW = -1005,
    TRLED_UNSUPPORTED = -1006
};

/* Initialize a fresh, serial, smallest-eigenpair problem without changing
 * nuTRLan's trl_info layout. maxlan=0 selects a per-batch basis of twice the
 * batch size ceil(ned/ndf); an explicit maxlan is an absolute per-batch
 * dimension, not a multiplier. tol=0 selects 1e-8; maxmv=0 selects an
 * automatic total operator budget. info->guess is set to -1 (deterministic
 * pseudo-random starting vector for each TRLan call); set info->guess = 0
 * after this call to start every call from the all-ones vector instead.
 * Assign info->mvparam after this call. Inspect info->stat for invalid inputs.
 */
void trled_init_info(trl_info *info, int nrow, int ned, int ndf,
                     int maxlan, double tol, int maxmv);

/* Compute the ned smallest eigenpairs of a real symmetric operator A by
 * thick-restart Lanczos with explicit external deflation (TRLED).
 *
 * op must implement Y=A*X with the original info->mvparam. TRLED constructs
 * A + U*diag(sigma)*U' internally, with sigma_i = lambda_1 + Anorm - lambda_i
 * (lambda_1 and Anorm from the first TRLan call). Only serial problems
 * (npes=1, ntot=nrow) and lohi=-1 are supported. Initialize info using
 * trled_init_info or the existing trl_init_info.
 *
 * Batches: each TRLan call targets k = ceil(ned/ndf) pairs (fewer for the
 * last call) with tolerance info->tol. The final, smaller call uses a basis
 * reduced in proportion to its target. Every pair converged by a call is
 * deflated and returned while the caller's storage (mev columns) permits,
 * so info->nec may exceed ned when mev > ned. Calls continue until at least
 * ned pairs have converged; ndf is the nominal number of calls. Returned
 * pairs are sorted by eigenvalue. Pairs beyond the ned smallest are converged
 * Ritz pairs, but are not guaranteed to be the next smallest eigenvalues.
 *
 * Starting vectors: info->guess < 0 (set by trled_init_info) gives each call
 * a different deterministic pseudo-random vector; info->guess >= 0 starts
 * every call from the all-ones vector, as in the original experimental
 * driver. The all-ones vector can miss copies of exactly repeated eigenvalues
 * or break down (backend status -202) on highly symmetric operators.
 *
 * Caller owns eval[mev] and column-major evec[lde*mev], with mev>=ned,
 * lde>=nrow. Padding rows and columns beyond info->nec are untouched.
 * eval, evec and wrk must not overlap. Do not free or resize them in op.
 *
 * lwrk<=0 means no user workspace (wrk may be NULL). Positive lwrk requires
 * a buffer of that many doubles. The buffer is reused as backend workspace.
 * On exit, its first min(lwrk, info->nec) entries contain ABSOLUTE residual
 * norms ||A*v_i-lambda_i*v_i||_2, recomputed using the original op.
 * Divide by info->anrm for relative residuals. info->anrm is the first
 * TRLan call's norm estimate, not an explicitly computed matrix norm.
 *
 * Output: info->ned keeps the requested total; info->nec counts returned
 * pairs, including on partial failure. info->stat is zero on success, a
 * TRLED_* error, or the original nonzero TRLan error. TRLED_RESIDUAL_FAILURE
 * means all pairs were returned but at least one recomputed relative residual
 * exceeds info->tol. Input info->nec and checkpoint settings are not reused.
 *
 * info->matvec/nloop/north/nrand and tick_t/tick_o/tick_h/tick_r aggregate
 * the statistics of all TRLan calls; residual-check operator calls are
 * excluded. maxlan reports the per-batch basis size. Other tuning fields and
 * mvparam are preserved. No output vectors are allocated on the caller's
 * behalf; all internal allocations are released on every exit.
 * The wrapper prints no summaries; the backend may print diagnostics.
 */
void trled(trl_matvec op, trl_info *info, int ndf,
           int nrow, int mev, double *eval, double *evec,
           int lde, int lwrk, double *wrk);

const char *trled_status_string(int status);

#ifdef __cplusplus
}
#endif
#endif
