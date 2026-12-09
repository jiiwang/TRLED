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
 * nuTRLan's trl_info layout. maxlan=0 selects a per-batch basis automatically;
 * tol=0 selects 1e-8; maxmv=0 selects a bounded automatic total iteration budget.
 * An explicit maxlan is an absolute per-batch dimension, not a multiplier.
 * Assign info->mvparam after this call. Inspect info->stat for invalid inputs.
 */
void trled_init_info(trl_info *info, int nrow, int ned, int ndf,
                     int maxlan, double tol, int maxmv);

/* Compute the ned smallest eigenpairs of a real symmetric operator A.
 *
 * op must implement Y=A*X with the original info->mvparam. TRLED constructs
 * A + U*diag(sigma)*U' internally. Only serial problems (npes=1, ntot=nrow)
 * and lohi=-1 are supported by this adapter to the existing serial backend.
 * Initialize info using trled_init_info or the existing trl_init_info.
 *
 * Batch target: ceil(info->ned/ndf), reduced for the last batch. A backend
 * call can converge extra pairs. Once storage is full, additional EED probes
 * request min(3, nominal batch size, remaining spectrum dimension) pairs to
 * check for lower unrepresented pairs (important for multiplicity)
 * and replace higher candidates if needed. The large batch basis is released
 * before probing with a basis of at most 64 vectors. Each solve uses a fresh
 * deterministic
 * starting vector. Returned pairs are sorted, and exactly ned are returned on
 * success. ndf is nominal; it is not a cap on the number of backend solves.
 * 1 <= ndf <= ned, except that ned=0 is a no-op. The smallest-set check relies
 * on the underlying solver's smallest-Ritz-pair contract; it is not an inertia
 * count or a mathematical certificate of spectral completeness.
 *
 * Caller owns eval[mev] and column-major evec[lde*mev], with mev>=ned,
 * lde>=nrow. Padding rows and columns beyond the requested ned are untouched.
 * eval, evec and wrk must not overlap. Do not free or resize them in op.
 *
 * lwrk<=0 means no user workspace (wrk may be NULL). Positive lwrk requires
 * a buffer of that many doubles. The buffer is reused as backend workspace.
 * On exit, if lwrk>=info->nec, its first info->nec entries contain ABSOLUTE
 * residual norms ||A*v_i-lambda_i*v_i||_2, recomputed using the original op.
 * Divide by info->anrm for relative residuals. info->anrm is the first
 * TRLan call's norm estimate, not an explicitly computed matrix 1-norm.
 *
 * Output: info->ned keeps the requested total; info->nec counts only verified
 * returned pairs, including on partial failure. info->stat is zero on complete
 * success, a TRLED_* error, or the original nonzero TRLan error. All returned
 * pairs pass residual/info->anrm <= info->tol (scale 1 for an all-zero norm
 * estimate). Internal subsolves use a tighter tolerance for this final check.
 * Input info->nec and warm-start/checkpoint settings are not reused.
 *
 * info->matvec/nloop/north/nrand and tick_t/tick_o/tick_h/tick_r aggregate
 * subsolver statistics. Residual-check operator calls are excluded. maxlan
 * reports the effective maximum per-batch basis size. Other tuning fields
 * and mvparam are preserved. No output vectors are allocated on caller's
 * behalf; all internal allocations are released on every wrapper exit.
 * The wrapper prints no summaries; the legacy backend may print diagnostics.
 */
void trled(trl_matvec op, trl_info *info, int ndf,
           int nrow, int mev, double *eval, double *evec,
           int lde, int lwrk, double *wrk);

const char *trled_status_string(int status);

#ifdef __cplusplus
}
#endif
#endif
