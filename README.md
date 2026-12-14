# TRLED

**TRLED** (**T**hick-**R**estart **L**anczos with **E**xplicit External **D**eflation) is a C software package for computing many eigenpairs of a large, sparse, real symmetric matrix.

As the number of desired eigenpairs grows, thick-restart Lanczos (TRLan) [[1]](#references) becomes limited by reorthogonalization cost and projection subspace memory. TRLED combines TRLan with explicit external deflation (EED) to compute eigenpairs in batches. This keeps the projection subspace manageable under memory constraints and shifts the dominant cost from internal reorthogonalization to external sparse-plus-low-rank matrix-vector multiplication.

TRLED is built on a modified serial, real-arithmetic subset of nuTRLan (v0.2) [[2]](#references) and relies on BLAS and LAPACK for its core numerical computations. It provides a matrix-free interface: the user supplies only a matrix-vector multiplication routine for the original matrix, and TRLED applies the deflated operator internally.

---

## Quick Start

### Requirements

- A C compiler (`cc`, `gcc`, or `clang`) and GNU `make`
- External BLAS and LAPACK libraries with a 32-bit integer (LP64) interface (e.g., Apple Accelerate, OpenBLAS, Netlib BLAS/LAPACK, Intel MKL, or Cray LibSci)

### Build and Run

Select a configuration template matching your platform (or edit `Make.inc` directly):

| Template | Platform / Libraries |
|---|---|
| `Make.macos` | macOS with Clang and Apple Accelerate (default `Make.inc`) |
| `Make.linux` | Linux with GCC and system BLAS/LAPACK or OpenBLAS |
| `Make.mkl` | Intel oneAPI MKL (LP64) |
| `Make.perlmutter` | [NERSC Perlmutter](https://www.nersc.gov/systems/perlmutter/) (LBNL) CPU nodes with Cray `cc` and Cray LibSci |

```sh
cp Make.macos Make.inc    # or Make.linux, Make.mkl, Make.perlmutter
make                      # builds libtrled.a, TEST/simple, and TEST/trled
make test                 # builds and runs TEST/test_trled
./TEST/simple             # runs a minimal diagonal-matrix example
```

You can also pass a configuration file without overwriting `Make.inc`:

```sh
make MAKE_INC=$PWD/Make.linux
```

*Threading note:* Dense BLAS/LAPACK operations inside reorthogonalization and external deflation use the threading of the linked BLAS library (e.g., `VECLIB_MAXIMUM_THREADS`, `OPENBLAS_NUM_THREADS`, `MKL_NUM_THREADS`, or `OMP_NUM_THREADS`). The user-supplied matrix-vector multiplication routine executes as provided.

---

## Usage

### C Interface

Include `INC/trled.h` and link against `libtrled.a` together with BLAS and LAPACK. The current implementation supports serial, real symmetric problems and computes the smallest eigenpairs.

#### Interface Routines

```c
#include "trled.h"

typedef void (*trl_matvec)(
    const int nrow, const int ncol,
    const double *x, const int ldx,
    double *y, const int ldy, void *mvparam);

void trled_init_info(
    trl_info *info, int nrow, int ned, int ndf,
    int maxlan, double tol, int maxmv);

void trled(
    trl_matvec op, trl_info *info, int ndf,
    int nrow, int mev, double *eval, double *evec,
    int lde, int lwrk, double *wrk);
```

#### Minimal Example

```c
#include "trled.h"
#include <stdlib.h>

/* User-supplied matrix-vector multiplication routine */
static void my_op(const int nrow, const int ncol,
                  const double *x, const int ldx,
                  double *y, const int ldy, void *mvparam) {
    /* Compute Y = A * X (column-major, leading dimensions ldx and ldy) */
}

int main(void) {
    const int n = 10000, ned = 20, ndf = 2;
    double *eval = calloc((size_t)ned, sizeof(double));
    double *evec = malloc((size_t)n * ned * sizeof(double));
    double *res  = calloc((size_t)ned, sizeof(double));

    trl_info info;
    trled_init_info(&info, n, ned, ndf, 0, 1e-8, 0);
    info.mvparam = my_context;

    trled(my_op, &info, ndf, n, ned, eval, evec, n, ned, res);
    if (info.stat == TRLED_SUCCESS) {
        /* Relative residual of pair i is res[i] / info.anrm */
    }

    free(res); free(evec); free(eval);
    return 0;
}
```

See `TEST/simple.c` for a complete runnable example (built via `make`). To call TRLED from your own C program, include `INC/trled.h` and link against `libtrled.a` together with the BLAS and LAPACK libraries configured in `Make.inc`.

#### Arguments and Tuning Parameters

| Argument | Description |
|---|---|
| `op` | User-supplied matrix-vector multiplication routine for the original matrix $A$ (context passed via `info->mvparam`). |
| `info` | Problem settings and solver statistics (`trl_info`), initialized by `trled_init_info`. |
| `nrow` | Matrix dimension $n$ ($n \ge 10$). |
| `ned` | Number of desired eigenpairs (passed to `trled_init_info`). |
| `ndf` | Nominal number of batches, including the first TRLan call on $A$. Larger `ndf` reduces per-batch basis memory while increasing low-rank deflation work in later batches. |
| `maxlan` | Maximum projection subspace dimension per batch (`0` selects the default of twice the nominal batch size). |
| `tol` | Relative residual tolerance (`0` selects `1e-8`). |
| `maxmv` | Maximum total backend operator applications (`0` selects an automatic budget). |
| `mev` | Capacity of `eval` and column count of `evec` (`mev >= ned`). Extra converged pairs may be returned up to `mev` (count reported in `info->nec`). |
| `eval`, `evec`, `lde` | Output eigenvalues (sorted ascending) and column-major eigenvectors (`lde >= nrow`). |
| `lwrk`, `wrk` | Optional workspace (`lwrk <= 0` allocates internally). On exit, the first `min(lwrk, info->nec)` entries of `wrk` hold absolute residual norms $\|A\widehat{v}_i - \widehat{\lambda}_i\widehat{v}_i\|_2$ recomputed with `op`; divide by `info->anrm` for relative residuals. |

*Starting vector:* `trled_init_info` defaults to `info.guess = -1`, using a deterministic pseudo-random starting vector per batch (reproducible and robust for repeated eigenvalues or symmetric grids). Set `info.guess = 0` after initialization to start each batch from the all-ones vector. See `INC/trled.h` for the complete API contract and status codes.

---

### Command-Line Driver (`TEST/trled`)

For real symmetric sparse matrices stored in Matrix Market (`.mtx`) or headerless coordinate triangle format, `TEST/trled` provides a ready-to-run command-line driver:

```sh
./TEST/trled --filename path/to/matrix.mtx --ned 500 --ndf 5 --eigenvalues evals.csv
```

Run `./TEST/trled --help` for all options (`--tol`, `--maxlan`, `--maxmv`, `--eigenvectors`, `--dry-run`).

---

## Package Structure

```text
TRLED/
├── INC/          # Public headers (trled.h, trlan.h) and internal nuTRLan headers
├── SRC/          # TRLED implementation (trled.c) and serial real nuTRLan backend
├── TEST/         # Sample drivers (simple.c, matrix_market.c) and unit tests (test_trled.c)
├── Make.inc      # Active build configuration
├── Make.*        # Platform templates (Make.macos, Make.linux, Make.mkl, Make.perlmutter)
├── Makefile      # Top-level targets: all (default), lib, simple, trled, test, clean
└── LICENSE       # LBNL nuTRLan license and modification notice
```

---

## References

1. K. Wu and H. D. Simon, *"Thick-Restart Lanczos Method for Large Symmetric Eigenvalue Problems,"* SIAM Journal on Matrix Analysis and Applications, Vol. 22, No. 2, pp. 602–616, 2000. (See also *TRLan User Guide*, Lawrence Berkeley National Laboratory, LBNL-42953, 1999.)
2. I. Yamazaki, Z. Bai, H. D. Simon, L.-W. Wang, and K. Wu, *"Adaptive Projection Subspace Dimension for the Thick-Restart Lanczos Method,"* ACM Transactions on Mathematical Software, Vol. 37, 2010.

---

## Citation & License

<!-- Placeholder: citation / BibTeX and license note to be filled in -->
