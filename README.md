# TRLED

TRLED computes the smallest eigenpairs of a sparse real symmetric operator
using thick-restart Lanczos with explicit external deflation. This project
provides the thesis C interface and manages the temporary memory internally.
It includes its own modified serial nuTRLan backend and builds from source;
no adjacent legacy checkout or prebuilt archive is required.

## Build

On macOS, install the Xcode command-line tools and run:

```sh
make -j4
make test
make sanitize
./build/trled_example
```

The default macOS build uses Apple Accelerate. On Linux, install a C compiler,
Make, Python 3, and LP64 BLAS/LAPACK development libraries, then use the same
commands. `LDLIBS` can select another compatible BLAS/LAPACK implementation.
The build produces `build/libtrled.a`, `build/trled`, and `build/trled_example`.
`make install PREFIX=/your/prefix` installs the library, public headers, CLI,
and third-party notices.

The vendored backend has a consistent 64-bit timing ABI. Always use this
repository's headers and library together; the old `libnutrlan.a` is not binary
compatible with these headers.

## Thesis interface

```c
#include "trled.h"

void trled(trl_matvec op, trl_info *info, int ndf,
           int nrow, int mev, double *eval, double *evec,
           int lde, int lwrk, double *wrk);
```

`trl_matvec` has the callback signature printed in the thesis:

```c
void op(const int nrow, const int ncol,
        const double *x, const int ldx,
        double *y, const int ldy, void *mvparam);
```

The callback applies the **original** matrix. TRLED constructs the shifted
operator internally and forwards `info->mvparam` to the callback. Input and
output blocks use column-major storage and the supplied leading dimensions.
The caller owns `eval`, `evec`, and `wrk` and frees them after use.

Initialize a problem with:

```c
trl_info info;
trled_init_info(&info, n, wanted, ndf, 0, 1e-8, 0);
if (info.stat != TRLED_SUCCESS) { /* handle invalid sizes/options */ }
info.mvparam = my_context;
trled(my_operator, &info, ndf, n, wanted,
      values, vectors, n, wanted, residuals);
if (info.stat == TRLED_SUCCESS && info.nec == wanted) {
    /* residuals[i] / info.anrm is the checked relative residual. */
}
```

See `examples/diagonal.c` for allocation and error handling, and
`include/trled.h` for the full contract. The supported mode is serial, real
symmetric, smallest eigenpairs, with dimension at least 10. Distributed,
largest/interior, s-step, and checkpoint continuation modes are rejected.

`info.ned` is the total target. `ndf` is the nominal number of batches, using
`ceil(ned/ndf)` as the initial target per batch. Successful calls return exactly
the requested count, in ascending order, with original-operator residuals.
The norm estimate from the first solve is used to normalize residuals.

Additional small deflated solves check for lower unrepresented pairs. These
request at most three pairs and use a basis of at most 64 vectors. The large
batch workspace is released before allocating this probe workspace. Thus
`ndf=2` does **not** promise exactly two backend calls. These checks rely on the
backend returning its smallest Ritz pairs; they are not a spectral certificate.

## Matrix files and CLI

The CLI accepts Matrix Market coordinate real/integer/pattern matrices.
Symmetric files must contain a single triangle. Full `general` matrices are
accepted only when their values are symmetric after duplicate entries are
summed. Complex, nonsymmetric, malformed, and nonfinite inputs are rejected.

The legacy headerless format used by the local Si34H36 experiments is also
accepted: the first data line is `nrow ncol nnz`, followed by a single triangle
of 1-based `row column value` entries. The CLI reports which format it read.

Check the matrix and configuration without starting an eigensolve:

```sh
./build/trled --filename /path/to/Si34H36.mtx --ned 9756 --ndf 2 --dry-run
```

To solve and retain logs/results:

```sh
mkdir -p TEST/output/si34h36-example
./build/trled --filename /path/to/Si34H36.mtx --ned 9756 --ndf 2 \
  --eigenvalues TEST/output/si34h36-example/eigenvalues.csv \
  > TEST/output/si34h36-example/output.log \
  2> TEST/output/si34h36-example/error.log
```

The example command starts a substantial calculation. It is not part of the
test suite. `--maxlan` is an **absolute basis dimension**, rather than the
multiplier accepted by the legacy experimental driver. `--maxmv` controls the
total backend operator budget; there is no wall-time timeout.

The CLI flushes stdout by line and reports original-operator applications
every 60 seconds by default (`--progress-seconds`). These counts include
residual checks and do not measure convergence percentage. `--eigenvalues`
writes CSV with full-precision eigenvalues and both residual measures. Optional
`--eigenvectors FILE` writes native-endian binary doubles, column-major, with
`nrow * computed_count` elements. Dimensions, status, and timings are in the log.
Partial results are labeled by the nonzero solver status and exit code.

## Memory and timing

The interface reuses residual scratch and deflation coefficients; it releases
all its internal buffers on success and failure. It does not allocate a dense
global Gram matrix. The backend checks allocation failures before initializing
its workspace and rejects unsupported integer-size products before allocation.
Avoidable whole-basis initialization and the former full-batch final probe have
been removed. Output eigenvectors still require `8*nrow*ned` bytes; batching
does not eliminate their storage or guarantee that every target fits in RAM.

The CLI's `Solve wall time` is end-to-end monotonic elapsed time for the API
call. Backend kernel times also use monotonic wall time but exclude adapter
checks, so they need not sum to the end-to-end total. They are not CPU time
summed across BLAS threads. See `docs/backend_notes.txt` for backend changes.

The prior 35 h 37 min Si34H36 result belongs to the separate legacy
`TRLED-memory-fixed` driver. It is **not** a performance measurement of this
new API. This project has numerical/API, IO, sanitizer, and leak checks; no
full 10% Si34H36 eigensolve is claimed for this implementation.

## Provenance

The adapter derives from the separately developed `TRLED_interface` project.
The original experimental driver is not called or copied into the solver.
The real serial nuTRLan source was copied from the legacy TRLED project and
modified as described in `NOTICE` and `docs/backend_notes.txt`. Its license and
source notices remain under `vendor/nutrlan/`. Matrix datasets, old experiment
logs, build artifacts, and credentials are not included in this repository.
