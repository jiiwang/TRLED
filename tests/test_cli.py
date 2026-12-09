"""Independent end-to-end checks of Matrix Market IO, API use, and saved results."""
import csv
import math
from pathlib import Path
import struct
import subprocess
import sys
import tempfile

binary = str(Path(sys.argv[1]).resolve())


def run(*args, success=True):
    result = subprocess.run([binary, *map(str, args)], text=True, capture_output=True)
    if (result.returncode == 0) != success:
        raise AssertionError(f"exit {result.returncode}\n{result.stdout}\n{result.stderr}")
    return result


with tempfile.TemporaryDirectory(prefix="trled-cli-") as directory:
    root = Path(directory)
    n = 60
    matrix = root / "diagonal.mtx"
    matrix.write_text("%%MatrixMarket matrix coordinate real symmetric\n"
                      f"% known spectrum 1 through {n}\n{n} {n} {n}\n" +
                      "".join(f"{i} {i} {i}\n" for i in range(1, n + 1)))
    values, vectors = root / "result.csv", root / "vectors.bin"
    result = run("--filename", matrix, "--ned", 9, "--ndf", 3,
                 "--maxlan", 24, "--eigenvalues", values, "--eigenvectors", vectors)
    assert "Status: 0 (success)" in result.stdout
    assert "Computed eigenpairs: 9" in result.stdout
    rows = list(csv.DictReader(values.open()))
    assert len(rows) == 9
    raw = struct.unpack(f"={n * 9}d", vectors.read_bytes())
    for k, row in enumerate(rows):
        value = float(row["eigenvalue"])
        assert abs(value - (k + 1)) < 1e-6
        v = raw[k * n:(k + 1) * n]
        residual = math.sqrt(sum(((i + 1 - value) * v[i]) ** 2 for i in range(n)))
        assert abs(residual - float(row["absolute_residual"])) < 1e-11
        assert float(row["relative_residual"]) <= 1e-8
        for j in range(k + 1):
            u = raw[j * n:(j + 1) * n]
            assert abs(sum(a * b for a, b in zip(u, v)) - (j == k)) < 1e-6
    # Symmetric expansion and duplicate coalescing tested through a known spectrum.
    laplacian = root / "laplacian.mtx"
    data = [(i, i, 1) for i in range(1, 41)] * 2
    data += [(i + 1, i, -1) for i in range(1, 40)]
    laplacian.write_text("%%MatrixMarket matrix coordinate integer symmetric\n"
                        f"40 40 {len(data)}\n" +
                        "".join(f"{i} {j} {v}\n" for i, j, v in data))
    run("--filename", laplacian, "--ned", 6, "--ndf", 3, "--maxlan", 24,
        "--eigenvalues", values, "--progress-seconds", 0)
    rows = list(csv.DictReader(values.open()))
    for k, row in enumerate(rows, 1):
        expected = 2 - 2 * math.cos(k * math.pi / 41)
        assert abs(float(row["eigenvalue"]) - expected) < 1e-6
    legacy = root / "legacy.mtx"
    legacy.write_text(f"40 40 {len(data)}\n" +
                      "".join(f"{i} {j} {v}\n" for i, j, v in data))
    run("--filename", legacy, "--ned", 6, "--ndf", 3, "--maxlan", 24,
        "--eigenvalues", values)
    for k, row in enumerate(csv.DictReader(values.open()), 1):
        assert abs(float(row["eigenvalue"]) - (2 - 2 * math.cos(k * math.pi / 41))) < 1e-6
    # A full symmetric general matrix is checked; a nonsymmetric one is rejected.
    general = root / "general.mtx"
    general.write_text("%%MatrixMarket matrix coordinate real general\n10 10 2\n1 2 3\n2 1 3\n")
    run("--filename", general, "--ned", 2, "--ndf", 2, "--dry-run")
    general.write_text("%%MatrixMarket matrix coordinate real general\n10 10 1\n1 2 3\n")
    run("--filename", general, "--ned", 2, "--dry-run", success=False)
    for body in [
        "%%MatrixMarket matrix coordinate real symmetric\n10 10 1\n11 1 1\n",
        "%%MatrixMarket matrix coordinate real symmetric\n10 10 1\n1 1 nan\n",
        "%%MatrixMarket matrix coordinate real symmetric\n10 10 2\n1 1 1\n",
        "%%MatrixMarket matrix coordinate real symmetric\n10 10 1\n1 1 1\n2 2 2\n",
        "%%MatrixMarket matrix coordinate real symmetric\n10 10 2\n1 2 1\n2 1 1\n",
        "%%MatrixMarket matrix coordinate complex symmetric\n10 10 0\n",
        "%%MatrixMarket matrix coordinate real symmetric\n10 11 0\n",
    ]:
        bad = root / "bad.mtx"
        bad.write_text(body)
        run("--filename", bad, "--ned", 2, "--dry-run", success=False)
    pattern = root / "pattern.mtx"
    pattern.write_text("%%MatrixMarket matrix coordinate pattern symmetric\n10 10 2\n1 1\n2 1\n")
    assert "Expanded CSR nonzeros: 3" in run("--filename", pattern, "--ned", 2,
                                             "--dry-run").stdout
    before = matrix.read_bytes()
    run("--filename", matrix, "--ned", 9, "--eigenvalues", root / "." / "diagonal.mtx",
        success=False)
    assert matrix.read_bytes() == before
    hardlink = root / "input-link.mtx"
    hardlink.hardlink_to(matrix)
    run("--filename", matrix, "--ned", 9, "--eigenvalues", hardlink, success=False)
    assert matrix.read_bytes() == before
    alias = root / "parent-alias"
    alias.symlink_to(root, target_is_directory=True)
    absent = root / "new-result"
    run("--filename", matrix, "--ned", 9, "--eigenvalues", absent,
        "--eigenvectors", str(root) + "/./new-result", success=False)
    assert not absent.exists()
    run("--filename", matrix, "--ned", 9, "--eigenvalues", absent,
        "--eigenvectors", alias / "new-result", success=False)
    assert not absent.exists()
    run("--filename", matrix, "--ned", "bad", success=False)
    run("--filename", matrix, "--ned", 9, "--maxlan", 2, "--dry-run", success=False)
    print("CLI TESTS PASSED: known spectra, saved residuals/vectors, symmetry, duplicate entries, malformed input")
