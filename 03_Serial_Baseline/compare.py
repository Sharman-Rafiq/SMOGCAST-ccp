"""Compare two SmogCast field dumps (final_field_member0_<tier>.bin).

Usage:  python compare.py reference.bin candidate.bin [abs_tol] [rel_tol]

File format: int32 NX, int32 NY, then NX*NY float64 values, row by row (south -> north).
Used in Phase 1 to check reproducibility and, in Phase 2, to compare OpenMP / MPI / CUDA
output against the serial reference.
"""
import struct
import sys


def load(path):
    with open(path, "rb") as f:
        nx, ny = struct.unpack("ii", f.read(8))
        data = struct.unpack(f"{nx * ny}d", f.read(8 * nx * ny))
    return nx, ny, data


def main():
    if len(sys.argv) < 3:
        print(__doc__)
        sys.exit(1)
    abs_tol = float(sys.argv[3]) if len(sys.argv) > 3 else 1e-9
    rel_tol = float(sys.argv[4]) if len(sys.argv) > 4 else 1e-12
    nx1, ny1, a = load(sys.argv[1])
    nx2, ny2, b = load(sys.argv[2])
    if (nx1, ny1) != (nx2, ny2):
        print(f"FAIL: grid sizes differ {nx1}x{ny1} vs {nx2}x{ny2}")
        sys.exit(1)
    max_abs, max_rel, worst = 0.0, 0.0, 0
    flips150 = flips250 = 0
    for k, (x, y) in enumerate(zip(a, b)):
        d = abs(x - y)
        r = d / max(abs(x), 1e-30)
        if d > max_abs:
            max_abs, worst = d, k
        max_rel = max(max_rel, r)
        flips150 += (x > 150) != (y > 150)
        flips250 += (x > 250) != (y > 250)
    ok = max_abs <= abs_tol + rel_tol * max(abs(v) for v in a)
    print(f"grid {nx1}x{ny1}  max|diff| = {max_abs:.3e}  max rel = {max_rel:.3e}  "
          f"worst cell (i={worst % nx1 + 1}, j={worst // nx1 + 1})")
    print(f"threshold flips: 150 -> {flips150} cells, 250 -> {flips250} cells")
    print("PASS" if ok else "FAIL")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
