"""Verify the uniform probability bounds in paired-intact-late-tail.md."""

from fractions import Fraction

MESH = 10_000
SCALE = 10**75
# First column equals 100000 d_* = 200000 b.
BOUNDS = (
    (13600, "3.30e-4"),
    (13500, "2.68e-4"),
    (13000, "8.65e-5"),
    (12500, "2.45e-5"),
    (12000, "5.93e-6"),
    (11400, "8.57e-7"),
    (11310, "6.26e-7"),
    (11210, "4.37e-7"),
    (11000, "2.19e-7"),
    (10000, "5.77e-9"),
    (9000, "5.32e-11"),
    (8000, "1.10e-13"),
    (7000, "2.45e-17"),
    (6010, "1.98e-22"),
    (5910, "4.66e-23"),
    (5575, "2.35e-25"),
    (5000, "3.72e-30"),
    (4000, "1.98e-42"),
)


def ceildiv(x, y):
    return (x + y - 1) // y


def dickman_upper():
    """Upper bounds for SCALE times Dickman(j/MESH) through 51."""
    values = [SCALE] * (MESH + 1)
    window = MESH * SCALE
    for j in range(MESH + 1, 51 * MESH + 1):
        values.append(ceildiv(window, j))
        window += values[j] - values[j - MESH]
    return values


def upper_bound(c, values):
    # Multiply s by 200000. The .144270 bound is part of its definition.
    s = 199800 - 2 * max(40000, 28854 + c) - 4 * c
    start = s * MESH // c
    split = 171000 * MESH // c - 2 * MESH
    end = ceildiv(200000 * MESH, c)
    atom = split + 2 * MESH
    assert 0 < start < split < atom < end < len(values)
    total = (57 * sum(values[start:split]) +
             100 * sum(values[split:end]) +
             100 * MESH * values[atom])
    return Fraction(total, 100 * MESH * SCALE)


if __name__ == "__main__":
    dickman = dickman_upper()
    for cutoff, bound in BOUNDS:
        assert upper_bound(cutoff, dickman) < Fraction(bound)
        print(f"Verified d_* = 0.{cutoff:05d} with bound {bound}")
