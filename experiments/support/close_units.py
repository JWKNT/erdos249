"""Lower-bound the mass of a triangular weight in the actual tail limit."""
from fractions import Fraction
from quadratic import SCALE, floor, measure, tail_bounds, variance_bound


def main():
    center, width = Fraction(73, 100), Fraction(9, 100)
    bounds = list(tail_bounds())

    def excess(t):
        z = t * SCALE
        assert z.denominator == 1
        energy, mass, upper = measure(bounds, int(z))
        return energy - t * mass, upper

    left, right = (excess(t)[0] for t in (center - width, center + width))
    middle = excess(center)[1] + Fraction(27, 8) * variance_bound() / center
    weight = (left + right - 2 * middle) / width
    residual = width / Fraction(39, 100)
    trim = Fraction(1, 1000)
    pairs = (weight - residual - trim) / 2
    for name, value in [("tent mass", weight), ("pair fraction", pairs)]:
        print(name, ">=", floor(value * 10**9), "/ 10^9")
    assert weight > Fraction(23625, 100000)
    assert pairs > Fraction(1, 500)


if __name__ == "__main__":
    main()
