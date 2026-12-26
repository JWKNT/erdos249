"""Upper grid for the five consecutive starts in paired-first-slot.md."""
from fractions import Fraction
from math import factorial

N = 192
SCALE = 10**8
WEIGHTS = (630, 255, 60, 35, 20)


def cosine_upper(index):
    # An upper bound for cos(2*pi*index/(2*N)), in units of 1/SCALE.
    distance = min(index, 2*N-index)
    x = Fraction(314159 * distance, 100000 * N)
    y = sum((-1)**j * x**(2*j) / factorial(2*j) for j in range(7))
    return -((-SCALE*y) // 1)


def main():
    assert sum(WEIGHTS) == 1000
    cos = [cosine_upper(i) for i in range(2*N)]
    first = [WEIGHTS[0]*cos[min(i, N-i)] for i in range(N)]
    best = -10**30
    for angle in range(N):
        tail = [sum(a * cos[2*((2**j*x+(2**j-1)*angle) % N)]
                    for j, a in enumerate(WEIGHTS[1:])) for x in range(N)]
        score = sum(max(tail[x] + first[(x-v) % N] for x in range(N))
                    for v in range(N))
        best = max(best, score)
    curvature = Fraction(WEIGHTS[0], 2) + sum(
        a * (4**j + (2**j-1)**2) for j, a in enumerate(WEIGHTS[1:]))
    upper = Fraction(best, 1000*N*SCALE) + 5*curvature/(1000*N**2)
    assert upper < Fraction(789, 1000)
    print("maximum grid numerator", best)
    print("upper bound including rounding", upper)


if __name__ == "__main__":
    main()
