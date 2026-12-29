"""Exact anchor bounds for middle deletions with an exceptional mass."""

from fractions import Fraction as Q
from math import factorial


def sine(w, order):
    return sum(
        (-1) ** k * w ** (2 * k + 1) / factorial(2 * k + 1)
        for k in range((order + 1) // 2)
    )


def cosine(w, order):
    return sum(
        (-1) ** k * w ** (2 * k) / factorial(2 * k) for k in range(order // 2 + 1)
    )


def exponential(v, order):
    return sum(v**j / factorial(j) for j in range(order + 1))


def arctangent(v, order):
    return sum((-1) ** k * v ** (2 * k + 1) / (2 * k + 1) for k in range(order + 1))


lo, hi = Q(".91377725"), Q(".91377726")
plo, phi = Q("3.14159265"), Q("3.14159266")
l2lo = sum(Q(2, (2 * k + 1) * 3 ** (2 * k + 1)) for k in range(12))
l2hi = l2lo + Q(9, 4 * 25 * 3**25)
assert lo < exponential(-1 / (16 * l2lo), 11)
assert hi > exponential(-1 / (16 * l2hi), 10)
assert plo < 16 * arctangent(Q(1, 5), 9) - 4 * arctangent(Q(1, 239), 4)
assert phi > 16 * arctangent(Q(1, 5), 10) - 4 * arctangent(Q(1, 239), 3)
assert 3 * Q("1.73205081") / (2 * plo) < Q(".827")
assert Q("1.73205081") ** 2 > 3


def check(row):
    eps, b, margin, x, y, expected = map(Q, row)
    assert lo**2 - b > margin
    assert min(b, Q(".83097")) > Q(".827") + Q(".173") * eps
    assert cosine(Q(".6"), 12) < b
    assert 2 * b**2 > 1 + eps
    al, ah = (eps / hi, eps / lo)
    cl, ch = (lo**2, hi**2)
    hl = plo * (1 - 2 * ah) / (2 * (1 - ah))
    hh = phi * (1 - 2 * al) / (2 * (1 - al))
    assert 0 < x <= y < Q(".6") < hl < hh < Q("1.6")

    def term(t, right):
        vl, vh = hl - t, hh - t
        assert 0 < vl <= vh < plo / 2
        sl, sh = sine(t, 15), sine(t, 13)
        co, cp = cosine(t, 14), cosine(t, 12)
        f = b / (2 * cp) + cl * (1 - ah) / (2 * phi) * (vl - sine(vl, 13))
        dl = b * sl / (2 * cp**2) - ch * (1 - al) / (2 * plo) * (1 - cosine(vh, 14))
        dh = b * sh / (2 * co**2) - cl * (1 - ah) / (2 * phi) * (1 - cosine(vl, 12))
        if right:
            f -= (1 - lo) * 2 * (2 * t + sh + cp) / (3 * plo)
            dl -= (1 - lo) * 2 * (2 + cp - sl) / (3 * plo)
            dh -= (1 - hi) * 2 * (2 + co - sh) / (3 * phi)
        assert -Q(".0001") < dl <= dh < Q(".0001")
        return f

    lower = term(x, False) + term(y, True) - hi - 2 * Q(".0001") ** 2 / b
    assert lower > expected
    print("exception", row[0], "threshold", row[1], "gap >", row[-1])


def dickman():
    """Use monotonicity on mesh 1/n and round outwards."""
    n, scale = 100000, 10**12
    low = [scale] * (n + 1)
    high = low.copy()
    for i in range(n + 1, 1000 * n // 201 + 1):
        low.append(max(0, low[-1] - (high[i - n - 1] + i - 2) // (i - 1)))
        high.append(high[-1] - low[i - n] // i)
    assert high[100 * n // 22] == 1222866184
    assert Q(high[100 * n // 22], scale) < Q(".002")
    assert Q(high[-1], scale) < Q(".0007")
    print(
        "Dickman upper numerators at 100/22 and 1000/201 over",
        scale,
        "are",
        high[100 * n // 22],
        high[-1],
    )


if __name__ == "__main__":
    dickman()
    check((".002", ".8278", ".00718", ".2340", ".3114", ".00049"))
    check((".0007", ".8272", ".00778", ".2348", ".3121", ".00042"))
