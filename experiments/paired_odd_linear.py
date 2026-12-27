"""Exact checks of the two polynomial phases in paired-odd-linear.md, Section 2."""


def valuation(n):
    assert n
    return (n & -n).bit_length() - 1


def log_term(z, degree, modulus):
    """Signed term of log(1+z), for z divisible by four."""
    twos = valuation(degree)
    power = pow(z, degree, modulus << twos)
    assert power % (1 << twos) == 0
    term = (power >> twos) * pow(degree >> twos, -1, modulus)
    return (term if degree % 2 else -term) % modulus


def unit_log(unit, modulus):
    assert unit % 4 == 1
    # All later terms vanish as 2*l - v_2(l) >= l.
    return sum(log_term(unit-1, l, modulus)
               for l in range(1, modulus.bit_length())) % modulus


def check():
    count = 0
    for j in (192, 224, 256):
        modulus = 1 << j
        log5 = unit_log(5, modulus)
        assert valuation(log5) == 2
        for exponent in range(64):
            assert unit_log(pow(5, exponent, modulus), modulus) == exponent * log5 % modulus
        for r in (3, 5, 7):
            for shift in (None, 5, 8, 13):
                s = 0 if shift is None else shift-4
                t = (2 * (j-s)) // (2*r+1)
                assert (r+1)*t - (r+1).bit_length() > j-s
                for a, n0, d in ((1, 17, 1), (17, 1, 11), (3, 27, 7)):
                    factors = [a] if shift is None else [a, a+(1 << shift)]
                    coeffs = [0] * r
                    for sign, factor in zip((1, -1), factors):
                        base = (factor*n0-1) // 16
                        assert 16*base == factor*n0-1 and base % 2
                        u = factor*d * pow(base, -1, modulus) % modulus
                        for l in range(1, r+1):
                            coeffs[l-1] += sign * log_term(u << t, l, modulus)
                    assert valuation(coeffs[-1] % modulus) == s + r*t
                    for z in (-12345, -3, 0, 1, 2, 7, 4567):
                        n = n0 + (d*z << (4+t))
                        ratio = 1
                        for sign, factor in zip((1, -1), factors):
                            unit = ((factor*n-1)//16) * pow((factor*n0-1)//16, -1, modulus)
                            ratio = ratio * pow(unit, sign, modulus) % modulus
                        predicted = sum(c*z**l for l, c in enumerate(coeffs, 1))
                        assert unit_log(ratio, modulus) == predicted % modulus
                        count += 1
    print("prime-phase identities", count, "known powers", 3 * 64)


if __name__ == "__main__":
    check()
