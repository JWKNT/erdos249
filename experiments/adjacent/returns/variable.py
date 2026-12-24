"""Two finite illustrations of chen-variable.md. No third-party modules.

Every primality claim is verified by trial division or full factorization
of p-1 with an order check. SPLITS contains untrusted small divisors to
speed up verification. The auxiliary primes have v2(z_i-1) = 2, 1, 1
instead of the asymptotic choice 3, 3, 3. In both cases 4 exactly
divides A and H.
"""
from functools import lru_cache
from math import gcd, prod


@lru_cache(None)
def factors(n):
    """Return a tuple of certified prime factors, with multiplicity."""
    assert n > 0
    if n == 1:
        return ()
    for p in range(2, 1001):
        if p*p > n:
            return (n,)
        if n % p == 0:
            return (p,) + factors(n // p)
    if n in SPLITS:
        p = SPLITS[n]
        assert 1 < p < n and n % p == 0
        return factors(p) + factors(n // p)
    # For each prime r | n, the witness has order n-1 modulo r.
    # Indeed the order divides n-1, and fails to divide (n-1)/p
    # for every prime p | n-1. Consequently r >= n.
    ps = factors(n - 1)
    assert prod(ps) == n - 1
    for w in range(2, 1000):
        if pow(w, n - 1, n) == 1 and all(
            gcd(pow(w, (n - 1) // p, n) - 1, n) == 1 for p in set(ps)
        ):
            return (n,)
    raise ValueError(f"Missing split or order witness for {n}")


def phi(n):
    r = n
    for p in set(factors(n)):
        r = (r // p) * (p - 1)
    return r


def a(n):
    return phi(n) // 2


def level(n):
    assert n != 0
    return (n & -n).bit_length()


def block(c, d, zs, t, p, q):
    assert c % 2 and d % 4 == 2 and gcd(c, d) == 1
    assert all(factors(x) == (x,) for x in (*zs, t, p, q))
    assert sorted(set((*zs, t, q))) == [*zs, t, q]
    n = c*p
    G = gcd(phi(c), phi(d))
    C, D = phi(c) // G, phi(d) // G
    assert C % 2 == D % 2 == 1
    assert gcd(C, c) == gcd(D, d) == 1
    u = d*prod(zs)
    b = D*prod(z - 1 for z in zs)
    assert n + 1 == u*t*q
    assert gcd(2*C*u, c*b) == 4
    A = 2*C*u + c*b
    H = A*t - c*b
    T = 2*C*(p-1) + b*(t-1)*(q-1)
    assert A % 8 == H % 8 == 4
    assert H*p == u*t*(T+2*C) + b*(t-1)*(u*t-1)
    assert H*q == c*(T+2*C+b*(t-1)) + 2*C
    assert 2*a(n) == G*C*(p-1) and 2*a(n+1) == G*b*(t-1)*(q-1)
    assert G*T == 2*(2*a(n)+a(n+1))
    numerator = c*A*2*C + A*2*C - 2*C*u*b*c
    assert c*A // gcd(c*A, numerator) == c*A // 4
    assert A*H*q == c*A*T + numerator + c*b*H
    return n, G, C, D, T, H, c*A, numerator


def check(left, right, K, levels, terms):
    n, G, C, D, T, H, den, num = block(*left)
    v, g, c, d, t, h, den2, num2 = block(*right)
    assert G == g and (C, D) != (c, d) and T == t and n > v
    assert max(H, h) < min(*left[-2:], *right[-2:])
    det = num*den2 - num2*den
    assert det and det % gcd(H, h) == 0
    i, j = n-1-K, v-1-K
    assert K+5 <= j < i <= 2*K+2
    assert (a(i)-a(j)) % 2 == 1
    delta = a(n)-a(v)
    assert delta and a(n+1)-a(v+1) == -2*delta
    m = max(levels)
    assert m < K
    b = sum((a(n-u)-a(v-u)) << (u-1) for u in range(1, m+1))
    assert tuple(map(level, (b, 2*b+delta, 4*b))) == levels
    assert levels[0] > levels[1] and levels[2] == levels[0]+2
    # Each omitted nonnegative tail is bounded by
    # (n+1+terms+2)/2^(terms+1). Prove their difference cannot
    # cancel the finite part, which has denominator 2^terms.
    val = sum((a(n+1+u)-a(v+1+u)) << (terms-u)
              for u in range(1, terms+1))
    assert 2*abs(val) > n+1+terms+2
    print(f"n={n} v={v} K={K} G={G} W={G*T//2} "
          f"increments=({delta},{-2*delta}) levels={levels}")


SPLITS = {
    86309627: 1709,
    88614167: 5879,
    104820041: 3967,
    122875063: 6959,
    173558233: 2381,
    179111483: 5077,
    199030397: 7243,
    677219579: 2287,
    1071699763: 5081,
    1186521421: 1129,
    1334310749: 33587,
    1417750847: 2887,
    9987134627: 17761,
    11577287263: 3511,
    12798827773: 1531,
    21375112037: 95311,
    22868933149: 1733,
    30415592923: 4817,
    34895057507: 137869,
    35235574397: 35153,
    66334329959: 166823,
    144129538139: 49711,
    230866389379: 97549,
    309449756533: 397379,
    843490119383: 67777,
    1068368167597: 162359,
    2083884878051: 13411,
    2394509033737: 5711,
    3107711239777: 51563,
    4272154437029: 104323,
    6556929910627: 95581,
    7432051930159: 967493,
    9006063425921: 383813,
    10694097637739: 128939,
    12283501786043: 1061,
    13048511707331: 44917,
    13474493031029: 25343,
    19814293361561: 2591,
    22513072900289: 1061,
    23876000145329: 1117,
    32062057338013: 4903,
    35758638532703: 2775247,
    84692226930601: 467629,
    127180867877801: 11156881,
    137984160337789: 14879,
    193739589761437: 112223,
    318635299272071: 9043,
    361231063539823: 42169,
    509422549400333: 13176341,
    803515372686599: 1801,
    897737605464373: 5099,
    1057806245981281: 17705917,
    1206854050478723: 343423,
    1265194675308007: 19073,
    1706310914726461: 44087,
    2387016773716859: 6703,
    3196163116187983: 16066691,
    3268972391536759: 812057,
    4338816555362873: 124339,
    4914904777866649: 1953569,
    9103961105308799: 2131,
    15123275384677847: 100058113,
    17846860023929663: 17562521,
    37237159420312381: 1511,
    43654140585672937: 477221,
    47415604014215473: 2393,
    55409015997770497: 244217,
    57145305725284327: 130043,
    72088208274710113: 3432137,
    116797703827425779: 59385217,
    160979186235803477: 24551,
    261283894364683339: 19391,
    493842214301902913: 2549,
    714765510901158263: 212856551,
    1049715149667610133: 3253,
    1153199403498906287: 128047,
    1459100110256294491: 8105081,
    2210785026319814783: 17383,
    2620113669243993947: 240859,
    2952337232533755271: 2791,
    4919375139270693641: 51361,
    5376093108320767277: 5809201,
    10806401832001544413: 1187,
    12149521481747871769: 17137181,
    20858855877266059417: 1061,
    22676084165545409461: 17923,
    23753554243907063581: 13921,
    33019561153338052373: 10331,
    90931574839956727771: 2083,
    96993679829287176289: 29671,
    108777958687051038829: 2897,
    201655177043600248421: 46477,
    529056435432475507031: 7773112891,
    554249599024498150223: 366851,
    564634495722080695579: 2161,
    868668454957047223967: 1759,
    1168514995872518531821: 5519,
    1454905197439307644337: 2855989,
    1613241416348801987369: 5036252747,
    1939873596585743525783: 41147773,
    2258537982888322782313: 126551,
    2823172478610403477891: 1277,
    2823172478610403477897: 3217,
    3764229971480537970527: 42569,
    3879747193171487051563: 328545401,
    3879747193171487051567: 126797053,
    3879747193171487051569: 2659,
    5819620789757230577353: 101839,
    11292689914441613911567: 14767,
    11292689914441613911579: 93262247369,
    11639241579514461154691: 10093,
    11639241579514461154699: 5271041,
}


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to enable verification.")
    check((7, 6, (29, 47), 59, 689630885987843, 10004966201),
          (11, 14, (13, 19), 23, 408062547938351, 56437347893),
          1839626240705741, (7, 6, 9), 3)
    check((11, 38, (37, 43, 47), 71, 1058112870864951014063, 57691881050239),
          (23, 22, (29, 31, 43), 67, 490986518019200604851, 198185452315243),
          4628151604279349963765, (8, 7, 10), 14)
