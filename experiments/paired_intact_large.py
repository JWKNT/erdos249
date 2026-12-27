"""Run python3 -B experiments/paired_intact_large.py with a C++17 compiler."""
from math import factorial, isqrt
from pathlib import Path
from subprocess import check_output, run
from tempfile import TemporaryDirectory

from paired_power import a, check_partner

X, M, N, G = 2**33, 34, 382, 56448
PSTAR, H = 39313, 4*39313
COUNT, TOP = 1183068, 88
GRID, SCALE = 2**15, 2**47


def tables():
    pi = 3141592653589793
    for k in (1, 2, 3):
        den = 10**15*GRID**k
        degree = (32, 4, 2)[k-1]
        common = factorial(degree)*den**degree
        weights = [(-1)**(j//2)*den**(degree-j)*(factorial(degree)//factorial(j))
                   for j in range(degree+1)]
        for index in range(GRID):
            x = index-GRID if k == 1 and index > GRID//2 else index
            angle = 2*pi*x
            pair = [0, 0]
            for j in range(degree, -1, -1):
                pair[j % 2] = angle**2*pair[j % 2]+weights[j]
            yield (pair[0]*SCALE//common, pair[1]*angle*SCALE//common)


def calculate():
    source = Path(__file__).with_suffix(".cpp")
    with TemporaryDirectory() as tmp:
        exe = Path(tmp)/"scan"
        run(["c++", "-std=c++17", "-O3", str(source), "-o", str(exe)], check=True)
        data = "".join(f"{c} {s}\n" for c, s in tables())
        return check_output([str(exe)], input=data, text=True)


def geometry():
    i, j, depth = 21990971246, 21990914798, X+7
    levels, = check_partner(X, depth, i, [j], 2*a(i)+a(i+1))
    assert levels == (8, 6, 10)
    assert G == i-j and G % 192 == 0 and G <= 3*X//40
    assert M == X.bit_length() and M**3 <= PSTAR <= 2*M**3
    assert all(PSTAR % p for p in range(2, isqrt(PSTAR)+1))
    assert all((G+j) % PSTAR for j in range(-3*M, 3*M+1))
    start = 4*((852*X+3999)//4000)
    last = 4*((88*X//100-8-(4*N-1)*H)//4)
    assert (start, last) == (7318624276, 7319018628)
    assert 100*(start+(4*(N+1)-1)*H+8) > 88*X
    assert 3*(last-start+4) == COUNT
    assert 1000*last <= 878*X
    assert 3*H == 471756 and TOP < G < 3*H-TOP
    for n in (start, last+(4*N-1)*H+8):
        d = depth+3*n+2-j
        assert d+3 <= j-1-depth < i-1-depth <= 2*d+2
        assert 85*X <= 100*n <= 88*X
    print("Strict levels, gap, n range, rows", levels, G, start, last, N)
    return start, last


def compare(data):
    # Units of 2^(-47) per coordinate. The total error of any one
    # complex factor is < 10^(-12), including the infinite remainder.
    (length, high, low, square, gap0, gap1, pos0, pos1, neg0, neg1, joint, first,
     smaller, rev0, rev1, both) = map(int, data.split())
    den = N*SCALE**2
    assert 10**12*square > 1000*N*den
    if length == 27:
        assert 10**12*high < 188999**2*N*den
        assert min(gap0, gap1)*10**12 > 50010*den
        assert (smaller, rev0, rev1, both) == (592791, 591958, 591034, 376758)
        assert joint >= 73682
    else:
        assert length == 34
        assert 10**12*high < 187999**2*N*den
        assert 10**12*low > 764001**2*N*den
        assert min(gap0, gap1)*10**12 > 2200010*den
        assert (smaller, rev0, rev1, both) == (0, 1018, 997, 2)
        assert joint >= 1179539
    print("Length, smaller modulus, reversed cosines, both", length, smaller, rev0, rev1, both)
    print("Certified >.05 in either direction, joint positive, first witness",
          pos0, pos1, neg0, neg1, joint, first)


def direct(t, row, ref):
    # Recompute the closest comparison independently using the two smooth primes.
    from paired_band import interval_phi
    from math import gcd

    def column(index, shift):
        start = t+3*index*H+shift
        num = 0
        for z, phi in enumerate(interval_phi(start+1, start+TOP), start+1):
            smooth = z
            for prime in (2, 3):
                if z % prime == 0:
                    smooth -= smooth//prime
            num = 2*num+smooth-(gcd(z, 6) == 1)-phi
        return num

    def diff(index):
        return (column(index+1, G)-column(index+1, 0)
                -column(index, G)+column(index, 0))

    v = diff(2*row)-diff(ref)
    return min(v % 2**TOP, -v % 2**TOP)


def check(data):
    from paired_columns import output

    start, last = geometry()
    exceptional, minimum, singles, short, long = data.strip().splitlines()
    v, row, offset, ref = map(int, minimum.split())
    assert (v, row, offset, ref) == (144812225980699140, 667, 1135639, 0)
    assert (v-24*X)*10**12 > 467*2**TOP
    assert v == direct(3*start-3+offset, row, ref)
    print("Minimum numerator, row, offset, reference", minimum)
    assert exceptional == "test 1458 834168"
    assert singles == "13652752463527549372 1458 834168 0"
    n = start+834168//3
    assert 834168 % 12 == 0 and n <= last
    x = n+1458*H
    assert x == 7548175748
    digits = [[output(M, x+j, G//3, u) for u in (-8, -2, 1, 2, 3)]
              for j in range(9)]
    assert all(y not in (3, 4, 5) for line in digits[:8] for y in line)
    assert digits[8] == [7, 4, 2, 4, 6]
    print("Unique direct check, ninth readings", x, digits[8])
    compare(short)
    compare(long)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to check assertions.")
    check(calculate())
