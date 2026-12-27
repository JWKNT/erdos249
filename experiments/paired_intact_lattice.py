"""Finite scan and lattice checks for paired-intact-scan.md. Run with python3 -B."""
from bisect import bisect_left, insort
from math import factorial, gcd, isqrt

from paired_band import interval_phi
from paired_disjoint import H, N, PAIRS, PI, a, check_partner, value

TOP, UNIT, SAMPLE = 80, 1 << 80, 4096
M, CENTER, PARTNER, DEPTH = PAIRS[-1]
X, G = 1 << (M-1), CENTER-PARTNER
START = 4*((852*X+3999)//4000)
LAST = 4*(min(878*X//1000, 88*X//100-(4*N-1)*H-8)//4)
COUNT = 3*(LAST-START+4)
T0, STEP = 3*START-3, 3*H
LENGTHS = (19, 22, M, TOP)


def geometry():
    check_partner(X, DEPTH, CENTER, [PARTNER], 2*a(CENTER)+a(CENTER+1))
    assert COUNT == 137676 and (X, G, STEP, N, TOP) == (2**22, 3684, 420, 128, 80)
    assert G % 12 == H % 4 == STEP % PI == 0 and 0 < G <= 3*X//40
    assert 852*X <= 1000*START and 1000*(START+4*((COUNT-1)//12)) <= 878*X
    offsets = []
    for j in [0, 1, 2, *range(2*N, 4*N)]:
        offsets.extend((STEP*j, STEP*j+G))
        for x in (START+j*H, START+j*H+4*((COUNT-1)//12)+8):
            assert 85*X <= 100*x <= 88*X
            depth = DEPTH+3*x+2-PARTNER
            assert depth+3 <= PARTNER-1-DEPTH < CENTER-1-DEPTH <= 2*depth+2
    offsets.sort()
    assert min(y-x for x, y in zip(offsets, offsets[1:])) == 96 >= TOP
    assert T0+COUNT+max(offsets)+TOP+2 < 3*X


def labels():
    # Every listed phase is in units of 2**(-TOP).
    end = COUNT+(4*N-1)*STEP
    totients = interval_phi(T0+1, T0+end+TOP+G)
    vals = [0]
    for j, totient in enumerate(totients, start=T0+1):
        smooth = j
        for p in (2, 3, 5, 7):
            if j % p == 0:
                smooth -= smooth//p
        vals.append(smooth-(gcd(j, PI) == 1)-totient)
    for j in range(1, len(vals), 4001):
        assert vals[j] == value(T0+j)
    # Unit signed totient phase reconstructed at offset j0=0.
    def affine(x):
        v = x
        for p in (2, 3, 5, 7):
            if x % p == 0:
                v -= v//p
        return v-(gcd(x, PI) == 1)

    def recovered(j):
        return affine(T0+j)-vals[j]

    smallest = min((dist(sum((recovered(t+j+G)-recovered(t+j)) << (TOP-j)
                             for j in range(1, TOP+1))), t)
                   for t in range(0, end, 12))
    print("Single starts and least grid distance", end//12, smallest)
    assert (smallest[0]-6*X)*10**7 > 65*UNIT
    assert smallest[0]-6*X > (14 << (TOP-22))
    gap = [v-u for u, v in zip(vals, vals[G:])]
    out = {}
    for k in LENGTHS:
        z = sum(gap[j] << (TOP-j) for j in range(1, k+1))
        table = []
        for t in range(end):
            table.append(z % UNIT)
            z = 2*z-UNIT*gap[t+1]+(gap[t+k+1] << (TOP-k))
        out[k] = [(y-x) % UNIT for x, y in zip(table, table[STEP:])]
        assert all(x % (1 << (TOP+1-k)) == 0 for x in out[k])
    return out


def rank(columns):
    basis = {}
    for z in columns:
        while z:
            k = z.bit_length()
            if k not in basis:
                basis[k] = z
                break
            z ^= basis[k]
    return len(basis)


def lattice(out, length, width):
    # Pivot rows for the two cutoffs. Subtract the column of the first start.
    b = M-length
    pivots = []
    for t in range(SAMPLE-width+1):
        bits = 0
        for j in range(width):
            x = t+j
            u = out[M][x]
            v = out[M][x+STEP]
            y = out[length][x+2*N*STEP]
            block = (v-u) >> (TOP+1-M) & 1
            block = 2*block+((y-u) >> (TOP+1-M) & 1)
            for r in range(N, 2*N):
                a0 = x+2*r*STEP
                block = 2*block+((out[M][a0]-u) >> (TOP+1-M) & 1)
            for r in range(N+1, 2*N):
                delta = out[length][x+2*r*STEP]-y
                if j < b:
                    block = 2*block+((delta >> (TOP+1-length)) & 1)
                else:
                    old = out[M][x-b+2*r*STEP]-out[M][x-b+2*N*STEP]
                    assert (delta-(old << b)) % UNIT == 0
            size = N+2+(N-1 if j < b else 0)
            bits = (bits << size) | block
        pivots.append(bits)
    actual = rank(u ^ pivots[0] for u in pivots)
    units, scaled = (N+2)*width, (N-1)*min(b, width)
    print("L width units scaled rank", length, width, units, scaled, actual)
    assert actual == units+scaled


def dist(v):
    return min(v % UNIT, -v % UNIT)


def pointwise(full):
    minimum = UNIT
    location = None
    # At offset zero this covers two remote pairs with no forbidden output.
    width = 4*(14 << (TOP-28))+24*X
    cluster = 0
    for base in range(2*STEP):
        terms = sorted(full[base+2*N*STEP:base+4*N*STEP:2*STEP])
        for t in range(base, COUNT, 2*STEP):
            if t > base:
                terms.pop(bisect_left(terms, full[t+(2*N-2)*STEP]))
                insort(terms, full[t+(4*N-2)*STEP])
            for i in (0, 1):
                ref = full[t+i*STEP]
                j = bisect_left(terms, ref)
                best = min(dist(terms[v]-ref) for v in (j-1, j % N))
                if best < minimum:
                    minimum, location = best, (t, i)
            if t % 12 == 0:
                twice = terms+[UNIT+y for y in terms]
                for j in range(N):
                    while twice[j+cluster]-terms[j] <= width:
                        cluster += 1
    assert (minimum-24*X)*10**10 > 523*UNIT
    assert cluster == 1
    print("Minimum in grid units, location, largest cluster", minimum, location, cluster)


def separation(out, k, i):
    hits = observed = omitted = 0
    for t in range(SAMPLE):
        ref = t+i*STEP
        a = b = 0
        for r in range(N, 2*N):
            remote = t+2*r*STEP
            actual = out[k][remote]-out[M][ref]
            full = out[TOP][remote]-out[TOP][ref]
            a += 8*dist(actual)**2
            b += 20*min(UNIT//2, dist(actual-full)+24*X)**2
        hits += a > b
        observed += a
        omitted += b
    scale = SAMPLE*N*UNIT**2
    print("K i separated upper lower", k, i, hits,
          1000-1000*observed//scale, 1000+(-1000*omitted//scale))
    assert hits == (4095 if (k, i) == (23, 0) else 4094)


SCALE, GRID = 10**6, 1 << 15


def circle_table():
    # Use 355/113 for pi. Taylor through degree 17 on [-pi, pi].
    den = 113*GRID
    table = []
    for j in range(GRID//2+1):
        num = 710*j
        poly = sum((-1)**(l//2)*(factorial(16)//factorial(l))*
                   num**l*den**(16-l) for l in range(0, 17, 2))
        table.append((poly*SCALE)//(den**16*factorial(16)))
    table += table[-2:0:-1]
    return table


def scan(out, k, table):
    def components(phase):
        j = (phase % UNIT)//(UNIT//GRID)
        return table[j], table[GRID//4-j]

    def row(t):
        c, s = components(out[k][t])
        u, v = components(out[k][t]-out[TOP][t])
        return c, s, u, v

    upper = 0
    lower = SCALE
    gap = [2*SCALE]*2
    nseen = 0
    for base in range(2*STEP):
        # Sliding sum of N remote phases on each residue class.
        block = [row(t) for t in range(base+2*N*STEP, COUNT+(4*N-2)*STEP, 2*STEP)]
        c, s, u, v = map(sum, zip(*block[:N]))
        for j, t in enumerate(range(base, COUNT, 2*STEP)):
            if j:
                outgoing = block[j-1]
                incoming = block[j+N-1]
                c, s, u, v = [x+y-z for x, y, z in zip((c, s, u, v), incoming, outgoing)]
            nseen += 1
            upper = max(upper, (isqrt(c*c+s*s)+N)//N+400)
            lower = min(lower, isqrt(u*u+v*v)//N-400)
            for i in (0, 1):
                ref = t+i*STEP
                a, b = components(out[M][ref])
                f, g = components(out[M][ref]-out[TOP][ref])
                diff = (u*f+v*g-c*a-s*b)//(N*SCALE)
                gap[i] = min(gap[i], diff-2000)
    print("K starts modulus-upper modulus-lower cosine-gaps", k, nseen, upper, lower, *gap)
    assert nseen == COUNT
    assert upper < {22: 247000, 23: 264000}[k]
    assert lower > {22: 739000, 23: 927000}[k]
    assert min(gap) > 100000


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to check assertions.")
    geometry()
    data = labels()
    pointwise(data[TOP])
    roots = circle_table()
    for length in [22, M]:
        scan(data, length, roots)
        for reference in (0, 1):
            separation(data, length, reference)
    for length in [19, 22]:
        lattice(data, length, 7)
