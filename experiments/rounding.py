"""Exact odd heights with a strict rounding gap. Standard Python 3."""
from fractions import Fraction
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from certificate import totients


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def cross(u, v):
    a, b, c = u
    x, y, z = v
    return (b*z-c*y, c*x-a*z, a*y-b*x)


def best_score(u, weights, cap):
    """Package-merge with runs of identical weights, including negative ones."""
    need = u + cap*((1 << len(weights))-1)
    assert cap > 0 and 0 <= need <= 2*cap*((1 << len(weights))-1)
    score = -cap*sum(weights)
    runs = []
    peak = 0
    for i, w in enumerate(weights):
        # Add 2*cap coins of denomination 2**i.
        j = next((j for j, (s, _) in enumerate(runs) if s <= w), len(runs))
        runs.insert(j, (w, 2*cap))
        out = []

        def append(s, count):
            if count:
                if out and out[-1][0] == s:
                    out[-1] = (s, out[-1][1]+count)
                else:
                    out.append((s, count))

        forced = need & 1
        need //= 2
        pending = None
        for s, count in runs:
            if forced:
                score += s
                count -= 1
                forced = 0
            elif pending is not None:
                append(pending+s, 1)
                count -= 1
                pending = None
            append(2*s, count//2)
            if count & 1:
                pending = s
        runs = out
        assert len(runs) <= 4*(i+1)
        peak = max(peak, len(runs))
    for s, count in runs:
        take = min(count, need)
        score += s*take
        need -= take
    assert need == 0
    return score, peak


def rectangle(k, w, z, cap):
    """All (U,A,B) in the first two strips, up to simultaneous sign."""
    top, _, last = z[-1]
    f = sum(t[0] for t in z)
    g = sum(abs(top*t[2]-last*t[0]) for t in z)
    assert g > 0
    x = (g, -f*(top*w+last))
    y = (0, (f*top) << k)
    # Gauss reduction by unimodular operations in the scaled rectangle.
    while True:
        if dot(x, x) > dot(y, y):
            x, y = y, x
        size = dot(x, x)
        if 2*abs(dot(x, y)) <= size:
            break
        q = (2*dot(x, y)+size)//(2*size)
        y = (y[0]-q*x[0], y[1]-q*x[1])
    det = abs(x[0]*y[1]-x[1]*y[0])
    assert det == g*((f*top) << k)
    radius = cap*f*g
    r = radius*(abs(y[0])+abs(y[1]))//det
    s = radius*(abs(x[0])+abs(x[1]))//det
    for i in range(-r, r+1):
        for j in range(-s, s+1):
            p, q = i*x[0]+j*y[0], i*x[1]+j*y[1]
            if p < 0 or (not p and q <= 0) or max(p, abs(q)) > radius:
                continue
            u, rem = divmod(p, g)
            assert not rem
            b, rem = divmod(q+u*f*last, f*top)
            assert not rem
            a, rem = divmod(b+u*w, 1 << k)
            assert not rem
            yield u, a, b


def verify(k, h, cap, i, j, changes):
    phi = totients(2*k+2+h)
    a = [x//2 for x in phi[k+3:]]
    w = 0
    for x in a[1:k+1]:
        w = 2*w+x
    z = [(1, 0, 0)]
    for l in range(1, h):
        u, b, c = z[-1]
        z.append((2*u, 2*b+a[l], 2*c+a[k+l]))
    normal = cross(z[i], z[j])
    weights = [dot(normal, t) for t in z]
    width = sum(map(abs, weights))
    assert width and {l for l, x in enumerate(weights) if not x} == {i, j}
    # Check uniqueness even on a larger real box, rounding outwards.
    den = 10 if k == 256 else 2
    enlarged = cap+(cap+den-1)//den
    feasible = [v for v in rectangle(k, w, z, enlarged)
                if (a[0]*v[0]+v[1]) % 2 and abs(dot(v, normal)) <= enlarged*width]
    assert len(feasible) == 1
    v, = feasible
    target = dot(normal, v)
    if target < 0:
        weights, target = [-x for x in weights], -target
    r = Fraction(target, width)
    assert cap-1 < r <= cap
    best, peak = best_score(v[0], weights, cap)
    assert best < target

    # Exact real lift. Work with width times the digits until rounding.
    y = [target*((x > 0)-(x < 0)) for x in weights]
    residual = [width*b-dot(y, col) for b, col in zip(v, zip(*z))]
    norm = dot(normal, normal)
    y = [x*norm for x in y]
    y[i] = dot(cross(residual, z[j]), normal)
    y[j] = dot(cross(z[i], residual), normal)
    unit = width*norm
    assert max(map(abs, y)) == target*norm
    assert all(dot(y, col) == unit*b for col, b in zip(zip(*z), v))

    # Round suffix sums, then use the listed unit adjustments.
    c = [0]*(h+1)
    for l in range(h-1, -1, -1):
        c[l] = y[l]+2*c[l+1]
    assert c[0] == unit*v[0]
    c = [round(Fraction(x, unit)) for x in c]
    for l, delta in changes:
        assert 0 < l < h and abs(delta) == 1
        c[l] += delta
    witness = [c[l]-2*c[l+1] for l in range(h)]
    assert max(map(abs, witness)) == cap+1
    assert all(dot(witness, col) == b for col, b in zip(zip(*z), v))
    assert dot(witness, a) % 2
    check = 0
    for l in range(1, k+1):
        check = 2*check+dot(witness, a[l:l+h])
    assert check == 0
    print(k, h, cap+1, f'{float(cap-r):.8f}', f'{(target-best)/width:.8f}', peak)
    return witness


if __name__ == '__main__':
    print('K h M ceil_minus_real score_deficit max_runs')
    verify(256, 129, 221517225029441935, 62, 126, [(37, 1), (31, 1)])
    verify(512, 267, 38750852341613115295321787899039583, 191, 264,
           [(38, 1), (196, 1), (183, 1), (153, -1)])
    verify(1536, 772, int('24484739941158638922844787085338347703605926863391993836'
                          '184056496837010316899430239329013661897493765275518043031'),
           492, 768, [(220, -1), (106, 1), (607, -1), (246, 1),
                      (718, 1), (746, 1), (736, 1)])
