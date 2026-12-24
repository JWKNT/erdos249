"""Finite repeated-label predictions. Keep all scoring separate from sampling."""
from functools import lru_cache
from math import gcd
from check_unit_loops import a, label, phi, future, valuation


def word(read, i, h):
    return sum(read(i-t) << t for t in range(h))


def table_values(transitions):
    """Solve Y[v] = C + 2^h Y[w]. Keep an odd common denominator per cycle."""
    values = {}
    for v in transitions:
        path, where = [], {}
        while v not in values and v not in where:
            where[v] = len(path)
            path.append(v)
            v = transitions[v][2]
        if v not in values:
            num, shift = 0, 0
            for w in path[where[v]:]:
                term, h, _ = transitions[w]
                num += term << shift
                shift += h
            values[v] = (-num, (1 << shift)-1)
        for w in reversed(path):
            term, h, z = transitions[w]
            n, d = values[z]
            ans = (term*d+(n << h), d)
            if w in values:
                assert ans == values[w]
            values[w] = ans
    return values


def predict(read, X, k, b, F, G, D, B):
    """No direct totient access. The caller logs every index supplied by read."""
    P = max(b, G+k)
    i = 265*X//100
    first, visited, jumps, transitions = {}, {}, [], {}

    def low(x, t):
        return word(read, x, t) % (1 << t)

    def visit(i):
        for z in range(i-P+1, i+F+1):
            read(z)
        if low(i, k):
            return -i
        f = word(read, i+F, F)
        return low(i, b), (2*B*f) >> (b+F)

    v = visited[i] = visit(i)
    while True:
        if v in first:
            if i*100 <= 245*X:
                break
            j = i-P-D-F
            jumps.append((i, j, word(read, i, P), word(read, j+F, F)))
            w = visited[j] = visit(j)
        else:
            first[v] = i
            h = next((u for u in range(1, G+1) if not low(i-u, k)), 1)
            j = i-h
            w = visited[j] = visit(j)
            transitions[v] = word(read, i, h), h, w
        i, v = j, w
    values = table_values(transitions)
    answers = []
    for i, j, end, begin in jumps:
        x, d = values[visited[i]]
        y, q = values[visited[j]]
        num = (x-d*end)*q - ((y << F)+begin*q)*d*(1 << (P+D))
        answers.append((i, j, num, (q*d) << P))
    return P, visited, first, transitions, values, answers


def score(j, b):
    X = 1 << j
    k, r, G, D, B = 3, j+1, 9, 512, 2
    F = r-b+5 if b < r else 0
    read_set = set()

    def read(i):
        assert 12*X <= 5*i and 10*i <= 27*X
        read_set.add(i)
        return a(i)

    P, visited, first, trans, values, answers = predict(read, X, k, b, F, G, D, B)
    assert answers
    last = 3*X
    for i, h, _, _ in answers:
        assert i-P < last and h+F == i-P-D
        assert all(t not in read_set for t in range(h+F+1, i-P+1))
        last = h+F+1
    assert len(read_set)+D*len(answers) == max(read_set)-min(read_set)+1

    def mismatch(x, t):
        num, den = values[visited[x]]
        return (num - den*label(x, t)) % (1 << t) != 0

    def extract(i, h, t):
        x = i if mismatch(i, t) else h
        while True:
            assert mismatch(x, t) and t > b
            z = first[visited[x]]
            dif = label(x, t) ^ label(z, t)
            if dif:
                return min(x,z), max(x,z), 1+valuation(dif)
            _, step, target = trans[visited[x]]
            assert t > step and visited[z-step] == target
            t -= step
            x = z-step

    @lru_cache(None)
    def depth(e, f):
        for K in range(X, 21*X//20+1):
            p = e-K
            if p%4 == 3 and phi(p) == p-1 and a(f-K)%2 == 0:
                assert K+3 <= p < f-K <= 2*K+2
                return K
        raise AssertionError('odd pairing not found')

    # Compute these certificates strictly before any access to omitted entries.
    def pretest(i, h, num, den):
        u, v = (values[visited[x]][1].bit_length() for x in (i,h))
        factor = (1 << gcd(u,v))-1
        assert num % factor == den % factor == 0
        residue = (num // factor) % 3 if (den // factor) % 3 == 0 else None
        return num % den != 0, num % (1 << P) != 0, residue

    tests = [pretest(*answer) for answer in answers]
    # Independent walk reconstruction. Compute local prefixes only after
    # prediction, using the actual shifted integer weights modulo three.
    low, high = min(visited), max(visited)+2*sum(v[1] for v in trans.values())
    prefix = bytearray(high-low+2)
    for x in range(low, high+1):
        prefix[x-low+1] = (2*prefix[x-low]+a(x)) % 3

    def along(x, y, shift):
        # sum 2^(shift-t) (a(x+t)-a(y+t)) for 1 <= t <= shift
        assert visited[x] == visited[y] and shift >= 0
        def diff(i):
            assert low <= i and i+shift <= high
            return prefix[i+shift-low+1] - (-1 if shift % 2 else 1)*prefix[i-low+1]
        return diff(x)-diff(y)

    def route(x):
        path, seen, t = [], {}, 0
        while visited[x] not in seen:
            key = visited[x]
            seen[key] = len(path), t, x
            z = first[key]
            if z != x:
                path.append((x, z, t))
            _, step, target = trans[key]
            x, t = z-step, t+step
            assert visited[x] == target
        count, prev_t, z = seen[visited[x]]
        u = t-prev_t
        if x != z:
            path.append((x, z, t))
        path.extend((y, w, s+u) for w,y,s in reversed(path[:count]))
        return path, u

    def walks(i, h):
        first_path, u = route(i)
        second_path, v = route(h)
        assert (1 << u)-1 == values[visited[i]][1]
        assert (1 << v)-1 == values[visited[h]][1]
        def traverse(sequence):
            cur, total = i, 0
            for path, shift, flip in sequence:
                for x, y, s in (reversed(path) if flip else path):
                    if flip:
                        x,y = y,x
                    assert cur == x+s+shift
                    total += along(x,y,s+shift)
                    cur = y+s+shift
            assert cur == i
            return total % 3

        def reduced():
            pos = 0
            while True:
                if pos < v:
                    yield (first_path,pos,False)
                    pos += u
                else:
                    pos -= v
                    yield (second_path,i-h+pos,True)
                if not pos:
                    return

        rectangle = traverse(((first_path,0,False),(second_path,i-h+u,False),
                              (first_path,v,True),(second_path,i-h,True)))
        return rectangle, (-traverse(reduced())) % 3, (1 << gcd(u,v))-1

    period_bound = 0
    for i, v in visited.items():
        period_bound = gcd(period_bound, first[v]-i)
    common = (1 << period_bound)-1
    violates = any((num*common) % den for num, den in values.values())
    noninteger = even = wrong = mod_three = reduced_three = blind_three = 0
    seen = set()
    best = None
    for (i, h, num, den), (fractional, blind, residue) in zip(answers, tests):
        noninteger += int(fractional)
        even += int(blind)
        delta = num - den*word(a, i-P, D)
        rect, red, factor = walks(i, h)
        assert rect == delta % 3
        assert delta % factor == 0 and red == (delta // factor) % 3
        reduced_three += int(red != 0)
        if residue is not None:
            assert red == residue
            blind_three += int(residue != 0)
        if delta == 0:
            continue
        wrong += 1
        # Denominators have intentionally not been reduced. This integer
        # is the defect of the walk built from the two transition paths.
        mod_three += int(delta % 3 != 0)
        t = 1+valuation(delta)
        assert (t <= P) == blind
        e, f, m = extract(i, h, t)
        assert b < m <= t and (label(e, m)-label(f, m)) % (1 << m) == 1 << (m-1)
        if blind:
            assert all(n-u in read_set for n in (e,f) for u in range(t))
        K = depth(e, f)
        assert m <= K
        score128 = abs(future(e)-future(f))+f+130
        assert score128*B < 1 << (128+m)
        seen.add((e,f,m))
        upper = (score128*10**9+(1 << (128+m))-1) >> (128+m)
        entry = (upper,e,f,m,K)
        if best is None or entry < best:
            best = entry
    assert best and (not violates or noninteger)
    print(j,b,len(read_set),len(answers)*D,len(answers),noninteger,even,wrong,len(seen),
          period_bound,int(violates),mod_three,reduced_three,blind_three,
          *best,sep='\t',flush=True)
    phi.cache_clear()
    future.cache_clear()


if __name__ == '__main__':
    print('j\tb\tread\thidden\tblocks\tnoninteger\teven_den\twrong\tpairs\tgcd\tviolates\tmod3\treduced_mod3\tblind_mod3\tbest_1e9\te\tf\tm\tK')
    for j in range(14,22):
        for b in (3, j+1):
            score(j,b)
