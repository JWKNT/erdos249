"""Check disjoint strict returns and translated tails at one shared depth.

Run from the repository root with
python3 -B experiments/adjacent/returns/one_depth.py
"""
from partners import a, check_pair
from gap_walk import tail, unit, X


# Consecutive gaps four apart in the wide R=5 sample, X=2^23.
walks = (
    ((21759906, 21735506), (20680680, 20656284)),
    ((21649180, 21593436), (21187073, 21131333)),
    ((20468538, 20386106), (22543600, 22461172)),
    ((21650122, 21401218), (22212925, 21964025)),
    ((21308464, 21038980), (20862428, 20592948)),
    ((20960930, 20657430), (22185150, 21881654)),
    ((21817188, 21510308), (22155887, 21849011)),
    ((21184986, 20805842), (22475806, 22096666)),
    ((21181709, 20706797), (22057295, 21582387)),
    ((21882574, 21344586), (20964604, 20426620)),
    ((22198913, 21560717), (21950294, 21312102)),
    ((21810804, 21025544), (22250852, 21465596)),
    ((21556328, 20653192), (22342659, 21439527)),
    ((21724632, 20813948), (22490996, 21580316)),
    ((22272426, 21324094), (21105994, 20157666)),
    ((22618562, 21566598), (21337602, 20285642)),
    ((22227589, 20993509), (22461696, 21227620)),
    ((22454721, 21100745), (22574494, 21220522)),
    ((22075285, 20323673), (22151970, 20400362)),
)


def check():
    edges = [edge for walk in walks for edge in walk]
    gaps = [n-v for n, v in edges]
    assert len(set(gaps)) == len(edges) == 38
    assert len({i for edge in edges for i in edge}) == 2*len(edges)
    assert all(n-v-(k-w) == 4 for (n, v), (k, w) in walks)
    u = next(i for i in range((146*X+99)//100, 148*X//100+1)
             if i % 4 == 3 and 2*a(i) == i-1
             and all(a(i+g) % 2 == 0 for g in gaps))
    M = 11*X//4
    print("shared lower position", u, "lower center", M, "depth", M-1-u)
    assert a(u) % 2 == 1
    # Both omitted positive tails are between 0 and 3X units of 2^-112.
    bound = 3*X
    for (n, v), g in zip(edges, gaps):
        assert 24*X <= 10*v < 10*n <= 27*X
        for i in (v, M):
            K = i-1-u
            assert K+7 <= u < u+g <= 2*K+2
            assert u+g+K+1 == i+g
        m, r, last = check_pair(n, v)
        assert r <= 5 < m and last == m+2
        t = tail(n)-tail(v)
        rounded = 2*((t+unit)//(2*unit))
        assert rounded and abs(t-rounded*unit)+bound <= unit//8
    errors = [abs((tail(M+g)-tail(M)+unit//2) % unit-unit//2) for g in gaps]
    print("minimum distance times 10^9 between",
          (min(errors)-bound)*10**9//unit,
          ((min(errors)+bound)*10**9+unit-1)//unit)
    for s in range(2, 11):
        threshold = unit >> s
        assert all(abs(err-threshold) > bound for err in errors)
        hits = sum(err < threshold for err in errors)
        assert hits == {2: 14, 3: 9, 4: 3, 5: 1}.get(s, 0)
        print("s", s, "hits", hits)

    # Independently verify the strongest odd rounding reported by
    # frequency.cpp --one-depth in the full sample at this same depth.
    n, v = 21610086, 20794538
    g = n-v
    assert g == 815548 and a(u+g) % 2 == 0 and u == 12250463
    assert check_pair(n, v) == (6, 2, 8)
    for i in (v, M):
        K = i-1-u
        assert K+7 <= u < u+g <= 2*K+2
    assert abs(tail(n)-tail(v)-65880*unit)+bound <= unit//20
    assert (a(M+g-1)-a(M-1)) % 2 == 0
    err = abs(tail(M+g)-tail(M)+775691*unit)
    assert err+bound < unit//32808
    print("full sample example", n, v, "odd rounding", -775691,
          "error below 1/32808")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
