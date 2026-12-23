"""Check all saved witnesses directly. Uses only Python's standard library."""
import json
from functools import lru_cache
from math import gcd, log2
from pathlib import Path

ROOT = Path(__file__).resolve().parent


@lru_cache(maxsize=None)
def a(n):
    # Independent from the sieve in the search scripts.
    return sum(gcd(n,j) == 1 for j in range(1,n+1)) // 2


def independent(rows):
    """Greedily choose independent rows over F_2, returning original vectors."""
    pivots = {}
    for row in rows:
        mask = sum((x & 1) << i for i,x in enumerate(row))
        while mask:
            pos = mask.bit_length()-1
            if pos not in pivots:
                pivots[pos] = mask
                yield row
                break
            mask ^= pivots[pos]


def check(k, m, start, y, need_odd=True):
    if (start != k+3 or len(y) != m or k < 1 or m < 1
            or any(type(x) is not int for x in y)):
        raise ValueError('invalid dimensions or coefficients')
    values = [a(i) for i in range(start,start+m+k)]
    pairings = [sum(c*x for c,x in zip(y, values[j:])) for j in range(k+1)]
    if (need_odd and pairings[0] % 2 != 1) or any(pairings[1:]):
        raise ValueError(f'bad pairing or cancellation at K={k}: {pairings}')
    cost = sum(abs(c)*(start+i+k+2) for i,c in enumerate(y))
    return max(map(abs,y)), cost, pairings[0]


def profiles():
    for path in sorted((ROOT/'profiles').glob('*.json')):
        info = json.loads(path.read_text())
        k, m, rows = info['k'],info['m'],info['rows']
        b = k+3
        future = [[a(b+i+j) for i in range(m)] for j in range(1,k+1)]
        if len(list(independent(future))) != k:
            raise ValueError(f'future rows deficient modulo two in {path}')
        if len(rows) != m-k or len(list(independent(rows))) != m-k:
            raise ValueError(f'kernel rows deficient modulo two in {path}')
        values = [check(k,m,b,y,False) for y in rows]
        if not any(p % 2 for h,c,p in values):
            raise ValueError(f'current row has even pairing throughout {path}')
        yield k,m,values,str(path.relative_to(ROOT))


def load():
    for line in (ROOT/'ones.jsonl').read_text().splitlines():
        s = json.loads(line)
        k, m = s['k'], s['m']
        value = check(k,m,s['B'],s['y'])
        if value != (1,s['cost'],s['pairing']):
            raise ValueError(f'incorrect ternary metadata at K={k}')
        yield k, m, value, 'ones.jsonl'
    for line in (ROOT/'exact.jsonl').read_text().splitlines():
        s = json.loads(line)
        k, m = s['k'], s['m']
        value = check(k,m,k+3,s['y'])
        if value[0] != s['minimum']:
            raise ValueError(f'incorrect peak metadata at K={k}')
        yield k, m, value, 'exact.jsonl'
    for directory in ['runs','strong','beam']:
        for p in sorted((ROOT/directory).glob('*.json')):
            info = json.loads(p.read_text())
            k, m, start = info['k'], info['m'], info['start']
            for s in info['trials']:
                value = check(k,m,start,s['y'])
                if value != (s['height'],s['cost'],s['pairing']):
                    raise ValueError(f'incorrect cost witness metadata in {p}')
                yield k, m, value, str(p.relative_to(ROOT))
                if 'peak_y' in s:
                    value = check(k,m,start,s['peak_y'])
                    if value[:2] != (s['peak'],s['peak_cost']):
                        raise ValueError(f'incorrect peak witness metadata in {p}')
                    yield k, m, value, str(p.relative_to(ROOT))


def main():
    results = list(load())
    print('  K   m  rank  peak  odd rows  (verified independent kernel rows)')
    for k,m,values,path in profiles():
        odd = [v for v in values if v[2]%2]
        print(f'{k:3} {m:3} {len(values):5} {max(v[0] for v in values):5} {len(odd):9}')
        results.extend((k,m,v,path) for v in odd)
    depths = sorted({k for k,*_ in results})
    print(f'{len(results)} witness records verified at {len(depths)} depths.')
    print('  K   m  height     cost   pairing    log2(cost/2^K)  file')
    for k in depths:
        (h,c,p),m,file = min((v,m,f) for t,m,v,f in results if t==k)
        print(f'{k:3} {m:3} {h:7} {c:8} {p:9} {log2(c)-k:17.2f}  {file}')


if __name__ == '__main__':
    main()
