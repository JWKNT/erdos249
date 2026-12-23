"""Independent integer verification of the certificates in unit/."""
from collections import defaultdict
from fractions import Fraction
from pathlib import Path
import json
from verify import a


def check(row):
    k, m, u, g, mode, y = (row[x] for x in ('k','m','u','g','mode','y'))
    if (len(y)!=m or k<1 or m<1 or row['B']!=k+3 or
            any(type(v) is not int for v in y)):
        raise ValueError('bad dimension or coefficients')
    if (mode=='all' and (u,g)!=(1,0)) or (mode!='all' and
            (mode not in ('low','high') or not 1<=u<=g<k)):
        raise ValueError('bad mode or gap')
    v=[a(i) for i in range(k+3,2*k+m+3)]
    f=[sum(x*t for x,t in zip(y,v[j:])) for j in range(k+1)]
    if f[0]!=1 or any(f[1:u]) or any(f[g+1:]):
        raise ValueError('bad unit pairing or exact shift')
    value=sum(Fraction(x,1 << (j+1)) for j,x in enumerate(f))
    if value%1 != (0 if mode=='low' else Fraction(1,2)):
        raise ValueError('bad normalized residue')
    h=max(map(abs,y))
    cost=sum((i+2*k+5)*abs(x) for i,x in enumerate(y))
    if (h,cost)!=(row['height'],row['cost']):
        raise ValueError('bad height or cost')
    return (k,m,u,g,mode,h,cost)


if __name__=='__main__':
    rows=defaultdict(dict)
    for name in (Path(__file__).resolve().parent/'unit').glob('*.json'):
        k,m,u,g,mode,h,cost=check(json.loads(name.read_text()))
        if mode in rows[k,m,u,g]:
            raise ValueError('duplicate key')
        rows[k,m,u,g][mode]=(h,cost)
    units={k for (k,m,u,g),items in rows.items() if items.get('all',(0,))[0]==1}
    if not set(range(1,22)).issubset(units):
        raise ValueError('missing ternary unit pairing through depth 21')
    print('   K    m     gap   all  low high      cost(s)')
    for (k,m,u,g),items in sorted(rows.items()):
        if set(items)!=({'low','high'} if g else {'all'}):
            raise ValueError('missing mode')
        modes=['all','low','high']
        heights=[items.get(mode,('-',))[0] for mode in modes]
        costs=[str(items[mode][1]) for mode in modes if mode in items]
        gap=f'{u}-{g}' if g else '-'
        print(f'{k:4} {m:4} {gap:>7} {heights[0]:>5} {heights[1]:>4} '
              f'{heights[2]:>4}  {", ".join(costs):>14}')
