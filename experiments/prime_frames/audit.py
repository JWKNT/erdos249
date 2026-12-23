"""Check every reported unit and perform a separate small-depth enumeration."""
from collections import Counter, defaultdict
from itertools import combinations
from math import isqrt
import sys

N, C = map(int, sys.argv[1:3])
small = min(255, N)
assert 4 <= N <= 1000000 and 1 <= C <= N
H = 3*N+3
phi = list(range(H))
for l in range(2,H):
    if phi[l]==l:
        for k in range(l,H,l):
            phi[k] -= phi[k]//l
A = [0]*H
for n in range(3,H):
    A[n] = sum((phi[n-j]//2) << j for j in range(min(n-2,(N*N).bit_length()-1)))

def unit(ks, b, c, sign, ends):
    return (ks, b, c, sign, ends)

def direct():
    found=set()
    for k in range(4, small+1):
        m=1 << ((k*k).bit_length()-1)
        for c in range(1, min(C,isqrt(2*k+2))+1):
            for b in range(1,min(2,c)+1):
                def columns(z):
                    return [n for n in range(k+3,2*k+3) if n%z==0 and n//z>max(c,3)
                            and phi[n//z]==n//z-1]
                right = defaultdict(list)
                for x,y in combinations(columns(c),2):
                    right[(phi[y]-phi[x])//2].append((x,y))
                for l,r in combinations(columns(b),2):
                    delta=(phi[r]-phi[l])//2
                    for s in ([1] if b==c else [1,-1]):
                        for x,y in right[delta-s]:
                            if b==c and not (y<l or r<x):
                                continue
                            if len({l,r,x,y})<4:
                                continue
                            e,f,g,h=ends=(l+k,r+k,x+k,y+k)
                            if (A[f]-A[e]+A[g]-A[h])%m == m//2:
                                found.add(unit(k,b,c,s,ends))
    return found

samples=set()
coverage=[Counter() for c in range(C+1)]
total=Counter()
per_type=Counter()
repeats=Counter()
F1_zero=[]
best=()
best_common=()
best_prog=()
candidate_counts = Counter()
with open(sys.argv[3]) as stream:
    next(stream)
    for line in stream:
        cells=line.rstrip('\n').split('\t')
        M,b,c,s,e,f,g,h,lo,hi,ok=map(int,cells[:11])
        ends=(e,f,g,h)
        assert len(set(ends))==4 and e<f and g<h
        assert M<=lo*lo<=hi*hi<2*M and 2*hi+3<=min(ends) and max(ends)<=3*lo+2
        assert (A[f]-A[e]+A[g]-A[h])%M==M//2
        ks=tuple(map(int,cells[11].split(','))) if cells[11] else ()
        assert not ks or ok
        assert ks==tuple(sorted(set(ks)))
        candidate_counts['all']+=1
        candidate_counts['admissible']+=ok
        candidate_counts['active']+=bool(ks)
        candidate_counts['repeated']+=len(ks)>=2
        if not ks:
            continue
        for k in ks:
            assert lo<=k<=hi
            for z,index in zip((b,b,c,c),ends):
                p,rem=divmod(index-k,z)
                assert not rem and p>max(3,c) and phi[p]==p-1
            values=[s*(-phi[e-k+j]+phi[f-k+j]+phi[g-k+j]-phi[h-k+j])//2 for j in range(3)]
            assert values[0]==1
            if not values[1]:
                F1_zero.append((k,b,c,s,ends,values[2]))
            if k<=small:
                key=unit(k,b,c,s,ends)
                assert key not in samples
                samples.add(key)
            coverage[c][k]+=1
            per_type[b,c]+=1
            total[k]+=1
        repeats[len(ks)]+=1
        record=(len(ks),b,c,s,ends,ks)
        best=max(best,record)
        if b==c:
            best_common=max(best_common,record)
            assert all((k-ks[0])%(6*b)==0 for k in ks)
        kset=set(ks)
        for x,y in combinations(ks,2):
            d=y-x
            if x-d in kset:
                continue
            z=y
            while z+d in kset:
                z+=d
            best_prog=max(best_prog,((z-x)//d+1, -d,b,c,s,ends,x,z))
assert samples==direct()
print('Checked all reported units. Direct check through',small,'agrees on',len(samples),'units.')
print('Depths',len(total),'units',sum(total.values()))
print('Frames',dict(candidate_counts))
print('Units by multiplier pair',dict(sorted(per_type.items())))
print('Active frames by number of depths',dict(sorted(repeats.items())))
print('Depths by number of units',dict(sorted(Counter(total.values()).items())))
print('Cumulative coverage')
print('max_c\tdepths\tunits\tlast_missing')
cumulative=Counter()
for c,row in enumerate(coverage):
    if not c:continue
    cumulative.update(row)
    last=max((k for k in range(4,N+1) if k not in cumulative),default=3)
    print(c,len(cumulative),sum(cumulative.values()),last,sep='\t')
print('Largest uncovered depths',[k for k in range(4,N+1) if k not in total][-12:])
print('Most units at one depth',max((v,k) for k,v in total.items()))
print('Longest repeated frame (count,b,c,s,endpoints,depths)',best)
print('Longest equal-multiplier frame',best_common)
print('Longest AP of depths (length,negative step,b,c,s,endpoints,min,max)',best_prog)
print('Also F1=0',len(F1_zero),'also F1=F2=0',sum(not x[-1] for x in F1_zero))
if F1_zero:
    print('Largest K with F1=0 (K,b,c,s,endpoints,F2)',max(F1_zero))
