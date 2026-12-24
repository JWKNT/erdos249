"""Enumerate pairs of proportional weighted sums with a shared prime.

Run with python3 shared.py [limit]. The default table goes through 10,000.
Every integer operation below is exact, including cross products.
"""
import math
import sys


def rows(limit):
    phi = list(range(limit+2))
    for p in range(2,limit+2):
        if phi[p] == p:
            for n in range(p,limit+2,p):
                phi[n] -= phi[n]//p
    for side in (0,1):
        # n = (i+side) P - side. The other prime is
        # ((i+side) P + 1-2*side) / (i+1-side).
        values = [2*phi[i]*(i+1)+i*phi[i+1] for i in range(limit+1)]
        for i in range(4,limit+1):
            for j in range((4*i+4)//5,i):
                first = values[j]*(i+1-side)
                second = values[i]*(j+1-side)
                g = math.gcd(first,second)
                a,b = first//g,second//g
                if max(a,b)>5:
                    continue
                # Both block differences must be nonzero.
                if a*phi[i]*(i+side)*j == b*phi[j]*(j+side)*i:
                    continue
                yield side,i,j,a,b


if __name__ == "__main__":
    print("side\ti\tj\tA\tB")
    for row in rows(int(sys.argv[1]) if len(sys.argv)>1 else 10000):
        print(*row,sep="\t")
