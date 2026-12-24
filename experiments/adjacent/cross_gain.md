# A repeated one-bit gain in two prime products

The [general construction](../../repeated-gain.md) gives
infinitely many pairs with a repeated gain. To test the real
error on a small example of the algebra, we use a different
family, $n=98q-1$ with $q,n$ both prime and $q\equiv3\bmod4$.
We do not know that this particular prime pattern repeats
infinitely often.

## What the scan found

In the fourteen intervals $[X,1.2X)$ for $X=2^j$, $20\le j\le33$,
there were 71,314 prime hits satisfying the residue condition,
57,791 after the prefix test, and 44,962,637 qualifying
unordered pairs within intervals. Exactly **11 pairs** had
normalized error below one at either of the two slots. Nine
used slot zero and two used slot one. All 11 admit odd pairing
at the selected slot and for the difference of the two slots.

The smallest certified upper bound is below $0.036914$, at
$$
 n=9{,}943{,}060{,}693,\qquad n'=9{,}417{,}887{,}317,\qquad
 K=3{,}314{,}353{,}722,\qquad i=0,\qquad M=7 .
$$
The two current positions are $6{,}628{,}706{,}971$ and
$6{,}103{,}533{,}595$. The coefficients are $+1,-1$. The
prefix difference is $64\bmod128$, and the absolute tail
difference is below $4.725$. Two pairs in the scan have a
bound below $1/16$ at the largest scale, and one more at
$X=2^{30}$. These are finite examples only.

## Why the gain repeats

Write $a_n=\varphi(n)/2$, $P_n=2P_{n-1}+a_n$ starting at
$P_2=0$, and $s_n=\sum_{j\ge1}2^{-j}a_{n+j}$. Multiplicativity
gives
$$
 a_n=49q-1,\qquad a_{n+1}=21(q-1),\qquad
 a_n+a_{n+1}=70q-22 .
$$
Both individual valuations are one and the sum has valuation
two. Keep centers with $P_{n-1}=0\bmod8$. Thus the two
adjacent prefix differences have midpoint levels 2 and 3,
where a level $b$ means valuation $b-1$.

For each pair write $\Delta P_i=P_{n+i}-P_{n'+i}$, and
similarly for $s,a$. The qualifying conditions are
$$
   4\le M=1+v_2(q-q')\le20,\qquad
                  \Delta P_{-1}=0\bmod 2^{M+1}.
$$
Now $\Delta P_0=2\Delta P_{-1}+49(q-q')$ and
$\Delta P_1-\Delta P_0=2\Delta P_{-1}+70(q-q')$.
Therefore
$$
 v_2(\Delta P_0)=v_2(\Delta P_1)=M-1,\qquad
 v_2(\Delta P_1-\Delta P_0)=M .
$$
The gain is one again. We score slot $i=0,1$ by
$|\Delta s_i|/2^M$. Since $2\Delta s_0-\Delta s_1=21(q-q')$,
$$
       \max_{i=0,1}|\Delta s_i|/2^M\ge 21/6=3.5 .
$$
The two success counts are necessarily disjoint.

For every reported pair we choose a depth $K$ so that all six
current positions are in $[K+3,2K+2]$. At $n+i-K$ we require
a prime $11\bmod20$. Its half-totient is odd and those at
its two neighbors are even. At $n'-K,n'+1-K$ we check that
both entries are even. This gives the odd pairing for the
chosen comparison and the four-position difference. It also
gives odd pairing for both local midpoints at the anchor when
$i=0$. The other comparison has even pairing at this depth.

## Reproduction

From this directory, with assertions enabled, run

```sh
clang++ -O3 -std=c++17 -Wall -Wextra cross_gain.cpp -o /tmp/cross_gain
/tmp/cross_gain > /tmp/cross_gain.tsv 2> /tmp/cross_gain_under_one.tsv
cmp /tmp/cross_gain.tsv cross_gain.tsv
cmp /tmp/cross_gain_under_one.tsv cross_gain_under_one.tsv
python3 -B check_cross_gain.py
```

The [scanner](cross_gain.cpp) sorts by the truncated tail
in each slot. At each $M$ it indexes earlier centers by
$(P_{n-1}\bmod 2^{M+1},q\bmod 2^M)$. Flipping digit $M-1$
of the second component gives exactly the qualifying
partners, each counted once. For the minimum bound we
only need the last entry of this opposite branch. For the
counts we check every partner.

Use $2^{72}s_n$ truncated after 72 terms. Its omitted part
is in $[0,(n+74)/2]$ since $a_j\le j/2$. Passing to slot
one by the recurrence doubles that error. Hence the error
in the scaled difference is at most $2X$ for either slot.
For absolute truncated difference $d$ we save
$\texttt{upper92}=(d+2X)2^{20-M}$. Divide by $2^{92}$
to get the normalized bound. No interval straddled the
cutoff one.

The [best rows](cross_gain.tsv) give one row per scale and
slot. The prime, center and pair counts repeat across slots.
The [full list below one](cross_gain_under_one.tsv) includes
all eleven witnesses. The [separate checker](check_cross_gain.py)
uses trial division, recomputes both local and comparison
levels, checks depth and parity and bounds the tails again
with 128 terms. The enumeration and minimality of the saved
bounds rely on the scanner.
