# Comparing three offsets in the ratio-one-half family

Take primes $p=2q-1$ with $q$ also prime. Writing
$a_i=\varphi(i)/2$, multiplicativity gives
$$
              a_p=q-1,\qquad a_{p+1}=(q-1)/2 .
$$
This is a simple fixed choice of affine relation. The
[asymptotic argument](../../disjoint-midpoints.md) allows the
relation to vary over a finite list. It gives no infinitude
claim about this particular family.

## 1. A restriction on simultaneous matches

Use $P_i=\sum_{v=3}^i2^{i-v}a_v$ and
$s_i=\sum_{v\ge1}2^{-v}a_{i+v}$. Take two distinct centers $p,p'$
of this form, both above 7. Write $g=|p-p'|$ and $g_o=g/2^{v_2(g)}$.
Both primes are $1\bmod12$, by reducing $2q-1$ modulo four
and three. Thus $g_o\ge3$. For $r=0,1,2$ put
$$
 L_r=2^{-r}(P_{p-1+r}-P_{p'-1+r}),\qquad
 T_r=2^{-r}(s_{p-1+r}-s_{p'-1+r}),\qquad h_r=v_2(L_r).
$$
The first differing level at that offset is $m_r=1+r+h_r$, and
the normalized error is $\eta_r=|T_r|/2^{1+h_r}$. The two
recurrences for $P$ and $s$ give
$$
 L_1-L_0=-(T_1-T_0)=(p-p')/4,\qquad
 L_2-L_1=-(T_2-T_1)=(p-p')/16 .
$$
Hence for distinct $r,s$ the nonzero dyadic rational $L_r-L_s$
has odd part in absolute value $g_o$ or $5g_o$. Its valuation is
at least $\min(h_r,h_s)$. Therefore
$$
 \max(\eta_r,\eta_s)
     \ \ge\ \frac{g_o}{2(1+2^{|h_r-h_s|})}.                  \tag{1}
$$
Indeed $|T_r-T_s|=|L_r-L_s|\ge g_o2^{\min(h_r,h_s)}$, while
the triangle inequality bounds the leftmost absolute difference
by $2\max(\eta_r,\eta_s)(2^{h_r}+2^{h_s})$.

In particular two offsets meeting the $1/16$ target must have
$|h_r-h_s|\ge5$, and $8g_o\le 1+2^{|h_r-h_s|}$. All three
cannot meet it. Since $L_0-5L_1+4L_2=0$, the minimum of
$h_0,h_1,h_2+2$ is attained at least twice. Two adjusted levels
$h_r,h_s$ thus differ by at most two, forcing
$\max_r\eta_r\ge g_o/10\ge3/10$.

## 2. Experiment

For each $Y=2^d$, $14\le d\le24$, take centers with the three
slots in $[2.4Y,2.7Y]$. The [C++ scan](affine_matches.cpp)
works separately at offsets $-1,0,1$ from $p$. It sorts by the
first 80 terms of the tail and takes every pair passing the
following upper-bound checks with its exact first differing bit
$m\le d$ at the same offset on both sides.
$$
          |s_e-s_f|\le\lfloor\sqrt Y\rfloor,\qquad
                    |s_e-s_f|/2^m\le1/16 .
$$
The omitted tail after multiplying by $2^{80}$ is between
zero and $(i+82)/2$ at endpoint $i$. The scan adds
$\lfloor2.7Y\rfloor+82$ to the absolute difference of truncated
integer tails, then uses integer arithmetic for both comparisons.
It can exclude a boundary case that the truncation fails to certify.

Across the [33 rows](affine_matches.tsv) the scan certified
**1,068** candidate pairs before checking current parity.
No unordered pair of centers appeared at two different offsets.
The column `repeated_so_far` counts such repeats cumulatively
within the scale. Equation (1) restricts possible repeats but
does not explain their complete absence.

For each row, at each of the first 128 depths starting at $Y$,
keep only edges that can be oriented with $e-K$ prime $3\bmod4$
and $a_{f-K}$ even. Greedily take edges in order of increasing
certified normalized error, discarding those reusing an endpoint.
Save the largest list, breaking ties by the number of levels,
then by earliest depth. These counts are lower bounds. The
listed $e,f,m$ and `upper_1e12` are for the first edge of this
list, the latter rounded **up** in units of $10^{-12}$.
The column `depths` counts depths with a nonempty list.

Since $p\equiv1\bmod12$, at offset $a$ a necessary condition
for any prime mark is $1+a-K\equiv7$ or $11\bmod12$.
Exactly 21 of the 128 depths are eligible in each row.
At $d=21,22,23,24$ **every eligible depth** has a match at
each offset considered separately.

At $Y=2^{24}$ there are 11,257 centers.

| Offset from $p$ | Candidates | Selected $K$ | Disjoint pairs | Levels used | Absolute error below one |
|---:|---:|---:|---:|---:|---:|
| $-1$ | 285 | 16,777,253 | 105 | 17 | 21 |
| $0$  | 148 | 16,777,314 | 58 | 18 | 11 |
| $1$  | 46  | 16,777,299 | 20 | 13 | 4 |

The first row covers every level from 2 to 18. The smallest
normalized upper bound among the saved examples occurs at
$Y=2^{23}$, $K=8\,388\,674$ and offset zero.
$$
        e=21\,630\,061,\quad f=21\,663\,373,\quad m=11,
        \qquad |s_e-s_f|/2^{11}\le0.000049237855 .
$$
Here the reduced denominator of
$(P_f-2^{f-e}P_e)/(2^{f-e}-1)$ has 33,309 bits at gap 33,312.

The [independent checker](check_affine.py) uses a segmented
totient sieve and 128 forward terms to verify all
[463 saved edges](affine_witnesses.tsv), including parity,
the first split, the error and disjointness within each list.
It certifies absolute error below one for 103. It computes
the exact reduced denominator **only for the first edge of each
nonempty row**. In all 29 cases $Q^2>2^g$ with $g=|e-f|$.
This forces $\operatorname{ord}_Q(2)=g$ since $Q\mid2^g-1$
and every proper divisor of $g$ is at most $g/2$.
See the [check output](affine_checked.tsv).

Run from this directory using C++17 with 128-bit integer support
and Python 3.

```sh
clang++ -O3 -std=c++17 affine_matches.cpp -o /tmp/affine_matches
/tmp/affine_matches > affine_matches.tsv 2> affine_witnesses.tsv
python3 -B check_affine.py > affine_checked.tsv
```

This is finite evidence. Even a fixed upper bound $1/16$
at infinitely many scales would still leave large rational
denominators possible.
