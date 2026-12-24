# Two exceptional primes on one translated edge

Use $a_n=\varphi(n)/2$, $s_i=\sum_{j\ge1}2^{-j}a_{i+j}$ and
$A_k(i)=\sum_{j=0}^{k-1}2^j a_{i-j}\bmod 2^k$, with $A_0(i)=0$.
Here is a sufficient condition for a two-position midpoint that
uses just two primes to force a nonzero sum. The
[isolated-exception bound](loop-divisors.md) motivates looking at
more than one exceptional argument. Divisibility by three alone
is enough for the positive test here. With larger real errors,
[a one-edge return](prime-returns.md) works unconditionally at
every sufficiently large scale.

## 1. A path test

Use starts in $[2.4X,2.7X]$ and allow all pairs $e\ne f$ with
$$
                A_k(e)=A_k(f),\qquad |s_e-s_f|\le E .
$$
For each $0\le r\le R$ add the undirected edge between $e+r$
and $f+r$ when **all** $2r$ half-totients at offsets
$1,\ldots,r$ from the two starts are divisible by three.
Call these edges clean. Every allowed pair gives a clean edge
at $r=0$.

Look for one more allowed pair $x,y$ and one shift $2\le r\le R$
with the following properties.

* Among the $2r$ arguments exactly two half-totients fail
  divisibility by three. Their arguments are distinct primes
  $p=x+t$ and $q=y+u$, with $t-u$ odd.
* The vertices $x+r,y+r$ are connected by a path of clean edges.

Orient the extra edge from $x+r$ to $y+r$ and close the walk
along the path. Both primes are $2\bmod3$ and
$a_p\equiv a_q\equiv2\bmod3$. Thus the signed sum of the
[translated weights](translated-loops.md#1-a-loop-test-using-only-the-forward-shifts)
satisfies
$$
      \Delta\equiv 2(2^{r-t}-2^{r-u})\not\equiv0\pmod3 .       \tag{1}
$$
No computation of the high bits of the labels enters (1).
The two primes are used in the proof. The two positions
giving the midpoint may come from a different edge on the path.

For a walk of length $l$, the loop test now gives a pair $e,f$
from this walk with
$$
 \begin{gathered}
 A_m(e)-A_m(f)\equiv2^{m-1}\pmod{2^m},\qquad
        k<m\le 1+R+\log_2(lE),\\
 \frac{|s_e-s_f|}{2^m}\le\frac{E}{2^{k+1}} .                  \tag{2}
 \end{gathered}
$$
Assume the upper bound on $m$ is at most $X$ as usual.
There are $\gg X/\ln X$ legal depths $K\in[X,1.05X]$ with
$a_{e-K}-a_{f-K}$ odd by the [pairing sieve](pair-split.md#4-obtaining-the-odd-pairing).

If this works for unbounded $X$ with $E/2^k\to0$ it proves
irrationality. Necessarily $l2^R E\ge2^k$ since $\Delta$ is a
nonzero multiple of $2^k$. Thus one must allow the length or the
shift bound to grow to reach that sufficient condition.

## 2. Finite searches

The [search](experiments/adjacent/prime_loops.cpp) found a
two-prime walk in **all 66 runs** at $X=2^j$ for $12\le j\le22$,
$k=0$ or $k_*=\lfloor\log_2 j\rfloor$, and $R=2,4,j$. These
are the results at $j=22$, rounded upward. The complete
[table](experiments/adjacent/prime_loops.tsv) includes every edge.

| $k$ | $R$ | Primes $p,q$ | Length | $E/2^k$ | $m$ | $\lvert s_e-s_f\rvert/2^m$ |
|---|---|---|---|---|---|---|
| 0 | 2 | 11306297, 10085843 | 792 | 46205.024 | 1 | 0.139022 |
| 0 | 4 | 11314889, 10827293 | 160 | 0.317451 | 1 | 0.115863 |
| 0 | 22 | 10145249, 11156441 | 161 | 0.262655 | 1 | 0.004973 |
| 4 | 2 | 11307377, 10085843 | 459 | 3577.011 | 5 | 0.923634 |
| 4 | 4 | 10992269, 10687013 | 82 | 0.090274 | 5 | 0.005072 |
| 4 | 22 | 10273481, 10960601 | 132 | 0.076977 | 5 | 0.011327 |

In the fifth row the output positions are $10344410,10687015$
and the legal depth is $4194327$. Only four shifts were needed.
For all 33 runs with $k=k_*$ the extracted bit was exactly
$k+1$. This is an observation about the chosen walks.

## 3. Method and reproduction

Use the [same tail approximation](translated-loops.md#4-a-search-using-consecutive-pairs-in-sorted-order)
with 32 fractional bits. For each shift and low label, sort
the starts admitting a clean block by tail value. Consecutive
pairs suffice for connectivity at any fixed threshold on the
recorded differences. Process these edges in increasing distance
and retain only those joining different components. This forest
preserves the components at **every** distance. In a separate
tree of component representatives, recording the distance of
each union and using union by size without path compression
makes it possible to query those components at earlier distances.

At a proposed distance and shift, scan the starts having just
one exceptional prime in their block, in order by low label
and tail. Group by low label and by the component of the
translated vertex. In each group retain the two latest starts
with distinct primes for each offset parity. One of the latest
two of the opposite parity gives the nearest eligible earlier
start if any exists, since only one prime value is forbidden.
Existence is monotone in the distance, so binary search finds
the minimum **recorded** threshold for (1). Read the forest
path and apply (2). This minimizes neither the length nor the
normalized error of the output pair.

The column `links` counts forest edges through that threshold.
Each `vertex:shift` entry gives the outgoing edge, wrapping to
the start. The first edge contains the two primes. Use
$E=(\texttt{threshold32}+2)/2^{32}$ and replace
$\texttt{threshold32}$ by $\texttt{diff32}$ for the output pair.

Run from `experiments/adjacent`.

```sh
c++ -O3 -std=c++17 -Wall -Wextra prime_loops.cpp -o /tmp/prime_loops
/tmp/prime_loops > /tmp/prime_loops.tsv
cmp /tmp/prime_loops.tsv prime_loops.tsv
python3 -B check_prime_loops.py
```

The [checker](experiments/adjacent/check_prime_loops.py) verifies
the two exceptional primes, their offsets, every divisibility
condition, the nonzero sum modulo three, and both recorded
distances. It also checks the entire midpoint and parity
certificate by independent factorizations and 128 forward terms.
Reproducing the search checks the threshold minimization.
