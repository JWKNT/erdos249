# How close can every prescribed prime get?

Use the first precision $m=1+\lceil\log_2(X\ln\ln X)\rceil$ from
[the original pair scan](first_bit.md). For every integer depth
$K\in[X,1.05X]$ and **every** prime $p\equiv3\bmod4$ with
$2.55X\le K+p\le2.65X$, minimize
$$
   |W_K(p)-W_K(n)-2^{m-1}|_{2^m}
$$
over $2.4X\le K+n\le2.7X$ with $\varphi(n)/2$ even. Distances
are in integer units. The signs $+1,-1$ give odd current pairing.

At $X=2^{20}$ there are 191,904,958 prime–depth cases.
Of these, 18,719,376 have exact error zero, about 9.75%.
The median minimum error is 10 and the 99th percentile is 64.
The worst minimum is 208. For example $K=1,081,691$ and
$p=1,658,203$ have no smaller error, and $n=1,486,729$ attains
208. The [complete table](prescribed.tsv) gives one worst-case
witness per scale. Across all eleven tested scales the largest
of these minima is 215.

These data concern prescribed primes. The earlier result that
**some** prime works exactly at every tested depth from $X=2^{13}$
through $2^{20}$ uses the full endpoint interval for both columns.
Neither calculation proves an asymptotic bound. An error $o(2^m)$
for even one pair at unbounded scales would imply irrationality
by the [two-position criterion](../../prescribed-pair.md).
That criterion permits varying the precision or moving to a
nearby depth in its implication from irrationality.

Run `python3 -B experiments/adjacent/prescribed.py` with Python
3.10 or newer. The [scan](prescribed.py) sorts the endpoint labels
around the circle. At each anchor endpoint it tracks all still
unresolved depths in a bit mask. Each successive nearest label
settles the depths at which its current half-totient is even.
The full histogram is checked by direct enumeration at the
first three scales. At every scale, the code recomputes all
possible errors for the reported worst case by summing the
defining terms directly.
