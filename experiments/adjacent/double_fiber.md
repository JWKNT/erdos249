# Testing the two fixed neighboring totients

For each $X=2^j$, $10\le j\le25$, we enumerated every
$X\le n<k<2X$ satisfying
$$
 \varphi(n-1)=\varphi(k-1),\qquad
 \varphi(n+1)=\varphi(k+1),\qquad
 \varphi(n)\ne\varphi(k).
$$
This tests [the split construction](../../double-fiber.md) over
full dyadic intervals. The earlier [one-equality scan](equal_steps.md)
used narrower intervals and tested only the incoming totient at
one comparison. The success rates are for different samples.

With $a_i=\varphi(i)/2$ and $P_i=2P_{i-1}+a_i$ starting from
$P_2=0$, call $m=1+v_2(P_{n-2}-P_{k-2})$ the left level and
$b=1+v_2(P_n-P_k)$ the right level. At depth $K$ use positions
$n-2-K,k-2-K$ with coefficients $+1,-1$. The left comparison
runs at depths $K,K+1$ and the right one at $K+2,K+3$.

## What the scan found

The [table](double_fiber.tsv) contains **48,297** candidate pairs.
For **45,775** the search found an integer $K$ making both positions
legal at all four depths, with the first prime $3\bmod4$ and
the second having even half-totient. The other pairs are excluded
from all score counts. We did not search other parity assignments.

* At least one normalized error was below $1/2$ on **44** pairs.
  Eleven beat $1/j$. No such pair beat $1/j$ at $j=23,24,25$.
* No pair with a verified $K$ had $\max(m,b)>j$.
* Just **one** pair with a verified $K$ was below $1/2$ on both sides.
  At $n=17936$, $k=18536$ and $K=6203$, use positions
  $11731,12331$ throughout. The four levels are $7,8,4,5$.
  The first two errors are below $0.430780$ and the last two
  below $0.284954$. The two totient triples are
  $(13440,8352,11952)$ and $(13440,7920,11952)$.

The smallest certified upper bound is on the left at $n=4837$,
$k=5125$. Starting at depth $1756$, positions $3079,3367$ give
levels $9,10$ and normalized error below **0.003191**.
At $n=1802699$, $k=1819589$, starting depth $606574$, levels
$20,21$ give error below $0.006772$ on the left. The right
error there exceeds $11000$. The data give no evidence of a
uniform decay rate for the best normalized error.

## Reproduction

From the repository root run

```sh
c++ -O3 -std=c++17 experiments/adjacent/double_fiber.cpp -o scratch/double_fiber
scratch/double_fiber | python3 -B experiments/adjacent/check_double_fiber.py > scratch/summary.tsv
diff -u experiments/adjacent/double_fiber.tsv scratch/summary.tsv
```

Create the scratch directory with `mkdir -p scratch` if needed.
The [enumerator](double_fiber.cpp) computes totients with a sieve,
hashes the two neighbor values and checks both values on each
collision. The [checker](check_double_fiber.py) recomputes each
candidate by trial division. It checks the two neighbor equalities,
the middle inequality, all four levels, and each supplied depth.
It does not independently enumerate missing pairs.

Put $s_i=\sum_{l\ge1}2^{-l}a_{i+l}$, $Z=s_n-s_k$ and
$\delta=a_n-a_k$. The two normalized errors are exactly
$$
                |Z+\delta|/2^{m+2},\qquad |Z|/2^b .
$$
Indeed $4(s_{n-2}-s_{k-2})=Z+\delta$. Both errors are
preserved on their second depth. After $h\le128$ forward terms,
the error in the scaled difference $2^h Z$ is at most $2X$,
since $0\le s_{i+h}\le (i+h+2)/2$. The checker stops early
only when both errors are certified at least $1/2$.
Otherwise it uses 128 terms and checks both sides of the
thresholds with integers.

In the table, `legal` counts the verified starting depths, one per
pair. The remaining counts and `max_m` concern those pairs.
`higher` counts $\max(m,b)>j$, `half` counts success below
$1/2$ on at least one side, `both` on both sides, and `target`
counts success below $1/j$ on either side. The final columns
identify the smallest upper bound below $1/2$, with denominator
$2^{196}$ and numerator `upper_num`. A dash and zeros indicate
that no upper bound below $1/2$ was found.
