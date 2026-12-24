# Extra bits at a tie of valuations

For every $N=2^j p$ in $[2^{11},2^{23})$ with $j\ge2$ and
$p$ an odd prime we checked
$$
 D_i=s_{N+i}-s_{N+i-1},\quad
 L_i=P_{N+i-1}+a_{N+i},\quad
 m_i=1+v_2(L_i),\quad E_i=|D_i|/2^{m_i}
$$
in the notation of [the two sides](../../prime-dyadic-sides.md).
Left means $i=0$, right means $i=1$. Each center admits a common
depth with odd pairing on both pairs. We did not restrict $j$ to
the range in that theorem or require either error to be small.

| Higher bit | Centers | Higher bit strictly wins | Reversals | $\min E_i<1$ | Needed extra bits to get below one |
|---|---:|---:|---:|---:|---:|
| Left | 88,435 | 82,910 | 20,862 | 58 | 41 |
| Right | 134,707 | 112,627 | 72,742 | 144 | 99 |
| Equal | 107,150 | — | 0 | 17 | 2 |

The higher bit wins in 195,537 of 223,142 unequal cases (87.63%).
In 93,604 cases the winner has **larger absolute error**.
Three scores tie exactly, at $N=48704,56864,64004$.
In each $a_N=a_{N+1}$ so $L_1=2L_0$ and $D_1=2D_0$.
For tabulation the left side is chosen in these three ties.

Consider what happens if we use only
$$
 b_i=1+\min\{v_2(P_{N+i-1}),v_2(a_{N+i})\}.
$$
The bit gain $m_i-b_i$ is positive exactly when these valuations
are equal. The last column counts centers with both
$|D_i|/2^{b_i}>1$ but some $E_i<1$. Thus 142 of the 219
successes need a gain. The smaller exponent $b_i$ itself
does not give a midpoint in the event of a gain.

The minimum is on the right at $N=1{,}599{,}968=32\cdot49{,}999$,
with $K=645{,}957$ and $(m_0,m_1)=(4,17)$. The two summands of
$L_1$ each have valuation eight, and their sum has valuation 16.
We get $0.00248806<E_1<0.00248807$. On the left at
$N=10{,}484$ we have $b_0=3$, $m_0=12$ and
$0.03886589<E_0<0.03886591$. These are finite comparisons.

## Verification

The [script](prime_sides.py) computes totients by sieving, then
rechecks each group minimum by trial division. It verifies
$K+3\le q-1<q+1\le2K+2$ with $q=N-K$ prime $3\bmod4$ and
both neighboring entries even. Every bit and valuation used
is read from a 48-term prefix. Compute
$2^{96}s_{N-1}=z+s_{N+95}$ with integer $z$ and
$0<s_{N+95}\le(N+97)/2$. Then
$D_0=s_{N-1}-a_N$ and $D_1=2s_{N-1}-a_N-a_{N+1}$.
All decisions use integer intervals.

In the [table](prime_sides.tsv) grouping is by $\min(j,10)$
and the higher bit. The minimum in each row lies between
$\mathtt{lo144}/2^{144}$ and $\mathtt{hi144}/2^{144}$.
The column `winner_gained` counts all centers with extra bits
on the chosen side, irrespective of the threshold.
Run from `experiments/adjacent`.

```sh
python3 -B prime_sides.py > /tmp/prime_sides.tsv
cmp /tmp/prime_sides.tsv prime_sides.tsv
```
