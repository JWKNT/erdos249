# Consecutive extra gains after doubling

The [multiple-jump proof](../../../successive-ties.md) forces
an unbounded number of consecutive gains on one pair. Here
we test the levels and odd pairing directly. Write $a_i=\varphi(i)/2$
for $i\ge3$, $P_2=0$, $P_i=2P_{i-1}+a_i$,
$s_i=\sum_{l\ge1}2^{-l}a_{i+l}$, $\Delta f_j=f_{n+j}-f_{v+j}$
and $M_i=1+v_2(\Delta P_i)$.

The [broad scan](broad.tsv) uses $128\le n<v<2^{29}$ with prime predecessors,
equal totients, and a nonempty depth range, grouped by
$2^{j-1}\le v<2^j$. The [narrower scan](tie_runs.tsv) also requires $2^{j-1}\le n$,
$5v\le7n$ and stops at $j=28$. Filter 1 additionally requires
$m=v_2(v-n)\le16$ and $P_{n-2}=P_{v-2}=0\bmod2^m$. Filter 0
does not. Require $M_i>M_{i-1}+1$ for all $1\le i\le r$ after
$M_0=M_{-1}+1$ as in [the drop argument](../../../two-position-drops.md).

Try $\lfloor(v+1)/3\rfloor\le K\le\lfloor(n-r-5)/2\rfloor$
until the current half-totients at $n-1-K,v-1-K$ are odd and
even respectively. Counts are before this test. All potential
winners are checked. Each run contributes to shorter lengths too.

Of 707,353,502 broad candidates for length two, the results
under filter 0 with best parity-checked examples are below.
The two threshold columns count certified bounds on the final error.

| Length | Count | Below $1/2$ | Below $1/16$ | $(n,v,K)$ | Levels | Final upper bound |
|---:|---:|---:|---:|---|---|---:|
| 2 | 10,268,338 | 761 | 119 | 374,492,167 | 1,2,4,6 | 0.00015818 |
| 3 | 247,148 | 51 | 10 | 100444650,107474250,35824755 | 4,5,7,13,15 | 0.00756473 |
| 4 | 1,584 | 1 | 0 | 128913770,135306980,45102350 | 1,2,4,6,8,17 | 0.409286 |
| 5 | 2 | 0 | 0 | 167372862,178609032,59536350 | 1,2,4,6,8,12,16 | 2.88123 |

The second run of five has $(475679750,495871464,165290522)$
and levels $1,2,4,6,9,11,13$. None reached six. Both runs of
five pass filter 1. The first row has both errors after the jumps below
$1/2$, with current entries 51 and 54.

## Why the last two errors differ

Let $e_i=\Delta s_i/2^{M_i}$ be the signed normalized error.
At a jump of size $d=M_i-M_{i-1}\ge2$, the recurrence for
$\Delta P_i$ forces $v_2(\Delta a_i)=M_{i-1}$. Thus the tail
recurrence gives
$$
  2e_{i-1}-2^d e_i=\frac{\Delta a_i}{2^{M_{i-1}}}\in2\mathbb Z+1,
  \qquad
  \max(|e_{i-1}|,|e_i|)\ge\frac1{2+2^d}.
$$
Two successive errors below $1/16$ require $d\ge4$.
The broad scan certified no run with every error after a jump below $1/16$.

For $n=374,v=492$, the common totient is 160. The two positions
at $K=167$ are 206 and 324. The totient differences at the
next two steps are $-248$ and $-32$, giving ties at both.
Here $d=2$ at the last jump and $\Delta a_2=-16$, so
$2e_1-4e_2=-1$. The signed scores are approximately
$e_1=-0.499683641$ and $e_2=0.000158180$.
Thus the very small final error forces the preceding one to be
near $-1/2$.

## Reproduction

Write $D_i=\sum_{l=1}^{48}2^{48-l}(a_{n+i+l}-a_{v+i+l})$.
The score $(2|D_i|+v+i+50)/2^{49+M_i}$ bounds the normalized
error by the larger tail remainder. The integer score column
multiplies by $2^{97}$. Mode 0 minimizes the final score.
Modes 1 and 2 minimize the maximum starting at $i=1$ and $i=0$,
respectively. No candidate exceeded the 48-bit level cap.
The [verifier](check.py) checks all 255 broad and 231 narrower
saved rows by trial division. Different modes can select the
same pair. Run these commands from this directory.

~~~sh
clang++ -std=c++20 -O3 -Wall -Wextra tie_runs.cpp -o /tmp/tie_runs
/tmp/tie_runs 29 broad > /tmp/broad.tsv
cmp /tmp/broad.tsv broad.tsv
python3 -B check.py broad.tsv broad
/tmp/tie_runs 28 > /tmp/tie_runs.tsv
cmp /tmp/tie_runs.tsv tie_runs.tsv
python3 -B check.py tie_runs.tsv
~~~
