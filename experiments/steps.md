# Does one extra column save a sixth?

Use the [one-column criterion](../relative-saving.md#4-a-test-using-just-one-additional-column).
At depth $K$ start at $K+3$, use $h$ consecutive columns, and
write $M_h$ for the minimum peak absolute integer coefficient
subject to the exact weighted equation and an odd current pairing.
A step passes if $5M_h\ge6M_{h+1}$. All widths
$K/2\le h<3K/4$ were tested at each depth below.

| $K$ | Steps passing | Steps failing | Undecided |
|---:|---:|---:|---:|
| 96 | 16 | 8 | 0 |
| 128 | 23 | 9 | 0 |
| 160 | 28 | 12 | 0 |

These give finite instances of the required saving. The open
part is to prove even one such step occurs at unbounded depths.

## Four exact drops

Both ends of the following steps have exact minima.

| Depth | Width change | Minimum before | Minimum after |
|---:|---:|---:|---:|
| 96 | 56 to 57 | 78,059 | 39,034 |
| 128 | 64 to 65 | 109,271,779 | 54,670,061 |
| 128 | 82 to 83 | 258,867 | 129,434 |
| 160 | 80 to 81 | 30,744,347,108 | 15,372,173,562 |

To find witnesses we chose a minimizing projected lattice point,
found a real lift on a supporting face of the cube image, then
rounded the corresponding carry variables. The search used Z3
to find small integer changes to the rounded carries that repair
the two endpoint sums. The saved vectors can be verified directly
without Z3. The lower bounds come from the real lifts allowing
a discrete choice of the projection. No solver status or
floating-point tolerance enters the checks.

## Reproduce

Run with python-flint installed from the repository root.

~~~sh
python3 -B experiments/steps.py --fast
python3 -B experiments/steps.py
~~~

The [script](steps.py) checks the [nine vectors](step_vectors.jsonl)
by directly summing the original shifted totients. For each
required width it computes the [certified interval](three.md#3-bounding-the-heights-on-wider-intervals)
using the same two-dimensional search, now with $a_i=\varphi(K+3+i)/2$.
Indeed the recurrence $V_i-2V_{i-1}=-2^K a_i+a_{K+i}$ holds at
any start. The Hermite calculation verifies the needed rank
and odd index for these finite intervals. The argument only
uses the full two-row lattice of the endpoints, so its first
two generators need not be independent. An explicit witness
improves the upper bound to its peak whenever smaller.

The fast check covers the nine widths with saved witnesses. The
first eight exact values in the table follow when these peaks meet
the lower bounds. The other vector, for $K=96,h=69$, gives a
peak of 434 against a lower bound of 433. Even at 434 the step
fails, since $M_{70}\ge365$. The full check certifies each step
from the two intervals. If the lower endpoint at width $h$ times
five is at least the upper endpoint at $h+1$ times six, the step
passes. Interchanging upper and lower with a strict reverse
inequality certifies failure. The [output](steps.txt) lists
all bounds and decisions.
