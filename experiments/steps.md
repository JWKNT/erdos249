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

## A real optimum that rounds one short

At depth $96$, width $69$, the true odd height is **434**, while the
[real optimum with integer moment and numerator](../one-unit.md) is
$$
 R_*=\frac{80484582627417718784667114}{185955305074034276372713}
     =432.81681367\ldots .
$$
So rounding this real answer up loses exactly one unit here.
The lower bound of 434 has a separate integer certificate.

Use the [three-coordinate projection](three.md#1-why-the-fourth-column-helps-both-minima-together)
$Z(y)=\sum_i y_i z_i$ translated to the start $K+3$. The index
of the projected integer relations in $(U,A)$ coordinates is one
in this case. The variables $(U,p)$ in the real optimum differ
from $(U,A)$ by an integral shear, so no classes are omitted.
Enumerating all projected candidates as in
[the wider interval check](three.md#3-bounding-the-heights-on-wider-intervals)
leaves just one triple up to sign whose real minimum is at most
433. The enumeration includes the rounding allowance in its
search radius. The triple with positive first coordinate is
$$
 v=\begin{pmatrix}
 134960226312766153866406\\
 3959348512272725138481155\\
 7913220874229319598033920
 \end{pmatrix}.
$$
For a supporting normal $n$ at this triple put
$w_i=n\cdot z_i$. We need the score $\sum_i w_i y_i=n\cdot v$.
Even discarding the last two coordinate constraints, the
**maximum** score at the specified first coordinate $U=v_0$
with integer digits of magnitude at most 433 is
$$
 724213675120386208247389242
 <724361243646759469062004026=n\cdot v.
$$
The vector of height 434 proves the upper bound.

Here is how the script maximizes the score. At step $i$ the
remaining quotient is $\lfloor U/2^i\rfloor+x$ for an integer
state $x$, initially zero. For outgoing state $t$, the current
digit must be $b_i+x-2t$, where $b_i$ is bit $i$ of $U$.
Both states stay in $[-433,433]$ by the recurrence. Store the
best score $D_i(x)$ so far for each reachable state. Then
$$
 D_{i+1}(t)=w_i(b_i-2t)+
 \max_{|b_i+x-2t|\le433}\big(D_i(x)+w_i x\big).
$$
A deque keeps the maximum as the permitted interval in $x$
slides to the right. At the end require the remaining quotient
to vanish. This fixes $t=-\lfloor U/2^{69}\rfloor$.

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

The fast check covers the nine widths with saved witnesses.
The first eight exact values in the table follow when these peaks
meet the lower bounds. The ninth uses the additional score
certificate above. The full check certifies each step
from the two intervals. If the lower endpoint at width $h$ times
five is at least the upper endpoint at $h+1$ times six, the step
passes. Interchanging upper and lower with a strict reverse
inequality certifies failure. The [output](steps.txt) lists
all bounds and decisions.
