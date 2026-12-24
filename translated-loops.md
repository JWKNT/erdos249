# An integer test for cancellation with two unit coefficients

Put $a_i=\varphi(i)/2$, $s_i=\sum_{j\ge1}2^{-j}a_{i+j}$ and
$S=\sum_{i\ge1}2^{-i}\varphi(i)$. Use
$$
 A_m(i)=\sum_{j=0}^{m-1}2^j a_{i-j}\pmod{2^m},\qquad A_0(i)=0.
$$
We start with pairs of nearby **real values**. Translate each
pair by a few steps. A closed walk through these translates yields
a single integer. If it is nonzero, one of the original pairs
has an exact midpoint. This works even if every vertex on the
walk came from a different pair.

We give an unconditional supply of short cycles, an equivalence
at larger translation distance and
[66 finite examples](experiments/adjacent/unit_loops.tsv). What
we cannot yet show is that any short cycle gives a nonzero
integer at unbounded scales.

## 1. A loop test using only the forward shifts

Use indices in $[2.4X,2.7X]$ for now. Select unordered pairs
$e,f$ with
$$
               A_k(e)=A_k(f),\qquad |s_e-s_f|\le E,             \tag{1}
$$
for $0\le k\le X$. We allow $k=0$ so that **only forward data**
are needed to select the pairs. For every pair and $0\le r\le R$
draw an edge from $e+r$ to $f+r$ with integer weight
$$
 W(e,f,r)=D_r(e)-D_r(f),\qquad
                  D_r(e)=\sum_{t=1}^r2^{r-t}a_{e+t}.
$$
Allow reversal by swapping $e,f$, negating the weight.
Keep parallel edges. Call the sum of the weights along a closed
walk its defect $\Delta$. A walk uses an original pair whenever
it uses any of that pair's translates.

**Loop test.** Suppose a walk of length $l$ with smallest and
largest shifts $r_-,r_+$ has $\Delta\ne0$. Some original pair
on it gives
$$
 \begin{gathered}
 A_m(e)-A_m(f)\equiv2^{m-1}\pmod{2^m},\qquad
 k<m\le 1+v_2(\Delta)-r_-\\
 \le 1+r_+-r_-+\log_2(lE),\qquad
              \frac{|s_e-s_f|}{2^m}\le \frac{E}{2^{k+1}} .      \tag{2}
 \end{gathered}
$$
The statement assumes the displayed upper bound on precision
is $\le X$ and that the labels used below start at indices at
least three, as in all applications. The
[two-position sieve](pair-split.md#4-obtaining-the-odd-pairing)
gives $\gg X/\ln X$ legal depths $K\in[X,1.05X]$ with
$e-K$ prime $3\bmod4$ and $a_{f-K}$ even. Thus the coefficients
$+1,-1$ give odd current pairing and precisely the midpoint on
the weighted columns.

Indeed, with signs set by the walk orientation, the recurrence
$s_{i+1}=2s_i-a_{i+1}$ gives
$$
  s_{f+r}-s_{e+r}=2^r(s_f-s_e)+W(e,f,r),
 \qquad \Delta=\sum_{\text{walk}}2^r(s_e-s_f).                 \tag{3}
$$
In particular $|\Delta|\le l2^{r_+}E$. For the integer prefixes
$P_i=\sum_{j=3}^i2^{i-j}a_j$ the same telescoping yields
$$
                    \Delta=\sum_{\text{walk}}2^r(P_f-P_e).
$$
Each summand is divisible by $2^{k+r}$. Some term must have
valuation at most $v_2(\Delta)$. At that pair read the first
differing bit, giving (2). In particular the proof need never
compute the full prefixes. A slightly sharper bound replaces
$l2^{r_+}E$ by the sum of the actual individual error bounds
times $2^r$.

If $E/2^k\to0$, a nonzero defect at unbounded scales proves
irrationality. Under rationality with odd denominator part $q$,
eventually both $q s_i$ and $q s_{i-k}$ are integral since $i-k\to\infty$.
Hence $q s_i\equiv-q A_k(i)\bmod 2^k$.
Thus every pair in (1) would satisfy $s_e=s_f$, making all
defects zero, even without a length restriction.

## 2. Many short cycles are guaranteed

Use $B=2X+3$, $H=\lfloor0.999X\rfloor$, $I=[B,B+H)$, and
$k=(2-o(1))\ln\ln X$ as specified in
[the disjoint close-pair bound](close-units.md). In this larger
interval legal depths can be taken in $[0.9998X,X]$ by the
same argument there. Select $\lceil X/500\rceil$ disjoint
pairs from (1) there with $E=0.39$ by the indicated finite
search. Let $R=\lceil c\log_2\ln X\rceil$ for fixed $c>0$.

The multigraph has at most $H+R$ vertices and at least
$X(R+1)/500$ edges. We can produce $\gg XR$ cycles of length
$O(\ln X)$ linearly independent as signed edge vectors. For
each edge in turn, omit it if its endpoints already have a
path of length $\le 2t-1$ in the retained graph, where
$t=\lceil\log_2(2X)\rceil$. The edge and the path give a
cycle containing no other omitted edge. The retained graph
has no cycle of length $\le2t$. It has fewer than four times
as many edges as vertices. Otherwise successively deleting
vertices of degree below four leaves a nonempty graph of
minimum degree at least four. There is no parallel edge, and
breadth-first expansion for $t$ steps gives at least
$1+4\sum_{j=0}^{t-1}3^j>2X$ vertices, a contradiction.

If any one of these cycles has nonzero defect, we have
(2) with
$$
                   m\le (1+c)\log_2\ln X+O(1).
$$
Independence of the edge vectors does not imply independence
of their evaluations on totients. In fact if $1+c<2\ln 2$
then (2) forces all those defects to be zero for large $X$.
The inequality $1+c>2\ln 2$ leaves room for a nonzero answer.
Even here, [the odd divisor obstruction](loop-divisors.md)
allows us to keep all but $o(X)$ pairs while forcing every such
short cycle to have zero defect.

## 3. A four-edge equivalence with longer translations

Use the same interval $I$ and select just **one** of the
$0.39$ pairs at each sufficiently large integer $X$, by any
rule. Write $e<f$ for that pair and $g<h$ for the pair at
$X+1$. Use the smaller of the two low-bit counts. Put
$d=f-e$, $v=h-g$, $j=\max(e,g)$. Draw the four-edge walk
$$
                 j,\ j+d,\ j+d+v,\ j+v,\ j .
$$
The first and third edges are translates of the first pair,
the others translates of the second pair. In particular
$r_+\le H+3$ since $j-e+v$ and $j-g+d$ are at most the span
of the two intervals. Even when the walk repeats a vertex
or cancels identically the following assertion holds.

**$S$ is irrational if and only if these walks have nonzero
defect at unbounded scales.** In that event (2) gives
$m\le H+5$ and the original positions admit odd current
pairing. To use a single depth range for either possible
pair, take $0.99985X\le K\le X$, still of positive proportional
length. Both intervals give legal positions for large $X$.

For the proof let $b_{ef}$ be the unique rational number with
$$
              s_e-s_f=(2^{e-1}-2^{f-1})(S-b_{ef}).
$$
It is rational because $s_n-2^{n-1}S$ is integral for large
$n$. Define $b_{gh}$ in the same way. By (3),
$$
 \begin{aligned}
 \Delta
     &= 2^{j-e}(1-2^v)(s_e-s_f)
              +2^{j-g}(2^d-1)(s_g-s_h)\\
     &= 2^{j-1}(2^d-1)(2^v-1)(b_{gh}-b_{ef}).
 \end{aligned}
$$
If the defects eventually vanish, the chosen rational is
identical at all late scales and converges to $S$. Conversely,
rationality makes both differences zero eventually by Section 1.
The large translation allowance is essential to this proof.
The construction does not prove the short-cycle condition of
Section 2.

## 4. A search using consecutive pairs in sorted order

For each low label sort the positions by their observed tail
value. Join consecutive positions in this order, processing the
resulting original pairs by increasing distance. At each pair
impose, for every $0\le r\le R$, the integer equation
$$
           z_{f+r}-z_{e+r}=W(e,f,r).
$$
Consecutive pairs suffice. Any pair below a given distance is
joined by a chain of consecutive pairs below that distance, and
the weights of the translates by the same $r$ telescope.
The equations include only differences. Joining components
adds a tree edge, and a new equation inside a component either
agrees with its tree path or gives a nonzero defect.
A disjoint-set data structure with integer differences to the
parent implements this test. Thus we can find the first
inconsistent distance for the recorded values without reading
any higher bits of $A$. We use the higher bits only to extract
a pair from the resulting walk.

The [search](experiments/adjacent/unit_loops.cpp) uses the
interval $[2.4X,2.7X]$, $X=2^j$ for $12\le j\le22$.
It tests $k=0$ and $k=\lfloor\log_2 j\rfloor$, with the
second choice written $k_*$ below. All 66 searches found a
nonzero defect. Here are upper bounds, rounded up, for the
largest values over the eleven scales in each row. The
threshold $E$ includes the tail truncation error.

| Low bits | Maximum shift $R$ | $E/2^k$ | $\lvert s_e-s_f\rvert/2^m$ for extracted pair | Largest $m-k$ |
|---|---|---|---|---|
| 0 | 1 | 0.574 | 0.257 | 2 |
| 0 | 4 | 0.164 | 0.041 | 3 |
| 0 | $j$ | 0.054 | 0.0132 | 2 |
| $k_*$ | 1 | 0.247 | 0.0742 | 1 |
| $k_*$ | 4 | 0.0766 | 0.0383 | 1 |
| $k_*$ | $j$ | 0.0213 | 0.0107 | 3 |

For example at $X=2^{22}$, $k=4$, $R=22$ the first
inconsistency has 23 edges. It gives $e=10771496$,
$f=10973109$, $m=6$, $K=4194309$, with normalized
difference below $0.001574$. The improvement with $R$ is
empirical. These scales do not establish an asymptotic rate.

### Reproduction and verification

From $\texttt{experiments/adjacent}$ run

```sh
c++ -O3 -std=c++17 -Wall -Wextra unit_loops.cpp -o /tmp/unit_loops
/tmp/unit_loops > /tmp/unit_loops.tsv
cmp /tmp/unit_loops.tsv unit_loops.tsv
python3 -B check_unit_loops.py
```

The scanner uses a segmented totient sieve and the floor of
$2^{32}$ times each truncated tail, with a common cutoff
at least 100 terms past the last endpoint. The omitted scaled
amount is less than one by $\varphi(i)\le i$. If the recorded
distance is $d$, then the actual distance is below
$(d+2)/2^{32}$. The columns `threshold32` and `diff32` give
the triggering distance and the distance of the extracted pair.
The rank counts original pairs processed. Each `vertex:shift`
entry gives the initial vertex and shift on one directed edge
to the next listed vertex, wrapping to the start.

The [checker](experiments/adjacent/check_unit_loops.py)
uses independent trial division and 128 forward terms with
integer error bounds. It verifies every saved loop, its
nonzero defect and valuation, the precision and error bound
of the extracted pair, and its depth and parity. Reproducing
the search checks the order in which the loops were found.
