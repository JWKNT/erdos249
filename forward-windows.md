# How many close pairs can stay equal back to the same index?

Use $a_i=\varphi(i)/2$, $S=\sum_{i\ge1}2^{-i}\varphi(i)$ and
$$
 s_i=\sum_{j\ge1}2^{-j}a_{i+j},\qquad
 C_d(i)=\sum_{j=0}^{d-1}2^j a_{i-j},\qquad
 A_d(i)=C_d(i)\bmod 2^d .
$$
Say that a pair $e<f$ **splits by $b$** if $A_b(e)\ne A_b(f)$.
This note combines a restriction on the gaps of pairs that have
not split with a bound from multiplicativity on how many pairs
can use each gap. It also gives an integer prediction test with
a completely unread interval between two samples.

## 1. A common starting point

Let $X$ run over positive integers. Fix the sufficiently small
constant $c>0$ from the [affine estimate](affine-pairs.md), and set
$$
 \begin{gathered}
 n=\lfloor 2.55X\rfloor,\quad h=\lfloor c\sqrt{\ln X}\rfloor,\qquad
 M=\lceil X\exp(-c\sqrt{\ln X}/4)\rceil,\\
 B=\ln\ln X,\quad k=\lfloor2B\rfloor,\qquad E=2^k/B .
 \end{gathered}
$$

**Theorem.** If $S$ is irrational, at unbounded scales $X$ there
are at most $O(M)$ pairs **in total** satisfying
$$
 \begin{gathered}
 n+M\le e<f\le 2.7X,\qquad |s_e-s_f|\le Xe^{-100h},\\
                      A_{e-n}(e)=A_{e-n}(f).                    \tag{1}
 \end{gathered}
$$
The precision varies with the earlier endpoint. In particular,
the label comparison uses only entries strictly after $n$.
For any family of disjoint pairs we may start at $n+k$ instead,
at the cost of at most $M$ more exceptions.

For the two-position application restrict to
$$
              A_k(e)=A_k(f),\qquad |s_e-s_f|<E .                \tag{2}
$$
For large $X$ this is within the tolerance in (1).
Every splitting pair gives, at its first differing bit,
$$
 \begin{gathered}
 k<m\le e-n,\qquad A_m(e)-A_m(f)\equiv2^{m-1}\pmod{2^m},\\
                 |s_e-s_f|/2^m<1/(2B).                         \tag{3}
 \end{gathered}
$$
There are $\gg X/\ln X$ depths $K\in[X,1.05X]$ with
$a_{e-K}-a_{f-K}$ odd by the
[two-position sieve](pair-split.md#4-obtaining-the-odd-pairing).
The coefficients are $+1,-1$. If $S$ is rational with odd
denominator part $q$, then eventually $qs_i$ is integral and
$q A_k(i)\equiv-qs_i\bmod2^k$. Thus (2) gives $s_e=s_f$
exactly, and all comparisons in (1) for these pairs are equal.

Section 3 supplies a family of such pairs whose size divided by
$M$ tends to infinity, so the conclusion on the number of exceptions in (1)
is **equivalent** to irrationality. We have not established
that conclusion unconditionally.

## 2. Proof by separating the possible gaps

Write $x=2^{n-1}S$. If $S$ is irrational then at unbounded scales
$$
     \|u x\|_{\mathbb R/\mathbb Z}>2^{-M/2}
                  \qquad (1\le u\le2^{M/3}).                   \tag{4}
$$
Indeed otherwise choose a violating $u,p$ with
$|ux-p|\le2^{-M/2}$ for each large integer $X$.
Use primes on letters to denote the next scale.
Then $x'=a x$ with $a\in\{4,8\}$ and $M'-M\in\{0,1\}$
eventually by the derivative of the unrounded expression.
The integer $apu'-p'u$ has magnitude at most
$$
              8\cdot2^{M'/3-M/2}+2^{M/3-M'/2}<1 .
$$
So $p/(2^{n-1}u)$ is eventually constant and tends to $S$,
a contradiction.

At a scale satisfying (4), consider the set of positive integers
$$
        \mathcal D=\{d\le X:\|(2^d-1)x\|\le 2X2^{-M}\}.
$$
All members exceed $M/3$, and any two differ by more than
$M/3$. Indeed, given $d,d+r$ in this set, subtraction gives
$$
       \|(2^r-1)x\|\le(1+2^r)2X2^{-M},
$$
contradicting (4) for $1\le r\le M/3$. Thus there are
$O(X/M)$ possible gaps.

For a pair in (1), put $d=f-e$ and
$P_i=\sum_{j=3}^i2^{i-j}a_j$. The labels are reductions of
these prefixes. Since $P_f-P_e$ is divisible by $2^{e-n}$
and $P_i+s_i$ equals $2^{i-1}S$ up to the contribution at
indices one and two, we get
$$
        (2^d-1)x\equiv 2^{n-e}(s_f-s_e)\pmod1 .
$$
The early contribution after division is integral for $n\ge3$.
Hence $d\in\mathcal D$.

For **each** prescribed nonzero gap, the number of pairs in
$[X,5X]$ with $|s_e-s_f|\le Xe^{-100h}$ is $O(Xe^{-h/2})$
uniformly. This is the single-line bound in
[Sections 2–3 of the affine estimate](affine-pairs.md#2-independent-residues-and-isolated-shifts)
with the list $(1,0,\ldots,0)$ and line $f-e=d$.
That proof uses the product formula for $\varphi$ to isolate
the effect of one prime divisor at one forward shift.
Uniformity allows us to apply the bound to the gaps just found.
Their combined contribution is
$$
              O((X/M)Xe^{-h/2})=O(M).
$$
This proves (1). In fact the same bound applies to **all**
close pairs in $[X,5X]$ on the gaps in $\mathcal D$ regardless
of the position of their earlier endpoint.

The moving-denominator step by itself separates all the labels
in a short interval placed sufficiently far to the right of
$n$, as in [the rare-pair test](rare-pairs.md). Here $e$
can be as close as $n+M$ while $f$ can be a positive multiple
of $X$ farther along. Counting exceptions uses multiplicativity.

## 3. Selecting pairs in the two windows

Take $H$ as in [the sparse prediction test](jump-predictions.md#1-statement),
so with $\kappa$ as there
$$
         H=\lceil X 2^{-2B}\exp(\kappa\sqrt B)B^{30}\rceil .
$$
In particular $M=o(H)$ and $H=o(X)$. Use two intervals
$$
            [n-3H,n-2H],\qquad [n+k,n+H].
$$
In each retain endpoints with $A_k(i)=0$, and bin their forward
sums truncated at $F=\lceil\log_2(XB)\rceil-k+5$ terms into
intervals of width $E/2$. Equal bins guarantee (2), since the
omitted tail is at most $2^{-F}(i+F+2)/2<E/4$.

The [rare valuation estimate](rare-pairs.md#1-selecting-endpoints)
gives $\gg H\exp(-\kappa\sqrt B)B^{-15}\gg XB^{15}/2^k$
retained endpoints in each interval, even after excluding
the first $M$ positions. There are only $O(XB/2^k)$ bins.
Thus pairing consecutive indices within each bin gives
$\gg XB^{15}/2^k$ disjoint pairs per side. This grows faster
than $M$. Either side may instead be any family of pairs
satisfying (2), chosen using the data on its side.

## 4. Predicting one block from both sides

For **any** $1\le D\le H$ omit the entries at
$n-D+1,\ldots,n$. Use a left pair $l<t$ and a right pair
$e<f$. Put
$$
 \begin{aligned}
 U&=2^{n-t}\frac{C_{t-l}(t)}{2^{t-l}-1},\\
 V_n&=2^{-(e-n)}
     \left(C_{e-n}(e)+\frac{C_{f-e}(f)}{2^{f-e}-1}\right),\\
 \Pi_D&=U-V_n-2^D C_{n-D-t}(n-D).                             \tag{5}
 \end{aligned}
$$
This predicts the integer $C_D(n)$. All inputs use either
indices at most $n-D$ or indices greater than $n$.
Changing $D$ changes $\Pi_D$ only by an integer.
The equal-tail equation for $e,f$ gives
$$
       V_n-s_n=\frac{s_e-s_f}{2^{e-n}(2^{f-e}-1)} .           \tag{6}
$$
The analogous equation at $l,t$ gives the left estimate.
Thus under rationality every prediction is eventually exact.

Under irrationality at the scales of (4), **all but $O(M)$
disjoint right pairs** give a noninteger prediction against
**every** left pair, simultaneously for every $D$. Indeed, set
$A=2^{e-n}(2^{f-e}-1)$ and $J=2^{t-l}-1$. We have
$$
         A(V_n+P_n)=P_f-P_e .
$$
Consequently $V_n$ has even reduced denominator exactly when
the right pair splits by $e-n$. Since $U$ has odd denominator,
in that case the exact bit can be read from the prediction,
$$
              m=e-n+1+v_2(\Pi_D).                             \tag{7}
$$
Here $v_2$ on rationals subtracts the valuation of the denominator.
No scoring of a hidden term is required. In particular,
**nonintegrality alone at unbounded scales is equivalent to
irrationality**, with either window sampled as in Section 3.

There is also a bound on the left side. Restrict right pairs
to $e\ge n+M$. If any cell of the table of predictions is
integral, $U,V_n$ have the same reduced odd denominator $q_*$.
Equation (6) gives
$$
           \|q_* x\|\le E2^{-(e-n)}
$$
because $q_*\mid 2^{f-e}-1$ and $s_n\equiv x\bmod1$.
By (4), $q_*>2^{M/3}$. The order $r$ of two modulo $q_*$
divides both gaps, and $r\le f-e$. Using (6) with $2^r-1$
in place of $q_*$ shows $r\in\mathcal D$. The left gaps
are therefore among at most
$$
   \sum_{r\in\mathcal D}\lfloor H/r\rfloor
               \ll (H/M)(1+\ln(H/M))=O(X/M)
$$
integers by spacing and the choice of $H$. The same one-gap
estimate shows that **at most $O(M)$ left pairs in total**
can take part in any integral prediction. This last bound
does not require disjointness.

### Extracting a pair even for an odd denominator

Even at a single arbitrary large scale, a noninteger prediction
certifies a unit pair. More generally a wrong prediction gives
the nonzero integer
$$
 \begin{aligned}
   \Delta &= AJ(\Pi_D-C_D(n))\\
          &= 2^{n-l}A(P_t-P_l)-J(P_f-P_e).
 \end{aligned}                                                 \tag{8}
$$
Using (6) and its left analogue gives
$|\Delta|\le E(2^{f-l}+2^{t-l})$. At least one pair must split
by $1+v_2(\Delta)\le4H+k+2$. Both have the prescribed low
label and the required tail bound. Apply the odd pairing sieve
as in (3). For odd denominators the extraction may require
additional entries, even though the nonintegrality test did not.

## 5. Two predictions that allow an early stop on the right

We can also use an arbitrary single right pair, even one
chosen by stopping immediately at the first repeated key.
Take $n$ through **consecutive integers**, with
$X=\lfloor20n/51\rfloor$. For each $n$ fix any one admissible
right pair by a deterministic rule. Use it to define $V_n$
as in (5). Equation (6) gives $|V_n-s_n|<1/B$ since $e\ge n+k$.
There is no lower bound on the gap other than one.

At $n$ make two predictions for the very same omitted sum.
Use any one common left pair for both. The first is (5).
In the second replace $V_n$ by $(V_{n+1}+a_{n+1})/2$, using
the right pair selected at the next scale. Both use only
data outside the omitted block.

**At least one prediction is nonintegral at unbounded scales
if and only if $S$ is irrational.** In fact the difference
of predictions is
$$
          R_n/2,\qquad R_n=V_{n+1}-2V_n+a_{n+1}=o(1).
$$
If both are eventually integral then $R_n=0$ eventually.
Now $V_n-s_n$ doubles at each step and tends to zero, so it
is eventually zero. Since $V_n$ is rational and
$s_n\equiv2^{n-1}S\bmod1$, this implies rationality. The
reverse implication follows from exact equality of the paired
tails under rationality. In particular, at any late scale
where $R_n\ne0$, every choice of left pair gives at least
one noninteger prediction. This proof does not use (4).

For $R_n\ne0$ one can extract a split from **the two right
pairs alone**. Mark the next pair and its parameters with
primes. We have
$$
        AA'R_n=A(P_{f'}-P_{e'})-2A'(P_f-P_e)
$$
by the prefix identity and $P_{n+1}=2P_n+a_{n+1}$.
The absolute value is at most $AE'+2A'E$ by (6). Thus some
pair splits by precision
$$
     1+\lfloor\log_2(AE'+2A'E)\rfloor
              -\min(e-n,e'-n)\le\max(H,H')+O(1).
$$
This is a version of the
[four-edge comparison](translated-loops.md#3-a-four-edge-equivalence-with-longer-translations)
using consecutive starting points and much shorter windows.

## 6. Finite calculation

The [program](experiments/adjacent/forward_windows.py) uses
$X=2^j$ for $14\le j\le20$, $n=\lfloor2.55X\rfloor$,
$H=\lfloor X/24\rfloor$, $D=H$, $B=2$ and $k=3$.
It uses 128 forward terms for binning and a remainder bound
of $2^{-128}(i+130)/2$. The parameters serve to test the
identities at finite scales. Neither $M$ nor the asymptotic
sieve estimates are used.

The [seven runs](experiments/adjacent/forward_windows.tsv)
gave 2,838 disjoint left pairs and 2,632 disjoint right pairs.
Every right pair gave an even denominator, with the first
differing bit between 4 and 13 inclusive. The program checks
the predicted bit with the actual labels, bounds the error
and finds a legal odd current pairing for each right pair.

The cross products within the runs give **2,701,075**
predictions. They share endpoints. For **2,701,006** of these,
the odd parts of the reduced denominators differ, so even
multiplying the prediction by any power of two could not make
it integral. The program counts these mismatches using
$$
            q(i,j)=\frac{2^{j-i}-1}
                  {\gcd(2^{j-i}-1,C_{j-i}(j))}.
$$
The left denominator is $q(l,t)$ and the odd part on the right
is $q(e,f)$. It also counts the integral predictions by comparing
fractional parts with the same reduced denominator, and checks
(8) on one entire cell per run after the predictions.

For the 2,632 right pairs the column `Q1` counts cases with
$q(e,f)=1$. There were none. The columns `Q_half` and `Q_90`
count those with $q(e,f)>2^{g/2}$ and $q(e,f)>2^{0.9g}$,
respectively, where $g=f-e$. These gave **2,631** and
**2,629** pairs. The maximum of $g-1-\lfloor\log_2 q(e,f)\rfloor$
over a run is `max_loss`. Across all seven runs it never
exceeded 17. The column `full_order` counts cases with
$\operatorname{ord}_{q(e,f)}(2)=g$. The only exception was
$(e,f)=(84781,84791)$ with $q(e,f)=31$ of order five at gap
ten. That pair still split at bit seven. See the
[unconditional bound with larger real error](large-odd-pairs.md)
for a comparison.

For example $X=2^{18}$ gave $e=671227$, $f=676249$, $m=5$
and $K=262164$ with $|s_e-s_f|/2^m<3.422\cdot10^{-6}$.
The final five columns report the smallest certified upper
bound in each run, rounded up in units of $10^{-9}$, and its
witness. From `experiments/adjacent` run

```sh
python3 -B forward_windows.py > /tmp/forward_windows.tsv
cmp /tmp/forward_windows.tsv forward_windows.tsv
```

The proof controls even denominators under irrationality.
The observed predominance of **different odd parts** remains
unexplained. A single mismatch at unbounded scales for pairs
in (2) would already imply irrationality.
