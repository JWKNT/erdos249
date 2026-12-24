# Matching the leading and trailing digits on two entire windows

We vary a prime multiplier in the [one-sided construction](chen-exterior-drop.md).
For every sufficiently large scale, there is one family of prime multipliers
with nearly all the available bits of variation modulo $2^h$, even though
the following digits agree **at every corresponding slot** of both windows.

* The low $\lfloor(\ln\ln X)/4\rfloor$ bits.
* The high $(1-o(1))\log_2\ln X$ bits, using a common length for the integers.
* On the last $h$ slots of each window the high $2h$ bits.

The matching is unconditional. Under rationality, differences of weighted
sums of just the remaining middle digits would have to realize a prescribed
half-period at $h-o(h)$ different powers of two. We give the exact
implication and the part still missing in Section 2.

## 1. The family

Put $L=\ln X$, $B=\ln L$ and use
$$
 X=2^{\lfloor n/16\rfloor},\quad h=\lfloor c\sqrt n\rfloor,\quad
 t=3h,\quad Q=\text{odd part of }\lfloor\sqrt{\log_2 n}\rfloor!,
 \quad N=6nw,\quad a_m=\varphi(m)/2 .
$$
Take $c>0$ sufficiently small. Choose one of the
[two progressions](chen-exterior-drop.md#3-choosing-multipliers-by-congruences)
$w\equiv b\bmod 4R$, $R$ odd, $b\equiv3\bmod4$, with
$\gg X/(R L)$ primes in $(X,2X]$ and $4R\le X^{.01}$.
All primes of $R$ exceed $L^{20}$ eventually. Retain primes satisfying
[the exceptional predecessor estimate](chen-exterior-drop.md#4-just-one-untreated-predecessor).
They still number $\gg X/(R L)$.

In particular each row has two unit signs, odd pairing, visible entering
level between $h$ and $2h+o(h)$, a drop to $1+v_2(\varphi(6n))$ and $t$
one-bit rises. Here we use
$$
 a_{9N}-a_{8N}=a_N=\varphi(6n)(w-1)/2 .
$$
These assertions concern the longer rise, without imposing an adjacent
identity on the two increments.

Use the same truncation on every row, with a little extra room. Write
$$
 \begin{aligned}
 F&=\lceil\log_2(3072QnX)\rceil,\qquad J=\lceil\log_2(64nX)\rceil,\\
 m_{b',r}&=6b'nw+r,\qquad b'\in\{8,9\},\quad t<r\le F,\\
 s&=\lfloor B/4\rfloor,\qquad
 u=\lfloor\log_2(L/B^{10})\rfloor,\qquad
 u_r=\begin{cases}u&r\le F-h,\\ 2h&r>F-h.\end{cases}
 \end{aligned}
$$
All slot values $a_m$ fit into $J$ bits and $F<n$ eventually.
The shared digits at slot $m=m_{b',r}$ are
$$
                 a_m\bmod 2^s,\qquad
                 \left\lfloor a_m/2^{J-u_r}\right\rfloor .       \tag{1}
$$

**Claim.** There is a set of retained primes meeting at least
$2^{h-o(h)}$ different classes modulo $2^h$ on which (1) is identical
slot by slot. The primes can all lie in one interval of length
$2X^{7/8}$ and be congruent modulo every prime power up to $\eta L$
for a small absolute $\eta>0$. They can share the **same entering
level** and the **same positive position** for the odd pairing.
Alternatively the pairs can be read at a common depth.

## 2. A test on the middle digits alone

Number bits from zero. Let $G=\lceil\log_2(128QF)\rceil$.
In $a_{m_{b',r}}$ retain only the bits at positions
$$
            r-G\le j<\min(r+h,J-u_r) .                           \tag{2}
$$
Keep their place values and put all other bits equal to zero. Call the
result $d_{b',r}(w)$. The lower end exceeds $s$ eventually. Since
$F-J=O(\log L)$ and $G=O(\log L)$, the range is empty on the last
$h$ slots. Form
$$
              M(w)=Q\sum_{r=t+1}^{F-h}2^{-r}
                            (d_{9,r}(w)-d_{8,r}(w)).
$$

Write $e=v_2(\varphi(6n))$. For **all but $o(h)$** integers
$2\le k\le h-e$, there exist two primes $w,w'$ in the single
family of Section 1 with $v_2(w-w')=k$. If $S$ is rational then
eventually **every** such pair satisfies
$$
 \operatorname{dist}\big(M(w)-M(w'),\,
                  2^{k+e-1}+2^{k+e}\mathbb Z\big)<1/8.          \tag{3}
$$
In particular the two observations cannot be within $1/8$ of
each other modulo $2^{k+e}$. A violation at unbounded $n$ would
prove irrationality. We do not show that a violation occurs.

For the existence of the pairs, expose the prime residues modulo
$2^h$ one bit at a time, low bit first. Unless some two have
difference of valuation $k$, lifting from $2^k$ to $2^{k+1}$
cannot increase the number of distinct classes. Each other step
at most doubles that number. The claim gives at least $h-o(h)$
doubling opportunities. Discarding the first two and the last
$O(\log n)$ steps is harmless.

For (3), the [prefix recurrence](chen-exterior-drop.md#2-the-shorter-observation)
under rationality predicts
$$
 Q\sum_{r=t+1}^{F}2^{-r}(a_{m_{9,r}}-a_{m_{8,r}})
      \equiv -Q\varphi(6n)(w-1)/2+\epsilon_w\pmod{2^h}
$$
with $|\epsilon_w|\le Q(9N+F+2)2^{-F}<1/24$ eventually.
In the difference between two rows, the common high bits cancel
exactly. Any other bits at or above $r+h$ vanish modulo $2^h$.
Removing the bits below $r-G$ costs at most $QF2^{-G}\le1/128$
per row, since the two discarded nonnegative remainders at a
slot each lie in $[0,2^{r-G})$. Thus the total error is below
$2(1/24+1/128)<1/8$. The predicted difference has valuation
$k+e-1$, proving (3). The low-bit agreement in (1) is an extra
constraint on the family. The error estimate itself needs only
the high-bit agreement.

## 3. Counting with a fixed record of small prime divisors

We prove the claim by comparison with independent residues for
**integers** in the progression. We need accuracy $o(1/L)$ to keep
a positive fraction of the available primes. This avoids a prime
distribution estimate for each separate record.

Partition $(X,2X]$ into $\lfloor X^{1/8}\rfloor$ equal intervals.
Further partition by residues modulo $W=\operatorname{lcm}(1,\ldots,
\lfloor\eta L\rfloor)$, taking $\eta$ small enough that $W\le X^{.01}$
by the Chebyshev bound. In each nonempty cell of the progression
there are $\gg X^{.85}$ integers. The low bits of $w$ through
$2^{v_2(W)}$ are fixed. Further fixing $w\bmod 2^h$ still leaves
$\gg X^{.84}$ integers. Before this last fixing the extensions are
uniform up to a relative error $O(X^{-.83})$ by direct counting.

In a cell we may select at most $L/B^4$ slots, depending only on
the cell. Record the prime divisors of their arguments through
$L^{10}$. On at most $2h$ fixed slots, included in the selection,
continue to $Y=2^{4h}$. We may also do this for just one slot.
Primes dividing $4RW$ are deterministic. At any other prime a
linear form either gives a constant test or singles out one residue.
Group coincident residues so that a positive record at a prime
specifies just one residue.

**Comparison.** In each cell, even after fixing $w\bmod 2^h$, the
record law differs by $o(L^{-4})$ in total variation from using
independent uniform residues at the remaining odd primes. This
latter law is independent of the dyadic extension.

Here are details of the elementary truncation, following the
[block argument](carry-density.md#4-transferring-the-truncated-model-to-consecutive-integers).
On $\eta L<p\le L^{10}$ the sum of hit probabilities is
$O(L/B^4)$ by the prime reciprocal sum, and each probability is
below $1/2$. Use an even cutoff $b_0\asymp L/B^2$.
Above $L^{10}$ use blocks
$(Y^{2^{-i-1}},Y^{2^{-i}}]$ cut off at $L^{10}$.
Each has sum of probabilities $O(h)$ and individual probabilities
below $1/2$. Use the next even cutoff above $C h$ on each such
block, for a sufficiently large absolute $C$.

For a block with mean at most $\mu$ and cutoff $b$, the independent
expectation of the binomial moment of order $b+1$ is at most
$(\exp(1)\mu/(b+1))^{b+1}$. For our choices this is
$\le \exp(-2\mu)L^{-10}$ for large $L$. This bounds the probability
of more than $b$ hits, and also the Bonferroni error for requiring
no hits at any subset of that block. In the latter application
the true no-hit probability is at least $\exp(-2\mu)$.

For each record with at most the cutoff many hits per block,
require its positive hits and majorize the remaining no-hit
conditions in each block by the even Bonferroni sum. The product
is nonnegative and majorizes the record indicator. By independence
its model mean is at most $(1+L^{-10})^{O(B)}$ times the record
probability. Transfer all these upper bounds, and the binomial
moments for excess hits, to integers by the Chinese remainder
theorem. Every expanded term specifies one residue at each of
its primes, with error $O(X^{-.84})$ per term. In a block of
upper endpoint $y$ and cutoff $b$ there are at most
$(1+y^2)^{2b+2}$ choices of the prescribed hits and expansion
terms together. The product of the counts, including the choice
of exceptional block for the excess moments, is at most
$$
                   \exp\{O(L/B)+O_C(h^2)\}<X^{.1}
$$
on shrinking $c$, since the upper log endpoints above $L^{10}$
sum to at most $2\ln Y$. Summing the excess and the positive
errors gives the comparison. Only upper bounds are needed since
both laws have total mass one.

## 4. Recovering all high words from the records

For $m=6b'nw+r$ and $z\ge\eta L$ use
$$
       f_z(w)=\frac{m}{2^{J+1}}\prod_{p\le z,\ p\mid m}(1-1/p).
$$
The normalized value $a_m/2^J$ differs from $f_z$ by at most
$\sum_{p\mid m,\ p>z}1/p$. Evaluate the linear factor at the
midpoint of the interval in Section 3, keeping the recorded product,
to define $\widetilde f_z$. This adds an error $O(X^{-1/8})$.

For any single slot and $z=\eta L,L^{10}$ or $Y$, the fraction
of all integers of the progression with $\widetilde f_z$ within
$\rho$ of a multiple of $2^{-v}$, for $0\le v\le 2h$, is
$$
       \ll B\,2^v(\rho+X^{-1/8})+o(L^{-4}).                    \tag{4}
$$
Indeed first fix the residue modulo $W$. In the comparison model
the law of the recorded product for that slot is the same on
each interval. For a fixed product the normalized affine function
of $w/X$ has slope $\gg1/B$ provided the number of prime hits beyond
$\eta L$ is at most $B^2$. The initial product is $\gg1/B$ by
Mertens and the additional factors cost $O(B^2/L)$ under that
restriction. The exceptional model mass is $o(L^{-5})$ by the
binomial moment bound, since the expected count is $O(B)$.
Here deterministic factors above $\eta L$ from primes dividing
$6b'n$ number $O(B)$, and those of $R$ exceed $2^{4h}$ and do
not enter. With fixed product, count interval midpoints in
$O(2^v)$ subintervals of length $O(B\rho)$ in the normalized
coordinate. Actual interval masses for this residue are uniform
up to relative error $O(X^{-.83})$. The one-slot comparison of
Section 3 now gives (4).

For the initial approximation $z=\eta L$, all slots on all but
$o(1/L)$ of the integers have errors at most $C_1 B^2/L$ for
a fixed large $C_1$. In fact through $L^{10}$ the hit count
above $\eta L$ is at most $B^2$ for each slot outside a set of
proportion $o(L^{-4})$ per slot, by the same comparison.
Beyond $L^{10}$ there are deterministically $O(L)$ prime
divisors, contributing $O(L^{-9})$.

Select the slots with $r\le F-h$ whose initial approximation
is within $C_1 B^2/L$ of a multiple of $2^{-u}$, and add the
last $h$ slots of both windows. The rule depends only on the cell.
The expected number of selections is $O(L/B^7)+2h$ by (4).
To discard cells with more than $L/B^4$ selections we need
a bound **among primes**. In any union of cells the proportion
of primes is $O(B)$ times the proportion of integers there.
Apply Brun–Titchmarsh in each interval modulo
$\operatorname{lcm}(4R,W)$, counting only reduced classes.
The length is $\asymp X^{7/8}$, the modulus is $\le X^{.02}$,
and the modulus divided by its totient is $O(B)$ by Mertens
and the sizes of the primes of $R$. Divide by the lower bound
in Section 1. Thus Markov's inequality loses only $O(B^{-2})$
of the primes.

On the retained cells use Section 3 for the selected slots.
At $z=L^{10}$ and $z=Y$ the error in the midpoint approximation
is deterministically $O(L/z+X^{-1/8})$. Apply (4) with $v=u$
and $v=2h$ respectively and these error bounds for $\rho$.
A union bound over the full windows costs $o(1/L)$ of the
integers, since $2^u\le L/B^{10}$ and $Y=2^{4h}$. Hence, outside
a negligible proportion of the primes, rounding down the indicated
approximations on their respective grids gives **every** upper
word in (1). Use the initial approximation on unselected slots.

## 5. The low words have a short description

For each slot retain the primes
$$
        L^{20}<p\le X^{1/B^4},\qquad p\nmid R .
$$
The residues $w=0$ and $m=0$ at such a prime are distinct
singletons since $0<r<n$ and $6b'n=O(L)$. Set
$Z=\sum_{p\mid m}\min(3,v_2(p-1))$ over these primes.
If $a_m\bmod 2^s$ is nonzero then $Z\le s$.

Average over integers of the progression the product of the
condition that $w$ avoids zero at every retained prime and
$3^{-Z}$. Its independent model mean is
$$
 \prod_p(1-1/p)
 \prod_p\left(1-\frac{1-3^{-\min(3,v_2(p-1))}}{p-1}\right)
 \le \exp\{-(1+43/54)B+O(\ln B)\}.
$$
Indeed the reciprocal sum is $B+O(\ln B)$ and the three marks
have respective proportions $1/2,1/4,1/4$ in this sum, up to
$O(\ln B)$ additive errors, by the
[fixed progressions modulo eight](prime-poisson.md#1-weighted-prime-sums).
Their weighted average is $11/54$. Removing divisors of $R$
costs $o(1)$.

An even Bonferroni truncation at order $B^2+O(1)$ transfers
this upper bound with additive error $o(L^{-5})$. Each local
factor is one minus a number in $[0,1]$ supported on the two
roots, so the same inequalities apply by independent thinning.
The next model binomial moment is at most
$(O(B)/B^2)^{B^2+O(1)}$ and the expanded terms number
$\exp(O(L/B^2))$, each counted by the Chinese remainder theorem.
Every prime $w$ avoids all zero roots for $w$.
Dividing by the prime density and multiplying by $3^s$ shows
that the probability of a nonzero word among retained primes
is at most
$$
            L^{-43/54+(\ln3)/4+o(1)}\le L^{-.52}
$$
eventually. Consequently all but $o(1)$ of the primes have at
most $L^{.49}$ nonzero low words over both windows. Their
locations and contents take $O(L^{.49}B)=o(h)$ bits in total.

## 6. Keeping the variation of the multiplier

The surviving primes have density $\gg1/L$ among all the
integers in the progression. Group them by cell and record
of Section 3, retaining only the primes where the reconstruction
of Section 4 is correct and the short description of Section 5
applies. Suppose each group met fewer than
$2^{h-v_2(W)}/L^2$ distinct classes modulo $2^h$. For each
cell and record list just the represented classes. In the
independent comparison, conditional on the cell, the chance of
membership in this list is at most $L^{-2}$ by independence of
the uniform dyadic extension from the record. The comparison
and the counting error in Section 3 add $o(1/L)$ to this
probability among integers. This contradicts the surviving
density. Empty or discarded cells can use empty lists.

Thus one group has at least $2^{h-O(\log L)}$ classes with the
same high words. Pick one prime per class and partition by the
low-word descriptions. Some part has at least $2^{h-o(h)}$
classes.

Finally fix the entering level by pigeonholing over $O(h)$
possibilities. For each remaining row there are
$\gg nX/L$ primes $U\equiv3\bmod4$ in $[5.4N,5.5N]$ with
$a_{U-N}$ even, by the
[translated-prime bound](pair-split.md#4-obtaining-the-odd-pairing).
For these choices the positions $U,U-N$ give odd pairing at
depth $K=9N-1-U$ with linear slack in the allowed range
through the rise. Pigeonhole over $O(nX)$ possible values of
$U$, losing a factor $O(L)$ in the row count. The resulting
rows have a common positive position. We can further pigeonhole
over the possible $K$ from the original lists of admissible
choices on these rows, losing another factor $O(L)$. This
gives a second way to read the family at one common depth,
with the positive position now allowed to vary. All these
losses take only $O(\log L)$ bits. This proves the claim.

## 7. Two finite checks

[Integer verifier](experiments/adjacent/returns/exterior_words.py).
The finite search used $n=81$, $Q=1$, $e=1$. It looked for
$2^h\mid C_0$ and $2^{h+i}\mid A_i$ for $1\le i\le t$ in
the notation of the [drop](chen-exterior-drop.md#1-parameters-and-claims).
These are sufficient for the same predicted congruence if the
denominator of $S-3/4$ divides $Q\,2^{8N-1-h}$ on each row.
Indeed, after the $t$ steps the factor on $S-3/4$ has valuation
$8N+t-1$ before allowing for the denominator. This condition is
only sufficient. A fixed unknown denominator need not meet it
at the tested scales.

* At $X=2^{24}$ use $w=21172439$, $w'=20482619$, $h=3$, $t=4$.
  Both rows have levels $4,2,3,4,5,6$ and share the positive
  position $51449026891$ with odd pairing. There is also an
  alternative placement at common depth $30869416482$.
  Here $k=2$. The measured difference of the middle sums modulo
  eight is $20863/8192$, about $2.547$, with total error below
  $.107$. The required midpoint would be four.
* At $X=2^{23}$ take $12190231,12053611,11973167,11109331$,
  representing all four classes $3\bmod4$ modulo sixteen.
  Here $h=4$, $t=2$. The common positive position is
  $29622261479$. The entering levels are $5,14,5,6$, followed
  in every case by $2,3,4$. The rise in this example is short.
  All six pairwise comparisons miss the prescribed midpoint
  by more than $1/8$. Each total error is below $.116$.

These checks use shorter rises and adjusted widths at small
sizes. They verify equality of the lowest bit everywhere and
of the top two bits at even offsets and one at odd offsets,
replacing the high widths on the last $h$ slots by $(2,3,5)$
and $(4,3,3,3)$ respectively. For (2) use lower limit
$\max(1,r-G)$ since the bottom bit already cancels. Omit all
last $h$ slots. Their cost per row is at most
$\sum_{r>F-h}2^{J-u_r-r}$ through $F$ after removing the
common upper bits. For the tail after $F$ use
$(9N+F+2)2^{-F-1}$, bounding the absolute difference of
two nonnegative tails by the larger bound. The verifier
adds all bounds with integer arithmetic. These examples do
not establish violations at unbounded scales.
