# Thresholds for covering every residue in the random phase model

The [coverage scan](coverage.md) suggests three different scales.
All three have matching upper and lower bounds up to constants
in the [comparison using a free binary phase](../../pair-cover.md).
This comparison reproduces the exact labels at $x=S$. The
probability statements concern Lebesgue measure over $x\bmod1$.
They give no conclusion at that particular input.

Use the $K$ columns $K+3\le n\le2K+2$, calling them odd or
even by the parity of $a_n=\varphi(n)/2$. All columns used
together must be distinct. Write $L=\ln K$.
For $M=2^m\le K^2$ set $i=K+n$ and use labels
$$
 \begin{aligned}
 b_i&=\sum_{u=1}^{\lceil10\log_2 K\rceil}2^{-u}a_{i+u},\\
 Z_i(x)&=\lfloor 2M\{2^{i-m-1}x\}\rfloor,\\
 B_n(x)&=\lfloor Z_i(x)/2+3/4-b_i\rfloor\bmod M.
 \end{aligned}                                                 \tag{1}
$$
These are the formulas of the linked comparison with divisor one.
Indeed $M s_{i-m}-s_i$ is the integer last-$m$-term label,
$s_{i-m}\equiv 2^{i-m-1}S\bmod1$ and $0\le s_i-b_i\ll K^{-9}$,
where $s_j=\sum_{u\ge1}2^{-u}a_{j+u}$. The net rounding perturbation
at $S$ before the final floor lies in $(0,1)$. Thus
$B_n(S)=W_K(n)\bmod M$. For every $x$ these labels are consistent
on reduction, since decreasing $m$ just deletes the leading bit
of $Z_i$.

Write $E$ for the sums using up to two signed even columns,
including zero.

**Theorem.** For almost every $x$ and all sufficiently large $K$,

* the largest dyadic $M\le K^2$ at which an odd signed singleton
  with at most one signed even column covers every residue is
  $\Theta(K^2/L^2)$,
* the largest such $M$ for **any fixed positive odd singleton**
  with up to two signed even columns is $\Theta(K^2/L)$,
* at the largest dyadic $M\le K^2$, the fewest odd anchors
  sufficient for their signed translates of $E$ to cover every
  residue is $\Theta(L)$. The upper bound works even with just
  positive signs.

The second assertion is exactly coverage by $E$, by translation.
The last lower bound holds even if we permit arbitrary translates
of $E$. In particular the worst support for odd pairing is
exactly three in this model for all large $K$.

## 1. The upper bounds on support

The labels in (1) are uniform, since $Z_i$ reads $w=m+1$ fair
bits and each label has two preimages. We work at moduli
$K^2/L^3\le M\le K^2$, so $w\asymp L$. In any fixed proportional
subinterval there are $\asymp K/L$ odd columns and $\asymp K$
even ones, by the
[prime-power criterion](../../halfway.md#2-two-positions-within-42k-of-the-target)
and [primes in progressions](https://kskedlaya.org/ant/chapter-11.html).

Take two column sets $I,J$ in separated proportional subintervals,
with $|J|\asymp K$ and either $|I|\asymp K$ or $|I|\asymp K/L$.
For any fixed target $z$ put $\mu=|I||J|/M$. We have
$$
 \Pr(z\notin B(I)+B(J))
       \le e^{-c\mu}+\exp(-cK/L^4)                            \tag{2}
$$
with a positive constant independent of $M,z$. Here $B(I)$
denotes the labels for the columns in $I$.

Subdivide the right interval into chunks of $w$ successive
positions and retain alternate chunks keeping at least half of
$J$. For $R$ the intersection of a kept chunk with $J$, the
hit count in $I\times R$ has mean $\mu_R=|I||R|/M=o(1)$ and
second moment $O(\mu_R+\mu_R^2)$. This is the
[chunk calculation](../../pair-cover.md#2-the-probability-of-a-hit-in-a-short-interval).
Two pairs with left displacement at least $w$ have independent
uniform left labels given all right bits. Otherwise at maximum
displacement $h<w$ there are $O(1+h)$ choices of the second
pair per first pair. After exposing the first pair and the less
displaced second word, the remaining word has $h$ new bits.
Its hit probability is at most $2^{1-h}$. Summing gives the bound.

The sum $F$ of the chunk hit probabilities conditional on all
left bits has mean $\gg\mu$ by Cauchy–Schwarz. Changing one of
$O(K)$ left bits changes $F$ by at most $2w|J|/M$. Hence the
[bounded differences estimate](../../pair-cover.md#3-concentration-on-the-left-and-independence-on-the-right)
gives
$$
 \Pr(F<\mathbb E F/2)\le
     \exp\big(-\Omega(|I|^2/(Kw^2))\big).
$$
The kept chunks are conditionally independent, so the conditional
probability of missing everywhere is at most $e^{-F}$. This
proves (2).

Use odd $I$, even $J$ at the largest power of two below
$c_1K^2/L^2$, then even $I,J$ at the largest power below
$c_1K^2/L$. With $c_1>0$ sufficiently small, (2) and a union
bound over targets give failure probability $O(K^{-3})$ in each
case. This proves coverage at the two stated orders of magnitude.

For the last assertion take $M$ at the quadratic scale, and
$I,J$ both even, leaving a third separated interval for anchors.
By (2) the expected number of residues in $B(I)+B(J)$ is
$\gg M$. Changing a bit changes at most $O(Kw)$ sums, so the
same bounded differences argument gives size $\gg M$ except
with probability $\exp(-\Omega(K/L^2))$. Choose $C L$ odd
anchors in the third interval with successive distances at least
$w$, rounding up. These exist by greedy selection because each
choice removes $O(w)$ candidates. Their labels are independent
uniform and independent of the first two sets. Conditional on a
sumset of the stated size, each target is missed by all these
translates with probability $\exp(-\Omega(CL))$. Take $C$ large
and sum over targets for failure probability $O(K^{-3})$.

## 2. Controlling overlaps even at short distances

For the reverse bounds we must allow *all* legal positions,
including adjacent ones. Consider any signed sum of two distinct
columns. Its probability of giving a prescribed residue is
$O(1/M)$. This is immediate for disjoint windows. For columns
$n,n+h$ with $0<h<w$, condition on the $h$ new bits on the
right, whose value is $v$. Write $Z_i=2u+e$ with $e=0,1$.
Given $v,e$, the variable $u$ is still uniform modulo $M$.
We have
$$
                        Z_{i+h}=2^h Z_i+v\bmod 2M .
$$
Consequently $B_n=u+c$ and $B_{n+h}=2^h u+c'$ modulo $M$,
with constants depending on the conditioning and the fixed
offsets. The coefficient $\pm1\pm2^h$ is odd. Thus the signed
sum is in fact exactly uniform. Singletons are also uniform.

Fix $t$ translates, chosen in advance. A single signed pair or
singleton hits a fixed target under at least one translation
with probability at most $p=t/M$. Use a graph on the hit events,
joining two when their bit sets intersect. The maximum degree
is $\Delta=O(Kw)$ since at most $O(w)$ columns overlap a given
window and each belongs to $O(K)$ expressions. Each event is
independent of the joint collection of its nonneighbors.

Let $t=O(L)$, so $p\Delta=o(1)$. Conditional on any set of
other events failing, the probability of one hit event is at
most $2p$. Induct on the number of conditioning events. First
condition only on nonneighbors failing, leaving probability
at most $p$. If neighbors remain, given the nonneighbor failures
their joint failure probability is at least
$(1-2p)^\Delta\ge1/2$ by exposing them successively and using
the induction hypothesis. This proves the claim. For a collection
of $N$ expressions it gives
$$
             \Pr(\text{no hit})\ge (1-2p)^N
                                     \ge\exp(-4Nt/M).         \tag{3}
$$
A zero term when allowed accounts for at most $t$ deterministic
residues, which we leave out of the target set.

## 3. Missing targets simultaneously for all choices of anchors

Apply (3) in the following three settings, rounding the first two
moduli up to powers of two.

| Expressions | $N$ | $M$ | Translations |
|---|---:|---:|---:|
| odd singletons and signed odd-even pairs | $O(K^2/L)$ | $C_2 K^2/L^2$ | just 0 |
| signed even singletons and signed even-even pairs | $O(K^2)$ | $C_2 K^2/L$ | just 0 |
| same even expressions | $O(K^2)$ | largest power $\le K^2$ | any $t\le c_2 L$ |

Take $C_2$ large and $c_2$ small so that $4Nt/M\le L/8$.
The number $U$ of missing residues has mean at least
$(M-t)K^{-1/8}$. Changing one bit changes $U$ by at most
$O(tKw)$ since only $w$ labels can change. There are $O(K)$ bits.
The bounded differences estimate now gives
$$
 \Pr(U=0)\le
    \exp\left(-\Omega\left(
       \frac{(M-t)^2 K^{-1/4}}{K(tKw)^2}\right)\right)
                   \le \exp(-K^{2/3})
$$
for large $K$. Even after a union bound over all
$\exp(O(L^2))$ choices of translations in the last row the
probabilities are summable. In particular choosing anchors
**after** seeing all the labels cannot bypass this bound.
Each anchor gives at most two translations. The first two rows
also rule out all larger dyadic moduli through $K^2$, by reduction.

Together with Section 1, summability shows that only finitely
many exceptions occur for almost every phase. The estimates
allow arbitrary fixed offsets $b_i$ in (1). At the special phase
$S$ the offsets and the input digits come from the same series,
so a separate arithmetic argument would be needed there.
