# Keeping every divisor and all but one occurrence of each

Use the [complete row comparison](paired-intact-infinite.md),
with $S_\Pi(a)$ as in (3) there and
$$
 V_\Pi(a;z)=\sum_{\substack{d\mid z,\ 1<d<z\\ (z/d,\Pi)=1}}a_d,
 \qquad a_1=0 .
$$
A divisor can have many occurrences, one at each eligible
multiple. The construction changes at most **one** of these
occurrences for each divisor. The exceptional positions can
be chosen independently of the table, the sieve and the
original row. The result concerns these modified series.
Restoring every occurrence gives back the open problem.

## 1. One exceptional multiple per divisor

**Theorem.** There exists a single set
$E$ of pairs $(d,z)$, $1<d<z$, $d\mid z$, with these properties.

1. Each $d$ occurs in at most one pair. For any fixed finite
   collection of primes, only finitely many first coordinates
   are supported on these primes. Any given finite prefix of
   both coordinates can be kept intact.
2. For growth $|a_d|\ll d^C$ at a fixed $C\ge1$, one can have
   $O_C((\ln x)^2)$ affected divisors up to $x$ and only
   $O_C(\ln x)$ affected physical inputs up to $x$. One set
   works for every polynomial bound on multiplying both
   counts by any prescribed $g(x)\to\infty$. The physical
   inputs belong to arbitrarily widely separated intervals
   $[L_j+1,L_j+O_{K_j}(\ln L_j)]$. In particular their
   reciprocals are summable and their doubles are all intact.
3. For **every** signed integer table of this growth with
   infinite support, and every $\Pi$, replace $V$ by
   $$
      V^\sharp_\Pi(a;z)=V_\Pi(a;z)-
          \sum_{\substack{(d,z)\in E\\(z/d,\Pi)=1}} a_d .
   $$
   Then $S^\sharp_\Pi(a)=\sum_z2^{-z}V^\sharp_\Pi(a;z)$ is
   irrational. For support involving infinitely many distinct
   prime factors the numbers $1,S^\sharp_\Pi(a)$ over all
   squarefree $\Pi$ are linearly independent over the rationals.
   This includes the **entire** table $a_d=\varphi(d)$ for $d>1$.

Here the omitted occurrence for a divisor is exactly the one
used at its stage of the construction. All its other terms
in the series are restored.

Use the deterministic tasks in [the infinite-support proof §5](paired-intact-infinite.md), letting each $U$
exceed every physical coordinate affected at any earlier stage,
and also the earlier $L$ by a factor tending to infinity and at least 10. At each
stage put in $E$ **only** the individual pairs
$$
  (d,L+n),\qquad
   U<d<L+n,\quad d\mid L+n,\quad 1\le n\le K\ln(2d),           \tag{1}
$$
with the enlarged integer cutoff of §5 also allowed. Within
one stage $n<d/2$ gives at most one such $n$ per $d$. Later
stages cannot repeat a divisor. The first-coordinate bound is
exactly that of §5. The second follows from $d\le2L$, choosing
$\ln U$ larger than the previous physical count, and choosing
$U$ large enough that $g(x)$ absorbs the current constants for
$x\ge U$ in the all-exponents version.

In fact every $d$ occurring in (1) has a prime factor $>U$.
Otherwise it divides the entire small-prime part $G_n$ of
$L+n$ in (15) of that proof, of size at most $n(n+R)^2$
because there are at most two changed coordinates and their
integer lifts are at most $R\le\ln U$. Since $n\ll_K\ln(2d)$
and $d>U$, this would give $d\ll_K(\ln(2d))^3$.
Choose $U$ larger than the implied threshold. This observation
will handle arbitrary signed tables of bounded transformed
support as well.

At a repeated task, every membership with $d\le U$ at **all**
future physical positions $L+n$ is the genuine one. Earlier
exceptions lie before $L$ and any further exception has larger
first coordinate. As before this genuine membership equals
that in the profinite target by the residue class modulo
$d\Pi$. The shifted contribution of $d>U$ is bounded by
$$
             O\left(\sum_{d>U}d^{C-K\ln2}\right)=o(1)
$$
since (1) removes all its early hits and $K\ln2>C+2$.
Thus (8) of the signed proof holds with $S^\sharp_\Pi$ on
the left and the **unrestricted** $T(x_I)$ there on the right.
It holds for every finite linear combination using the task
at the lcm of the sieves. The mixed tests of §§3 and 6 give
the same finite transformed support conclusion. For a single
sieve the remaining case of §4 forces $a$ supported on the
monoid of a fixed finite prime set. Only finitely many of its
occurrences were then deleted, so the change is rational and
the same isolated-term proof applies.

One can even split $E$ into countably many disjoint masks,
each giving all the conclusions of §1 on its own. Give the
tasks countably many colors, repeating every task in every
color infinitely often. Any restoration of pairs leaving
at least one complete color still gives all these conclusions,
since the untouched color supplies the required shifts.

## 2. Restoring the integer values

For any signed coefficient sequence one can recover $a_d$
from the modified lists if all sieves are available. Take
$p=2$ or $3$ with $(d,pd)\notin E$ and choose $\Pi$ to be
the product of the primes dividing $pd$ other than $p$.
The eligible cofactors are powers of $p$. The cofactor $p$
gives $a_d$, and all other retained terms are known by
induction on $d$.

For genuine totients no sieve change or recursion is necessary.
Write $F_\Pi(z)=\prod_{p\mid(z,\Pi)}(1-1/p)$ and
$\chi_\Pi(z)=\mathbf1_{(z,\Pi)=1}$. Put $\gamma(z)=1$ for
odd $z$ and 2 otherwise. At **every** affected physical
argument $z$ one has
$$
 V_\Pi(\varphi;z)=zF_\Pi(z)-\chi_\Pi(z)-
   \frac{2zF_\Pi(2z)-\chi_\Pi(2z)-V^\sharp_\Pi(\varphi;2z)}
        {\gamma(z)} .                                          \tag{2}
$$
This follows from $\chi_\Pi*\varphi(z)=zF_\Pi(z)$, equivalently
from $\varphi=I*\mu$, and $\varphi(2z)=\gamma(z)\varphi(z)$.
The $2z$ term is always intact by the spacing of the task
intervals. Thus the difference between (2) and the retained
list gives the exact aggregate of the omitted terms including
sign. In particular no freedom in the integer table is needed
for the universal conclusion of §1.

## 3. What remains for the original row

Take the unchanged coefficients $a_d=\varphi(d)$ for $d>1$.
Keep a prefix in $z$ through every finite slot in the original
comparison. Formula (2) recovers the exception at every later
$z$ from the same sieve. Write
$$
      D_\Pi=\sum_z2^{-z}(V_\Pi(\varphi;z)-V^\sharp_\Pi(\varphi;z)).
$$
The finite actual phases at both cutoffs are unchanged.
The row multiplier in [the complete lift](paired-intact-denominators.md)
shows that every row with the modified continuation differs
from its omitted phase. If a genuine row instead gives exact
agreement, $S^\sharp_\Pi(\varphi)+D_\Pi$ must be rational,
so $D_\Pi$ itself must be irrational. The series weights
at positions $z$ and $2z$ are different.
Exact recovery of the integers does not decide this cancellation.

In fact $D_\Pi$ is unconditionally a **Liouville number**,
and so is every nonzero rational linear combination of
differences $D_\Pi-D_1$ for distinct squarefree $\Pi>1$.
For the individual assertion there are infinitely many
positive contributions. Use any repeated zero-residue task
with a fixed $K$ and fix a prime $q\nmid\Pi$. At all late
repetitions $q\mid L$ and $d=(L+q)/q$ gives a pair in (1)
at $n=q$, with eligible cofactor. For the differences,
irrationality follows already from §1 since all original
differences $S_\Pi(\varphi)-S_1(\varphi)$ are rational.
In particular the combination has infinitely many nonzero
blocks.

To see the approximation explicitly, clear any fixed
denominators and end the prefix at $2L_j$, beyond all
the positions of stage $j$. The denominator divides
$2^{2L_j}$. The error is $O(L_{j+1}2^{-L_{j+1}})$ by the
totient divisor identity, and $L_{j+1}/L_j\to\infty$.
For an individual correction the error is strictly positive,
and for a combination of differences it is nonzero by
irrationality. These approximations thus give arbitrarily
large exponents in the rational approximation inequality.
They also prove irrationality directly for the individual
corrections by the spacing from a fixed rational.
