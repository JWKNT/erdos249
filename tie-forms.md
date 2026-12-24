# Exact recovery at a tied step on two positions

In the tied case of [the two-position drop construction](two-position-drops.md)
one can force a growing gain. The two new entries that matter
are at **different offsets**. A common factor makes them cancel
with their actual binary weights. This restores the level to
exactly where it would have been without the drop. The centers
here have a fixed ratio, and the predecessors need not be prime.

## 1. Result

Write $a_i=\varphi(i)/2$ for $i\ge3$, $P_2=0$,
$P_i=2P_{i-1}+a_i$, $s_i=\sum_{l\ge1}2^{-l}a_{i+l}$.
Set $\Delta f_j=f_{n+j}-f_{v+j}$ and $M_j=1+v_2(\Delta P_j)$.

Choose $(a,b)=(3,4)$ or $(15,16)$, fix $\eta>0$ and put
$$
 L=\ln X,\qquad h=\lfloor c_\eta\sqrt L\rfloor,\qquad
 \delta=e^{-h/200}
$$
for a sufficiently small positive $c_\eta$. At every sufficiently
large integer $X$, for each of $\gg X/L$ depths
$K\in[X,1.03X]$, there are at least $X^{1-\eta}$ disjoint pairs
$n=au,v=bu$ with a common level sequence satisfying
$$
 \begin{aligned}
 M_{-1}&=4h+O((\ln L)^2),\\
 M_j&=M_{-1}+1+j &&(0\le j<a),\\
 M_a&=h+O((\ln L)^2),\\
 M_b&=M_{-1}+1+b .
 \end{aligned}                                                   \tag{1}
$$
Thus the last increase exceeds one by $3h+O((\ln L)^2)$.
At this step $2\Delta P_a$ and $\Delta a_b$ have the same
valuation. The positions $n-1-K,v-1-K$ with signs $+1,-1$
are legal at every depth $K+1+j$, $-1\le j\le b$. They have
odd current pairing, exact midpoint at level $M_j$, and
both differences double exactly from $-1$ to zero.

The real differences satisfy, uniformly for $0\le j\le b$,
$$
          \Delta s_j=2^{j-b}\frac{u\delta}{4}(1+o(1)),
          \qquad \Delta s_{-1}=\tfrac12\Delta s_0 .             \tag{2}
$$
In particular the normalized error $|\Delta s_j|/2^{M_j}$
falls by a factor $2^{3h+O((\ln L)^2)}$ at the tie. It still
grows with $X$. The second choice of $(a,b)$ places both centers
in $[2.4X,2.7X]$. Section 7 extends the result to every fixed
odd $a\ge15$ with $\varphi(a)=\varphi(a+1)$.

## 2. The two identities

Require $u\equiv1\bmod 4a$. Since $b$ is a power of two and
$\varphi(a)=\varphi(b)=b/2$ in both cases,
$$
 \varphi(n)=\varphi(v),\qquad
 \varphi(v+b)=b\varphi(u+1)=2\varphi(n+a).                      \tag{3}
$$
Indeed $u+1$ is even and coprime to $a$. The second identity
removes the two indicated terms completely from $\Delta P_b$.

Use $u\in[.71X,.72X]$ for $(3,4)$ and
$u\in[.164X,.166X]$ for $(15,16)$. We shall arrange
$$
 \begin{aligned}
 v_2(\varphi(n-1))&=4h+O((\ln L)^2),\\
 v_2(\varphi(n+a))&=h+O((\ln L)^2).
 \end{aligned}                                                   \tag{4}
$$
At all entries of $n+j,v+j$ with
$-8h\le j\le-1$ or $1\le j\le b$ except
$n-1,n+a,v+b$, require the totient divisible by $2^{8h}$.
These requirements imply (1). In fact the preceding $8h-1$
entries before $n-1,v-1$ make $P_{n-2},P_{v-2}$ zero modulo
$2^{8h-1}$. The first identity in (3) and the forced high
valuations now give the first two lines of (1). Only $n+a$
supplies the low valuation at $a$. At the tie
$$
 \Delta P_b
  =4\Delta P_{a-1}
   +\underbrace{2a_{n+a}-a_{v+b}}_{=0}
   +a_{n+b}-2a_{v+a}
  \equiv4\Delta P_{a-1}\pmod {2^{8h-1}} .
$$
This gives the last line, with the valuation tie following
also from $a_{v+b}=2a_{n+a}$.

## 3. Real targets at the first few entries

Let $f(w)=\varphi(w)/w$ and $F_{c,j}=c f(c+j)$ for
$c\in\{a,b\}$, $j\ge1$. These are the reference values of
$2a_{cu+j}/u$ when $u=1$ modulo the small primes. We control
the products for $1\le j\le h$. Put
$$
 T_0=\sum_{j\ge b+2}2^{b+1-j}(F_{a,j}-F_{b,j}).
$$
For each $1\le j\le b$, reduce the larger of $F_{a,j},F_{b,j}$
to the smaller, leaving both alone if equal. At $j=b+1$ leave
$F_{a,b+1}$ alone and reduce $F_{b,b+1}$ to
$$
                      F_{a,b+1}+T_0-\delta .                   \tag{5}
$$
A reduction uses extra Euler factors. The following bounds
verify that (5) is positive and strictly smaller, with room
to spare.

| $(a,b)$ | $(F_{a,a},F_{b,a})$ | $(F_{a,b},F_{b,b})$ | $(F_{a,b+1},F_{b,b+1})$ | $T_0$ |
|---|---|---|---|---|
| $(3,4)$ | $(1,24/7)$ | $(18/7,2)$ | $(3/2,8/3)$ | $(-.396,-.394)$ |
| $(15,16)$ | $(4,480/31)$ | $(450/31,8)$ | $(15/2,320/33)$ | $(-.068,-.065)$ |

The bounds in the last column follow by summing
$j=b+2,\ldots,b+21$ with $f(w)=\prod_{p\mid w}(1-1/p)$
and bounding the remainder by $b2^{-20}$. In particular
neither member of the proportional pair $n+a,v+b$ needs
any adjustment. They are the only two proportional forms
among the positive offsets through $b+1$ since
$bj=al$ requires $(j,l)=(at,bt)$.

We next implement the reductions with an error $o(\delta)$,
including a correction to (5) for later entries affected by
the same small primes.

## 4. Selecting the Euler factors

Write $\kappa=\min(\eta,.04)$, $R=\kappa L/100$,
$z=(\ln L)^2$, $Y=e^h$. Initially prescribe $u=1$ at
all primes through $R$, using modulus
$2^{\lceil\log_2(64h)\rceil}$ at two. At selected odd primes
$p>z$ change the residue to $cu+j=0\bmod p$ for the indicated
reduction. At $p>R$ a selection means imposing this residue
for the first time. Eventually all unselected primes in
$(R,Y]$ will be excluded from the tested entries. Call
$$
            c\prod_{p\le Y,\ p\mid cu+j}(1-1/p)
$$
the model value with these conventions. Initially it equals
$F_{c,j}$ through $j=h$, since $c+j<R$. An assigned prime
misses all other forms through $b+1$ and also $n-1$. This
follows by the nonzero fixed determinants, the exclusion of
the proportional pair from the reductions, and $p>z$.

For each strict reduction use its required log decrease,
namely the logarithm of the old value divided by the target.
Each is between fixed positive constants. Use disjoint primes
in $(z,L^{.1}]$ and subtract $-\ln(1-1/p)$ until the required
decrease remaining lies between $2/z$ and $4/z$. This works
since the total reciprocal sum tends to infinity by Mertens'
estimate and each decrement is at most $2/z$. Such a prime can
change a later model value only at an offset $l$ with
$l\ge z/(3b)$ for large $X$. Indeed the old root requires
$p\mid c'+l$, and the new root requires
$p\mid cl-c'j$ with nonzero determinant for any later offset.
The resulting change to $T_0$ is $O_b(2^{-z/(3b)}+2^{-h})$
when using the model through $h$ and omitting the rest.
Replace $T_0$ in (5) by this actual truncated model sum.
The remaining log decreases are now all in $[1/z,5/z]$.

Put $N_0=1000h$. Every further selected prime exceeds $N_0$
and therefore affects just its intended entry among all
positive offsets through $h$. Indeed every nonzero determinant
there has absolute value below $N_0$. Thus the revised
tail in (5) stays unchanged. For each reduction use primes
in $[N_0,2N_0)$ until the remaining log decrease is at most
$2/N_0$, without overshooting. This uses $O_b(h/z+1)$
primes, available by the prime number theorem. In the following
dyadic bands $[N,2N)$, $N=2N_0,4N_0,\ldots$, through the first
$N\ge e^{h/100}$, reduce the remainder to at most $2/N$.
It starts at most $4/N$ and each decrement lies between
$1/(2N)$ and $2/N$, so at most five primes per reduction suffice
in each band. The new log modulus from these bands is $O_b(h^2)$.
All these selected primes are below $Y$.

This gives errors $O_b(e^{-h/100})$ on the target values.
After the exclusions, prime factors above $Y$ change any
product by $O(L/Y)$ since all arguments are $O(X)$.
Replacing $cu+j$ by $cu$ in the numerator costs $O(h/X)$
in the normalized values. Therefore
$2\Delta a_j/u=o(\delta)$ for $1\le j\le b$.
At $b+1$ the revised (5) gives
$$
          \sum_{j\ge b+1}2^{b+1-j}\frac{2\Delta a_j}{u}
                       =\delta+o(\delta),
$$
since terms after $h$ contribute $O_b(2^{-h})$ by geometric
summation. This proves (2) by the recurrence for $s$, using
(3) at the last backward step.

## 5. Forcing the valuations and excluding unwanted primes

For the entries with $-8h\le j\le-1$ or $1\le j\le b$
in Section 2 group proportional forms together.
Proportionality between the two slopes occurs exactly at
offsets $(at,bt)$. Assign one prime to each group. Give the
group of $n-1$ prescribed valuation $4h$, the group of $n+a$
valuation $h$, and every other group valuation $8h$.
For assigned valuation $d$ take a fresh prime
$$
         Q\in[e^{30h},2e^{30h}],\qquad
                     Q\equiv1+2^d\pmod{2^{d+1}} .
$$
The [power-of-two progression bound](experiments/pair_translation/modular.md#1-a-uniform-progression-estimate)
at exponent $1/3$ gives exponentially many choices since
$2^{8h+1}<(e^{30h})^{1/3}$. Impose the form equal to zero
at its prime. This hits all proportional forms and no others
on the list by the determinant bound. The prime exceeds $Y$
so does not change the small-prime prescriptions.

Let $W$ be the full progression modulus. There are $O(h)$
assigned primes, so by the prime number theorem
$$
                     \ln W\le (1+o(1))R+O_b(h^2).
$$
Take $c_\eta$ small enough that $W\le X^{\kappa/8}$.
Write $u=u_0+Ww$ with the interval of $w$ of length
$x\asymp X/W$. For primes $R<p\le Y$ outside $W$, exclude
all roots at $n-1$ and at $cu+j$, $c=a,b$, $1\le j\le h$.
Write $\nu_p\le2h+1$ for the number of forbidden classes and
$V=\prod_p(1-\nu_p/p)$. By Mertens' estimate,
$V\ge\exp(-O(h\ln L))=X^{-o(1)}$.

We use the following count in any progression of $w$ of step
coprime to all these sieve primes, with $x'\ge X^{.3}$
terms in the interval. The number surviving is
$(1+o(1))x'V$, uniformly. Here are details of the
[band argument](avoidance-transfer.md#3-relative-polynomial-estimates).
Group the primes by $h/2^{i+1}<\ln p\le h/2^i$.
In a band the sum of forbidden probabilities is $O(h)$
and survival in the independent model is at least $e^{-C h}$.
Use the even Bonferroni upper polynomial through order $m$
just above $C'h$ and the preceding odd lower polynomial.
For large enough $C'$ the difference has model mean at most
$(O(eh)/m)^m\le e^{-(C+2)h}$. Multiply the upper polynomials.
An error majorant is the sum of each band difference times
all the other upper polynomials by telescoping. Independence
bounds its mean by $o(V)$ as there are $O(\ln L)$ bands.
Each monomial uses modulus at most $\exp(2mh)\le X^{.01}$
on decreasing $c_\eta$. For each such squarefree modulus $d$
there are at most $d$ residue classes, with coefficients
$O(\ln L)$ even including the error majorant. The total
rounding error is $O(X^{.02}\ln L)=o(x'V)$ by the Chinese
remainder theorem. This proves the count.

## 6. Unassigned valuations and common depths

It remains to check the upper bounds in (4) after the exclusions.
Take $A=n-1$ or $n+a$, $F=aW$, $g=(A,F)$ independent of $w$.
The only varying contribution to $v_2(\varphi(A))$ outside
the primes of $F$ comes from primes above $Y$. At the primes
of $F$ we have exactly the one assigned large prime, and
among the rest only the primes of $a-1$ or $2a$ respectively.
Indeed no reduction hits either form or removes any of those
fixed primes. The 2-part is fixed by the prescribed power of two.
Thus these primes of $F$ contribute the assigned valuation
plus $O(1)$, even when an odd prime occurs to higher multiplicity.

Use uniform probability on the surviving parameters.
For any product $d\le\sqrt X$ of primes outside $F$ above $Y$,
the conditional probability of $d\mid A$ is at most $2/d$
by the progression count. Thus the expected number of prime
divisors outside $F$ is $O(\ln L)$ by Mertens' estimate, since
there are at most two above $\sqrt X$. With probability at
least $.99$ this number is $O(\ln L)$. Let
$T=\lceil 20\log_2 L\rceil$. The probability of an unassigned
prime $p\le\sqrt X$ outside $F$ with $2^T\mid p-1$ is
$O(L2^{-T})$ by summing $2/(1+2^T s)$.

For $p>\sqrt X$ outside $F$ with the same property write
$A=pl$, so $l\le3\sqrt X$, $g\mid l$ and $(F,l)=g$.
No sieve prime can divide $l$. We must have
$A\equiv l\bmod 2^T l$, selecting at most one progression of
$w$ of step $2^T l/(2^T l,F)$. Its step is coprime to the
sieve primes, its length if consistent is $\gg x/(2^T l)>X^{.3}$,
and $(2^T l,F)\le2^{v_2(F)}g$. Hence by the same count the
conditional probability, summed over these $l$, is at most
$$
        \ll \sum_{l\le3\sqrt X,\ g\mid l}
                   \frac{2^{v_2(F)}g}{2^T l}
         \ll \frac{h L}{2^T}=o(1).
$$
This proves (4) simultaneously on a positive fraction of
the sifted parameters. All the high lower bounds were forced
by their assigned primes.

There are $\gg xV$ such parameters. Fix the two integers in
(4) by pigeonholing at polylogarithmic cost. A center occurs
at most twice, so disjointness costs only a constant by greedy
selection. For each pair the
[prime translate argument](pair-split.md#4-obtaining-the-odd-pairing)
gives $\gg X/L$ choices of $K$ in the stated interval with
$n-1-K$ prime $3\bmod4$ and $a_{v-1-K}$ even.
The two positions stay in the allowed interval at every
indicated depth, by the numerical ranges of $u$. The finite
weighted columns agree with the corresponding prefixes modulo
$2^{M_j}$ since their lengths exceed $M_j$. Counting incidences
gives the claimed number of pairs at each of $\gg X/L$ depths.

## 7. Other fixed consecutive multipliers

More generally take any fixed odd $a\ge15$ with $b=a+1$ and
$\varphi(a)=\varphi(b)$. For example $a=255,65535,4294967295$
work by the factorizations into the first three, four and five
Fermat primes, respectively. Both (1) and (2) hold, with constants
now allowed to depend also on $a$. Take $au\in[2.44X,2.46X]$.
Then both centers are in $[2.4X,2.7X]$. Require
$u\equiv1\bmod 4ab$, consistent with the small prime prescriptions
by fixing the finitely many necessary prime powers. We still
have $\varphi(v)=\varphi(n)$, and now
$$
 \varphi(v+b)=2\varphi(b)\varphi(u+1)
             =2\varphi(a)\varphi(u+1)=2\varphi(n+a)
$$
since $(b,u+1)=2$ and $(a,u+1)=1$.

Here is a replacement for the numerical targets that works
uniformly for each such fixed pair. Use slots through $2a-1$.
Again the only proportional forms within these slots are
$n+a,v+b$. Before the reductions in Section 4, fix $u=-1$
at a finite set of primes greater than $100b^2$ so that the
model value at $n+a$ is a constant $C\le1/8$. This is possible
by divergence of the prime reciprocal sum. These primes affect
only $n+a,v+b$ in these slots and miss $n-1$. The model value
at $v+b$ is exactly $2C$, since all prime divisors of $ab$ are
included. These fixed primes lie below $z$ eventually and cost
only $O_a(1)$ in (4).

Set the two targets at each offset equal to $1/8$, except that
at $a,b$ set both to $C,2C$ respectively. Leave the proportional
forms untouched. At $b+1$ change just the target for $v+b+1$
to $1/8+T-\delta$, where $T$ is the sum in Section 3 starting
at $j=2a$ and using the current model through $h$. We have
$$
                |T|\le b\,2^{4-a}\le 1/128 .
$$
All required adjustments are strict reductions, since at each
remaining slot $c f(c+j)\ge c/(c+j)\ge1/3$. The intervening
offsets $b+2,\ldots,2a-1$ have equal targets and thus contribute
only $o(\delta)$ to the normalized tail difference.

Apply Section 4 using these targets and updating $T$ after the
first set of reductions as there. Every newly adjusted form
has no proportional partner even at a later offset, since none
of the adjusted offsets on slope $c$ is a multiple of $c$.
The same determinant bound works with $N_0=1000bh$.
All arguments of Sections 5 and 6 now apply, with $O_a(1)$
additional fixed factors at $n+a$ and a sufficiently small
$c_{\eta,a}$. This proves both assertions.
