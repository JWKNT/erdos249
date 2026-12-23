# The support profile at the actual phase, with no rationality assumption

Let $a_n=\varphi(n)/2$ for $n\ge3$, $s_n=\sum_{j\ge1}2^{-j}a_{n+j}$,
$S=\sum_{j\ge1}2^{-j}\varphi(j)$ and $W(n)=2^Ks_n-s_{K+n}$.
Use the [finite convex profile](profile.md).
Thus $h\ge1$ is fixed, $I_K=[K+3,2K+2]\cap\mathbb Z$, and
$D_h(K,M;z)$ is the minimum number of distinct signed columns
with $\sum y_n W(n)\equiv z\pmod M$ and
$\sum y_na_{n+i}=\mathbf1_{i=0}$ for $0\le i<h$.
Take arbitrary powers of two $M=2^m$ satisfying
$$
                 L=M/K\to\infty,\qquad M/K^2\to0 .
$$
Use $A=A_{h,Y}(k)$ from that profile, $Y=\ln(K^2/M)/20$ and
$k=(K\bmod p)_{p\le Y}$. Write $\|u\|$ for distance to the
nearest integer and let $B$ be the [largest limiting normalized tail](sharp.md#1-the-constant). Put
$$
       x=2^{2K+2-m}S,\qquad R=2^K-1,\qquad
       P(x,v)=\sup_{q\ge1}\frac{(\|qv\|-R\|qx\|)_+}{q}.
$$
The supremum uses positive integers $q$, including even ones.

**Theorem.** Uniformly for all residues $z$,
$$
          \boxed{\displaystyle
          \frac{D_h(K,M;z)}{L}=\frac{P(x,z/M)}{A}+o(1).}       \tag{1}
$$
This holds for the actual phase of $S$ whether rational or
irrational. In particular the midpoint uses just **odd** $q$,
with numerator $(1/2-R\|qx\|)_+$. To determine the right side
to fixed accuracy one need only check bounded $q$, as $A$ is
bounded away from zero. One may truncate $S$ after $3K+2$ terms,
since this changes $x$ by $O(2^{-K}/L)$ and $P$ is $R$-Lipschitz
in $x$.

A positive normalized cost at just one depth forces an exponentially
precise approximation with **bounded denominator** to the phase
there. For example, if $D_h(K,M;M/2)\ge\epsilon L$, then for
some odd $q=O_h(1/\epsilon)$,
$$
                    R\|qx\|\le1/2-c_h\epsilon q              \tag{2}
$$
for all sufficiently large such depths, with $c_h>0$.
The theorem does not exclude this approximation at all depths.
The same proof gives a uniform estimate on smaller costs.
$$
   \frac{L P(x,z/M)}{3B/2+O(1/K)}
       \le D_h(K,M;z)
       \ll_h L P(x,z/M)+\ln L.                              \tag{3}
$$
In particular, if $R\|qx\|\ge1/2$ for every odd
$q\le L/\ln L$, then $O_h(\ln L)$ terms suffice for the
midpoint at this particular depth. With the condition for all
positive $q\le L/\ln L$ they suffice simultaneously for every
residue, with separate vectors. Section 2 needs just **one**
Dirichlet approximant, and characterizes the obstruction by it
up to $O(1/L)$.

## 1. A lower bound on every phase

Index the $K$ positions by $n_i=K+3+i$, $0\le i<K$. The
prefix formula gives
$$
            W(n_i)/M\equiv 2^i x-s_{K+n_i}/M\pmod1.          \tag{4}
$$
Let a witness have $D$ terms, and set $U=\sum_i2^iy_{n_i}$.
Then $|U|\le R$ and (4) shows
$$
      \frac1M\left|\sum_i y_{n_i}s_{K+n_i}\right|
        \ge \|z/M-Ux\|\ge P(x,z/M).                        \tag{5}
$$
For the second inequality multiply by $q$ and use the triangle
inequality on the circle for every $q$. Since
$2s_{K+n}\le(3K+2)B+2$, this proves the lower bound in (3).

We can assume $D=O_h(L)$ by the unconditional upper bound of the
[convex profile](profile.md#3-selecting-columns-with-signs).
As in its lower bound, approximate each signed vector
$((a_{n+i})_{i<h},s_{K+n})/K$ by a point of its convex body
$C$ to error $\delta$, using zero on the $o(L)$ exceptions.
The average of the $D$ approximating points has first $h$
coordinates of norm at most $1/(KD)+\delta+o(L/D)$.
Move this average to the last coordinate axis inside $C$ by
convexity and the fixed interior ball. The last coordinate
changes by $O_h(1/(KD)+\delta)+o(L/D)$. Thus the left side
of (5) is at most $AD/L+O_h(\delta)+o(1)$, uniformly in $z$.
Taking $\delta\downarrow0$ proves the lower bound of (1).

## 2. One Dirichlet approximation and two short sets of binary digits

Write $v=z/M$. By Dirichlet approximation choose coprime
integers $a,q$ with
$$
       x=a/q+\theta,\qquad 1\le q\le\lceil L\rceil,\qquad
                         |q\theta|\le1/L.
$$
In particular $|q\theta|=\|qx\|$ for all large $K$. Take an
integer $j$ nearest to $qv$, and write
$$
        v=j/q+u+e,\qquad |u|\le R|\theta|,\qquad
        |e|=(\|qv\|/q-R|\theta|)_+\le P(x,v).               \tag{6}
$$
Here $u$ is the projection of $v-j/q$ to the indicated interval,
so $|u|\le1/2$. Put
$$
        f=\lceil\log_2 q\rceil,\qquad
        g=\lceil\log_2 L\rceil .
$$
The first $f$ indices $0,\ldots,f-1$ are reserved for a binary
moment $U_0$ controlling the rational part. In particular
$2^f|\theta|\le 2/L$.

We can choose a signed binary moment $U_1$ with at most $g$
digits in positions $f,\ldots,K-1$ satisfying
$$
                           |\theta U_1-u|\le 3/L .             \tag{7}
$$
If $\theta=0$ take $U_1=0$. Otherwise truncate $|u/\theta|\le R$
down to an integer, keep only the leading $g$ binary places
and discard any places below $f$. Use the sign of $u/\theta$.
More explicitly if $2^{b-1}\le |u/\theta|<2^b$ with $1\le b\le K$,
round the magnitude down to a multiple of $2^{\max(f,b-g)}$.
The error after multiplication by $|\theta|$ is at most
$\max(2/L,2|u|2^{-g})$. If $|u/\theta|<1$ just use zero.

When $e\ne0$, we have $R|\theta|<1/(2q)$ and
$|u|=R|\theta|$. We may then take $U_1$ on the last $g$
indices $K-g,\ldots,K-1$, by the same truncation. Moreover
**every** signed moment $U'$ supported strictly below those
indices has
$$
                 |\theta U'|\le 2^{K-g}|\theta|\le 1/L.     \tag{8}
$$
Thus in this case we still have the entire middle interval
available for adjusting the real tail.

For comparison, using just $U_1$ and choosing
$0\le U_0<2^f$ so $a(U_0+U_1)\equiv j\pmod q$, we obtain
$$
  |e|\le P(x,v)\le\min_{|U|\le R}\|v-Ux\|
                \le |e|+5/L .                               \tag{9}
$$
The middle inequality is the same triangle inequality as in
(5), and $U$ ranges over integers. Our approximation uses only
$O(\ln L)$ indices, including when $e=0$.

## 3. Adjusting the remaining real part

If $e=0$ no middle positions are used and $U_2=0$.
Otherwise apply the single-column selection argument of the
[convex profile](profile.md#3-selecting-columns-with-signs)
on the real vectors $((a_{n+i})_{i<h},-s_{K+n})/K$, with
target $(0,\ldots,0,Le)$. It uses no rationality assumption
to approximate a real target in this body. For fixed small
$\epsilon>0$ take
$$
                   N=\lceil L|e|/(A-\epsilon)\rceil
$$
steps. There are $\gg_{h,\epsilon} K/Q$ approximants per generator,
where $Q=\prod_{p\le Y}p$ and $K/Q$ exceeds $L$ by a factor
tending to infinity. Hence we may exclude the first $f$ and
last $g$ indices and all $O_{h,\epsilon}(L)$ columns already
selected, and keep the entire interval $[1.1K,1.8K]$ unused.
The last restriction is possible since the generators only use
$n$ close to the endpoints. The real target is attained to
error $O_{h,\epsilon}(1)$ in these units. Let $U_2$ be the
moment of these positions.

Select a subset of the first $f$ positions with moment $U_0$
such that
$$
                       a(U_0+U_1+U_2)\equiv j\pmod q .
$$
This is possible since $2^f\ge q$. For $q=1$ the empty subset
suffices. The combined phase is within $O(1/L)$ of $j/q+u$
modulo one by (7), (8) and $2^f|\theta|\le 2/L$.
The two sets of short digits cost $O_h(K\ln L)$ in the ordinary
pairings and real tail sum. By (4) and (6) the remaining weighted
error is also $O_{h,\epsilon}(K\ln L)$ modulo $M$. Although the
intermediate targets are real, the final residue and pairing
errors are integers.

Split the corrections into $O_{h,\epsilon}(\ln L)$ parts of
size at most $K$. Use the
[all-depth correction](correction.md)
successively in $[1.1K,1.8K]$, avoiding any previously used
positions in that interval. These total $O_{h,\epsilon}(\ln L)$,
including any short digits of $U_1$ there in the case $e=0$.
Thus the exclusion allowance suffices. The count is at most
$$
           \frac{L P(x,v)}{A-\epsilon}+O_{h,\epsilon}(\ln L).
$$
Fixing $\epsilon$ gives (3), and letting $\epsilon\downarrow0$
after $K\to\infty$ proves (1).

## 4. The relevant prime cutoff for smaller costs, including quadratic precision

Here allow **any** fixed $C>1$, $M=2^m\le K^C$, $L=M/K\to\infty$.
Keep the same $x$, $R$ and $P$, and let
$$
               J=L P(x,z/M),\qquad T=J+\ln L .
$$
The lower bound of (3) always holds. If $T=o(K)$ along any
sequence of depths and targets, put
$$
   Y'=\ln(K/T)/20,\quad k'=(K\bmod p)_{p\le Y'},\quad
   A'=A_{h,Y'}(k').
$$
Then
$$
       D_h(K,M;z)\ll_{h,C} T,\qquad
       D_h(K,M;z)=(1+o(1))J/A'\quad\text{if }\ln L=o(J).     \tag{10}
$$
In particular at $M\asymp K^2$, sublinear support is equivalent
to $P=o(1)$ along the depths and targets considered. If $J\gg K$
with ratio tending to infinity, the lower bound makes the target
impossible, since there are just $K$ available positions.

To prove (10), the approximation argument of Section 2 uses only
$f+g=O_C(\ln K)$ positions. For the middle positions replace
$L$ **only in the sampling estimates** of the convex profile by
$T$. That proof applies to arbitrary positive real $T\to\infty$
with $T=o(K)$. It uses the factor $T/K=\exp(-20Y')$ in the
exception count and the pool sizes, and no divisibility requirement.
We now have $o(T)$ exceptional positions and uniformly many more
than $T$ approximants per generator. The target is still $Le$,
of magnitude at most $J\le T$. Thus Section 3 gives the same
bound $J/(A'-\epsilon)+O_{h,C,\epsilon}(\ln L)$, using the
[polynomial-modulus extension of the correction](correction.md#4-distinct-positions).
With $D=O_{h,C}(T)$ established, the Section 1 lower bound uses
an approximation error of $O_h(\delta D)+o(T)$ in (5) after
multiplying by $L$. Hence $J\le(A'+O_h(\delta))D+o(T)$.
When $\ln L=o(J)$ these inequalities prove (10), since $A'$ is
uniformly bounded away from zero.

## 5. A short computational form at fixed depth

For an integer $q_0$ as in Section 2 and $v=z/M$ set
$$
                d_0=\frac{(\|q_0v\|-R\|q_0x\|)_+}{q_0}.
$$
Equation (9) gives $d_0\le P(x,v)\le d_0+5/L$ at once for
**all** targets. Thus in the quadratic case, if
$R\|q_0x\|\ge1/2$, all targets have $O_h(\ln K)$ support.
If $q_0$ is even, the midpoint has this small support regardless
of the approximation error.

For these conclusions one can also use $x'$ computed by truncating
$S$ at $3K+2$. The Lipschitz bound preceding Section 1 gives
$P(x',v)=P(x,v)+O(1/L)$, so use the Dirichlet approximant of
$x'$ and absorb this additional error. For example if $M=2^m$
and $U=\sum_{n\le3K+2}2^{3K+2-n}\varphi(n)$ then
$x'=U/2^{K+m}$. This uses only the same last $K+m$ totient
entries for its fractional part. Neither (9) nor (10) determines
whether the small-denominator obstruction is present for all large
depths of the actual sequence.

## 6. A finite test for the linear support range

An alternative to the sampled convex sets works even when a
positive proportion of positions would be needed. The cost is
a linear program on the actual real tails. For $1\le N\le K$ put
$$
 V_K(N)=\max \left\{\sum_{n\in I_K} y_n s_{K+n}:
       y\in[-1,1]^{I_K},\quad
       \sum_n |y_n|\le N,\quad \sum_n y_n a_{n+i}=0\ (0\le i<h)
                                     \right\}.
$$
Use $M\le K^C$ as in Section 4 and write $P=P(x,z/M)$. There
are constants depending only on $h,C$ such that, for every integer
$1\le N\le K$ and all large $K$,
$$
 \begin{aligned}
  D_h(K,M;z)\le N&\quad\Longrightarrow\quad
                               MP\le V_K(N)+O_h(1),\\
  MP\le V_K(N)-C_{h,C}K\ln K&\quad\Longrightarrow\quad
                               D_h(K,M;z)\le N .
 \end{aligned}                                                \tag{11}
$$
In particular the test at $N=K$ distinguishes feasibility and
infeasibility outside an $O_{h,C}(K\ln K)$ transition interval.
The same test holds with $P$ replaced by $d_0$ of Section 5,
increasing $C_{h,C}$ to cover the $5K$ margin in (9).
For the truncated phase also weaken the first error to $O_h(K)$. One may truncate each $s_{K+n}$ after
$\lceil 3\log_2 K\rceil$ terms at total cost $O(1/K)$.

For the first implication use a witness and (5). The only
difference in the linear program is the unit target in row zero.
We first construct a well-conditioned collection of positions.

One can choose $\gg_h K$
disjoint $h$-tuples of positions such that the normalized current
matrix $((a_{n+j}/K)_{0\le j<h})_n$ on each tuple has inverse
of norm $O_h(1)$. Here are details. For each desired column
$i$ force $d(n+i)=\varphi(n+i)/(n+i)$ within a sufficiently
small fixed $\delta$ of one, and $d(n+j)<\delta$ for $j\ne i$.
To do so impose one progression for $n$ at all primes through
a sufficiently large fixed cutoff. Avoid hits at $n+i$ and
use disjoint sets of primes above $h$ with large reciprocal
sums to force the small ratios. At larger primes the average
sum of reciprocals hitting $n+i$ on this progression is
bounded by the tail of $\sum_p p^{-2}$ plus $o(1)$ by counting
multiples. Thus a positive proportion survives with the desired
ratios. Since $(n+j)/(2K)\in[1/2,1+o(1)]$, the matrices are
uniformly invertible by taking $\delta$ sufficiently small
depending on $h$. The $h$ pools are disjoint for $h>1$ by
the ratio conditions. This proves the assertion.

Using these tuples represent a current correction of $(-1,0,\ldots,0)$
by spreading it equally on all tuples. The individual real
coefficients have magnitude $O_h(K^{-2})$ and total absolute
sum $O_h(1/K)$. Add this to the witness and divide by
$1+C_h'/(NK)$ for $C_h'$ sufficiently large. This satisfies
the budget and box constraints since $N\le K$. It costs
$O_h(1)$ in the last coordinate, proving the first implication.

For the converse, the following stability fact is useful. Deleting
$r=O_{h,C}(\ln K)$ positions and decreasing the budget by $r$
reduces $V_K(N)$ by at most $O_h(rK)$, provided $N\ge2r$.
Indeed scale an optimizer by $(N-r)/N$ and delete those
positions. Its early rows are now $O_h(rK)$ and its value
has decreased by $O_h(rK)$. On the remaining positions, with
budget $N-r$, one can realize **any** early vector of norm
at most $c_h NK$ for a small fixed $c_h>0$. Spread it equally
across the untouched tuples above. The coefficients are
$O_h(c_h N/K)$ and their total absolute sum is $O_h(c_h N)$,
as required. The last coordinate of this correcting vector
has magnitude at most $2NK$. Mix the scaled optimizer with
a vector whose early rows have norm $c_h NK$ directed opposite
to the error. A mixing weight $O_h(r/N)$ restores zero early
rows at further cost $O_h(rK)$.

When $e=0$ in (6), Section 3 gives $D_h=O_{h,C}(\ln K)$, and
the second hypothesis in (11) already implies
$N\ge (C_{h,C}/2)\ln K$ since $V_K(N)\le2NK$.
Take $e\ne0$ for the rest. Reserve the first $f$ and last
$g$ indices from Section 2. Also reserve, disjointly, a predetermined
list of $O_{h,C}(\ln K)$ positions in $[1.1K,1.8K]$ on which
**all** integer corrections of size $O_{h,C}(K\ln K)$ in
the $h+1$ coordinates can be made, for a sufficiently large
fixed implied constant. To construct the list, for each coordinate
make disjoint bounded corrections for the powers of two through
$K$ and for $O_{h,C}(\ln K)$ copies of $K$ itself in that
coordinate alone. Quotient and binary remainder, with a choice
of overall sign per coordinate, suffice. The exclusion allowance
in the correction theorem permits this. The required bound on
the corrections below depends only on $h,C$ and not on the size
of this reserve.

Take $r$ to be the total reserved count and $C_{h,C}$ large enough
that $N\ge2r$ and the stability loss is covered. By (6) and
the hypothesis of (11), the restricted program can attain
$-Me$ exactly in its last coordinate with early rows zero
and budget $N-r$, by scaling and sign change. Fix the signs
of such an optimizer or scaled vector and take a vertex of
the feasible polytope in the absolute values, with that exact
last coordinate. At most $h+2$ coordinates lie strictly between
zero and one, by the $h+1$ equalities and the one budget inequality.
Round these entries to zero. The errors in all real coordinates
are $O_h(K)$, using at most $N-r$ positions.

With their moment as $U_2$, take $U_1$ and $U_0$ exactly as
in Sections 2 and 3. The phase discrepancy is $O(1/L)$
and the endpoint segments cost $O_h(K(f+g))$ in the real
coordinates. Thus the remaining integer corrections are
$O_{h,C}(K\ln K)$ and fit the reserved list. This proves (11).

## 7. Recovering the obstruction to exponential precision

The estimate for $P$ alone can be much more precise than (9).
If a reduced fraction $a/b$, $1\le b\le R$, satisfies
$|bx-a|<1/(2R)$, every other positive contribution with
$q\le R$ comes from the same fraction after reduction. Indeed
$|qx-j|<1/(2R)$ implies $|qa-bj|<(q+b)/(2R)\le1$.
Thus $q$ is a multiple of $b$, and $\|qv\|\le(q/b)\|bv\|$
shows that none of these contributions exceeds the one at $b$.
The remaining terms are bounded by $1/(2R)$.

In particular take $b$ minimizing $\|bx\|$ for $1\le b\le R$,
breaking ties by the smaller denominator. If this minimum is
less than $1/(2R)$ the nearest numerator is coprime to $b$,
since reducing a common factor improves the minimum or the tie.
Otherwise every contribution through $R$ vanishes. In either case
$$
  0\le P(x,v)-\frac{(\|bv\|-R\|bx\|)_+}{b}\le\frac1{2R}.
$$
This refinement concerns the phase alone. The transition width
in (11) still includes the cost of realizing signed positions
and making the integer corrections.
