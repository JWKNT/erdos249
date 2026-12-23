# Simultaneous predictions on omitted blocks of logarithmic length

Put $a_n=\varphi(n)/2$ for $n\ge3$,
$S=\sum_{n\ge1}2^{-n}\varphi(n)$,
$L=\ln X$, $B=\ln L$, $r=\lceil\log_2(XB)\rceil$, $D=4r+1$.
Use the **ordinary integer** forward record and the version
including the start.
$$
 F(t)=\sum_{u=1}^r2^{r-u}a_{t+u},\qquad
 C(t)=2^r a_t+F(t).
$$
At a prime $p$, the division of $C(p)\bmod 2^{r+1}$ into
$F(p)\bmod 2^{r+1}$ and $2^r\mathbf1_{p\equiv3\bmod4}$
is exactly the one in [the prime test](prime_forks.md).

We construct an odd $M$ with
$$
             \ln M=B(\ln B-\ln\ln B+O(1)),
             \qquad m=\lfloor M/L^6\rfloor .
$$
Use $N\gg X/L^2$ primes $p\in[2.45X,2.6X]$, all $1\bmod D$,
with $\gg X/L^2$ in **each** odd class modulo four.
Omit the entire blocks
$$
                  [t,t+r],\qquad t=p+bD,\quad 0\le b<m.       \tag{1}
$$
They lie in $[2.4X,2.7X]$. Distinct starts give disjoint blocks.
A block can be used more than once at different translations.

**Consequence of rationality.** From the prime list and totients
outside the union (1), one can select $N-o(N)$ ternary vectors
$y=(y_p)$, independent even after reduction modulo two, each with
$\sum y_p=0$. If $S$ is rational then eventually all the following
ordinary integer equalities hold simultaneously.
$$
         \sum_p y_p C(p+bD)=0
                  \qquad\text{for every selected }y
                  \text{ and every }0\le b<m.                \tag{2}
$$
Indeed a single family of $2^{N-o(N)}$ subsets of the prime list
must give identical sums at **all** these translations. This
includes at $b=0$ the restrictions
$$
 \sum_p y_p F(p)=-2^{r-1}\sum_p y_p(p-1).
$$
One may instead arrange that no block is reused at all, with
$m=\lfloor\sqrt M/L^3\rfloor$ and $N\gg X/(mL^2)$.

This extends the [omitted-block argument](../../omitted-blocks.md)
in the number of simultaneous tests per vector, at the cost of
larger support. It avoids the odd residue required by the
[two-dimensional prediction](../../outside-lattice.md). It does not prove that the identities fail, or produce
a two-prime witness. An identity failure at arbitrarily large $X$
would imply irrationality.

## 1. Finding usable exterior blocks

For odd primes $v\le B/(2000\ln B)$ take
$$
 \mu_v=B/(v-1),\quad e_v=\lfloor\mu_v-20\sqrt{\mu_v\ln B}\rfloor,
 \quad M=\prod_v v^{e_v},\quad J=\lfloor\log_2 M\rfloor .
$$
The estimate of $\ln M$ is the one in
[the common divisor bound](../../prime-collisions.md#1-a-common-divisor-on-a-short-block).
Call $i$ good if $M\mid a_{i+j}$ for every $1\le j\le J$.
Set $\tau=\lceil B\rceil$, $H=\tau J=o(r)$. For a given
$t$ test as left indices $i=t-1-lJ$ for $1\le l\le\tau$,
and as right indices $i'=t+r+lJ$ for $0\le l<\tau$.

On either side the number of $t\in[2X,3X]$ with **no** good
index is $O(X M^{-10})$. Here are details to control the joint
exception, since a union bound for one index would be insufficient.
Failure at every index on the side selects $\tau$ distinct shifts
$u_j$ and one prime $v_j$ per shift with
$v_{v_j}(\varphi(t+u_j))<e_{v_j}$. There are at most
$(JB)^\tau$ such choices. For one choice use primes
$$
 Z=\exp(B^2)<q\le Y=X^{1/(4A)},\qquad
 A=\text{least even integer at least }100\tau B.
$$
The shifts are distinct modulo every such prime.
Let $\lambda_j=4\sqrt{\ln B/\mu_{v_j}}$ and $w_{q,j}$ count
the positive powers of $v_j$ not exceeding $B$ dividing $q-1$.
The two estimates (5) of the linked proof give
$$
 \sum_q w_{q,j}/q\ge\mu_{v_j}(1-O(\ln B/B)),\qquad
 \sum_q w_{q,j}^2/q\le4\mu_{v_j}.
$$
Indeed $\ln\ln Y=B-O(\ln B)$ still, so its Siegel–Walfisz
calculation for moduli at most $B$ is unchanged.

Bound the count by multiplying
$\exp(\sum_j\lambda_j e_{v_j})$ by the sum over $t$ of
$$
 \prod_q\left(1-\sum_j (1-e^{-\lambda_j w_{q,j}})
                             \mathbf1_{q\mid t+u_j}\right).
$$
As in the [upper Bonferroni proof](../../prime-collisions.md#2-a-lower-tail-bound-with-a-prime-center-allowed),
replace the indicators in the product by $1/q$ and multiply
by the interval length, with additive upper error
$O(Xe^{-10\tau B})$ before the exponential prefactor.
Indeed truncate at order $A$. The rounding error is at most
$O((A+1)(\tau Y)^A)=O(X^{1/2})$, and the first omitted
independent term is at most $(2\tau B)^{A+1}/(A+1)!$.
The prefactor is $\exp(O(\tau\sqrt{B\ln B}))$.
Using $1-e^{-x}\ge x-x^2/2$, the main contribution after
multiplication is at most
$$
 X\exp\left(\sum_j
    \left[\lambda_j(e_{v_j}-\mu_{v_j}(1-O(\ln B/B)))
                    +2\lambda_j^2\mu_{v_j}\right]\right)
                 \le X\exp((-48+o(1))\tau\ln B).
$$
The claimed bound follows on summing the choices, since
$\ln(JB)=(2+o(1))\ln B$.

## 2. Selection and the two labels

Take the primes in the indicated class and interval. Their counts
in both odd classes modulo four follow from
[Siegel–Walfisz](https://kskedlaya.org/ant/chapter-11.html)
at modulus $4D$, since $D$ is odd. Discard rows touching any
start at which a good index cannot be found on both sides.
This loses $O(mX M^{-10})=o(X/L^2)$ rows. For the version with
no reuse first use its smaller $m$, then choose a subset of
the remaining primes separated by at least $mD$. This can be
done in both classes with $\gg X/(m L^2)$ primes in each.
Use separated fixed proportional subintervals for the two classes,
then greedily take points, removing at most $2m$ other primes of
the progression per selection.

Write $s_i=\sum_{j\ge1}2^{-j}a_{i+j}$. With $h_j$ the binary
digits of $M$, for a good index $i$ use
$$
 E_i=M^{-1}\sum_{j=1}^J\lfloor M/2^j\rfloor a_{i+j}\in\mathbb Z,
 \qquad
 U_i=s_i-E_i=M^{-1}\sum_{j=0}^J h_j s_{i+j}.
$$
The identity follows by iteration of $s_i=2s_{i-1}-a_i$.
Thus $0<U_i\ll XJ/M$. Under rationality let $q$ denote the
odd part of the reduced denominator. Then $q s_i$, and hence
$q U_i$, are integers for all the large indices in use.

For each $t$ choose good $i,i'$ from Section 1 by a fixed rule.
Use $\ell=\lceil\log_2(X B^4/M)\rceil$ and form the left label
$$
  Z_i=E_i+\sum_{j=0}^{\ell-1}2^j a_{i-j}\pmod{2^\ell}.
$$
There are $O(X B^4/M)$ possible labels. Under rationality
$q Z_i\equiv-q U_i\pmod{2^\ell}$, so the label determines
$U_i$ uniquely for all sufficiently large $X$ since
$q XJ/M=o(2^\ell)$ and $q$ is fixed.

On the right use
$$
   Z'_{i'}=\left\lfloor B
    \left(\sum_{j=1}^r 2^{-j}a_{i'+j}-E_{i'}\right)\right\rfloor.
$$
The parentheses differ from $U_{i'}$ by $O(X2^{-r})=O(1/B)$,
so there are $O(X B^4/M)$ possible labels here as well.
Under rationality equal labels give equal $U_{i'}$, since the
separation of distinct multiples of $1/q$ exceeds $O(1/B)$
eventually. Only equality of values is used. Neither label
requires the denominator.

Put $l=t-1-i$, $w=i'-(t+r)$. Iterating the recurrence gives
$$
 \begin{aligned}
 s_{t-1}&=2^l U_i+P_t, &
 P_t&=2^l E_i-\sum_{j=1}^l2^{l-j}a_{i+j},\\
 s_{t+r}&=2^{-w} U_{i'}+Q_t, &
 Q_t&=2^{-w}E_{i'}+\sum_{j=1}^w2^{-j}a_{t+r+j}.
 \end{aligned}
$$
All observations are contained in
$[t-H-\ell,t-1]$ or $[t+r+1,t+2r+H]$.
Since $D=4r+1$ and $H=o(r)$, they avoid every omitted block.
This holds also for the good-index tests at discarded rows.

## 3. Many independent tests from one family

For every subset of the retained rows record its cardinality.
At each $b$ also record, with $t=p+bD$ for rows in that subset,

* for each left label the sum of $2^l$ over its occurrences,
  and for each right label the sum of $2^{H-w}$,
* the two integers $\sum P_t$ and $2^H\sum Q_t$.

Each integer costs $O(L)$ bits because $H=o(r)$, $r=O(L)$ and
all individual totients are $O(X)$. The entire record costs
$$
            O(L+m X B^4 L/M)=o(N)
$$
bits in either version. Choose a largest family of subsets
sharing a record. Under rationality, label equality and the
displayed sums imply that this family's sums of $s_{t-1}$ agree,
as do its sums of $s_{t+r}$. This proves equality for
$C(t)=2^{r+1}s_{t-1}-s_{t+r}$ at every translation.

There are at least $2^{N-o(N)}$ subsets in the family.
Subtract the incidence vector of one fixed member from all
others. Their reductions modulo two are still that numerous
and therefore span dimension at least $N-o(N)$ over $\mathbb F_2$.
Choose a basis from these differences. This is the required
exterior selection and proves (2).
