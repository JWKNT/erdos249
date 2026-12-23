# Bounded differences of totients and two-column midpoints

**Proposition.** There are fixed integers $1\le r\le69$ and
$1\le g\le366$ for which
$$
                   |\varphi(n+g)-\varphi(n)|=2r               \tag{1}
$$
for infinitely many $n$. In particular, for the set $\mathcal D$ of
positive integers occurring infinitely often as differences of two
totients, $\min\mathcal D\le138$. This improves the bound 154 in
[Ford and Konyagin, *Differences between totients*, Theorem 1](https://www.ford126.web.illinois.edu/wwwpapers/totient_gaps.pdf#page=1)
by changing their tuple of linear forms. The certificate allows
every even difference from 2 through 138. The proof does not say
which one recurs.

The [exhaustive lower bound](optimality.md) shows that 138 is optimal
when one slope is a multiple of every other slope with quotients
supported on 2 and 3, within the two-hit construction described there.
[Forcing an odd pairing](odd.md) has a different optimum. For
the exact unit see [the limit of direct prime tuples](obstruction.md)
and [upper bounds on the number of close units](gaps.md).

## 1. A certificate

Use $an+b$ for all entries of this table.

| $a$ | Values of $b$ |
|---:|:---|
| 9 | 1 |
| 32 | 3 |
| 36 | −1, 5, 11 |
| 72 | 5, 7, 11, 17 |
| 96 | 11, 13 |
| 144 | −1, 5, 29, 31, 35 |
| 288 | −17, −11, −7, −5, −1, 5, 7, 13, 23, 35, 47, 49, 53, 55, 59, 67, 73, 77, 79, 83 |
| 576 | 29, 31, 35, 41, 43, 53, 55, 59, 83, 85, 89, 91, 101, 103 |

These 50 forms are pairwise nonproportional and admissible. At
the primes $2,3,5,\ldots,47$, in increasing order, the following
residues of $n$ avoid all zeros, respectively.
$$
            0,1,3,6,7,11,14,0,19,7,10,0,4,4,3 .
$$
Each row has primitive forms, so at any larger prime there are at most 50 forbidden classes.
By [K. Ford, Lemma 2 and Appendix A](https://ford126.web.illinois.edu/wwwpapers/phink.pdf#page=2),
the arbitrary-linear-forms version $\mathrm{DHL}^*(50;2)$ holds.
Consequently a fixed pair $p=an+b,\ q=cn+d$ is simultaneously
prime for infinitely many $n$.

For any pair put $h=\gcd(a,c)$, $u=c/h$, $v=a/h$,
$D=\operatorname{rad}(uv)$, with $\operatorname{rad}(1)=1$.
Because $\varphi(Du)=u\varphi(D)$ and similarly for $v$, for large
prime hits the two arguments $Du p,Dv q$ have differences
$$
 \begin{aligned}
 Du p-Dv q&=D(ub-vd),\\
 \varphi(Du p)-\varphi(Dv q)
   &=\varphi(D)\big(u(b-1)-v(d-1)\big).
 \end{aligned}
$$
In all 1,225 cases the first right side has absolute value in
$[1,366]$ and the second in $[2,138]$. These finite assertions and
admissibility can be checked by running [certificate.py](certificate.py)
with Python 3.8 or later. Taking the smaller argument as $n$ in (1) proves
the proposition.

The [search](branch3.cpp) encodes intercepts as $2x+1$ and slopes
as $1152/d$ for $d=2^j3^i$. It keeps distinct integers $dx$, which
prevents a zero totient difference after matching slopes. It branches
over admissibility residues, pruning when fewer than 50 such integers
survive. The following commands reproduce the search and convert the
output to the displayed table. Only the short certificate script is
needed to verify the result.

```sh
c++ -std=c++17 -O3 branch3.cpp -o branch3
python3 cert3.py "$(./branch3)"
python3 certificate.py
```

## 2. The unit case under a three-form hypothesis

Assume $\mathrm{DHL}^*(3;2)$, as in
[Ford–Konyagin, Theorem 3(i)](https://www.ford126.web.illinois.edu/wwwpapers/totient_gaps.pdf#page=4).
Their triple at difference 2 is $p=t+1,\ q=t+3,\ s=2t+3$.
Use the following columns for each possible prime hit.

| Primes | Columns | Gap |
|:---|:---|---:|
| $p,q$ | $p,q$ | 2 |
| $p,s$ | $4p,2s$ | 2 |
| $q,s$ | $4q,2s$ | 6 |

Doubling the odd prime $s$ preserves its totient. Thus each row
has absolute totient difference 2 and (1) holds with $r=1$,
$g\in\{2,6\}$. The hypothesis here concerns infinitely many
parameters. If one assumes hits in every sufficiently large
proportional interval, one can also get a unit in every sufficiently
large column interval $[K+3,2K+2]$ by taking
$.56K\le t\le .62K$ and using $2p,2q$ in the first row,
$3p,s$ in the second and $3q,s$ in the third. This latter choice
can have a gap comparable to $K$.

## 3. Weighted consequences

Use $a_i=\varphi(i)/2$,
$F_0(y)=\sum_i y_i a_i$ and
$W_K(y)=\sum_i y_i\sum_{j=1}^K2^{K-j}a_{i+j}$.
Put $\theta=0.4736$ and
$$
 0<c<\sqrt{2\theta\cdot55/82}=0.79706\ldots,\qquad
 m(K)=\lfloor c\sqrt{\log_2 K}\rfloor .
$$
For every fixed $g,r\ge1$, the following are equivalent.

* Equation (1) holds for infinitely many $n$.
* At unbounded $K$ there are two columns in $[K+3,2K+2]$ of
  gap $g$ with opposite signs such that
  $F_0(y)=r$ and $W_K(y)\equiv 2^{m(K)-1}\pmod {2^{m(K)}}$.

In particular the latter conclusion holds unconditionally for
some fixed $r\le69,g\le366$ and under the preceding three-form
hypothesis for $r=1$ and $g=2$ or 6. There is no assertion here
that the unconditional $r$ is odd. The modulus is much smaller
than the quadratic modulus used in the irrationality test.

Only the forward direction needs proof. Fix a large solution $n=X$
of (1). Choose $E\in[1.58X,1.70X]$. We can restrict this to a
subinterval of length $.02X$ on which $m(E+j-X)$ is constant,
say $m$, for every integer $0\le j\le\log X$.
Indeed the real expression inside the floor varies by $o(1)$
over the enlarged interval, so there is at most one transition.
The planned depth will be $K=E+j_0-X$ with bounded $j_0\ge0$.
Both columns $X,X+g$ are in the allowed interval.

Here are details of the one-block version of
[the movable distinguished coefficient](../../experiments/prime_frames/translated.md#2-a-movable-distinguished-coefficient).
Choose $\alpha>1/\theta$ with $2/(\alpha c^2)>82/55$.
Use the [rough endpoint sieve](../../rough-endpoint.md#2-a-sieve-in-one-residue-class)
on a fixed compact interval of exponents about $2/(\alpha c^2)$
strictly above $82/55$, and let $C$ be the bound it gives for
$v_2(\varphi(u))$. We use a subinterval of length $.02Y$ in
$[1.58Y,1.70Y]$. The first sieve there has main parameter
$.02Y/Q$ in place of $Y/(2Q)$ with the same rounding error.
The upper bounds on losses still apply by inclusion, so increasing
the fixed power of two in the exclusion step suffices uniformly.

Put $B=2^{m-C+1}$, $Y=X/B$ and seek $E=Bu$ with $u$ odd.
At each $h\in[-m+1,g+C]\setminus\{0\}$ impose
$$
 2^{b_h}\mid\varphi(E+h),\qquad
 b_h=m+1-\max(0,-h).
$$
The total cost is $m^2/2+O_{C,g}(m)$. Take the
[Harman prime pools](../../harman.md#2-replacing-the-auxiliary-pools)
with $q_h=2^{\lceil8\log_2m\rceil+b_h+1}$. Choose distinct primes
$$
 P_h\equiv1+q_h/2\pmod{q_h},\qquad
 q_h^\alpha/(\log(q_h^\alpha))^2<P_h\le q_h^\alpha.
$$
There are $\gg_\alpha q_h^{\alpha-1}/\log q_h$ choices at each
step, all exceeding $|h|$. Require $E\equiv-h\bmod P_h$, giving
the divisibilities and one unit class for $u$ modulo $Q=\prod_hP_h$.
Here $\log_2Q=\alpha m^2/2+O(m\log m)$ and
$\log Y/\log Q\to 2/(\alpha c^2)$. The odd squarefree product has
largest prime factor $Q^{o(1)}$ and reciprocal prime sum $o(1)$.
The sieve thus supplies $\gg Y/(Q\log Y)$ choices of odd $u$ in
the indicated interval with $v_2(\varphi(u))\le C$.

Set $j_0=m-v_2(\varphi(E))=C-v_2(\varphi(u))\in[0,C]$.
In the two endpoint labels
$\sum_{j=0}^{m-1}2^j a_{E+j_0+t-j}$, $t=0,g$, all terms vanish
modulo $2^m$ by the requests, except possibly the position $E$.
Its contribution to the first has exact valuation $m-1$, and in
the second its extra factor $2^g$ kills it. This proves the midpoint
independently of sign, so orient the columns for $F_0=r$.

Summing over auxiliary choices gives at least
$$
 \frac{Y}{\log Y}\prod_h\frac{c_\alpha}{q_h\log q_h}
 \ge X\,2^{-m^2/2-O(m\log m)}
$$
assignments with centers, for a sufficiently small constant $c_\alpha$.
Each $E$ occurs at most $(O(\log X))^{O(m)}$ times since each
$P_h\mid E+h$. At most $C+1$ centers give each depth.
The same lower bound with adjusted error therefore holds for
distinct depths from this one raw pair.
