# Controlled coefficients and a finite list of target scales

Use [the consecutive-growth argument](../../consecutive-growth.md).
One can take
$$
       \eta=\frac1{42\,000\,000},\qquad C_0=1000,\qquad
       Y\in\{\lfloor 53X/j\rfloor:1\le j\le53\}.
$$
Here $\eta$ is the gain for individual labels. The gains for
differences and sums are respectively $\eta/2$ and $2\eta/3$.
We give an explicit finite certificate. The variant allowing an
affine constant between the two consecutive totients leads to
much smaller coefficients.

## 1. The tuple

Let $k=54$. The [standard Python verification](verify.py) constructs
integers $0=h_0<h_1<\cdots<h_{53}$ and positive integers $d_i$.
It verifies all the following with integer arithmetic, with the
first condition holding for a single integer $S>0$.

* $0\le h_i-iS<10^{-5} S$.
* $(d_i,d_j)=h_j-h_i$ for $i<j$.
* For every prime $p\le k$, $v_p(d_0)>v_p(d_j)$ for every $j>0$.
* $h_{53}<2^{758}$ and $d_i<2^{40045}$.

The verifier takes only a few seconds. There is no need to
factor any large integers.

Put $F=\operatorname{lcm}(d_i)$ and choose $1\le C\le F$ with
$C\equiv-h_i\bmod d_i$ simultaneously. The pairwise gcd identities
ensure compatibility by the Chinese remainder theorem. In particular
$b_i=C+h_i$ is already a solution of the question about the
**original** construction, since $b_j-b_i\mid b_i$.
The lcm $F$ divides
$$
      \prod_{p\le54}p\ \prod_{i<j}(h_j-h_i)
$$
where $p$ ranges over primes, by construction of the $d_i$.
Thus the original $b_i$ have at most 1,100,000 bits. In this
version $u$ and $u+1$ also have at most that many bits and
$u\varphi(u+1)/((u+1)\varphi(u))$ has numerator and denominator
of at most 2,200,000 bits even before cancellation.

For the stronger bound use
$$
       P_i(t)=(Ft+C+h_i)/d_i .
$$
These forms are integral, primitive and admissible. Indeed, if a
prime $p\mid F/d_i$, choose $j$ with $v_p(d_j)=v_p(F)$.
Since $v_p(h_j-h_i)=v_p(d_i)$ and $d_j\mid C+h_j$, we have
$v_p(C+h_i)=v_p(d_i)$, so this form never vanishes modulo $p$.
At $p\le k$ only $P_0$ has slope prime to $p$. At $p>k$
the number of roots is at most $k$. Distinctness of the $h_i$
gives pairwise nonproportionality.

If $P_i(t),P_j(t)$ are prime with $i<j$, set
$$
 g=h_j-h_i,\qquad u=d_i/g,\quad v=d_j/g,\qquad
 n=(Ft+C+h_i)/g.
$$
Then $n=uP_i(t)$ and $n+1=vP_j(t)$. The large primes exceed all
fixed multipliers. Consequently $a_n=\varphi(n)/2$ and $a_{n+1}$
are affine, individually injective functions of $t$, with ratio
of slopes
$$
               \frac rs=\frac{u\varphi(v)}{v\varphi(u)}
$$
in lowest terms. Thus $s a_{n+1}=r a_n+c$ for a fixed integer $c$.
In Section 3 of the linked proof one now has $x+y=sR_n-c$,
which takes at most as many values as $R_n$. The injective
combination is unchanged. We have $r,s<2^{80090}$ and
$\ell(r)+\ell(2s+r)\le160182$. In particular
$$
 \frac{1}{2-\nu}-\frac12>\frac{\nu}{4}>
 \frac1{42\,000\,000}
$$
for the exponent $\nu$ there.

## 2. Quantitative prime count

For completeness, the fixed-form input needed is that every
fixed admissible collection of $k=54$ pairwise nonproportional
primitive linear forms $a_i t+b_i$ with positive slopes has
$\gg x/(\ln x)^{930}$ simultaneous two-prime hits on
$[x,1.01x]$ for all sufficiently large $x$. The weak exponent
930 permits a short proof avoiding any roughness restriction.
Here are details of the adaptation of
[Maynard, Propositions 4.1–4.2 and Sections 5–6](https://arxiv.org/pdf/1311.4600#page=5).
The numerical input is
[Polymath, Theorem 3.9(vii)](https://arxiv.org/pdf/1407.4897#page=14),
$M_{54}>4.00238$, for the ordinary simplex. Choose the smooth
test function as in Maynard's proof of Proposition 4.2 so its
quotient exceeds $4$ by a fixed margin. Use $R=x^{1/4-\epsilon}$
for sufficiently small fixed $\epsilon>0$, so the quotient
times $1/4-\epsilon$ exceeds one.

Use Maynard's $W$ with the residue class avoiding all the forms,
and replace each condition $d_i\mid n+h_i$ by
$d_i\mid a_i t+b_i$. For large $x$, all prime factors of the fixed
slopes and pairwise determinants divide $W$. In the expansion of
the square, nonzero terms thus still require the $[d_i,e_i]$ to
be pairwise coprime, and give one class for $t$ modulo
$Q=W\prod_i[d_i,e_i]$. All interval lengths in the count are
$0.01x+O(1)$. In the prime-weighted sum for index $j$ one still
requires $d_j=e_j=1$. The selected form then lies in one reduced
class modulo $a_j Q$ on an interval of length $0.01 a_j x+O(1)$.
The class is reduced by primitivity, the choice modulo $W$ and the
pairwise determinant condition. Since $\varphi(a_j Q)=a_j\varphi(Q)$,
the main factor is $(1+o(1))0.01x/(\varphi(Q)\ln x)$, with the
same divisor weights as for translates. More precisely take the
common integral of $1/\ln t$ on the prime interval divided by
$a_j$, independent of the divisors, before using this asymptotic.
The summed errors in Maynard's Lemma 5.2 are unchanged using
Bombieri–Vinogradov at the two new interval ends and moduli
$a_j Q\le a_j W R^2<x^{1/2-\epsilon}$, since multiplication
by fixed $a_j$ is injective on moduli. All remaining estimates
in those sections concern the same divisor sums. Thus the
difference $S_2-S_1$ is $\gg x(\ln x)^{k-1}$ by (4.4), using
$W=(\ln x)^{o(1)}$.

Write $w(t)$ for the nonnegative square weight on the indicated
class modulo $W$. The defining formula for its coefficients gives
$|\lambda_{\mathbf d}|\ll(\ln x)^{k+1}$. Indeed write each summation
variable $r_i=d_i s_i$, use squarefreeness and the bound
$\sum_{s\le R}1/\varphi(s)\ll\ln x$, and use
$\prod d_i/\varphi(d_i)\ll\ln x$ by pairwise coprimality.
Expand $w^2$ into four divisor tuples. Their combined lcm $m$
is squarefree and below $R^4<x$. Each contributing prime factor
can occur in just one form and in a nonempty subset of the four
tuples, at most $15k$ choices. Each assignment costs $O(x/m)$
integers after forgetting $W$. Hence
$$
 \sum_t w(t)^2
 \ll x(\ln x)^{4k+4}\prod_{p\le x}(1+15k/p)
 \ll x(\ln x)^{19k+4}.
$$
By Cauchy–Schwarz, $S_2-S_1$ is at most $k$ times the square root
of the product of this bound and the count with two or more hits.
This proves a count $\gg x/(\ln x)^{17k+6}$, sufficient for 930.

## 3. The scales

Take $x=(5/2)\cdot53SX/F$ and $x\le t\le1.01x$ in Section 2.
Choose the successful pair of indices with the largest count.
Writing $j$ for the difference of their indices, we have
$g/S=j+O(10^{-5})$, so $n-2,\ldots,n+1$ lie in
$[2.4Y,2.7Y]$ for $Y=\lfloor53X/j\rfloor$, uniformly for all
large $X$. The deletion losses and the inverse totient estimate
go through with the exponent 930 in place of $k$ in the original
proof. This gives the asserted finite list, and the estimates
hold throughout small fixed relative neighborhoods of the
selected scale as well, by the same margins.

This does not force the prescribed interval $[2.4X,2.7X]$.
In any single collection of primitive linear forms, if positive
integer multipliers $u,v$ turn two of them into consecutive
integers identically in $t$, the common slope is the reciprocal
of the gap between their intercept-to-slope ratios. Indeed
$u a_i=v a_j$ and $v b_j-u b_i=1$. The largest gap between $k$
distinct ratios is at least $k-1$ times the smallest. Merely
guaranteeing an unspecified prime pair cannot by itself put all
the possible slopes in one narrow band.

## 4. A polynomial bound on the bit lengths for any tuple size

The construction of the finite certificate generalizes. For any
sufficiently large $k$ one can achieve $\ln h_{k-1}=O(k\ln k)$,
$\ln d_i=O(k^2\ln k)$ and $\ln b_i=O(k^3\ln k)$. All constants
can depend on the chosen relative error $10^{-5}$ in Section 1.

Set $h_0=0$. For each prime $p\le2k$ set
$e_p=\lceil(k-1)/(p-1)\rceil$, and take
$W=\prod_{p\le2k}p^{e_p}$, with $\ln W=O(k\ln k)$ by the usual
prime sum estimates. For $1\le i<k$ prescribe
$$
 h_i\equiv(1+((i-1)\bmod(p-1)))p^{\lfloor(i-1)/(p-1)\rfloor}
                        \pmod{p^{e_p}}.
$$
For each such $p$ the valuation of every difference is exactly
the minimum of the two individual valuations, treating zero as
having infinite valuation. This follows because the nonzero
residues within one valuation level are distinct.

Take $T=\lceil k^{Ck}\rceil$, $C$ sufficiently large and fixed,
and seek $h_i$ in its prescribed class modulo $W$ in
$[iTW,(i+10^{-5})TW)$. We can do this successively so no prime
$p>2k$ divides two different pair differences. At step $i$, let
$D$ be the product of the previous positive differences, with
$\ln D\ll_C k^3\ln k$. At each $p>2k$ dividing $D$ forbid
the classes of all previous $h_j$. This suffices even for two
new differences, since any prime dividing both divides an old
difference. Each prime forbids at most $k$ classes on an interval
of $\asymp T$ possible parameters.

The sum $\mu$ of forbidden proportions is at most $3k$ for all
sufficiently large $k$ depending on $C$. Up to $k^5$ use the
reciprocal prime estimate between $2k$ and $k^5$, giving
$k(\ln5+o(1))$. Above that use $k(\ln D)/(k^5\ln 2)$.
Every proportion is below $1/2$, so independent survival is at
least $e^{-6k}$. Truncate lower Bonferroni at $100k-1$ terms.
The main term loss is at most $\mu^{100k}/(100k)!<e^{-20k}$.
For every selected set of $j$ primes the error in counting
parameter classes is at most $k^j$ by CRT. Thus the total error
is at most $(1+k\ln D/\ln 2)^{100k}\le k^{500k}$ for sufficiently
large $k$ depending on $C$. Taking $C=1000$ suffices.

Now take $d_i$ to be the lcm of all incident differences,
multiplying $d_0$ additionally by the primorial through $k$.
For $p\le2k$ the valuation rule gives exactly the required pair
gcds, and $d_0$ has uniquely maximal valuation at every $p\le k$.
For larger $p$ there is at most one incident pair, so the gcd
rule holds there too. The indicated size bounds follow by taking
products of the differences as in Section 1.

The same argument permits the intervals for $h_i/(TW)$ to be
any prescribed fixed disjoint small intervals of positive length
in increasing order, the first containing zero, with a sufficiently
large $T$ depending on the intervals. For fixed $k$ one can also
use the same argument with $T\to\infty$ and a growing Bonferroni
depth. Indeed $\mu\le O_k(1+\ln\ln\ln T)$ by splitting the prime
sum at $(\ln T)^2$, and depth $\asymp_k\ln\ln T$ has counting
error $\exp(O_k((\ln\ln T)^2))=o(T e^{-2\mu})$.
