# Even consecutive dyadic cutoffs have an almost uniform difference

Use [the full-progression bound](paired-intact-gram.md), including
its good starts in every interval of $C_\xi\sqrt m$ starts.
Fix $0<\alpha<1/4$. For $J\le j\le2J$, $l=0$ or $J\le l<j$,
and $Z=A_i$ or $Y_i$,
$$
 \mathbb E_r\left|\mathbb E_r[e(kZ_{(D_l,D_j]})
                  \mid\mathcal R_j]\right|
          \le \exp(-J^\alpha),\qquad
                    1\le |k|\le 2^{.01J}.                       \tag{1}
$$
This includes $l=j-1$. The estimate holds simultaneously
for every legal gap and step at each such start. Take $m$
sufficiently large depending on $\alpha$. The expectation
uses every original row and the conditioning includes the
first $20J$ slots through primes $D_j^{.95}$.

## 1. Separated products of rough prime divisors

Work in the coupled independent-prime model of §2 of the
linked proof. Put $D=D_j$, $B=D_l$. At the inputs
$t+2rh+n$ with $.25j\le n\le .4j$ use the full $\Pi$-parts
$a_n$. Outside probability $\exp(-\Omega(J))$ there is
a set $\mathcal N$ of at least $.05j$ of these slots
with $a_n\le D^{.01}$. Fix the small prime coordinates
determining these parts.

For each integer $s$ with
$10\log_2 m\le 4^s\le .001j$ use the primes $\ell$ with
$$
                    4^s<\log_2\ell\le 2\cdot4^s.
$$
The number $K$ of these disjoint ranges is
$(1+o(1))\ln j/\ln4$. They belong to the exposed record
and are coprime to $2h$. A given range is empty at a slot
if none of its primes divides the input there. Its
probability of being empty is $1/2+o(1)$ uniformly by
the Mertens product. For any $d$ specified slots the
probability of simultaneous emptiness in this range is
$$
          \prod_\ell(1-d/\ell)\le
                           \left(\prod_\ell(1-1/\ell)\right)^d ,
$$
since each such prime sees distinct residues at those slots.

Let $E$ count all empty slot-range pairs on $\mathcal N$.
For $z>1$, expanding the product of
$1+(z-1)\mathbf1_{\rm empty}$ and using independence across
ranges gives
$$
           \mathbb E z^E\le
              (1+(z-1)(1/2+o(1)))^{K|\mathcal N|}.
$$
For any small fixed $\epsilon>0$, choosing $z$ sufficiently
close to one shows that
$E\le(1/2+\epsilon/2)K|\mathcal N|$ outside probability
$\exp(-\Omega_\epsilon(jK))$. Hence $\gg_\epsilon j$
slots have at least $(1/2-\epsilon)K$ nonempty ranges.

At each such slot choose one prime per nonempty range
and form all subset products $u$, including one. These
divide the input. They are at most $D^{.003}$ by the
geometric sum of the upper bounds on their binary
logarithms. Any two distinct products have ratio exceeding
two in one direction, since the largest differing index
$s$ contributes more than $4^s$ and all smaller indices
together less than $2\cdot4^s/3$. There are at least
$j^\beta$ products per selected slot for any fixed
$\alpha<\beta<1/4$ if $\epsilon$ is sufficiently small.

## 2. Independent changes in the band

As in the earlier bound, leave unexposed primes
$D^{.97}<q\le D$ avoiding all differences of distinct
remote inputs through slot $20J$. For each product $u$
at a selected slot use
$$
                   D/(2a_n u)<q\le D/(a_n u).                 \tag{2}
$$
All these ranges lie within the indicated prime band for
large $m$. They are disjoint for a fixed slot. Their
endpoints ensure $B<a_n u q\le D$.

Write $b=\lfloor D/q\rfloor$ and
$b'=\lfloor b/2^{j-l}\rfloor=\lfloor B/q\rfloor$.
The contribution of this prime hit to the angle is
$$
  \pm 2^{-n}(q-1)
   \sum_{\substack{b'<d'\le b,\ d'\mid t+2rh+n\\a_n\mid d'}}
                                  \varphi(d').
$$
The sum is fixed by $n,b$ and the exposed coordinates.
It is at least one because $d'=a_n u$ contributes, and
at most $b^2$, with $b<2D^{.013}$. This counts **all**
the changes. In particular smaller multiples of $a_n q$
that remain below $B$ contribute nothing.

Each interval (2) supplies $\gg1/j$ reciprocal mass by
the prime number theorem, even after omitting the
$m^{O(1)}$ forbidden primes. The same sieve as in §2 of
the linked proof bounds the mass putting $k$ times the
contribution within $\eta$ of an integer by
$$
                \ll \frac{\eta+D^{-.18}}j
                  \sum_{a_n u\le b<2a_n u}\frac1b
                \ll \frac{\eta+D^{-.18}}j .
$$
Indeed the reduced modulus still lies between $D^{.18}$
and $D^{.4}$. With $\eta$ sufficiently small we retain
$\gg1/j$ per product. Comparing to no hit in the squared
modulus as before, these costs add over products at one
slot by disjointness, and over slots because hits of the
same prime there are mutually exclusive. Independence
across primes now gives
$\exp(-\Omega_\epsilon(j\cdot j^\beta/j))$.
All the earlier record multipliers are exposed. Adding
the exponentially small exceptional probabilities and
coupling and truncation errors proves (1).

## 3. A common budget including the uncut trial

Set $\mathcal R_0$ trivial. For each of the readings, with
$Z_{\le D_0}=0$, we get the sharp leading constant
$$
 \sum_{j\in\{0\}\cup[J,2J]}
  \left(\mathbb E_r\left|\mathbb E_r[
     f e(-k Z_{\le D_j})\mid\mathcal R_j]\right|\right)^2
       \le (1+\exp(-J^\alpha))\mathbb E_r |f|^2.               \tag{3}
$$
Indeed apply §3 of the earlier bound, using (1) with an
exponent strictly between $\alpha$ and $1/4$ to absorb
the number of off-diagonal entries. The constant cannot
be reduced below one, as seen by taking $f=1$.

For example at the **ordinary first harmonic** put
$$
   b_j=|\mathbb E_r e(A_{i,>D_j})|,\qquad
   d_j=|\mathbb E_r e(A_{i,>D_j}-U_i)|.
$$
Then
$$
 \begin{aligned}
  b_0^2+\sum_{j=J}^{2J} b_j^2 &\le 1+\exp(-J^\alpha),\\
  d_0^2+\sum_{j=J}^{2J} d_j^2 &\le 1+\exp(-J^\alpha).
 \end{aligned}
$$
Take $f=e(A_i)$ and $f=e(A_i-U_i)$, respectively.
The second bound measures the actual large-divisor lists
against the full true omissions, including the unmodified
comparison at level zero. Using $Z=Y_i$ instead gives the
same bound with the omissions restricted to $d>D_j$.

The proof of (3) in the earlier note now gives
$b_j+b_l\le4/\pi+o(1)$ for **every distinct pair**, and
likewise for the $d_j$. In particular for every step at
a good start there is at most **one** level, including zero,
where either reference has actual cosine mean above $.637$.
All others have simultaneous gains of at least
$\rho-.637-o(1)$ over their own omitted means. The exception
can still be level zero. If the complete uncut row angles are
all integral, (1) even gives $d_j\le\exp(-J^\alpha)$ at
every positive level under consideration.

One can trade a larger value of $b_l$ for a better bound on
all other levels. Rotate as before, now weighting the summand
at $l$ by $z=1.31$. Then
$$
 b_j\le \int_0^1|z+e(x)|\,dx-z b_l+o(1)
       =z\left(\sum_{n\ge0}\binom{1/2}{n}^2 z^{-2n}-b_l\right)+o(1)
$$
by expanding the two conjugate square roots. For $b_l\ge.832$
the main term is less than $.41922$, by summing through
$n=8$ and bounding the remaining terms by the eighth term
times $1/(z^2-1)$. In particular an original cosine mean
of at least $.832$ implies $b_j<.420$ on **every** positive
level considered here. The same trade applies to the $d_j$.
