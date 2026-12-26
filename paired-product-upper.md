# An explicit upper bound on discrepancies for smooth moduli

We optimize the [stopped expansion](paired-smooth-means.md) for the
[disjoint progression](paired-disjoint.md#1-the-statistic). At the
first harmonic, for progressions of length a fixed power of $X$, the
logarithm of the error is at most of order $m/\sqrt{\ln m}$. We give
a length-dependent bound down to individual terms. The original
strict pair and odd pairing are unchanged. No extra condition on the
gap or auxiliary prime is needed.

## 1. Bounds

Use $B=\ln m$, $b=\ln 2$, $P=m/10$, $Y=X2^{-L}$ and
$$
 U(r)=e(D_L(2r)-D_\infty(2r)),\qquad A(r)=e(D_L(2r)),
             \qquad e(x)=\exp(2\pi i x).
$$
Take an integer interval $I\subset[N,2N)$, an integer $1\le q\le|I|$
with every prime factor dividing $6H$, and any two residue classes
$c,c'$ modulo $q$. Write
$$
 M=|I|/q,\qquad \Sigma_c f=\sum_{r\in I,\ r\equiv c\bmod q}f(r),
 \qquad \mathcal E_v=|\Sigma_c U^v-\Sigma_{c'} U^v|.
$$
Use any integer $1\le |v|\le m^{o(1)}$. Put
$$
 \Lambda=32\pi |v|Y,\quad \ell=\ln(2M),\quad W=\ln P,\quad
                       J=\ln(\Lambda W/\ell).
$$

**Uniform estimate.** At every sufficiently large scale,
$$
 \ln(2+\mathcal E_v)
   \le \frac{\ell}{W}\big(J-\ln J+1+o(1)\big)+O(B).              \tag{1}
$$
The $o(1)$ is uniform in $I$ and $q$, including $M=1$.
The trivial bound $\mathcal E_v\le 2\lceil M\rceil$ is also available.
For long progressions with $\ell=m^{1-o(1)}$ one can take
$W=\ln\Lambda$ instead, recalculating $J$ accordingly.

In particular, uniformly in the length,
$$
 \ln(2+\mathcal E_v)
 \le \left(\frac1{4\sqrt B}+\frac{\ln|v|+\tfrac12\ln B}{B}\right)
                                  \ln M+O(m/B).                 \tag{2}
$$
For the [even–odd discrepancy](paired-product-discrepancy.md#1-statements)
of the omitted phases, this gives
$$
 \ln\left(2+\max_{1\le l\le N}
              \left|\sum_{r=N}^{N+l-1}(-1)^r U(r)\right|\right)
          \le \left(\frac b5+o(1)\right)\frac m{\sqrt B}.         \tag{3}
$$
All these bounds are unconditional for $U$. They apply to the actual
length-$L$ phases $A$ under rationality, by the
[common phase identity](paired-smooth-means.md#1-bounds).
Without that hypothesis the corresponding discrepancy for $A^v$ is
at most $\mathcal E_v+2F+o(1)$ with $F$ the number of hitting indices
defined there. The estimates give no contradiction to rationality.

## 2. The optimized exponent

The same upper bound (1) holds with $\mathcal E_v$ replaced by the
absolute error on a single class against the
[independent-prime integral](paired-smooth-means.md#2-the-independent-prime-model).
We prove this slightly stronger assertion. The factor two to pass to
two classes costs $O(1)$ in the logarithm.

Take $0<\epsilon\le 2$, which may depend on $X,I,q,v$. Use
$\mathcal P=\{p\le4X:p\text{ prime},\ p\nmid6H\}$ and set
$$
 \rho_p=-\ln(1-1/p),\qquad
 w=\sum_{p\in\mathcal P}\rho_p p^{-\epsilon}.
$$
The [stopped expansion and its cost](paired-smooth-means.md#3-a-finite-expansion-with-a-stopping-rule)
give, whenever $w\le1$,
$$
 \ln(2+\mathcal E_v)\le
              \epsilon\ell+\Lambda(\exp w-1)+O(B).               \tag{4}
$$
To see the uniformity, the slot bounds there are $y_s=8\pi|v|Y2^{-h}$
with four slots at each $1\le h\le3m$, so $\sum_s y_s\le\Lambda$.
Before any prime sum estimate, the total for completed terms
including variation is bounded by
$$
 M^\epsilon(1+O(\Lambda\exp w))\exp(\Lambda(\exp w-1)).
$$
For terms stopped on the first product $d>M$, the factor
$(M/(d/p))^\epsilon$ is inserted using the last selected prime $p$.
Summing that prime without the factor $p^{-\epsilon}$ costs at most
$\sum_{p\le4X}\rho_p\ll\ln X$, and the extra derivative costs at
most $\Lambda\exp w$ overall. All these prefactors apart from
$M^\epsilon$ have logarithm $O(B)$ independently of $\epsilon$.
The truncation after $3m$ omitted slots costs $O(N|v|Y2^{-3m})=o(1)$.

For $Z\to\infty$, $u=\epsilon\ln Z\to\infty$, $0<\epsilon\le2$,
the prime number theorem gives uniformly
$$
 \sum_{p>Z}\rho_p p^{-\epsilon}=(1+o(1))e^{-u}/u.                \tag{5}
$$
Indeed $\rho_p=p^{-1}(1+O(1/Z))$ for $p>Z$. The main term on
integrating $x^{-1-\epsilon}$ against the prime counting function is
$$
 \int_Z^\infty\frac{x^{-1-\epsilon}}{\ln x}\,dx
       =\int_u^\infty\frac{e^{-t}}{t}\,dt
       =\frac{e^{-u}}{u}\big(1+O(1/u)\big).
$$
With $\delta_Z=\sup_{x\ge Z}|\pi(x)-\operatorname{li}(x)|\ln x/x=o(1)$,
partial summation bounds the error by $O(\delta_Z)$ times
$Z^{-\epsilon}/\ln Z$ plus $O((1+\epsilon)\delta_Z)$ times the main
integral. Both errors are $o(e^{-u}/u)$.

Use $Z=P$, so $W=\ln Z$. Take
$$
                   u=J-\ln J,\qquad\epsilon=u/W.
$$
We have $\sqrt B/4\le J\le (1+o(1))B$ for large $m$, since
$\ln(Y/m)=\sqrt B/4+O(1)$ and $\ln2\le\ell\le \ln(2N)<m$.
In particular $u\to\infty$ uniformly and $\epsilon\le2$ eventually.
Since every prime in $\mathcal P$ exceeds $P$, (5) implies $w=o(1)$ and
$$
 \Lambda(\exp w-1)\le(1+o(1))\Lambda e^{-u}/u
         =(1+o(1))\frac{\ell}{W}\frac J{u}
         =(1+o(1))\frac{\ell}{W}.
$$
This proves (1) by (4). The choice of $u$ is within $o(1)$ of the
minimizer of $\ell u/W+\Lambda e^{-u}/u$, whose derivative vanishes
at $u+\ln u=J+\ln(1+1/u)$.

For (2), use $W=B-\ln10$ and
$$
 J-\ln J\le\frac{\sqrt B}{4}+\ln|v|+\tfrac12\ln B+
                               \ln(m/\ell)+O(1).
$$
Replacing $W$ in the denominator of (1) by $B$ costs $O(m/B)$
since $J=O(B)$. Now $\ell\ln(m/\ell)\le m/e$ and
$\ell-\ln M=\ln2$. For (3) take $q=2$ on each prefix of length
$l\ge2$, so $M=l/2$ and $\ell=\ln l\le\ln N=(.8b+o(1))m$.
The prefix of length one contributes exactly one.

## 3. A refinement for long progressions

In (1) one may use $W=\ln\Lambda$ when $\ell=m^{1-o(1)}$. More
generally, given any $\ell_*=m^{1-o(1)}$ with $\ell_*\le m$, this
version of (1) with $\ell_*$ in place of $\ell$ holds simultaneously
for all $\ell\le\ell_*$. The latter formulation covers maxima over
prefixes of arbitrary lengths.

We split the difference operator at each prime into two parts. Write
$$
 h_p=\max(0,\lfloor\log_2(\Lambda/p)\rfloor).
$$
For any one residue $a\bmod p$ the translation $E_{p,a}$ of the
[stopped expansion](paired-smooth-means.md#3-a-finite-expansion-with-a-stopping-rule)
factors as $E^{<}_{p,a} E^{>}_{p,a}$ acting on the slots $h\le h_p$
and $h>h_p$ respectively. Use
$$
     E_{p,a}-1=(E^{<}_{p,a}-1)+E^{<}_{p,a}(E^{>}_{p,a}-1).
$$
Keep the same stopping rule, which depends only on the selected
primes. The first summand can be nonzero on at most $4h_p$ residues,
because each slot has just one root modulo $p$. We bound it by
summing two contributions, both translations, allowing the identity.
For the second summand we differentiate only in the late slots
$h>h_p$. All translations commute with those derivatives and preserve
nonnegative coordinates.

With $w\le1$ as before, write
$$
               w_s=\sum_{p\in\mathcal P,\ h>h_p}\rho_p p^{-\epsilon}
                     \quad\text{for a slot }s\text{ at }h.
$$
After inserting the same power majorant the resulting bound is
$$
 \ln(2+\mathcal E_v)
 \le\epsilon\ell+8\sum_{P<p\le\Lambda} h_p p^{-\epsilon}
            +\sum_s y_s(\exp w_s-1)+O(B).                        \tag{6}
$$
Indeed, we may drop the requirement that primes selected for the two
types of contribution be disjoint when summing the absolute bounds.
The first type costs at most $\prod_{P<p\le\Lambda}(1+8h_p p^{-\epsilon})$.
For the second type, at each slot the sum with $k$ assigned primes is
bounded by $T_k(y_s)w_s^k/k!$, with the
[derivative polynomials](paired-smooth-means.md#4-the-total-cost-of-the-expansion)
$T_k$ used in the original expansion. Their generating function gives
the second sum in (6) after taking logarithms. Variation uses
$w_s\le w$ and still costs a factor $1+O(\Lambda\exp w)$.
For stopped terms the last selected prime without a power penalty
costs at most $8\sum_{P<p\le\Lambda}h_p\ll\Lambda\ln\Lambda$ for the
first type, or $O(\Lambda\exp(w)\ln X)$ for the second. This proves
(6) including the uniform $O(B)$ term.

Take $W=\ln\Lambda$, $J=\ln(\Lambda W/\ell_*)$,
$u=J-\ln J$ and $\epsilon=u/W$. Then $u\gg\sqrt B$,
$\epsilon=o(1)$ and $w=o(1)$ by (5) with $Z=P$.
Since $\sum_{s:\ h>h_p}y_s\le \Lambda 2^{-h_p}\le2p$ for
$p\le\Lambda$, we have
$$
 \sum_s y_s w_s\le
 \Lambda\sum_{p>\Lambda}\rho_p p^{-\epsilon}
                           +O\left(\sum_{P<p\le\Lambda}p^{-\epsilon}\right).
$$
For $0<\epsilon\le1/2$, dyadic decomposition gives
$$
 \sum_{P<p\le\Lambda}(1+h_p)p^{-\epsilon}
       \ll \frac{\Lambda^{1-\epsilon}}{\ln\Lambda}
       =\epsilon\frac{\Lambda e^{-u}}{u}.
$$
In fact the interval $(2^{-j-1}\Lambda,2^{-j}\Lambda]$ contributes
at most a constant times $(1+j)2^{-j(1-\epsilon)}$ times the
displayed upper bound, by prime counting and $\ln P\asymp\ln\Lambda$.
Thus all primes up to $\Lambda$ in (6) cost $o(\ell_*/W)$, using
$\exp w_s-1=(1+O(w))w_s$. Applying (5) at $Z=\Lambda$ to the
remaining terms gives
$$
 \ln(2+\mathcal E_v)
       \le\frac{\ell_*}{W}\big(J-\ln J+1+o(1)\big)+O(B),
$$
as claimed.

For example, set $y=Y/(m\exp(\sqrt B/4))\in[1,2)$ and $v=1$.
Taking $\ell_*=\ln N$ for all prefixes of length at least two
gives $W=B+\sqrt B/4+\ln(32\pi y)$ and
$J=\sqrt B/4+\ln B+\ln(40\pi y/b)+o(1)$. Expanding the last bound
shows that the left side of (3) is at most
$$
 \frac{\ln N}{4\sqrt B}+\frac{\ln N}{B}
 \left(\tfrac12\ln B+\ln\frac{160\pi y}{b}+1-\frac1{16}+o(1)\right).
$$
The numerical constants here depend on the chosen slot majorants.
We make no claim that the leading constant in (3) is best possible.
