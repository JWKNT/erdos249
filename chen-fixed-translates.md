# All low residues at translates of the same strict return

The [prime word argument](long-prime-word.md) varies the gap
when prescribing a low residue. Here we can **fix the gap at
each scale** before choosing the residue, the interval of
observation or the sign of the real difference. The new
observations use the same two signed positions at later depths.
The absolute error bound still grows with the scale. Section 6
gives a uniformity requirement on the actual tails under rationality.

## 1. Result

Let $L=\ln X$, $B=\ln L$, $S_0=\sqrt{B\ln B}$ and
$H=\lfloor X\exp(-c_0 L/S_0)\rfloor$ for a sufficiently small
fixed $c_0>0$. Fix $7/12<\gamma<1$ and $0<\epsilon<\gamma$.
Take $h=\lfloor c\sqrt L\rfloor$ with $c>0$ sufficiently small
in terms of these two parameters. Write
$$
 a_i=\varphi(i)/2\quad(i\ge3),\quad P_2=0,\quad P_i=2P_{i-1}+a_i,
 \qquad T_i=\sum_{j\ge0}2^{-1-j}a_{i+j}.
$$
Put $S=\sum_{i\ge1}2^{-i}\varphi(i)$.
At every sufficiently large integer scale, use the
[repeated-gap theorem](chen-repeated.md#1-result)
on $[\lceil2.5X\rceil,\lceil2.5X\rceil+H]$ with its
$u=w=1$ and $\alpha=\beta=\gamma_{\rm drop}=1/10$.
We can keep all its conclusions with some $\rho>1/2$ and require
$$
        \prod_{\substack{r\le B/2\\ r\ \mathrm{prime}}}r\mid g
                   \qquad(g=n-v>0) .                          \tag{1}
$$
In particular there are $\ge X^\rho$ such gaps, each on
$\ge\exp(c_0L/S_0)$ disjoint strict returns. We also take
$g>100h$.

Each original pair satisfies $2a_n+a_{n+1}=2a_v+a_{v+1}$ and $a_n\ne a_v$.
At the original centers the levels are $m,r,m+2$ with
$m=1+v_2(P_{n-1}-P_{v-1})>r=1+v_2(a_n-a_v)$.
Fix any such gap and original pair. Write
$$
 P(t)=P_{n+t-1}-P_{v+t-1},\qquad T(t)=T_{n+t}-T_{v+t}.
$$
In **any** interval of length $\lceil X^\gamma\rceil$ inside
$[2.51X,2.65X]$, for every new residue $w\bmod 2^{2h}$ and every
$|x|\le L^{-1/100}$ there are at least $X^{\gamma-\epsilon}$
integers $k=n+t$ in the interval with $k-1$ prime such that
$$
 \begin{gathered}
 P_{k+j-1}\equiv 2^j w\pmod{2^{2h}},\qquad
 P_{k-g+j-1}\equiv0\pmod{2^{2h}}\qquad(0\le j\le h),\\
             \left|\frac{4T(t)}k-x\right|\le e^{-2h}.
 \end{gathered}                                               \tag{2}
$$
In particular $x=\pm e^{-3h/2}$ prescribes either sign with
$0<|T(t)|\le Xe^{-h}$. For $w=2^{d-1}$, $1\le d\le h$,
the levels through this run are exactly $d,d+1,\ldots,d+h$.
The real bound concerns the first slot in the run. The
strict return is required at the original centers only.

If $S$ is rational then eventually on every such translate
$$
                 T(t)\in -w+2^{2h}\mathbb Z .                 \tag{3}
$$
There is **no odd denominator factor** in this prediction.
Indeed $Z(s)=P(s)+T(s)=2^s Z(0)$ by the recurrences.
The original rounded test gives $T(0)=J+o(1)$ for an integer $J$.
A fixed denominator for $S-3/4$ clears $Z(0)$ since
$Z(0)=(2^{n-2}-2^{v-2})(S-3/4)$, so $T(0)=J$ eventually.
Now $t>2h$ and (2) gives (3). Thus finding even one failure on
unbounded scales would settle irrationality. For example, both signs
of the real difference can be required with $w=2^{h-1}$, where
the predicted integer would have valuation exactly $h-1$.

Use the earliest original copy of each gap to choose the physical
positions $+(n_0-1-K),-(v_0-1-K)$, where $n_0,v_0$ are that
copy. Use the $\gg X/L$ odd-pairing depths $K\in[X,1.03X]$
of the [two-position estimate](two-unit-return.md#6-returning-to-the-two-columns).
Keep these positions fixed through every original copy and all the
new observations, increasing depth by the translation from this
earliest copy. This is legal since the positions lie between
$1.37X-O(1)$ and $1.7X$, and every depth increase is at most
$.16X$ eventually. If desired, take the observation interval
immediately to the right of the original interval instead,
so all increases are at most $2H$. The proof works unchanged there
by leaving a buffer of $3h$ between the intervals.

## 2. Choosing the gaps

In [the matching argument](chen-repeated.md#3-supply-and-collisions)
adjoin the residue of the center modulo the product in (1) to
the key. The number of keys increases by at most $\exp((1/2+o(1))B)$
by the prime number theorem. Increase $\nu$ there so that
$$
 \zeta(2)\nu^2> 2+u+w+(\alpha+\beta)\ln2+1 .
$$
Both bad-pair ratios still tend to zero. Their exponents divided
by $B$ are bounded above by
$1/2+(.3-2)\ln 2+o(1)$ and $1/2+.2\ln 2-4+o(1)$.
The original visibility and gap counts therefore apply.
The $O(h)$ gaps below the cutoff in Section 1 can be omitted by
[the divisor estimate for a fixed gap](chen-gap-fiber.md#5-consequences-for-many-copies).
That estimate applies to the entire pool, so it also applies
after the extra congruence in the matching. It gives a bound
$X^{1/2-\eta_1}$ per gap for some $\eta_1>0$. The surviving
$X^{1-o(1)}$ pairs therefore give $\rho=1/2+\eta_1/2$. In fact (1) alone implies
$g\ge L^{1/2+o(1)}$, but we use the counting argument to ensure
the stated strict inequality. All these gaps satisfy
$g/X\ll\exp(-3c_0L/S_0)$.

## 3. A prime supply and an exceptional character

Use the prime variable $p=k-1$ in the requested interval shifted
back by one. Let $y$ be its left endpoint and $H_1=\lceil X^\gamma\rceil$
its length. With a fixed nonnegative smooth function $\psi_0$
of integral one supported inside $(0,1)$, put
$$
       \mathcal P(F)=\frac1{H_1}\sum_{p\ {\rm prime}}(\ln p)
                     \psi_0((p-y)/H_1)F(p).
$$
The [short-interval prime estimate](short-prime-groups.md#2-short-interval-prime-averages)
applies uniformly at all our locations. For some
$\eta>0$ depending only on $\gamma$ we have
$$
 \mathcal P(1)=1+o(1),\qquad
 \sum_{f\le X^\eta}\sum_{\chi\bmod f}^*|\mathcal P(\chi)|\ll1 .
                                                                    \tag{4}
$$
The star restricts to primitive characters. For primes $r$ put
$B_r=\sum_{f\le X^\eta,\ r\mid f}\sum_\chi^*|\mathcal P(\chi)|$,
where the outer sum is over the conductors in (4) divisible by
$r$. Thus $\sum_r B_r\ll L$.

Set $F_0=\exp(L^{.999})$. Apart from the principal character
and at most one primitive real character $\xi$, the sum of
absolute twists for $f\le F_0$ is $o(1)$. This follows as in
[the small-conductor estimate (10)](long-prime-word.md#3-comparing-the-records-for-all-requested-residues-at-once).
Indeed, we may choose $\eta>0$ and $\delta>0$ with
$\alpha_0=(12/5+\delta)(1-\gamma+3\eta)<1$ because
$\gamma>7/12$. At height $X^{1-\gamma+\eta}$ and conductor
cutoff $X^\eta$ the [log-free density estimate of Klurman,
Mangerel and Teräväinen, Lemma 7.3](https://arxiv.org/pdf/1909.12280#page=17)
gives $O(\exp(\alpha_0(j+1)))$ zeros in the strip
$j\le(1-\Re\rho)L<j+1$, $\Re\rho\ge1/2$. Each costs
$O(e^{-j})$ in the [short-interval explicit formula](fixed-unit.md#7-shorter-intervals-of-centers),
whose other errors save a fixed power of $X$.

For conductors through $F_0$, the
[Landau–Page bound, Lemma 7.1](https://arxiv.org/pdf/1412.5029#page=32)
permits at most one primitive character with a real zero satisfying
$(1-\Re\rho)L<L^{.0005}$, since $L^{-.9995}=o(1/\ln F_0)$.
Such a character is real. Apart from possible real exceptional
zeros, [Thorner–Zaman (2.4)](https://arxiv.org/pdf/2108.10878v2#page=5)
gives $(1-\Re\rho)L\gg L/(\ln F_0+L^{2/3}B^{1/3})\gg L^{.001}$
through the indicated height. Thus after excluding the indicated
character only a vanishing tail of the geometric sum over $j$
can occur for conductors through $F_0$. If present, the largest
odd prime $r_*$ of the conductor of $\xi$ tends to infinity.
Indeed a primitive real conductor divides eight times the product
of its distinct odd prime factors and any finite set of characters
is eventually excluded by nonvanishing at one.

Let $J=10h$, $Y=e^{4h}$. We will impose a fixed unit class for
$p$ modulo a product $M$ consisting of $2^{2h+1}$ and distinct
odd primes. It contains all odd primes through $100J$. At two
use $p\equiv1+2w\pmod{2^{2h+1}}$. For each of
$$
       p-i\quad(1\le i\le2h),\qquad
       p-g-i\quad(0\le i\le2h),\qquad
       p+j,\ p-g+j\quad(1\le j\le h)
$$
require divisibility by a separate prime $r$ with
$$
  2^{40h}<r\le2^{40h+1},\qquad r\equiv1\pmod{2^{2h+1}},
                      \qquad B_r\le L^{-3}.
$$
Choose these primes different from $r_*$ and avoiding all nonzero
offsets and their pairwise differences as divisors. As in
[the prime word construction](long-prime-word.md#2-a-sample-with-independently-chosen-neighboring-divisors),
use [Chen, Gupta and Li, Corollary 1.5](https://arxiv.org/pdf/2507.08296v2#page=4)
with $z=2^{40h}$, interval $(z,2z]$, modulus $2^{2h+1}$ and
class one. The base prime is two and
$z/\varphi(2^{2h+1})=2^{38h}>z^{17/30+1/10}$.
Higher prime powers have total weight $O(h^2 2^{20h})$,
so there are $\gg 2^{38h}/h$ candidates.
At most $O(L^4)$ fail the twist condition by $\sum_r B_r\ll L$,
and the divisors of the
offsets and differences cost $O(h^2L)$ more. The offsets are
nonzero since $g>100h$. All prescribed classes are therefore
units. Each such divisor $r$ makes the corresponding $a_i$
divisible by $2^{2h}$, since $r-1\mid\varphi(i)$. The
preceding $2h$ terms vanish separately modulo $2^{2h}$ on
both sides, while $a_p=(p-1)/2\equiv w$ and
$a_{p-g}\equiv0$. Iterating the recurrence through the next
$h$ terms gives the prefix congruences in (2).

## 4. Forcing a signed real target

For $1\le j\le J$ consider both lists of forward arguments
$p+j$ and $p-g+j$. For each odd prime $r\le100J$ choose the
residue of $p$ as follows.

* For $r\le B/2$ use $p=1\bmod r$, so the two lists have
  identical hits at this prime by (1).
* For $B/2<r\le100J$ use any unit class avoiding both lists
  through $j\le\lfloor r/10\rfloor$, stopping at $J$.
  There are at most $r/5$ forbidden classes.

If $\xi$ is present with $r_*\le100J$, we allow a change at
$r_*$ to ensure
$\overline{\xi(p)}\mathcal P(\xi)\ge0$ for the prescribed class.
All its conductor primes are then prescribed. At $r_*\le B/2$
exclude only the class $-1$ among units so that neither first
argument is divisible by $r_*$. At $r_*>B/2$ keep the same
avoidance as above. Either sign of the quadratic character at
$r_*$ is available since $r_*\to\infty$. In particular the
two first arguments always have Euler product exactly $1/2$
through $100J$, including the prime two.

For prescribed primes through $Y$, use $F_j,F'_j$ for the
respective products of $1-1/r$ over the prime divisors already
prescribed at $p+j,p-g+j$, including two when applicable.
At first we use only the primes through $100J$. Put
$$
                 D=\sum_{j=1}^J 2^{1-j}(F_j-F'_j).
$$
For $j\le\lfloor B/20\rfloor$ the two products agree. Indeed
the gap is a multiple of every prime through $B/2$, and the
larger prescribed primes avoid both arguments at these offsets.
Thus $|D|\ll2^{-B/20}=O(L^{-(\ln2)/20})$.
We now prescribe additional prime factors
to put $D$ within $e^{-3h}$ of $x$. At the other primes through
$Y$ outside $M$ we will forbid **all** hits on both lists.

Take the dyadic stages $V=100L,200L,400L,\ldots$ ending at
the first $V\ge4e^{3h}$. At each stage take primes $r\in[V,2V)$
different from $r_*$ and not dividing any $g+i$ with
$|i|\le 6$. For $V\ge L^5$ insist also on $B_r\le L^{-3}$.
There are $\gg V/\ln V$ eligible primes. Indeed the thirteen
integers exclude at most $13(L+O(1))/\ln V$ primes, and at
the higher stages the twist restriction costs $O(L^4)$.
All these primes lie between $100J$ and $Y$ eventually.

For $D>x$ prescribe $p\equiv-1\bmod r$ to lower $D$.
For $D<x$ prescribe $p\equiv g-1\bmod r$ to raise it. Both are
units by the exclusions. Each prime hits only the first
argument on its chosen side since $r>J$. On the other side
it can hit only at $j\ge8$ by the exclusions, since an earlier
hit would give $r\mid g+(1-j)$ or $r\mid g+(j-1)$. As long as the
first Euler products remain at least $1/3$, the correction has
the indicated sign and magnitude between $1/(10V)$ and $2/V$.
Indeed the adverse contribution is at most
$\sum_{j\ge8}2^{1-j}/r=1/(64r)$.

While $|D-x|>2/V$ apply such a correction, adding its prime
to $M$. The sign of $D-x$ cannot change during this procedure.
At the first stage this uses $O(L^{.99})$ primes since the
starting error is $O(L^{-.01})$. At subsequent stages it uses
$O(1)$ primes each since the initial error there is at most
$4/V$. These bounds also justify the lower bound on the first
products by induction, since the total of the reciprocals used
is $O(L^{-.01})$. Thus the supply is sufficient at every
stage. At the last stage we have $|D-x|\le2/V\le e^{-3h}/2$.
The logarithm of the product of correction primes below
the higher stages is $O(L^{.99}B+B^2)=o(\ln F_0)$. The higher
stages cost $O(h^2)$ in logarithm, and have total $B_r$ weight
$o(1)$, as do the prime factors above $Y$ used in Section 3.

After all prescriptions and the promised avoidance, the
truncated Euler products through $Y$ give this final $D$. For
the actual tails,
$$
 \frac{4T(t)}k=D+O\left(2^{-J}+L/Y+(g+J)/X\right).
$$
Indeed $4T_k/k=\sum_{j\ge1}2^{1-j}\varphi(p+j)/k$.
The argument sizes divided by $k$ on either side are
$1+O((g+J)/X)$ through $J$, and primes above $Y$ cost
$O(L/Y)$ in each product. The displayed error is $o(e^{-2h})$
by the original gap bound and $10\ln2>2$. This proves the real assertion of (2)
for every survivor, including the strict sign at the two indicated
targets.

## 5. Relative lower bound for the simultaneous avoidance

Let $\mathcal R$ be the primes $100J<r\le Y$ outside $M$.
Write $A_r$ for the reduced classes among $-j,g-j\bmod r$
for $1\le j\le J$, counting each only once. Then
$|A_r|\le 2J$. Let $G$ be the indicator of avoiding them all.
On the product of the unit groups modulo these primes use the
independent uniform law $\mathbb E$. Its survival probability is
$$
        \mu=\mathbb E G=\prod_{r\in\mathcal R}
               (1-|A_r|/(r-1))\ge\exp(-O(hB)).
$$
The small size of $\mu$ makes a relative estimate necessary.
For the prescribed class $u\bmod M$ put
$\mathcal P_u(F)=\varphi(M)\mathcal P(\mathbf1_{p=u\bmod M}F)$.
As in [the signed measure comparison](long-prime-word.md#3-comparing-the-records-for-all-requested-residues-at-once),
define
$$
  \mathcal L_u(F)=
    \sum_{\operatorname{cond}(\chi\psi)\le X^\eta}
       \overline{\psi(u)}\,\mathcal P(\chi\psi)
                                 \mathbb E(F\overline\chi),
$$
where $\chi$ ranges over characters of the product and $\psi$
over characters modulo $M$. Each primitive character occurs
at most once since the moduli are coprime. The primes sampled
are larger than every prime in these moduli. By (4),
$|\mathcal L_u(F)|\ll\mathbb E|F|$, and by orthogonality the
two functionals agree for functions supported in Fourier space
on conductors at most $X^\eta/M$.

In fact $\mathcal P_u(G)=\mathcal L_u(G)+o(\mu)$.
For this direct relative version of
[the band argument](prime-transfer.md#2-a-comparison-by-maximum-fourier-coefficient),
split $\mathcal R$ into the bands
$(Y^{2^{-j-1}},Y^{2^{-j}}]$ for $j\ge0$. In each band let $N_j$ count
forbidden hits. Its mean in the independent model is
$O(J)$ by Mertens, and the probability $\mu_j$ of no hit is
$\ge e^{-O(J)}$. With $b_j$ the least even integer above
$C(J+j+1)$ for a sufficiently large absolute $C$, put
$$
 U_j=\sum_{i=0}^{b_j}(-1)^i\binom{N_j}{i},\qquad
 D_j=\binom{N_j}{b_j+1}.
$$
Then
$0\le U_j-\mathbf1_{N_j=0}\le D_j$, and
$\mathbb E D_j\le (O(J))^{b_j+1}/(b_j+1)!
 \le e^{-J-j}\mu_j$. Thus for
$U=\prod U_j$ and $D'=\sum_j D_j\prod_{i\ne j}U_i$,
$$
        0\le U-G\le D',\qquad \mathbb E D'\ll e^{-J}\mu .
$$
The first inequality follows by telescoping the product,
and the expectation bound uses independence of the bands
and $\mathbb E U_j\le(1+e^{-J-j})\mu_j$.
The conductors in $U,D'$ are at most
$\exp(O(J\ln Y))=\exp(O(h^2))$, by summing
$(b_j+1)2^{-j}\ln Y$. Since $\ln M\le O(h^2)+o(L)$ with
an absolute implied constant, take $c$ sufficiently small that
$M\exp(O(J\ln Y))\le X^\eta$ for the indicated conductor
bound and $M\le X^{\epsilon/2}$. Both polynomials then transfer.
Positivity of $\mathcal P_u$, agreement on $U,D'$ and the
absolute bound on $\mathcal L_u$ give
$$
 |\mathcal P_u(G)-\mathcal L_u(G)|
   \le \mathcal P_u(D')+|\mathcal L_u(U-G)|
   \ll\mathbb E D'=o(\mu).
$$

Finally, for every $\chi$ we have
$$
 \frac{|\mathbb E(G\overline\chi)|}{\mu}
  \le \prod_{r\mid\operatorname{cond}(\chi)}
               \frac{2J}{r-1-2J}.
$$
At each nonprincipal component this follows by summing over
the omitted classes. Every factor is $<1/20$. The principal
term of $\mathcal L_u(G)$ is $(1+o(1))\mu$.
Nonprincipal terms of conductor at most $F_0$ cost $o(\mu)$
apart from the possible $\xi$. If its entire conductor divides
$M$, then $r_*\le100J$ by the prime exclusions and its
contribution is nonnegative by construction. If it occurs in
the sum with a nontrivial component outside $M$, it costs at most
$(1+o(1))\mu/20$ by $|\mathcal P(\xi)|\le\mathcal P(1)$.
If its conductor has any prime factor outside both $M$ and
$\mathcal R$, it does not occur in the sum.

Terms having in their primitive conductor any of the prescribed
primes with the twist bound $B_r\le L^{-3}$ from the high
correction stages or Section 3 cost $o(\mu)$ by summation.
For any remaining conductor exceeding $F_0$ its part in
$M$ has logarithm $o(\ln F_0)$ by the low-stage bound and
$\sum_{r\le100J}\ln r=O(J)$. The part from $\mathcal R$
through $L^{3/4}$ also has logarithm $o(\ln F_0)$.
At larger $r$ the factors in the last display are at most
$r^{-1/4}$ since $J=O(\sqrt L)$. Thus the product is
$\le F_0^{-1/5}$ eventually. By (4) these terms cost $o(\mu)$
in total. This proves $\mathcal P_u(G)\ge\mu/2$.

Since each prime has weight $O(L/X^\gamma)$ in $\mathcal P$,
the number of distinct primes is $\gg X^\gamma\mu/(L\varphi(M))$.
This is at least $X^{\gamma-\epsilon}$ for large $X$ since
$\mu\ge\exp(-O(hB))=X^{-o(1)}$. The choices of corrections can
depend on the gap and on the interval, and all estimates are
uniform in them. No independence between different gaps or
between the actual tails and the actual prefixes has been used.

## 6. A conditional distribution with no unknown denominator

Fix the interval, the gap, the real target and one class
$w_0\bmod4$. In the construction take the same choices at odd
primes for all $w\equiv w_0\pmod4$. This works because
$p\bmod8$ is fixed and the component at two of the possible
exceptional character factors through eight. The forward products
use only the parity of $p$ at two. Take as one sample **all** the
surviving primes with the indicated odd-prime conditions and
$p\equiv1+2w_0\pmod8$, with the smooth weights of Section 3.
No test on the actual tails is used in defining this sample.

In this probability measure, uniformly in the $2^{2h-2}$
lifts $w$ of $w_0$,
$$
     \Pr(P(t)\equiv w\bmod 2^{2h})
                       =(1+o(1))2^{2-2h}.
$$
Indeed the proof of Section 5 evaluates
$\mathcal P_u(G)$ to within $o(\mu)$ by its principal and
possible exceptional terms. Both terms are identical for all
these lifts, and their sum is at least $\mu/2$ eventually.
The modulus $M$ is also identical. Now use (2) and
$p\equiv1+2w\bmod 2^{2h+1}$.

Consequently rationality requires the actual values $T(t)$ in
this narrow real window to be integers with the same uniform
asymptotic on all lifts of $-w_0\bmod4$, by (3). In particular
even the **top bit** of that residue must be predicted correctly
by $(p-1)/2$ with the negative sign on every observation. This
is a restriction on the joint law, stronger than uniformity of
either marginal. The construction gives no independence of
these bits.
