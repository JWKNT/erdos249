# Choosing tail differences around simultaneous prime hits

This version of [the prime tuple argument](spaced-returns.md#3-fitting-the-prime-forms)
controls a whole interval of neighboring tails. At an argument
$w+l$ we prescribe one prime divisor. Its size controls the Euler
factor $1-1/p$ and its residue controls the power of two in $p-1$.
The number of such prescriptions and the logarithm of each prime
can both be of order $\sqrt{\ln X}$.

## 1. Uniform hypotheses

Use $L=\ln X$, $B=\ln L$, and $H=\lfloor .001L\rfloor$.
Before selecting any tuples let $\mathcal D$ consist of the
conductors $d\le X^{.03}$ of primitive characters having a
nontrivial zero $\beta+i\gamma$ with
$$
          (1-\beta)L\le B^2,\qquad |\gamma|\le\exp(B^2).
$$
The [log-free density estimate, Lemma 7.3](https://arxiv.org/pdf/1909.12280#page=17)
gives $|\mathcal D|\le\exp(O(B^2))$. There is at most one such
conductor $d_*\le\exp(L^{.7})$. The corresponding character
is real, and $d_*$ exceeds every fixed power of $L$ eventually
by the [zero-free and Siegel argument](gain-scale.md#2-a-progression-estimate-with-conductors-to-avoid).
Indeed the lcm of any two candidate conductors is at most
$\exp(2L^{.7})$ and $B^2/L=o(L^{-.7})$. If present let $p_*$
be the largest prime dividing $d_*$. Then $p_*\to\infty$ since
the odd part of the conductor is squarefree and its 2-part divides
eight. When absent omit every restriction mentioning $p_*$.

Take fixed $0<\eta<1$, sufficiently large fixed $r$ and fixed
$k\ge r$. Use distinct positive integers $h_1<\cdots<h_k$,
all dividing $Q$. Assume
$$
       \ln Q=O_k(B^{1.32}),\qquad
       p\mid Q\prod_{i<j}(h_j-h_i)\implies p\le H
                  \quad\text{and}\quad p\ne p_*
$$
for primes $p$. Use $f_i(t)=(Q/h_i)t+1$. On each edge $i<j$
consider the two expressions
$$
          a=U(Qt+h_i),\qquad b=U(Qt+h_j)
$$
with an edge-specific positive integer $U$. Each $U$ is divisible
by every prime through $H$. Assume all $U$ lie within a ratio
$1+o(L^{-1/2})$ of one another and satisfy $X^\eta\le U\le 4X$.
Take a common interval
$$
    x_0\le t<x_0+x_0/R,\qquad X^\eta\le x_0\le X^2,
          \quad R\ge 2,\quad \ln R=O_k(B^{1.32}).
$$
Suppose $a,b\asymp X$ and $0<b-a\le X^{1-\eta}$ uniformly.

Use $a_i=\varphi(i)/2$ for $i\ge3$, $P_2=0$,
$P_i=2P_{i-1}+a_i$ and $s_i=\sum_{j\ge1}2^{-j}a_{i+j}$.
Put $T=c\sqrt L$, $m=\lfloor T\rfloor$ for sufficiently small
fixed $c>0$ depending on $k,\eta$. Fix $0<\delta<1/10$.
Choose arbitrary real numbers $\tau_d$ with
$$
     |\tau_d|\le1\quad(-m\le d\le m),\qquad 2\tau_{-1}=\tau_0.
$$
For any given $r$-subtuple at least $x_0 X^{-\eta/10}$ integers
$t$ give at least two prime hits therein, with no prime hit
dividing any $U$. On **every** edge having both hits, write
$A=(j-i)a e^{-3T}/2$. Then
$$
 \begin{gathered}
      \varphi(a)=\varphi(b),\\
      2^m\mid P_{b+d}-P_{a+d},\qquad
      \left|(s_{b+d}-s_{a+d})/A-\tau_d\right|\le\delta
                        \qquad(-m\le d\le m).                 \tag{1}
 \end{gathered}
$$
The tuple size $r$ can be chosen independently of $k$. All
thresholds are uniform in the chosen real numbers.

## 2. Prescribing prime divisors

Collect the distinct endpoint expressions $w=U(Qt+h_i)$,
indexed by $(U,h_i)$. Take
$$
 J=\lceil10T\rceil,\qquad Y=e^{8T},\qquad
 \mathcal J=([-2m,J]\cap\mathbb Z)\setminus\{0\}.
$$
Extend the targets by zero and write
$d_l=2\tau_{l-1}-\tau_l$, $\theta_l=\varphi(|l|)/|l|$
for $l\in\mathcal J$. Choose a different prime $p_{w,l}$
for every $(w,l)$ with
$$
 p_{w,l}\equiv1\bmod 2^{m+1},\qquad
 \left|\theta_l e^{3T}/p_{w,l}-(4k-i d_l)\right|<\delta/10.
$$
Require each prime to divide no slope of a form $w'$ or $f_j$,
no member of $\mathcal D$, and no nonzero determinant between
$w+l$ and the forms $f_j$ and $w'+l'$ for $l'\in\mathcal J$.
Only identical shifted expressions have coincident roots.
Indeed equality requires $h_i+l/U=h_{i'}+l'/U'$ or
$h_i+l/U=h_j$. Integrality forces matching indices,
the second case is impossible, and in the first
$l'-l=l(U'/U-1)=o(1)$ forces $l'=l$ and $U'=U$.

To verify the supply, $k\le4k-i d_l\le7k$ and
$1/J\le\theta_l\le1$. Each prescribed interval has lower
endpoint $z=\exp(3T+O_k(\ln T))$ and length a fixed positive
fraction of $z$ up to constants depending on $k,\delta$.
Apply [Chen, Gupta and Li, Corollary 1.5](https://arxiv.org/pdf/2507.08296v2#page=4)
to a subinterval of length $\asymp_{k,\delta}z$, at most $z$.
The modulus $2^{m+1}=z^{(\ln 2)/3+o(1)}$ leaves the main term
larger than $z^{.74}$ in their weighted count. Higher prime powers
cost $O(\sqrt z\ln^2 z)$. The exclusions discard at most
$\exp(O_k(B^2))$ primes by the bound on $|\mathcal D|$ and the
sizes of the determinants. This leaves exponentially many choices
in $T$, all between $H$ and $Y$.

Let $W_0$ be the radical of
$Q\prod_{i<j}(h_j-h_i)\prod_{p\le B,\ p\ne p_*}p$.
Thus $\ln W_0=O_k(B^{1.32})$ and all its primes are at most $H$.
Use
$$
 \begin{gathered}
 W=W_0\prod_{w,l}p_{w,l},\qquad t=t_0+Wv,\quad 0\le t_0<W,\\
 t_0\equiv0\bmod W_0,\qquad w(t_0)+l\equiv0\bmod p_{w,l}.
 \end{gathered}
$$
Every $f_i$ is a unit at every prime of $W$. We have
$\ln W=O_k(T^2+B^{1.32})$, so choose $c$ sufficiently small
that $WQ\le X^{.00001\eta}$. Set
$x=\lfloor(x_0-t_0)/W\rfloor$ and $N=x_0/(WR)$.
The corresponding interval of integers $v$ lies in $[x,2x)$
and has size $N+O(1)$. We have $x\ge X^{\eta/2}$ and $\ln x\asymp L$.

Choose the $r$-subtuple and retain its indexing. At every prime
$p\le Y$ outside $W$ other than $p_*$ exclude its $r$ form roots.
For $p>H$ in this range also exclude all roots of $w+l$ for
$l\in\mathcal J$ over all endpoints, removing duplicates. A constant
$w+l$ modulo such a prime is nonzero since $p\mid U$ and $0<|l|<p$.
Let $j_p$ count the distinct extra roots outside the $r$ form roots and put
$$
 \mu=\prod_{\substack{p\le Y,\ p\nmid W\\p\ne p_*}}
                 \left(1-\frac{j_p}{p-r}\right).
$$
Here $j_p\ll_k T$ and $\mu\ge e^{-O_k(TB)}$. We will separately
exclude the hits on the shifted expressions if $H<p_*\le Y$.

Suppose these exclusions hold, including the ones at $p_*$,
and both $f_i,f_j$ are primes dividing no $U$. They exceed all
$h_i$ by the size hypotheses. Since $h_i$ is supported on primes
dividing $U$, we have
$$
 \varphi(a)=\varphi(U)h_i(f_i(t)-1)=\varphi(U)Qt=\varphi(b).
$$
For $l\in\mathcal J$ both $a_{b+l}$ and $a_{a+l}$ are divisible
by $2^m$ by the prime prescriptions. Together with equality at
zero, the recurrence over the preceding $m$ entries ending at
each $d$ gives the prefix congruence in (1).

The Euler product through $H$ at $w+l$ is exactly $\theta_l$,
since $U$ contains every such prime and $0<|l|\le J<H$.
The only other prime divisor through $Y$ is $p_{w,l}$. There
are $O(L)$ remaining prime factors per argument, hence
$$
 \frac{2(a_{b+l}-a_{a+l})}a
  =\theta_l\left(\frac1{p_{a,l}}-\frac1{p_{b,l}}\right)
                  +O_k(L/Y+X^{-\eta}+J/X).
$$
The subscripts $a,b$ on the primes refer to the two expressions.
The error is $o(e^{-3T})$, so $(a_{b+l}-a_{a+l})/A$ differs from
$d_l$ by at most $\delta/3$. This holds at $l=0$ as well with
$d_0=0$. Summing with weights $2^{d-l}$ over $d<l\le J$
telescopes the targets to $\tau_d-2^{d-J}\tau_J=\tau_d$.
The remaining tails divided by $A$ are $O_k(2^{m-J} e^{3T})=o(1)$.
This proves the real estimate in (1).

## 3. Short prime intervals and the possible exceptional prime

Use $B_M=p_*$ if present and $B_M=1$ otherwise as the parameter
called $B$ in [Maynard, Proposition 6.1 and (6.2)–(6.10)](https://arxiv.org/pdf/1405.2593#page=7).
It is $x^{o(1)}$ and $B_M/\varphi(B_M)=1+o(1)$. The forms
$F_j(v)=f_j(t_0+Wv)=a_jv+b_j$ have slopes
$a_j=WQ/h_j\le x^{.0001}$ and $0<b_j\le2a_j$. Each slope has
precisely the prime support of $W$, where every form is a unit.
Outside $W$ the roots are distinct by the choice of $W_0$.
In particular $(a_j,B_M)=1$.

Here are the two analytic estimates needed below. For a fixed
form write $a,b$ for its coefficients only in this paragraph and
the next two. On the prime interval $\mathcal I$ obtained by mapping
the full real interval of $v$ under $av+b$, of length $aN$, put
$I=\int_{\mathcal I}dt/\ln t$. Write
$$
 E(\chi)=\frac{\ln x}{aN}
      \left(\sum_{p\in\mathcal I}\chi(p)
                         -\mathbf 1_{\mathrm{cond}(\chi)=1}I\right).
$$
The first estimate is
$$
 \sum_{d\le x^{.01}}\sum_{\chi\bmod d}^*|E(\chi)|\ll1,qquad
 \sum_{\substack{d\le x^{.01}\\d\notin\mathcal D}}
       \sum_{\chi\bmod d}^*|E(\chi)|\ll \exp(-.3 B^{1.6}).       \tag{2}
$$
The star means primitive. Here $x^{.01}\le X^{.03}$ by construction. Adding back the principal main term
keeps the first bound. Use the proof of
[the primitive twist estimate and its explicit formula](gain-scale.md#2-a-progression-estimate-with-conductors-to-avoid)
at scale $x$. For clarity the smoothing width in the variable scaled
by $ax$ is $x^{-1/20}$ as there. All errors there with power
savings remain power savings after multiplication by $O(R\ln x)$.
For the low-lying zeros with real part at least $1/2$ use the
Mellin integral bound $O(1/(R\ln x))$ on the strip, from the
length of the shorter indicator. As $x/N\asymp R$, the sum in
the strip $u\le(1-\Re s)\ln x<u+1$ through height $x^{.1}$
therefore costs $O(\exp(.30(u+1)-u))$ by the same log-free
zero-density bound. This sums to $O(1)$. For the second bound,
if $u<B^{1.6}$ then the height must exceed $\exp(B^2)$ by
the definition of $\mathcal D$ and $\ln x\asymp L$. In that case use
one integration by parts instead, gaining $O(R e^{-B^2})$.
The remaining strips sum to $O(\exp(-.6 B^{1.6}))$.

Second, at level $\theta=.002$ the progression error summed
over $q\le x^\theta$ coprime to $B_M$, relative to the main term
$I/\varphi(aq)$ per reduced prime class, is $O_D(N L^{-D})$
for every fixed $D$. Indeed as in the linked bound the contribution
of conductor $d$ in the normalized sum is multiplied by at most
$$
      \frac{a}{\varphi(a)}\frac{O(\ln x)}{\varphi(d/(d,a))}.
$$
All conductors are coprime to $B_M$ and $\le ax^\theta<x^{.01}$.
For $d\in\mathcal D$ that are coprime to $B_M$ we must have
$d>\exp(L^{.7})$. None of our prescribed primes divides $d$,
so $(d,a)\le W_0Q$ and the factor is $O(e^{-L^{.7}/3})$ by
$\varphi(u)\gg\sqrt u$. Use the first bound of (2) on these
conductors. For the rest use the second bound and the trivial
polylogarithmic bound for the factor. The $q=1$ term gives the
normalized prime density $(\ln x)/\ln(ax)+o(1)>.9$ and permits
substitution of
the full prime count for $I/\varphi(a)$ as usual. Direct counting
gives the integer hypotheses since $N=x^{1-o(1)}$. Thus Maynard's
Hypothesis 1 holds on this interval with coefficient exponent two.

## 4. Passing the rare event through the weights

The number of parameters satisfying the exclusions of Section 2
away from $p_*$, giving two or more hits among the $r$ forms,
and having every form free of prime factors through $x^\alpha$
apart from $p_*$ for some fixed $\alpha>0$, is at least
$$
               \gg_k \mathcal N,\qquad
        \mathcal N=\mu N (W/\varphi(W))^r L^{-r}.                \tag{3}
$$
We detail the changes to
[Sections 3–4 of the relative transfer](avoidance-transfer.md#3-relative-polynomial-estimates)
to justify uniformity.

* Use as model primes all $p\le Y$ outside $W$ coprime to $B_M$.
  Their least size tends to infinity. The extra root counts
  satisfy $j_p=0$ through $H$ and $j_p/p\ll_k T/H$ thereafter.
  Hence all hit probabilities are uniformly $o(1)$ and in each
  band $8T/2^{j+1}<\ln p\le8T/2^j$ their sum is $O_k(T)$.
  The same Bonferroni upper polynomials and error polynomials
  through even order $O_k(T)$ per band give the relative error
  $O(e^{-3T})$ and modulus cutoff $x^{.001}$, since
  $T^2=c^2 L$ and $\ln x\ge\eta L/2$. Every nonprincipal local
  coefficient relative to the surviving mass in a prime model
  is at most $(r+j_p)/(p-r-j_p)=o(1)$ uniformly by summing
  the character by complement.
* In Maynard's positive sum take threshold one, fixed sufficiently
  large $r$ and sufficiently small roughness exponent. Use his
  parameter $B_M$ throughout. The singular series excluding
  $p\mid B_M$ is $\asymp_k (W/\varphi(W))^r$ by the exact root
  counts. Thus the weight sum is $\asymp_k (W/\varphi(W))^r NL^r$
  and the signed sum exceeds a fixed positive proportion of it
  by the progression estimates. The divisor weights and the
  small-factor penalty omit $p\mid B_M$, hence on avoidance
  of the form roots at the model primes all remaining divisors
  in the expansion (4) of [the weight calculation](maynard-transfer.md#2-the-positive-sum-and-its-expansion)
  have primes above $Y$ outside $W$, coprime to $B_M$.
* In the integer estimate (3) of the relative transfer replace
  the interval length by $N$. The rounding error $O(x^{.004})$
  per progression remains negligible after summing, since
  $N=x^{1-o(1)}$ and $\mu=x^{-o(1)}$. In its prime estimate
  (4) use normalization $(\ln x)\varphi(a_j)/(a_j N)$.
  The three character supports are disjoint as before, and
  their product has conductor at most
  $a_j x^{2\theta/3}x^{.001}<x^{.01}$. Thus (2) supplies the
  summable twist estimate. Nonprincipal components supported
  on the divisor weight moduli cost $O(L^{O_k(1)}Y^{-1/2})$
  relative to the model mass as before. For the principal
  component on those moduli use first the form-root avoidance
  alone to bound the signed factor $\Gamma_i$ of that proof.
  Its normalized full prime count is bounded below by Section 3.
  The centered extra avoidance event then contributes $o(\mu)$
  times the weight sum, by the local coefficient bound above.
* This gives the same positive lower bound with factor $\mu$ as
  there. Positive terms are $O_k(L^{2r})$ by Maynard's (6.3),
  which only counts factors coprime to $B_M$. This proves (3).

## 5. The omitted prime

In upper bounds on (3) impose all the original exclusions through
$Y$ away from $p_*$ and also the $r$ form roots outside $W B_M$
through $Z_0=x^{1/(C_3 B)}$, which lies between $Y$ and
$x^\alpha$ eventually. The product of local survival probabilities is
$$
     \Pi=\mu\prod_{p\le Z_0,\ p\nmid WB_M}(1-r/p)
          \ll_k \mu (W/\varphi(W))^r (B/L)^r.
$$
This uses Mertens and $B_M/\varphi(B_M)\ll1$.

In any one progression modulo $p_*$ the upper count is
$$
          \ll_k (N/p_*)\Pi+O(x^{.012}).                       \tag{4}
$$
Use the upper band polynomials of Section 4 through $Y$,
which cost a relative factor $1+o(1)$. For $Y<p\le Z_0$
use one additional band of total hit mean $O_k(B)$ and even
order just above $C_4 B$ for sufficiently large $C_4$.
Its relative error is $o(1)$ by the same factorial moment bound.
Choose $C_3$ much larger than $C_4$, so its monomials have
modulus at most $x^{.01}$. There are at most $x^{.011+o(1)}$
residue monomials altogether. Each squarefree modulus through
$x^{.011}$ occurs with at most
$(O_k(T))^{O_k(T\ln L+B)}=x^{o(1)}$ choices of roots.
Since these moduli are coprime to $p_*$, each term costs $O(1)$
in rounding, proving (4).

If $H<p_*\le Y$, discard hits of $w+l$ there for all $w$ and
$l\in\mathcal J$. Each excludes at most one class since a constant
argument is a unit by $p_*>H>J$. Applying (4) costs $O_k(T B^r/p_*)=o(1)$ of (3) up to negligible
rounding. This completes the event needed for the real bounds.

Finally discard hits dividing any $U$, costing only $O_k(L)$
parameters by injectivity of each prime form. Since
$W\le X^{.00001\eta}$ and $R,\mu^{-1},L^r=X^{o(1)}$,
the remaining count exceeds $x_0X^{-\eta/10}$, as required.
