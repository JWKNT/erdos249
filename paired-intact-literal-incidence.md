# Incidence of individual proper divisors near the square root

Consider the literal summands in
[Disjoint](paired-disjoint.md) at any fixed trial with
the original odd pairing. In a narrow interval of indices
just below the square root of the scale, two distinct inputs
have asymptotically the product of their hit rates.
This holds uniformly even at shifts divisible by many small
primes. The local factors cancel after summing over the
gcd of the two indices. Multiple hits at a single input
have negligible total expectation over the paired list.

## 1. Statement

Write
$$
   m=1+\lfloor\log_2 X\rfloor,\quad B=\ln m,\quad P=m/10,
   \quad \Pi=\prod_{p\le P}p,\quad
   D=\sqrt X\exp(-B^4).
$$
More generally take $D=\sqrt X\exp(-f)$ with
$f>0$, $B=o(f)$ and $f=o(m)$. All products indexed by $p$ are
over primes. Call an integer rough if it is coprime to
$\Pi$. The input function is
$$
      V(n)=\sum_{\substack{1<d<n,\ d\mid n\\(n/d,\Pi)=1}}
                                                    \varphi(d).
$$
For a fixed bounded finite union $U$ of intervals of
positive length on the real line, let $H_U(n)$ count
the summands in $V(n)$ with
$$
                  u(d)=\frac mB (d/D-1)\in U .
$$
Both positive and negative endpoints are allowed. Write
$|U|$ for total length and $\gamma_E$ for Euler's constant.

Take $n=t+b_1$, $n'=t+b_2$ in $[X,5X]$ throughout an
ordinary consecutive scan of starts $t$ of length $\asymp X$.
Use its uniform mean or the central taper of
[Weighted §1](paired-intact-weighted.md#1-statement).
Thus one can fix the row, gap and step and take any two
of the original remote or reference inputs.
For any fixed such $U,U'$,
$$
 \begin{aligned}
  \mathbb E H_U(n)
       &= (e^{-\gamma_E}|U|+o(1))/m,\\
  \mathbb E H_U(n)H_{U'}(n')
       &= (e^{-2\gamma_E}|U||U'|+o(1))/m^2
                               &&(b_1\ne b_2),\\
  \mathbb E H_U(n)(H_U(n)-1)
       &\ll_U 1/(m B).
 \end{aligned}                                                   \tag{1}
$$
The estimates are uniform in the shifts. The second
line concerns distinct physical inputs. At the same
input the mixed count has diagonal $H_{U\cap U'}(n)$,
with the remaining part bounded by the third line for
$U\cup U'$. In particular the expected number of
same-input pairs among $O(m)$ physical inputs is $o(1)$.
These are incidence estimates. They do not estimate the
intact first harmonic.

The first line follows from complete periods modulo
$d\Pi$, since $d\Pi=X^{1/2+.1/\ln2+o(1)}$ and the
probability of a hit is
$$
          \frac{\varphi(\Pi)}{\Pi d}+O(\varphi(\Pi)/X).
$$
Sum over the band, using
$\sum_{u(d)\in U}1/d=(B/m)(|U|+o(1))$ and Mertens'
product estimate. The same counting arguments below
apply with the central taper by summation by parts,
since it has bounded unnormalized variation and mass
$\asymp X$.

## 2. A single physical input

Enclose the band in $D_0\le d\le D_0(1+\eta)$ with
$D_0\sim D$ and $\eta=cB/m$ for a fixed $c>0$.
For a pair write $d=ga$, $d'=gb$, $g=(d,d')$, so
$(a,b)=1$ and $n=gabu$. Necessarily $a,b,u$ are rough
at level $P$. Neither $a$ nor $b$ can be one since the
distinct divisors are within a factor less than two.
Consequently $g\le2D_0/P$. For given $g,a,b$ the probability
of such a hit satisfies
$$
        \Pr(gabu=n\text{ for some rough }u)\ll \frac1{gab}
          \begin{cases}
          1,&g<m^3,\\
          1/B,&g\ge m^3.
          \end{cases}
$$
Indeed $X/(gab)\gg g e^{2f}$. For the first
case use interval counting, and for the second count rough
$u$ in an interval of length $\asymp X/(gab)$.

Here we need only the elementary upper sieve bound
$O(L/B)$ rough integers in any interval of length
$L\ge m^{3/2}$. For instance take Selberg weights through
$z=m^{1/8}$. With $R=\sum_{d\le z}\mu^2(d)/\varphi(d)
\gg\ln z$ define $\lambda_d$ by
$$
      \sum_{d\mid e,\ e\le z}\lambda_e/e
                      =\mu(d)/(R\varphi(d)).
$$
Then $\lambda_1=1$ by inversion, $|\lambda_d|\le d$
and $\sum_{d,e\le z}\lambda_d\lambda_e/[d,e]=1/R$
by expanding the gcd into totients. Summing
$(\sum_{d\mid n,d\le z}\lambda_d)^2$ gives the bound
$L/R+O(z^4)$, as required.

Set $Y=D_0/g$ and sum reciprocals of rough $a>1$ on
$[Y,(1+\eta)Y]$. This is $O(\eta/B)$ for $Y\ge m^3$
by the same sieve, since $\eta Y\ge m^{3/2}$. For
$P/2\le Y<m^3$ use $O(\eta+1/P)=O(\eta)$. Dropping
coprimality in the resulting positive upper sum and
squaring these two bounds, the contribution of
$Y<m^3$ is $O(B\eta^2/B)=O(\eta^2)$ since this
range costs $O(B)$ in harmonic $g$ mass and $g>m^3$.
For the other range $g<m^3$ costs $O(B\eta^2/B^2)$,
and $g\ge m^3$ costs $O(m\eta^2/B^3)$.
Together these give the claimed estimate.

## 3. Distinct physical inputs

Write $\Delta=b_2-b_1\ne0$ and $\eta=B/m$.
Use $u(d)\in U$ and $u(d')\in U'$.
Pair $d=ga,d'=gb$ using $(a,b)=1$. Only $g\mid\Delta$
contribute. On the single progression $d\mid n$,
$d'\mid n+\Delta$, of step $gab$, write
$u=n/d$, $v=(n+\Delta)/d'$. These affine forms have
steps $b,a$ respectively and
$$
                             bv-au=\Delta/g .
$$
The probability in the uniform progression-residue model
of both forms being coprime to $\Pi$ is
$V=\prod_{p\le P} V_p$, where we include the local
coprimality of $a,b$ by the convention
$$
 V_p=\begin{cases}
    0,& p\mid(a,b),\\
    (1-1/p)\mathbf1_{p\nmid\Delta/g},&p\text{ divides just one of }a,b,\\
    1-1/p,&p\nmid ab,\ p\mid\Delta/g,\\
    1-2/p,&p\nmid ab,\ p\nmid\Delta/g.
 \end{cases}
$$
Thus if $p\mid a$ only, for instance, the constant form
$v$ modulo $p$ must be a unit and the other form must avoid
one residue. The other cases are immediate as well.
For coprime $a,b$ the actual probability of the pair is
$(1+o(1))V/(gab)$ by the elementary sieve in §4.

Take $g\le X^{.05}$, so $Y=D/g\ge X^{.45-o(1)}$.
The bands for $a,b$ are $Y(1+\eta U)$ and
$Y(1+\eta U')$. Their lengths are $\eta Y|U|$ and
$\eta Y|U'|$, both $\gg X^{.44}$.
At a relative cost $O(\eta)$ replace the weights
$1/(ab)$ by $1/Y^2$. In the resulting uniform average
the coprimality requirement above $P$ can be dropped with
absolute error
$$
     \ll \sum_{P<p\le 2Y}(1/p+1/(\eta Y))^2\ll 1/P ,
$$
and the pair of residues modulo $\Pi=X^{.1/\ln2+o(1)}$
is independent uniform up to total variation $O(X^{-.25})$.
The local average of the displayed $V_p$ over $a,b$
is precisely
$$
            (1-1/p)^2 (1-1/p)^{\mathbf1_{p\mid\Delta/g}} .
$$
Indeed when $p\mid\Delta/g$ both $a,b$ must be units.
In the other case the sum is
$(1-1/p)^2(1-2/p)+2(1-1/p)^2/p$.

Write $F_P(z)=\prod_{p\le P,\ p\mid z}(1-1/p)$. The
resulting main term for this $g$ is therefore
$$
          \eta^2|U||U'|
           \left(\frac{\varphi(\Pi)}{\Pi}\right)^2
                              \frac{F_P(\Delta/g)}g .
$$
The remaining sum over $g$ has an exact Euler product,
$$
  \sum_{g\mid\Delta}\frac1g F_P(\Delta/g)
    =\prod_{\substack{p>P\\p^e\Vert\Delta}}
                (1+p^{-1}+\cdots+p^{-e})=1+O(1/B).
$$
The last estimate uses $O(m/B)$ primes above $P$ in
$\Delta$. Also $\sum_{g\mid\Delta}1/g=O(B)$ by
Mertens and this same estimate. Hence the absolute
errors $O(1/P+X^{-.25})$ in the uniform averages cost
$o((\varphi(\Pi)/\Pi)^2)$ even after summation.
Finally $g>X^{.05}$ contributes only $X^{-.05+o(1)}$
in either sum. Indeed $\sum_{Y/2\le a\le2Y}1/a$
is bounded uniformly for every $Y$, and $\Delta$ has
$X^{o(1)}$ divisors. This proves the result.

## 4. Progression sieve

Fix $\epsilon>0$. For coprime $a,b$, when $V>0$ there are $0\le r_p\le2$
forbidden residues at each prime, $r_p<p$. If $V=0$
no admissible progression member exists. In the positive
case take bands $P^{2^{-j-1}}<p\le P^{2^{-j}}$ for $j\ge0$
until all primes are included. Each band has total
forbidden mass $O(1)$ by Mertens, and independent avoidance
probability bounded below absolutely since $r_p/p\le2/3$.
For that band let $U_j,L_j$ be the upper and lower
Bonferroni polynomials through degrees $2(R+j)$ and
$2(R+j)-1$ in the forbidden indicators, with a sufficiently
large fixed integer $R=R(\epsilon)$. In the independent
model their expectations differ by at most
$O(1)^{2(R+j)}/(2(R+j))!$. The pointwise joint upper and
lower bounds are
$$
         \prod_j U_j,\qquad
         \prod_j U_j-\sum_i(U_i-L_i)\prod_{j\ne i} U_j .
$$
The second follows by telescoping against the actual
band indicators bounded between zero and $U_j$.
By independence the expectations of both polynomials
are $(1+O(\epsilon))V$.

Every monomial uses a squarefree modulus at most
$$
           P^{\sum_{j\ge0} 2(R+j)2^{-j}}=P^{4R+4}.
$$
There are at most $m^{10R+20}$ progression indicators
in these expansions, counting the forbidden residue
choices, by summing $2^{\omega(d)}\le d$ through this
bound and including the number of bands. Individual
rounding costs $O(1)$ in counts by CRT. Since the
uncensored progression has length $\gg g e^{2f}$
and $V\gg B^{-2}$ by Mertens, the accumulated rounding
error is negligible for each fixed $R$. Taking $\epsilon$
arbitrarily small proves the required estimate.
