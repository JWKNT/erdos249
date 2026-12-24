# Primes with both a large gcd and a large lcm at three neighbors

Here we supply the prime input for [the height reduction](three-neighbors.md).
Take any fixed interval $I=[c_1 X,c_2 X]\subset[2.4X,2.7X]$
with $c_2>c_1$, and use
$$
 L=\ln X,\quad V=\ln L,\quad \exp(4L/V)\le Y\le X^{1/160},
              \qquad H=\lceil Y^{17}\rceil .
$$
For all sufficiently large $X$ we obtain at least
$\gg X Y^{-5.5}L^{-6}$ primes $p\in I$ with the following
properties. Write $a_i=\varphi(i)/2$ and $a=(p-1)/2$. Then
$p=3\bmod8$, $a_{p-1},a_{p-2},a_{p+1}$ are all even and
$$
 \begin{gathered}
 W_1=a,\qquad W_2=a+\varphi(a),\qquad W_f=\varphi(a+1),\\
 (W_1,W_2,W_f)\ge Y^{1.1},\qquad
       \operatorname{lcm}(W_1,W_2,W_f)\gg X^2Y^{2.2}.          \tag{1}
 \end{gathered}
$$
In a single interval of at most $H$ consecutive integers inside
$I$, we can keep at least $Y$ such primes with the $a$ values
pairwise coprime.

The main point is to force a factor $\ell$ of $W_f$ that
does not occur in $W_1W_2$. We use a separate prime divisor
$Q$ of $a$ as a variable when excluding $\ell\mid W_2$.

## 1. Prime choices and distribution estimates

Use three primes in the following half-open ranges:
$$
 \begin{aligned}
 Y^{1.1}&\le d<2Y^{1.1},\\
 Y^{3.3}&\le\ell<2Y^{3.3},\qquad \ell=1\bmod d,\\
 Y^9&\le Q<2Y^9,\qquad Q=1\bmod d .
 \end{aligned}                                                 \tag{2}
$$
For all but $o(Y^{1.1}/\ln Y)$ primes $d$ there are
$\gg Y^{2.2}/\ln Y$ choices of $\ell$ and
$\gg Y^{7.9}/\ln Y$ choices of $Q$. This follows by
[Bombieri–Vinogradov, for example Akbary and Hambrook, Corollary 1.4](https://arxiv.org/pdf/1309.2730#page=3)
at the endpoints of both intervals. The moduli are prime and
their exponents relative to the two scales are $1/3$ and
$1.1/9$. In the cited estimate take the least-prime-factor
cutoff $Y^{1.1}/2$ and the modulus bound $2Y^{1.1}$. The
total error saves a power at both scales.

We remove $O(L^{30})$ individual primes across all three
ranges, which leaves the stated orders of magnitude unchanged.
Here is the selection and the estimate it guarantees.
For primitive Dirichlet characters put
$$
 P(\chi)=X^{-1}\sum_{p\in I,\ p\ \mathrm{prime}}(\ln p)\chi(p).
$$
By [Vaughan's mean value inequality, Akbary and Hambrook, Theorem 1.2](https://arxiv.org/pdf/1309.2730#page=2),
for $1\le U\le X^{0.4}$,
$$
 \sum_{f\le U}\sum_{\chi\bmod f}^{*}|P(\chi)|
   \ll L^4(1+X^{-1/2}U^2+X^{-1/3}U^{3/2}+X^{-1/6}U).           \tag{3}
$$
Indeed prime powers contribute $O(U^2 X^{-1/2}L^2)$ and two
initial segments suffice. Up to $U=X^{1/8}$ this is $O(L^4)$.
Charge each term in this last sum to each prime dividing $f$,
for a total $O(L^5)$. Remove primes with charge above $L^{-20}$.

For each remaining triple impose
$$
     p=3\bmod8,\qquad p=1\bmod dQ,\qquad p=-1\bmod \ell^2.
                                                                    \tag{4}
$$
The resulting unit class has modulus
$R=8d Q\ell^2\ll Y^{16.7}\le X^{16.7/160}$ up to a fixed factor.
For squarefree $l$ coprime to $R$ write $P_l$ for the normalized
sum defining $P(1)$ with conditions (4) and $p=1\bmod l$.
Put $z=H+1$, $Z=z^{12/5}$. We claim
$$
 \sum_{\substack{l\le Z\\(l,R)=1\\l\ \mathrm{squarefree}}}
  \left|\varphi(R)P_l-\frac{P(1)}{\varphi(l)}\right|\ll L^{-4}. \tag{5}
$$

Apply the [conductor expansion](scaled-anchors.md#12-sieve-errors-in-the-progression).
All sampled primes exceed $RZ\ll Y^{57.5}<X^{0.36}$.
Every primitive character of conductor $f>1$ gets coefficient
in absolute value at most
$$
 \sum_{\substack{l\le Z\\f\mid Rl}}1/\varphi(l)
        \ll L/\varphi(f/(f,R)).
$$
Up to $X^{1/8}$ those meeting $d Q\ell$ cost $O(L^{-19})$
by selection. Otherwise $(f,R)\le8$. For $f>L^{30}$ use
$\varphi(f/(f,R))\gg\sqrt f$ in this range and (3).
For smaller nonprincipal conductors use
[Siegel–Walfisz](https://kskedlaya.org/ant/chapter-11.html)
with arbitrarily large log saving, absorbing the $O(L^{60})$
characters. Above $X^{1/8}$ the cost on a dyadic interval
$U<f\le2U$ is
$$
       \ll L^6 R\big(U^{-1}+X^{-1/2}U+
                        X^{-1/3}U^{1/2}+X^{-1/6}\big)
$$
by (3) and $n/\varphi(n)\ll\ln(2n)$. This saves a power since
$R<X^{0.105}$ and $X^{1/8}/2\le U\le X^{0.36}$. This proves (5).

## 2. Factoring the predecessor

Sift the primes in (4) by primes $r\le H$ outside $R$, excluding
$p=1\bmod r$. By (5) the local densities are $1/(r-1)$ with
base mass $P(1)\asymp1$ after normalization by $\varphi(R)$.
The [lower linear sieve, Theorem 2 and (13)](https://terrytao.wordpress.com/2015/01/29/254a-supplement-5-the-linear-sieve-and-chens-theorem-optional/)
has positive lower factor at parameter $12/5$. To include the
omitted primes dividing $R$ in the formulation with densities
$1/r+O(1/r^2)$ everywhere, split the weights using independent
artificial hits of probabilities $1/r$ there. Each actual
remainder in (5) is then multiplied by $1/e$ for extra squarefree
$e\mid R$, at bounded total cost. The artificial survival product
is bounded below. Mertens' theorem gives total survival product
$\gg1/L$. Consequently the count for **each** triple is
$$
                         \gg X/(R L^2).
$$
Remove $d^2\mid a$ or $Q^2\mid a$ by counting integers in the
additional classes, costing $O(X/(Rd)+X/(RQ)+1)$, negligible.
We have
$$
                       a=d Q v,\qquad
             r\mid v\Longrightarrow r>H\quad(r\ \text{prime}).
$$
Indeed $a$ is odd, $\ell\nmid a$ and the two exact exponents
handle the other omitted primes.

We further require $(a,\varphi(a))=d$. The factor $d$ occurs
because $Q=1\bmod d$. Write $U_0=2X/(d Q)$. If $Q\mid\varphi(a)$
then $Q\mid\varphi(v)$, so a prime $r=1\bmod Q$ divides $v$.
There are $O(U_0 L/Q)$ such $v\le U_0$ even ignoring all
other conditions. A common factor from $v$ itself must also
divide $\varphi(v)$, since $d,Q<H$. It gives either a square
$t^2\mid v$ with $t>H$, or primes $t,r\mid v$ with $t>H$
and $r=1\bmod t$. The cost is
$$
       \ll U_0\sum_{t>H}\frac{1+L}{t^2}\ll U_0 L/H
$$
by summing the reciprocals of integers in each progression
through $U_0$. Both errors are negligible compared with
$X/(R L^2)$, since $\ell^2\ll Y^{6.6}$ and $Q,H\ge Y^9$.

## 3. Separating a factor of the successor

Fix $d$ among our retained choices. Before any further exclusions
the number of triples with $p$ (now varying $\ell,Q,p$) is
$$
          \gg Y^{2.2+7.9} X Y^{-16.7}L^{-4}
                       =X Y^{-6.6} L^{-4}.                     \tag{6}
$$
If $\ell\mid W_2$, put $w=dv=a/Q$. We have
$$
       Qw=-1\bmod\ell,\qquad
           Qw+(Q-1)\varphi(w)=0\bmod\ell
$$
since $Q$ occurs exactly once in $a$. Thus
$$
                   \ell\mid w+(w+1)\varphi(w).
$$
For fixed $v\ll X/(dY^9)$ this positive integer is $O(X^2)$,
giving $O(L)$ choices of $\ell$. For each choice the conditions
$Q=1\bmod d$ and $Qw=-1\bmod\ell^2$ give at most one residue
modulo $d\ell^2$. Hence there are $O(Y^9/(dY^{6.6}))$ choices
of $Q$ even counting all integers, since $9>1.1+6.6$.
These data determine $p$. The total exclusion at this $d$ is
$$
            \ll \frac{X}{dY^9}\,L\,\frac{Y^9}{dY^{6.6}}
                    \ll X L Y^{-8.8},
$$
negligible in (6).

Now $d\mid W_1,W_2$ and $d\ell\mid W_f$ since
$\ell^2\mid a+1$ and $\ell=1\bmod d$. Also
$(W_1,W_2)=d$ and $\ell\nmid W_1 W_2$. Therefore
$$
 \operatorname{lcm}(W_1,W_2,W_f)
        \ge W_1 W_2\ell/d\gg X^2Y^{2.2},
$$
proving (1). The two half-totients $a_{p-1}$ and $a_{p+1}$
are even, the first since $a$ has two distinct odd prime
factors and the second since $4\mid p+1$ with $p$ large.
For $a_{p-2}$ odd, $p-2=1\bmod4$ would have to be a square,
since it would be a power of one prime $3\bmod4$. Discard
the $O(\sqrt X)$ corresponding primes. There are $O(L)$
representations per $p$ as $d,Q$ are uniquely determined
by the two prime factors of $a$ below $H$ in disjoint ranges,
and $\ell\mid a+1$. Summing (6) over $d$ gives
$\gg X Y^{-5.5}L^{-5}$ representations after this deletion
and proves the stated count of primes.

## 4. Selecting a cluster

By partitioning $I$ there is a piece of at most $H$ consecutive
integers with $\gg H Y^{-5.5}L^{-5}$ representations.
Each fixed $d,\ell,Q$ contributes $O(H/Y^{16.7})$ there by
(4), since $H\ge Y^{17}$. At fixed $d$ count $\ell,Q$ by
the elementary progression bounds $O(Y^{2.2})$, $O(Y^{7.9})$,
giving at most $O(H Y^{-6.6})$ representations. At fixed
$Q$ there are $O(L)$ choices for $d\mid Q-1$ and then
$O(Y^{2.2})$ choices for $\ell$, giving $O(H L Y^{-14.5})$.

Select one representation at a time and discard all that share
its $d$ or $Q$. This leaves a selection of size
$\gg Y^{1.1}L^{-5}\ge Y$ with distinct primes $p$.
The corresponding $a$ are pairwise coprime. Their small factors
are disjoint, and a prime above $H$ cannot divide the nonzero
difference of two such $a$ in the piece. This proves the
cluster assertion.
