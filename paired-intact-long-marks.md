# A square root number of freely changed inputs on long blocks

We extend [Many Cofactors](paired-intact-many-cofactors.md) to
a constant times $\sqrt m$ complete marked inputs. Keep the
marks through $\lfloor m/(\ln m)^2\rfloor$ consecutive starts.
One may delete any nonempty subset chosen separately from
the disclosed information on each row and at each start.
There is no common endpoint requirement through the block.

The unchanged lists have quantitative lower bounds on their
two signed gains. These bounds allow zero. The strict positive
gains concern the changed lists.

## 1. Statement

Keep the original odd pairing, gap, step, scan, taper, uniform
row and two references of Many Cofactors §1. Take sufficiently
small absolute constants $0<c_0<\epsilon\le .01$ and put
$$
  B=\ln m,\quad k=\lfloor c_0\sqrt m\rfloor,\qquad
  w=\lfloor\epsilon m/k\rfloor,\quad W=\lfloor m/B^2\rfloor.
$$
Use the same slots $j_d$ and spacing $5w$ in anchor
selection (1) there. Require also that each cofactor $a_d$
have a prime divisor $q_d>2^w$ outside the exceptions
of §2. Use block length $W$ to partition the scan and let
$0\le s<W$ in each full block. Extend the hit record through
slot $L+W+\lceil10B\rceil$. Keep the same cofactor and
residue reports, and allow one shared message with
$\exp(o(wB))$ values.

**Theorem.** The conclusions (2), (3), (4) of Many Cofactors
hold with these choices, averaging over $W$ advances in (2),
for every nonzero integer vector $\ell$ in either range
below. The range and the vector can be chosen from the
record afresh at every start. Write $d$ for its last nonzero
index.
$$
\begin{array}{c|cc|c}
  &\max_i\log_2(1+|\ell_i|)&v_2(\ell_d)&\text{batch size }T\\ \hline
 \mathrm I &\le\sqrt w/B^5&\text{unrestricted}
               &\lfloor\sqrt w B^4\rfloor\\
 \mathrm {II}&\le w/B^{10}&\le B^2&\lfloor B^8\rfloor
\end{array}
$$
In particular every nonzero vector with polynomially bounded
entries is allowed. The success probability in the tapered
mean is bounded below by a positive constant for a suitable
block origin. The signed gain bound on the unchanged trial is
$$
       [g_i]_\omega\ge \frac{2.29}{2\pi}\bar F_i-o(1)
                         \qquad(i=0,1),
$$
where $F_i$ tests the remaining arithmetic as in Many
Cofactors (3) using the enlarged choice above. We do not
use the additional row twists of Many Cofactors §6.

## 2. A prime in each denominator

In each range discard primes dividing any **nonzero** sum
$$
        \sum_{s\in S}2^s v_s,\qquad
          S\subset[0,W)\cap\mathbb Z,\quad |S|\le T,\quad
          v_s\in\mathbb Z,\quad |v_s|\le2^K ,
$$
where $K$ is the first bound in that range. Use the union
of both exceptional sets. There are at most $2^{o(w)}$ such
primes since each sum has $O(W)$ bits and
$T(K+\ln W)=o(w)$ in each range.

To see that the extra condition leaves the single-slot
probability $\asymp w/m$ in Many Cofactors §2, take
$$
  2^{1.2w}<q_d<2^{1.3w},\qquad a_d=q_d a',
                     \quad 2^{.3w}<a'<2^{.4w}.
$$
The eligible primes have reciprocal sum bounded below by
Mertens. Apply the cofactor restrictions of that proof on
the smaller interval for $a'$ using the same first and
second moment calculation. The total harmonic mass retained
is $\gg w$ with no repetition because $q_d$ is unique.
The upper second moment there is unchanged. We have
$w^2/m\ge1$ eventually, so the same Cauchy argument gives
an absolute positive chance per window. Choose $\epsilon$
small enough to fit the required windows and then $c_0$
small enough in terms of $\epsilon$. Average over $W$
block origins with the plateau shortened by $W$ at both ends.

With $\beta_d=F_P(a_d)-\varphi(a_d)/a_d$ as in Many
Cofactors (5), we have
$$
      -2w\le v_2(\beta_d)\le 2w,\qquad
           v_{q_d}(\beta_d)=-1,\qquad
           v_{q_d}(\beta_i)\ge0\quad(i\ne d).
$$
Indeed $a_d\beta_d$ is a positive integer below $a_d$.
The prime $q_d$ divides $a_d F_P(a_d)$ but cannot divide
$\varphi(a_d)$, being the largest prime and simple.
It cannot divide $a_i$ since $0<|z_i-z_d|<m$.

## 3. Partitioning the advances

Fix a list, message value and the other disclosed data.
This fixes a vector at each advance. Set $A=\lceil wB^2\rceil$.
Group the advances by range, last nonzero index $d$, and
$v=v_2(\ell_d)$. Each group of size at least $A$ forms
a part by itself. For the smaller groups in a single range,
split each into batches of size at most $T$ using the minimum
number, then number the batches consecutively **at each $d$**,
with different $v$ at that $d$ receiving different numbers.
Take as one part all batches with a common number in that
range. Use any fixed order throughout.

The number of parts is at most
$$
 \frac WA+
 (1+\sqrt w/B^5)(1+A/\lfloor\sqrt w B^4\rfloor)
 +(1+B^2)(1+A/\lfloor B^8\rfloor)
                          \ll w/B^4.
$$
For any nonempty subset $S$ of one part and signs $\epsilon_s$
write
$$
   n_i=\sum_{s\in S}\epsilon_s 2^s\ell_i(s),\qquad
   \alpha=\sum_i n_i 2^{-j_i}\beta_i .
$$
Then $\alpha\ne0$. Indeed take $d$ largest among the last
indices occurring in $S$. The advances contributing to
$n_d$ have common $v$, so $n_d\ne0$ by its unique term of
least valuation. In a part consisting of combined batches,
at most $T$ advances contribute to $n_d$. Thus $q_d\nmid n_d$
by §2 and only the term at $d$ in $\alpha$ has negative
$q_d$-valuation. In a part consisting of a single large group,
$v_2(n_d)=v+\min S$. All other $n_i$ have valuation at least
$\min S$ and use $j_i\le j_d-5w$. The bounds in §2 and
$v=o(w)$ give strictly least two-adic valuation at $d$ in
$\alpha$, again proving nonvanishing.

In both cases a common denominator divides
$2^{\max_i j_i}\prod_i a_i$, so
$$
        2^{-.75m-2wk}\le|\alpha|
                 \le k\,2^{-.4m+W+w}.                         \tag{1}
$$

## 4. Cost of the changing partition

Use the residue and hit argument of Many Cofactors §3.
The change in its truncation is to take
$J=\lceil W\sqrt B\rceil$. There are $O(W)$ classes per
prime, with independent total hit mass $O(W\ln B)$ and
$J\ln m=o(m)$. The factorial moment estimate and truncation
error thus give an error $\exp(-\omega(W))$. In each
nonconstant term from §3 the slope $H\alpha$ times $N$
exceeds $X^{.17}$ by (1), and times the progression
modulus $\le X^{.031+o(1)}$ tends to zero. Thus the
corresponding geometric estimate is $O(X^{-.17})$.
The list cost (6) there is now $\exp(O(kB))$.

For clarity, number all parts using at most $G_0\ll w/B^4$
numbers, padding with empty parts. For a given number let
$X_s$ be the real part in the proof of Many Cofactors (8)
if $s$ belongs to this part and zero otherwise. Membership
may vary with the record. Nevertheless for $0<\lambda<1/2$
$$
              \mathbb E_M\prod_{s<W}(1+\lambda X_s)=1+o(1)
$$
on each list progression of modulus $M=\prod_i b_i$,
for fixed extra message. Indeed every nonconstant term is
supported on records where all advances in the term belong
to this part. At every such record the nonvanishing and
slope bounds of §3 apply. At other records take the
coefficient equal to zero. The total of $3^W$ errors is
$o(1)$. Here all artificial records can use arbitrary
extensions subject to the same partition and vector rules.

If the real parts across all advances sum to $>\eta W$,
$0<\eta<1$, some part of size $n\ge\eta W/(2G_0)$ has
mean above $\eta/2$. For this number and $\lambda=\eta/6$
the product exceeds $\exp(\eta^3 W/(40G_0))$ by the same
logarithmic bound as in Many Cofactors. The exceptional
probability on the original rows is therefore
$$
       \ll G_0\exp(O(kB)+o(wB)-\eta^3 W/(40G_0))=o(1)
$$
since $W/G_0\gg w B^2$ and $k\asymp w$. This proves
(2) there with $W$ in place of the block length.
The approximation to both true omissions and the covariance
argument in Many Cofactors §§4–5 apply unchanged since
$W=o(m)$ and $B=o(W)$. The same partition of the successful
rows proves the two stated gain comparisons.
