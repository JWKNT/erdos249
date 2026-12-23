# Testing the factor $2-x$ by one rational approximation

The [dual structure theorem](dual_structure.md) leaves a particular possible factor $2-x$. A single scalar approximation measures its strength, even when this factor occurs alongside several others. The [finite calculation](certificate.py) also excludes an explicit class of exact relations containing this factor at every depth from **32 to 499,900**. The bounds on these relations are stated in Section 3. This calculation does not exclude rationality.

Use
$$
 S=\sum_{n\ge1}2^{-n}\varphi(n),\qquad
 a_n=\varphi(n)/2,\qquad
 z_n=\sum_{j\ge0}2^{-j-1}a_{n+j}\quad(n\ge3).
$$
Let $E$ be the forward shift. Then $(2-E)z=a$, $0<z_n\le(n+1)/2$, and for $n\ge4$
$$
 z_n=2^{n-2}S-\frac14\sum_{m<n}2^{n-m}\varphi(m)
 \equiv 2^{n-2}S\pmod1.
$$
For the congruence, the last term of the finite sum is even times two, and the earlier terms are multiples of four. Put $B=K+3$, $N=K^4$. Write $\|x\|_{\mathbb R/\mathbb Z}$ for distance to the nearest integer and define
$$
 \eta_K=\min_{D\in\mathbb Z_{>0}}
 \max\left(2^{-K}D,\ 2^{N-B}\|2^{K+1}DS\|_{\mathbb R/\mathbb Z}\right).
 \tag{1}
$$
The first term makes the minimum attainable. It charges for the multiplier, while the second measures how many doublings the approximation must survive.

## 1. From a relation to a scalar approximation

Assume an integer row $b$ on $[B,N]$ has an exact relation
$$
 Q(E)b=U(E)a\quad (B\le n\le N-d),\quad
 Q=(2-x)J,\quad d=\deg Q\ge1,\quad
 \deg U\le K+d,\quad U(2)\ne0
 \tag{2}
$$
with integral polynomials, where $N-d\ge B$. Put $D=U(2)$, $n_*=N-d+1$, and
$$
 w_n=(J(E)b)_n-(U(E)z)_n \qquad (B\le n\le n_*).
$$
By (2), $(2-E)w=0$ on the available indices. Since $U(x)-D$ is divisible by $2-x$ over the integers, $(U(E)z)_B\equiv Dz_B\bmod 1$. Thus
$$
 \|2^{K+1}DS\|_{\mathbb R/\mathbb Z}
 \le |w_B|=2^{B-n_*}|w_{n_*}|.
 \tag{3}
$$
This identity needs neither a real approximation nor an asymptotic theorem.

Now suppose $b$ is from a phase $P$ of degree at most $K$ with $\|P(E)a-b\|_\infty\le\delta$ and reduced denominator $Q$ as in [dual_structure.md](dual_structure.md). Suppose $\delta\le e^{-cK}$ for fixed $c>0$ and $K$ is sufficiently large. We have $d=O_c(\log K)$, $\|Q\|_1+\|J\|_1=K^{O_c(1)}$, and with $V=U-QP$, coefficient recovery in Section 3 of that note gives
$$
 \|V\|_\infty\ll (K/N)\|Q\|_1\delta.
$$
Indeed $V(E)a=Q(E)(b-P(E)a)$ through $N-d$. Also $D=V(2)$ and
$$
 w=J(E)(b-P(E)a)-V(E)z.
$$
Consequently
$$
 |D|\le(2^{K+d+1}-1)\|V\|_\infty,\qquad
 |w_{n_*}|\le\|J\|_1\delta+\tfrac12(N+K+2)\|V\|_1.
$$
By (3), $|D|$ in (1) gives $\eta_K\le K^{O_c(1)}\delta$. If $P(0)=1/2$, then $U(0)=Q(0)/2=J(0)$ for large $K$. In particular $D$ is odd exactly when $J(0)$ is odd. A parity phase with several denominator factors need not give an odd $D$ by this argument.

## 2. From a scalar approximation to a phase

For any positive $D$, let $v_B$ be a nearest integer to $Dz_B$ and define $v_{n+1}=2v_n-Da_n$ for $B\le n<N$. This gives integers with
$$
 |v_n-Dz_n|=2^{n-B}\|2^{K+1}DS\|_{\mathbb R/\mathbb Z}.
$$
Take
$$
 P_D(x)=\frac D2\sum_{j=0}^K(x/2)^j .
$$
The omitted tail is $D2^{-K-1}z_{n+K+1}$. Hence
$$
 \|P_D(E)a-v\|_\infty
 \le 2^{N-B}\|2^{K+1}DS\|_{\mathbb R/\mathbb Z}
      + D(N+K+2)2^{-K-2}.
 \tag{4}
$$
Subtracting an integral polynomial $F$ from $P_D$ and $F(E)a$ from $v$ normalizes the coefficients. The new exact relation has denominator $2-x$ and numerator $D-(2-x)F$, coprime to it. At any fixed positive exponential accuracy the uniqueness part of the dual theorem identifies this reduced denominator. The normalized constant coefficient can be $1/2$ exactly when $D$ is odd.

For the minimizing $D$ the error in (4) is at most $O(K^4)\eta_K$. Together with Section 1 this characterizes the exponential rates at which $2-x$ can occur, up to polynomial factors in the error. Whenever any sufficiently accurate phase contains this factor we can isolate it with polynomial loss, possibly losing the parity condition. If $S$ is rational with odd denominator part $q$, choosing $D=q$ for sufficiently large $K$ makes the second term of (1) zero.

## 3. A finite exclusion for exact relations

**Proposition.** For every integer $32\le K\le499900$, no relation (2) exists satisfying
$$
 d\le4\lceil\log_2 K\rceil,\qquad
 \|Q\|_1,\ \|U\|_1,\ \|b\|_\infty\ \le K^6 .
 \tag{5}
$$
Here polynomial $1$-norms are sums of absolute coefficients. This is an explicit range of sizes, independent of any ineffective starting depth for the dual theorem. The $b$ bound holds automatically for a phase with normalized coefficients and error at most one. The proposition makes no assertion that every possible phase in this finite range must have a relation of the indicated size.

**Proof.** The [integer certificate](certificate.txt) gives relatively prime positive $u,v$ with
$$
 2^{1000048}\le u<2^{1000049},\qquad
 |uS-v|<2^{-1000000}.
$$
For $1\le q\le2^{999999}$ and every integer $p$, $qv-pu$ is a nonzero integer by coprimality and $q<u$. The triangle inequality therefore gives
$$
 u|qS-p|\ge1-q|uS-v|>1/2,\qquad
 \|qS\|_{\mathbb R/\mathbb Z}>2^{-1000050}.
 \tag{6}
$$
Run `python3 certificate.py 1000000` to regenerate the integer certificate, check the gcd, and verify the endpoint inequalities below.

Suppose (2) and (5) hold. Set $h=\lceil\log_2 K\rceil$. We have $|D|\le 2^{K+d}K^6$, so
$$
 1\le q=2^{K+1}|D|\le 2^{2K+1+10h}\le 2^{999999}.
$$
The last inequality holds at $K=499900$ and the exponent is nondecreasing. Also $\|J\|_1\le\|Q\|_1$, by the triangle inequality in $Q=2J-xJ$. All needed $z$ entries are at most $(N+K+2)/2\le K^4$, so $|w_{n_*}|\le K^{12}+K^{10}$. Equation (3) gives
$$
 \|qS\|_{\mathbb R/\mathbb Z}
 \le 2^{-K^4+K+3+d}K^{12}
 \le 2^{-K^4+5K}
 <2^{-1000050}.
$$
Here $d\le4h\le K$ and $3+12\log_2 K\le3K$ for $K\ge32$. The last inequality holds already at $K=32$ and $K^4-5K$ is increasing. This contradicts (6).

The proposition excludes only a specified family of binary relations. Other factors can obstruct small coefficients. An unknown rational denominator could also be too large to be detected in this finite range.

## 4. Removing the bounds on the polynomial coefficients

For the following two ranges we can remove **both** polynomial height bounds in (5). In fact the coefficients of $J$ and $U$ may even be real. We still require the row $b$ to be integral with $\|b\|_\infty\le K^6$, as is automatic for normalized phases of error at most one.

| Depths | Allowed denominator degree |
|---|---|
| $32\le K\le3900$ | $1\le d\le K$ |
| $32\le K\le9600$ | $1\le d\le 4\lceil\log_2 K\rceil$ |

Fix $d$ in either range. In coefficient coordinates consider the linear system
$$
 J(E)(2-E)b=U(E)a\qquad (B\le n\le N-d),
 \qquad \deg J\le d-1,\quad \deg U\le K+d .
$$
We will show that every real solution has $U(2)=0$. The matrix is integral with $K+2d+1$ columns and entries bounded by $3K^6$, from the size bound on $b$ and the estimate $a_n\le K^4$ for the required indices.

Suppose that $U(2)$ does not vanish on the kernel. Write $l$ for the rank, so $l\le K+2d\le3K$. Choose $l$ independent columns and $l$ rows witnessing their independence. For each remaining column express it as a linear combination of the chosen ones and multiply by the determinant of that square submatrix. These dependencies span the real kernel, since their coordinates on the remaining columns are independent. Thus at least one has $U(2)\ne0$. Its coefficients are integral minors of order $l$, bounded by
$$
 (3K^6\sqrt{3K})^l\le K^{7(K+2d)}
$$
by Hadamard's inequality, since $K\ge32$. In rank zero use a unit vector and the empty determinant.

Use this integral solution in (3). The argument there works with $d$ as a degree bound throughout, even if $J$ vanishes or has smaller degree. With $h=\lceil\log_2 K\rceil$ and
$$
 L=7h(K+2d)+4K
$$
we obtain
$$
 1\le q=2^{K+1}|U(2)|\le 2^L,\qquad
 \|qS\|_{\mathbb R/\mathbb Z}\le 2^{-K^4+L}.
$$
Indeed $|U(2)|\le 2^{K+d+1}K^{7(K+2d)}$ by geometric summation. At $n_*$ we have $|w_{n_*}|\le(3K+1)K^{7(K+2d)+6}$. The factor $2^{B-n_*}$ in (3) equals $2^{-K^4+K+2+d}$. Since $2+\log_2(3K+1)+6\log_2 K\le2K$ for $K\ge32$, these bounds give the displayed estimates.

For the first range $h\le12$ and $L\le256K$. For the second $h\le14$ and $L\le102K+10976$. In each range the stated linear bound is at most $999999$ at the right endpoint, and $K^4$ minus the linear bound is increasing and already exceeds $1000050$ at $K=32$. This contradicts (6) in both cases. The endpoint checks are included in the script.
