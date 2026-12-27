# The spacing of Shapiro step closures

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST). Equal proposers. Supporting analysis for review, 27 December 2026.

## 1. When a voltage step closes

Use the dimensionless overdamped Josephson junction
$$
                  \dot\phi=-\sin\phi+B+A\cos\omega t .
$$
Here $B$ is the direct bias, $A>0$ the amplitude of the alternating bias and $\omega>0$ its frequency. Fix a step index $\ell=0,1,2,\ldots$ and set
$$
   B=\ell\omega,\quad a=1/\omega,\quad s=A/\omega,\quad
   b=a^2/4.
$$
With $\tau=\omega t$, the phase satisfies
$$
          \phi'=-a\sin\phi+\ell+s\cos\tau .
$$
Call $s>0$ a closure if every real initial phase returns at $2\pi$ with displacement $2\pi\ell$. These are the positive-amplitude constrictions of the $\ell$-th step (§2). Write $s_{\ell,k}(a)$ for the $k$-th such value in increasing order, $k\ge1$.

**Question.** Is it true that
$$
        \frac{d}{da}\big(s_{\ell,k+1}(a)-s_{\ell,k}(a)\big)<0
        \qquad(\ell\ge0,\ k\ge1,\ a>0)?
$$
In other words, is the derivative with respect to frequency of each normalized spacing strictly positive? We ask for the sign everywhere, so even a zero derivative would count against the proposed inequality. This is a question about the separation of successive closures of one step, not the width of the step in direct bias.

\newpage

## 2. The physical label and a known equation

The mean voltage is proportional to the mean phase velocity. A Shapiro step at index $\ell$ is a plateau in direct bias of rotation number $\ell$, i.e., mean phase velocity $\ell\omega$. On fixing frequency, consecutive lobes of a step meet at a constriction. We exclude the intersections at zero alternating bias.

We use the following results with their original sign conventions. The identity period map on the phase circle characterizes the positive-amplitude constrictions [H, Remark 5.4]. All constrictions on the step of order $r$ have $B=r\omega$ [F, Theorem 1.4]. Thus at our bias the lift of an identity period map advances by $2\pi\ell$. In particular one need not test the displacement separately if using the analytic characterization below.

Buchstaber and Glutsyuk [B, (3.3)–(3.5), Theorem 3.3; H, Theorem 5.5] give the following criterion for $B=\ell\omega$, $\ell$ a nonnegative integer. Set $\mu=s/2$, $\lambda=b-\mu^2$. There must be a nonzero entire solution of
$$
 z^2 E''+((\ell+1)z+\mu(1-z^2)) E'
              +(\lambda-\mu(\ell+1)z)E=0 .
$$
Equivalently, with $v=e^{-\mu z}E$,
$$
 z^2 v''+((\ell+1)z+\mu(1+z^2))v'+b v=0.
$$
This change is already explicit in [B]. We use the second equation to obtain a symmetric spectral problem in which *amplitude* is the spectral parameter. The result differs from the finite matrix for polynomial solutions of another Heun equation [P, (1.9)].

\newpage

## 3. A half-line problem with no spurious roots

Write $v=\sum_{n\ge0}v_n z^n$. The coefficient at zero gives $bv_0+\mu v_1=0$ and the others are
$$
 [n(n+\ell)+b]v_n+\mu((n-1)v_{n-1}+(n+1)v_{n+1})=0 .
$$
Set $g_0=0$, $g_n=(-1)^n n v_n$ for $n\ge1$. Put
$$
 d_n=n+\ell+b/n,\quad (Dg)_n=d_n g_n,\qquad
 (Cg)_n=(g_{n-1}+g_{n+1})/2 .
$$
Then
$$
                         (D-sC)g=0 .
$$
The entire solution gives a nonzero square-summable $g$, since a constant alone is impossible for $b>0$.

Conversely consider any nonzero square-summable solution of the recurrence. It belongs to the domain of $D$ since $C$ is bounded. For $M_n=\sup_{j\ge n}|g_j|$, we have
$$
                     M_n\le (s/n)M_{n-1},\qquad n\ge2.
$$
This follows by bounding the two neighbors of every $g_j$ for $j\ge n$. Hence the Taylor series reconstructed from $g$ and $v_0=-\mu v_1/b$ is entire. No extra condition on the eigenvector is necessary. Also, $g_1$ cannot vanish, by forward recursion.

The distinction at $b=0$ matters. We will use the limiting **spectral** problem there. It does not impose the coefficient relation at zero for the physical Heun equation with $b=0$.

\newpage

## 4. All branches are graphs

On $\ell^2(\mathbb N)$ the selfadjoint matrix
$$
           K=D^{-1/2} C D^{-1/2}
$$
is compact since $d_n\to\infty$. Its only off-diagonal weights are $(2\sqrt{d_n d_{n+1}})^{-1}$ between successive sites. It has infinite rank, for example by considering coordinate vectors spaced three sites apart. Conjugating by alternating signs changes $K$ to $-K$. Hence it has infinitely many positive eigenvalues decreasing to zero. Each is simple by §3, since $Kf=s^{-1}f$ is equivalent to the recurrence with $g=D^{-1/2}f$. In the reverse direction use $f=D^{1/2}g$.

The reciprocals, in increasing order, are exactly the $s_{\ell,k}$. Each is real analytic in $b\ge0$ by isolated simple eigenvalue perturbation: the weights admit uniformly convergent Taylor series in a neighborhood of any such $b$, and the ordering agrees locally. Uniform finite-section approximation on compact $b$ intervals shows the reciprocals escape to infinity locally uniformly in $b$ as $k\to\infty$. Thus locally each graph is separated from all others. These disjoint graphs are the connected components in the open quadrant.

In particular this gives the projection property asked about in [F, Conjecture 6.8, first sentence] and [G, Conjecture 1.7]. Each positive-amplitude branch has exactly one point at every frequency and cannot turn back in frequency. This by itself gives no ordering of the rates at which the branches move.

\newpage

## 5. Endpoints and the first derivative

At $b=0$ the decaying solution with boundary value not yet imposed is $J_{n+\ell}(s)$ by the Bessel recurrence. It is square summable and nontrivial by the fixed-argument large-order series. Two decaying solutions are dependent since their discrete Wronskian is constant and tends to zero. Thus $g_0=0$ gives $J_\ell(s)=0$. The limiting values are the ordered positive Bessel zeros, consistent with [G, Theorem 1.17].

Write $S_k(b)=s_{\ell,k}(2\sqrt b)$ with $\ell$ understood. Let $g$ be a real normalized null vector of $D-S_k C$. The identities
$$
 \langle C\rangle_g=\langle D\rangle_g/S_k>0,\qquad
 S_k'(b)=\frac{\langle W\rangle_g}{\langle C\rangle_g}>0,\qquad
                 W_{nn}=1/n
$$
use diagonal $W$ and $\langle T\rangle_g=\langle g,Tg\rangle$. Indeed, differentiate the null equation and pair with $g$. One may choose $g$ analytic locally in norm via §4, hence also in the graph norm by the equation and boundedness of $C,W$.

Since $d_n\ge a+\ell$ and $\langle C\rangle_g<1$ (equality would require a constant sequence with zero boundary value),
$$
                             s_{\ell,k}(a)>a+\ell .
$$
The individual derivatives are positive; the question asks if $S_k'(b)>S_{k+1}'(b)$ at every $b>0$. We next give a proof in the limit regime $a\to\infty$ for each pair of fixed labels. It rests on the structure of the recurrence near its lowest diagonal entries.

\newpage

## 6. What determines the low-frequency sign

Fix $\ell,k$, put $m=k-1$ and $E_m=2m+1$. We prove
$$
 \begin{aligned}
  s_{\ell,k}(a)&=a+\ell+E_m+c_m/a+O(a^{-2}),\\
  \partial_a s_{\ell,k}(a)&=1-c_m/a^2+O(a^{-3}),\\
 c_m&=m^2+m+\tfrac12+\ell E_m/2.
 \end{aligned}
$$
Consequently the spacing in §1 and its derivative satisfy
$$
 \begin{aligned}
  s_{\ell,k+1}-s_{\ell,k}&=2+(\ell+2k)/a+O(a^{-2}),\\
  \partial_a(s_{\ell,k+1}-s_{\ell,k})&=-(\ell+2k)/a^2+O(a^{-3}).
 \end{aligned}
$$
The derivative is strictly negative for all sufficiently large $a$ depending on the labels. No uniform onset in either label is asserted. In physical amplitude $A=\omega s$, the leading location $1+(\ell+2k-1)\omega$ is consistent with the limit vertices of [L, Theorem 1.2].

There are two pitfalls. A local oscillator approximation alone may miss extra eigenvalues below a computed level. And one cannot differentiate a big-O bound just because the functions are analytic on the positive real axis. We first prove the index count, then produce residuals to higher order than the displayed expansion, and finally control second derivatives separately.

\newpage

## 7. Counting via a confining operator

Write $\epsilon=a^{-1/2}$, $x_n=(2n-a)/\sqrt a$, $h=2\epsilon$ for the mesh and $s=a+\ell+u$ for bounded real $u$. Then
$$
 d_n=a+\ell+V_\epsilon(x_n),\qquad
 V_\epsilon(x)=\frac{x^2}{2(1+\epsilon x)} .
$$
The operator $D-sC$ equals
$$
                 T_\epsilon(u)-u I,\qquad
 T_\epsilon(u)=V_\epsilon+s(I-C).
$$
It has compact resolvent since its diagonal is confining and its off-diagonal part bounded for fixed parameters. By congruence of forms with $I-sK$ under $f=D^{1/2}g$, its negative index is the number of $S_j(b)<s$. Indeed the form domain maps bijectively onto $\ell^2$, preserving dimensions of negative subspaces.

We claim that each fixed ordered eigenvalue of $T_\epsilon(u)$ tends to the corresponding eigenvalue of
$$
                         H=-2\,d^2/dx^2+x^2/2
$$
on the real line. The latter are $E_m$ with normalized eigenfunctions $\varphi_m$ given by the Hermite functions in this scaling. In fact only the convergence at each fixed $u$ is needed. Taking $u=E_m\pm\eta$ with $0<\eta<1$ then gives exactly $m$ and $m+1$ negative eigenvalues, respectively, for large $a$. Thus $s_{\ell,k}(a)-a-\ell\to E_m$.

\newpage

## 8. No missing levels

For the upper bound on the eigenvalues, sample compactly supported smooth functions at $x_n$ with factor $\sqrt h$. Their norms and forms converge by Riemann sums since
$$
 \langle I-C\rangle_g=\tfrac12\sum_{n\ge0}|g_{n+1}-g_n|^2,
 \qquad sh^2/2\to2 .
$$
Here the bracket denotes the quadratic form also for unnormalized $g$. Approximate the first finitely many oscillator eigenfunctions by smooth cutoffs, and use the min-max principle on the sampled span.

For the reverse bound, take the first $j$ orthonormal eigenvectors along a sequence approaching the lower limit of the $j$-th eigenvalue. Their forms are uniformly bounded by the upper bound. Extend by zeros to $n\le0$ and interpolate $g_n/\sqrt h$ linearly. The derivative norm squared is $h^{-2}\sum|g_{n+1}-g_n|^2$. The distance in $L^2$ to the step interpolation with left endpoint values is at most $h$ times the derivative norm. The latter step interpolation has exactly the sequence norm.

For $0<\epsilon\le1$ the potential on the actual sites is at least $x_n^2/(2(1+|x_n|))$. Thus the step and linear interpolations have uniformly small tails as the cutoff grows and $h\to0$. Local compactness and a subsequence give strong $L^2$ limits, still orthonormal. For any fixed linear combination, weak lower semicontinuity of derivative norm and local uniform convergence of the potential on bounded intervals bound the limiting oscillator form by the lower limit of the discrete forms. Use positivity to remove the spatial cutoff. The limiting $j$-dimensional space now gives the reverse inequality by min-max. This proves the claim in §7.

\newpage

## 9. Quasimodes on a moving mesh

For fixed $m$ seek a formal expansion
$$
 u=E_m+\sum_{j=1}^{11}c^{(j)}\epsilon^j,\qquad
 f=\varphi_m+\sum_{j=1}^{11} f_j\epsilon^j,
 \quad f_j\perp\varphi_m .
$$
In the formal equation $(V_\epsilon+s(I-C)-u)f=0$ use the geometric series for $V_\epsilon$ and the Taylor series of the shift average
$$
                    C=\sum_{j\ge0}\frac{(2\epsilon)^{2j}}{(2j)!}
                                  \partial_x^{2j}.
$$
The overall leading term is $H-E_m$. Every higher equation has the form
$$
              (H-E_m) f_j+R_j-c^{(j)}\varphi_m=0 .
$$
Indeed the other occurrence of $u$ multiplies $I-C$ of order two. The known term $R_j$ is a finite sum of Hermite functions, since multiplication by $x$ and differentiation preserve their algebraic span. Take $c^{(j)}=\langle\varphi_m,R_j\rangle$ and invert on the orthogonal complement to obtain another finite sum. This constructs the unique normalized formal solution through the indicated order.

Reflection $x\mapsto-x$ combined with $\epsilon\mapsto-\epsilon$ preserves the equation. Multiplication by $(-1)^m$ restores the leading term and normalization. Hence $c^{(j)}=0$ for odd $j$. This uses reflection of the **formal** equation only; the actual half-line mesh need not be reflection symmetric.

\newpage

## 10. From formal series to actual branches

Multiply the truncated $f$ by a smooth cutoff equal to one for $|\epsilon x|\le1/3$ and zero for $|\epsilon x|\ge1/2$. Sample with factor $\sqrt h$ on the mesh. The norm tends to one, and the left endpoint condition is automatic. The residual in sequence norm is $O(\epsilon^{12})$ at
$$
                         s_*=a+\ell+u.
$$
Indeed in the region unaffected by the cutoff, the potential series remainder is bounded by $C\epsilon^{12}|x|^{14}$. Expand the shift average through degree 13 (odd terms cancel), with remainder of order 14 before multiplication by $s_*=O(\epsilon^{-2})$. All resulting bounds are a polynomial times Gaussian decay, also for shifts of size at most $h$. Such squared bounds have uniformly bounded mesh sums with weight $h$. At and within one mesh step of the cutoff transition, polynomial losses are dominated by exponential decay. Outside the enlarged support there is no residual.

Let $g$ be this sampled vector. The residual for $I-s_*K$ on $D^{1/2}g$ is $D^{-1/2}(D-s_*C)g$. Since $D\ge aI$, its relative norm is $O(\epsilon^{12}/a)$. The spectral theorem puts an eigenvalue of $K$ within $O(\epsilon^{12}/a^2)$ of $1/s_*$. Hence some reciprocal lies within $O(\epsilon^{12})$ of $s_*$. By §7 this must be branch $k=m+1$. We have proved an expansion through $a^{-5}$ with error $O(a^{-6})$, without having to evaluate all its coefficients.

\newpage

## 11. The first correction

The first and second perturbations of the oscillator (excluding the subtracted eigenvalue corrections) are
$$
  V_1=-x^3/2,\qquad
  V_2=x^4/2-2(\ell+E_m)\partial_x^2-\tfrac23\partial_x^4.
$$
The recursion of §9 gives
$$
 c^{(2)}
  =\langle V_2\rangle_{\varphi_m}
   +\sum_{j\ne m}\frac{|\langle\varphi_j,V_1\varphi_m\rangle|^2}{E_m-E_j}.
$$
Use $x=L+L^*$ and $\partial_x=(L-L^*)/2$, with $L\varphi_m=\sqrt m\,\varphi_{m-1}$. The expectations of $x^4,\partial_x^2,\partial_x^4$ are respectively $6m^2+6m+3,-E_m/4,(6m^2+6m+3)/16$.

For clarity, the squared coefficients of $x^3\varphi_m$ at offsets $-3,-1,1,3$ are
$$
   m(m-1)(m-2),\quad 9m^3,\quad
   9(m+1)^3,\quad (m+1)(m+2)(m+3),
$$
with nonexistent levels contributing zero. Multiplying by $1/4$ and dividing by minus twice each offset gives a sum of $-(30m^2+30m+11)/8$. Thus
$$
        c^{(2)}=m^2+m+\tfrac12+\ell(2m+1)/2=c_m .
$$
The companion algebra check uses unnormalized number states and sums paths of raising and lowering operators.

\newpage

## 12. Controlling the derivative of the remainder

In this section derivatives are in $a$. We have
$$
 \|K\|\le a^{-1},\qquad
 \|K'\|=O(a^{-2}),\qquad \|K''\|=O(a^{-3}).
$$
Indeed $d_n'/d_n\le2/a$, $d_n''/d_n\le2/a^2$ uniformly. Differentiate the two diagonal factors in §4.

For fixed $k$, the separation of $\lambda_k=1/s_{\ell,k}$ from the rest of the spectrum is bounded below by a positive constant times $a^{-2}$ by §7 applied also to neighbors. This gives $|\lambda_k'|\le\|K'\|$ and
$$
 |\lambda_k''|\le\|K''\|+
     \frac{2\|K'\|^2}{\operatorname{dist}(\lambda_k,
              \operatorname{spec}K\setminus\{\lambda_k\})}=O(a^{-2}).
$$
For the second inequality choose a real unit eigenvector locally. Its derivative is orthogonal to it, so the differentiated eigenvalue equation and the inverse on that complement bound its derivative by the first operator derivative divided by the gap. Differentiate the expectation for $\lambda_k'$.

Taking reciprocals gives $s_{\ell,k}''=O(1)$. The difference between this branch and the finite expansion of §10 is $O(a^{-6})$ and has bounded second derivative. A forward difference of length $a^{-3}$ gives derivative $O(a^{-3})$ for that difference, including its Taylor error. This proves all assertions of §6. In particular $c_{m+1}-c_m=\ell+2k>0$ gives the sign even though the derivatives of both individual branches tend to one.

\newpage

## 13. Why a finite matrix can mislead

One natural conjecture would be that the slope ordering already holds for all finite principal sections of $D-sC$. This fails. For $\ell=0$ and only four sites let $t=s^2$ and $p(t,b)=\det(D-sC)$ on that section. The continuant recurrence gives
$$
          p(t,0)=t^2/16-9t/2+24,\qquad
          p_b(t,0)=205/6-53t/24 .
$$
At the increasing roots $t=36\pm4\sqrt{57}$, take
$$
                        -p_b/(2\sqrt t\,p_t)
$$
for the two derivatives in $b$. They are respectively about $1.175$ and $1.824$; the second is strictly larger, as one can also see by squaring the two positive expressions. The reversal persists for small positive $b$ by continuity. But the half-line ordering here goes the other way, as verified in §§14–18.

There are two other difficulties with a direct comparison. First, min-max orders the eigenvalues themselves, not derivatives with respect to the diagonal perturbation. Second, the ratio in §5 has the indefinite operator $C$ in its denominator. Replacing that expectation by one, or comparing only the means of $1/n$, is not justified by positivity of the selected eigenvalues.

We give a way to verify derivative inequalities on whole intervals while controlling the omitted tail. The proof uses finite integer arithmetic for the spectral counts and rational arithmetic for all signs. Floating-point computations only propose candidates.

\newpage

## 14. A signed count on the full half-line

Consider $Q=D(b)-sC+tI$ for rational $b\ge0,s>0,t\in\mathbb R$. Choose a positive integer $L$ clearing denominators of $b,s/2,t$, and write $B_*=Lb$, $M=Ls/2$, $T=Lt$. For principal sections of size $n$ put $p_n=L^n n!\det Q_n$. With $p_{-1}=0,p_0=1$,
$$
 p_n=\big((L(n+\ell)+T)n+B_*\big)p_{n-1}
                  -n(n-1)M^2p_{n-2}.
$$
Through site $N$ require no zero determinant. The number of negative pivots is the number of sign changes starting at $p_0$.

For the omitted block require
$$
             R=L(N+1+\ell)+T-2M>0.
$$
That block is bounded below by $(R/L)I$. Eliminating it subtracts a nonnegative term at the last head diagonal only, of size at most $M^2/(LR)$. This is exact completion of squares with a bounded inverse for the positive tail, valid also on the form domain. The first $N-1$ pivots do not change. The last keeps its sign provided
$$
               p_N(Rp_N-NM^2p_{N-1})>0 .
$$
Indeed the last uncorrected pivot is $p_N/(LNp_{N-1})$. The displayed test checks it at the worst allowed subtraction. Thus the finite count is the full negative index and zero is excluded. Failure of any test gives no count.

\newpage

## 15. Following the same index throughout a cell

Use a cell $b'\in[b-r,b+r]$ with $b\ge r\ge0$. Let $s$ be a rational approximation to $S_k(b)$. With $\delta=10^{-9}$, require $s>\delta$ and the counts of §14 at $s-\delta$ and $s+\delta$ (zero shift) to be $k-1$ and $k$, respectively. This brackets the true root by §7.

For $p=r/(1+\ell+b)$ one has
$$
               (1-p)D(b)\le D(b')\le(1+p)D(b)
$$
since $n d_n=n(n+\ell)+b\ge1+\ell+b$. In particular $p<1$. Comparing negative dimensions of $D-sC$ after scaling the entire form gives
$$
               (1-p)S_k(b)\le S_k(b')\le(1+p)S_k(b).
$$
This argument does not require positivity of $C$. For example, if $s'>(1+p)S_k(b)$ then $D(b')-s'C$ is strictly negative on a $k$-dimensional subspace by comparison with $(1+p)(D(b)-s'C/(1+p))$.

The center operator $Q_0=D(b)-sC$ therefore differs from $Q_*=D(b')-S_k(b')C$ by a bounded operator of norm at most
$$
                     e=r+\delta+(s+\delta)p.
$$
Now require counts $k-1,k$ for $Q_0+\gamma I,Q_0-\gamma I$ with some $\gamma>e$. Only its $k$-th eigenvalue can be inside the resulting gap. By min-max all other eigenvalues of $Q_*$ have absolute value at least $\gamma-e$. The $k$-th eigenvalue of $Q_*$ is exactly zero by the index argument.

\newpage

## 16. Slopes from a single trial vector

Take a nonzero integer vector $z$ of length $N$, extend it by zeros, and set $v=z/\|z\|$. Obtain $\rho\ge\|Q_0v\|$ by squaring and rounding the square root upwards. One must include site $N+1$ of the residual; its unnormalized entry is $-s z_N/2$.

For the true normalized kernel vector $g$ of $Q_*$, §15 implies
$$
        \sin\angle(v,g)\le \alpha:=\frac{\rho+e}{\gamma-e}.
$$
Indeed $\|Q_*v\|\le\rho+e$, and the part orthogonal to $g$ is separated by the gap. The difference of the two unit rank-one projections has nonzero eigenvalues $\pm\sin\angle(v,g)$ unless it is zero. Thus any bounded selfadjoint observable with spectrum in $[m,M]$ changes in expectation by at most $(M-m)\alpha$.

Write $w=\langle W\rangle_v$, $c=\langle C\rangle_v$. Since $0\le W\le I$ and $-I\le C\le I$, if $c>2\alpha$ then
$$
       \frac{\max(0,w-\alpha)}{c+2\alpha}
            \ \le\ S_k'(b')\ \le\
                     \frac{w+\alpha}{c-2\alpha}.
$$
Both expectations are rational. This test uses just one trial vector for all $b'$ in the cell; the vector need not have been produced by any particular eigenvalue algorithm. An unjustified swap of branch indices fails the spectral count or the residual test unless the supplied data also meet the actual requirements for the requested index.

\newpage

## 17. Certificate procedure

The supplied **bounds.py** tests the sign of
$$
                        S_k'(b')-S_{k+1}'(b').
$$
It takes separate enclosures from §16 at the two indices and subtracts intervals. A positive lower endpoint suffices for the predicted order. A negative upper endpoint on a positive cell proves failure there. A certified isolated equality in the open domain would also refute the strict inequality, but this routine is not an equality prover.

The program tries $\gamma=1,1/2,\ldots$ down to the bracketing tolerance. A candidate comes from a finite symmetric tridiagonal eigenproblem. It is rounded to a rational root center and an integer vector before any sign certification. In §16 the square-root upper bound on a nonnegative rational $x$ is computed as
$$
    10^{-16}\big(1+\lfloor\sqrt{\lfloor10^{32}x\rfloor}\rfloor\big).
$$
All determinant signs, gap requirements and comparisons are exact. Printed decimals are for orientation only.

The run bisects any unresolved cell, including cells on which the slope enclosures overlap. It returns a hull of the resulting bounds. A subdivision limit, an unresolved pivot or an inadequate vector does not give a mathematical counterexample. Larger sections, higher-precision proposals or smaller root tolerances may be necessary in other ranges. Sections 14–16 justify a successful computation without trusting SciPy, or assuming that the same section size will work for all parameters.

\newpage

## 18. A finite interval theorem and controls

The rational tests above give the strict slope ordering for
$$
       \ell=0,1,2,3,\quad k=1,2,3,\quad 0\le b\le1 .
$$
For physical parameters this covers all $\omega\ge1/2$ for those labels. The result at $b=0$ is for the $b$ derivatives of the spectral extension. The numbers of certified cells in our run were:

| $\ell$ | $k=1$ | $k=2$ | $k=3$ |
|---:|---:|---:|---:|
| 0 | 64 | 177 | 375 |
| 1 | 64 | 128 | 256 |
| 2 | 64 | 128 | 256 |
| 3 | 64 | 128 | 256 |

The default invocation verifies these twelve comparisons. It uses no precomputed lookup table. The smallest lower bound returned in this run was about $0.000137$.

**controls.py** recomputes slopes by a backward recurrence and implicit differentiation at 70 decimal digits. It compares 90 and 140 sites, tests Bessel zeros at $b=0$ and checks inclusion in the half-line enclosures for 24 individual cases. It also exercises wrong indices, incorrect vector data, bad domains and an ambiguous tail. The independent recurrence here is a consistency check, not the source of rigor.

The finite interval theorem and §6 do not establish full coverage even for one of these pairs: the low-frequency onset from the asymptotic argument has no specified numerical value.

\newpage

## 19. A different comparison: transporting closures

There is a natural way to move from one closure to the next using isomonodromic deformation [F, Problem 6.12; G, Problem 1.10]. It might seem to bypass comparing eigenvectors. We show below what it does to the frequency, which explains why it does not immediately settle §1.

Use the system [G, (1.10)] with independent variable $s$. Denote its two dependent variables by $\chi(s)$ and $\alpha(s)$, using $\alpha$ for the signed continuation of the parameter called $a$ there. Set $x=2\chi$ and $y=\alpha/s$. Then
$$
        x'=y(1-x^2)-\ell x/s,\qquad
        y'=-x(1-y^2)+(\ell-1)y/s .
$$
Start at $s_0=s_{\ell,k}(a)$ with $x=0,y=a/s_0$. Advance to the **next** zero $s_1$ of $x$. At a return we take the physical value $a_1=|\alpha(s_1)|$. The sign matters: $\alpha(s_1)$ is negative at the first return. Upon changing the sign of the coefficient of $\cos\theta$ at $\chi=0$ in [G, (1.8)], a shift of $\theta$ by $\pi$ gives the usual positive representative.

We claim that for every such starting point there is a finite regular return, $a_1>a$, and
$$
                          s_1=s_{\ell,k+1}(a_1).
$$
In fact the induced map of positive branches is a real analytic diffeomorphism. The argument only concerns closures and the indicated sign identification, not the action on arbitrary interior components.

\newpage

## 20. A moving barrier

Put $x=\sin u$, $|u|<\pi/2$. Direct differentiation gives
$$
 u''+\frac{u'}s+\sin u\cos u-
              \frac{\ell^2\sin u}{s^2\cos^3 u}=0.
$$
The quantity
$$
        W_*=(su')^2+s^2\sin^2 u-\ell^2\tan^2 u
        \quad\text{satisfies}\quad W_*'=2s\sin^2 u .
$$
Define $G=(s-\ell)^2-W_*$. At $s_0$, one has $W_*=a^2$ and $G_0=G(s_0)>0$ by §5. Also $s_0\cos^2 u>\ell$ initially. The identities
$$
 G'=2(s\cos^2 u-\ell),\qquad
     G+(su')^2=\frac{(s\cos^2 u-\ell)^2}{\cos^2 u}
$$
keep $s\cos^2 u>\ell$ and $G\ge G_0$ throughout the forward evolution. Indeed while the former inequality holds, the latter does too, so the former cannot reach equality inside the coordinate chart.

Neither can the solution escape the chart at finite $s$. We have
$$
             \cos u-\frac{\ell}{s\cos u}\ge\sqrt{G_0}/s .
$$
Thus on each finite interval $\cos u$ stays bounded below by a positive number, and the energy identity bounds $u'$. The first equation in §19 then bounds $y$. This proves forward existence. The argument includes $\ell=0$, for which the singular term alone would have provided no barrier.

\newpage

## 21. Existence of crossings

In time $t=\log s$ the equation of §20 becomes
$$
     u_{tt}+s^2 K u=0,\qquad
   K=\frac{\sin u}{u}\cos u
          \left(1-\frac{\ell^2}{s^2\cos^4u}\right)
$$
with continuous convention at zero. The barrier gives
$$
            s^2 K\ge (2/\pi)s\sqrt{G_0}.
$$
Along any trajectory this is a scalar linear oscillation equation with its coefficient evaluated along that trajectory. It must have infinitely many forward zeros by Sturm comparison. Equivalently, for a solution whose value and derivative never vanish together, the angular speed of the pair $(u_t,u)$ is
$$
                  \frac{u_t^2+s^2 K u^2}{u_t^2+u^2}.
$$
It is bounded below by a positive constant. All zeros are simple by uniqueness. In particular there is a next zero with $u_t<0$.

At each zero $s_i$, $W_*(s_i)=\alpha(s_i)^2$. The integral of $2s\sin^2 u$ between successive zeros is strictly positive, giving $a_1>a$. Transverse crossing and smooth dependence give local analytic dependence of return time on the initial data. That this is still the *first* crossing nearby follows from transversality at both ends and the nonzero minimum of $|x|$ on closed subintervals away from those ends. Reversing the flow locally gives the analytic inverse of the return map between sections. The simultaneous sign change of $x,y$ is a symmetry, so the sign identification is harmless.

\newpage

## 22. Which branch is reached?

By preservation of the conjugacy class of the period map along this deformation [F, Lemma 6.7 and its proof], the return is again an identity map at the same step index. This applies on the regular finite segment proved above. At $x=0$ the usual junction equation is restored, with sign identification as in §19.

By §§4 and 21 the new index is locally constant as a function of $a>0$ along the starting branch, hence constant. To find it let $a\downarrow0$. Then $s_0\to j_{\ell,k}$, the $k$-th positive Bessel zero. Divide the equation for $u$ in §20 by $a$ and linearize at zero. The limit $v$ solves
$$
        v''+s^{-1}v'+(1-\ell^2/s^2)v=0,\qquad
        v(j_{\ell,k})=0,\quad v'(j_{\ell,k})=1/j_{\ell,k}.
$$
It is a nonzero multiple of $J_\ell$. On any fixed compact segment up to and slightly beyond the next zero this convergence holds in $C^1$ by ordinary smooth dependence with moving initial time. Thus $s_1\to j_{\ell,k+1}$ and $a_1\to0$ by the simple-zero argument of §21. This identifies the index as $k+1$ by §5.

Restricted to these graphs the map has nonzero derivative in the graph parameters by the local inverse in §21. It is onto since $a_1\to0$ at the left end and $a_1>a$ at the right. This proves §19. The two endpoints have frequencies $1/a$ and $1/a_1$, so this transport property does not compare the velocities of consecutive closures at the **same** frequency.

\newpage

## 23. Numerical comparisons outside the proof

In **probe.py**, at $\omega=0.7$, a 96-site calculation gives the following amplitudes $A$:

| $\ell$ | first | second | third | fourth |
|---:|---:|---:|---:|---:|
| 0 | 2.052652 | 4.091825 | 6.224225 | 8.386625 |
| 1 | 2.978077 | 5.106618 | 7.270325 | 9.447850 |
| 2 | 3.853992 | 6.067997 | 8.270496 | 10.470020 |
| 3 | 4.701678 | 6.994800 | 9.238051 | 11.462683 |

These agree to the expected displayed accuracy with the available values in [T, Table 1]. Direct integration of the phase at 25 initial values for each amplitude gave a worst displacement residual below $10^{-12}$ in our run. This is a check of signs and scaling, not a test of every phase.

For the third row, first amplitude, integrating §19 and taking absolute values at returns gives successive frequencies about $0.540362$, $0.459258$, $0.407101$, $0.369733$, $0.341196$, consistent with the frequency data of [T, Table 2]. The maximum absolute error in $s$ on comparing the initial and six return points to the corresponding tridiagonal roots was below $10^{-11}$.

At $a=500$ the computed values of $a^2(\partial_a s_{\ell,1}-\partial_a s_{\ell,2})$ for $\ell=0,1,2$ are about $1.996,2.989,3.980$, respectively, compared with the limiting values $2,3,4$. No floating comparison is used to exclude a change of sign at finite amplitude.

\newpage

## 24. Sources and scope

**[B]** V. M. Buchstaber and A. A. Glutsyuk, [On determinants of modified Bessel functions and entire solutions of double confluent Heun equations](https://arxiv.org/abs/1509.01725v4), §3. In particular the gauged differential equation in §2 above is their (3.5).

**[H]** V. M. Buchstaber and A. A. Glutsyuk, [On monodromy eigenfunctions of Heun equations and boundaries of phase-lock areas in a model of overdamped Josephson effect](https://arxiv.org/abs/1609.00244v3), §5.3.

**[F]** Y. Bibilo and A. A. Glutsyuk, [On families of constrictions in model of overdamped Josephson junction and Painlevé 3 equation](https://arxiv.org/abs/2011.07839v5), Theorem 1.4 and §6.

**[G]** A. Glutsyuk, [On germs of constriction curves](https://arxiv.org/abs/2308.04310v1), §§1.1–1.4. **[P]** A. Glutsyuk, [On extended model of Josephson junction](https://arxiv.org/abs/2402.11236v3), (1.9) and discussion near Fig. 1.

**[L]** A. Glutsyuk, [On phase-lock area parquet in a special slow-fast limit](https://arxiv.org/abs/2607.26158v3), Theorem 1.2. **[T]** S. I. Tertychnyi, [On transportation of constrictions](https://arxiv.org/abs/2611.09931v1), Tables 1–2.

The strict velocity ordering in §1 is our proposed question. The limiting results, interval enclosures and branch and transport arguments are offered for review. The graph and transport questions of [F, G] are distinct from this ordering. We make no assertion for junction capacitance, noise or a nonsinusoidal current-phase relation.
