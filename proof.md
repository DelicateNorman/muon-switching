# Two lines through an intermittent magnetic field

**Can perfect muon-decay spectra identify the switching environment?**  
Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST)  
26 December 2026 / Results for review

### The question

Synchrotron cooling competes with the decay of an ultrarelativistic muon. The daughters retain information about the magnetic field traversed by the muon. If the field along a trajectory switches randomly, does knowing how the spectrum changes between two injection energies determine the field statistics?

We pose the question for **three** distinct cooling strengths with positive, reversible transition rates and equilibrium injection in physical time. The data are two ideal source spectra, separately resolved by injection energy. Equivalently, one can give the two distributions of muon energy at decay. All units and the decay law are known. The aim is exact identification, not conditioning or a data analysis of a particular source.

### What we can prove

- One line is insufficient for three states. We certify continuous families with different magnetic strengths, different switching laws and **exactly the same entire spectrum**. Any different second line identifies each exhibited model against all three-state competitors.
- With only two states, one line always suffices. With any fixed finite number, one suffices generically. Losing identifiability at two injection energies requires an integer condition involving the rates and the field contrasts.
- For each fixed medium even a single injection works except possibly at finitely many energies. We also give a finite test for exact equality at specified energies. For two three-state candidates it uses derivatives only through order 20 per line.

The unresolved part is whether **every** three-state medium is identified by the specified pair, including exceptional parameters. The construction for one line and the exclusions for two are separate results. The examples use a Markov idealization of field intermittency, not a claim that astrophysical sources literally provide monochromatic muon beams.

\newpage

## 1. Transport in physical time and in inverse energy

Use dimensionless energy $E$ and physical time $t$ with the decay coefficient scaled to one. In state $i$ let
$$
 \frac{dE}{dt}=-\frac{E^2}{d_i},\qquad
 \text{decay hazard per unit time}=\frac1E,\qquad
 0<d_1<\cdots<d_n .
$$
Thus smaller $d$ means stronger cooling. At fixed pitch-angle prescription the coefficient $1/d_i$ is proportional to the effective squared magnetic field. This is the continuous-loss, ultrarelativistic scaling model [1,2]. Use it as an ideal law down to $E=0$ with no escape, energy diffusion or other losses.

The field state is an autonomous continuous-time Markov chain with row generator $Q$, positive off-diagonals, rows summing to zero, stationary probabilities $\pi_i$, and detailed balance $\pi_i Q_{ij}=\pi_j Q_{ji}$. Start at energy $1/s$ independently of the state, whose law is $\pi$. Put
$$
 x=1/E,\quad D=\operatorname{diag}(d_i),\quad
 d=D{\bf1},\quad K=D Q,\quad r_i=\pi_i/d_i .
$$
As $dx/dt=1/d_i$, the switching generator per unit $x$ is $K$ and the decay hazard per unit $x$ is $x d_i$. The column $p_s$ of undecayed probabilities satisfies
$$
 p_s'=(K^\top-xD)p_s,\qquad p_s(s)=\pi,\qquad
 S_s(x)={\bf1}^\top p_s(x). \tag{1}
$$
In particular $S_s(x)$ is the probability of reaching inverse energy $x\ge s$ before decay. It tends to zero by comparison with $\exp[-d_1(x^2-s^2)/2]$. The inverse-energy density at decay is $-S_s'$.

It is convenient to use $p_{s,i}=r_i y_{s,i}$. Detailed balance gives
$$
 y_s'=(K-xD)y_s,\qquad y_s(s)=d,\qquad S_s=r^\top y_s .
 \tag{2}
$$
Here $K{\bf1}=0,\ r^\top K=0,\ r^\top d=1$. In particular injection is **not** sampled with weights proportional to $r$. Conversely given such $K,D,r$ with $r_i K_{ij}=r_j K_{ji}$, recover $Q=D^{-1}K$ and $\pi_i=r_i d_i$.

\newpage

## 2. Equivalent observations and the precise problem

Suppose that, rather than the parent energy at decay $U_s$, one measures the exact energy law of the electron-flavor daughter at production, with charges combined, in unpolarized muon decay. In the scaling approximation [1, Eqs. (13), (21)] its energy has the distribution of $Z U_s$, where $Z$ is independent with density
$$
 f(z)=2-6z^2+4z^3,\qquad 0<z<1 .
$$
This is $2(1-z)^2(1+2z)$, with integral one. Every nonnegative integer moment is strictly positive. The daughter moments therefore determine every parent moment. Polynomial approximation on $[0,1/s]$ gives the entire parent law, hence (1); conversely the parent law fixes the daughter law. This is only an injectivity argument. We assume neither a stable numerical unfolding nor a measured source flavor split at a telescope.

**Open problem.** Take $n=3$. If two admissible models in Section 1 have identical laws for each of $s=1,2$, must they have the same $D$ and $Q$? Sorting fixes the state labels. Data for the two injection lines are not mixed. Neither a change in the physical time unit nor an unknown overall scaling of the loss coefficients is allowed.

### Other interpretations

An era of strong cooling, particularly of muons relative to pions, can change both the neutrino spectrum and the flavor ratios [2,3]. Recent calculations for magnetized Seyfert coronae include secondary losses [4]. Our question concerns a transport component of a forward model. It does not infer a coronal magnetization, require a specified proton accelerator, or fit IceCube data.

In the $x$ variable this is absorption from a time-dependent finite chain. In contrast to a common change of clock, the term $K$ is constant and only the killing part has the linear factor $x$. Results on order and ambiguity for other Markov models [5,6] are useful context; we prove the needed facts for (2).

### Analytic continuation

The coefficients in (2) are polynomials. Picard iteration on bounded complex disks, with the successive integrals bounded by an exponential series, gives entire solutions. Equal outputs on an interval coincide as entire functions. Values away from the physical interval are used only as identities, not assigned a probabilistic interpretation.

\newpage

## 3. What a line always fixes

Put $\alpha=-K_{11}$ and $\Delta_i=d_i-d_1$ for $i>1$. One line fixes
$$
 d_1,\quad \alpha,\quad
 \beta=\sum_{i>1}\frac{K_{1i}K_{i1}}{\Delta_i},\quad
 M_1=\sum_i\pi_i d_i .
$$
The first three are the tail coefficients
$$
 \log S_s(x)=-d_1 x^2/2-\alpha x+\beta\log x+O(1).
 \tag{3}
$$
The last is $-S_s'(s)/s$. We give an estimate that does not assume the scalar equation has full order.

For $i>1$ set $z_i=y_{s,i}/y_{s,1}$. All components are positive by cooperative evolution. Then
$$
 z_i'=K_{i1}+(\alpha+K_{ii}-\Delta_i x)z_i+
 \sum_{j>1,j\ne i}K_{ij}z_j-z_i\sum_{j>1}K_{1j}z_j.
$$
For $Z_0=\max_{i>1}z_i$ the upper derivative is bounded by
$C+(C-\Delta_{\min}x)Z_0$ for a constant $C$. A sufficiently large multiple of $1/x$ is an upper barrier on a late half-line (start high enough to dominate the value at its left endpoint). Thus all ratios are $O(x^{-1})$. Subtract $K_{i1}/(\Delta_i x)$; the difference satisfies
$$
 e_i'=-\Delta_i x e_i+O(x^{-1}).
$$
The same barrier argument on the absolute value gives $e_i=O(x^{-2})$. Consequently
$$
 (\log y_{s,1})'=-d_1 x-\alpha+\beta/x+O(x^{-2}).
$$
Integration and $S_s/y_{s,1}\to r_1>0$ prove (3). The proof for $n=1$ just omits the sums. The coefficient $\beta$ describes how switching away and back affects even the slowest survival tail.

In addition the ratios show that $y_s$ approaches the first coordinate direction at infinity. This will restrict which subsets occur in the exceptional condition below.

\newpage

## 4. Two states and two curvatures

**Two states.** Write $d_2=d_1+\Delta$ and $K_{12}=\alpha,\ K_{21}=\gamma$. Then $\gamma=\beta\Delta/\alpha$ by (3). The equilibrium law in physical time has $\pi_2=\alpha d_2/(\gamma d_1+\alpha d_2)$. Hence
$$
 \frac1{M_1-d_1}=\frac1\Delta+\frac{\beta d_1}{\alpha^2(d_1+\Delta)} .
$$
The right side decreases strictly from infinity to zero. Thus one spectrum always identifies an admissible two-state model among two-state models.

**Two curvatures, any number of states.** Use $\langle u,v\rangle_r=\sum r_i u_i v_i$. Set
$$
 M_2=\sum_i\pi_i d_i^2,\qquad
 \mathcal D=-\langle d,Kd\rangle_r
 =\frac12\sum_{ij}\pi_i Q_{ij}(d_i-d_j)^2 .
$$
Differentiating $S_s'=-x\langle d,y_s\rangle_r$ at injection gives
$$
 S_s''(s)=-M_1+s\mathcal D+s^2 M_2. \tag{4}
$$
Thus two distinct positive injection coordinates separate the second moment from the switching term. These are local constraints; higher derivatives are not assumed redundant.

### Calibration check

At one fixed state the survival is $\exp[-d(x^2-s^2)/2]$. Transforming its density back to energy gives $d E^{-3}\exp[-d(E^{-2}-s^2)/2]$, the quadratic-loss case in [1, Eq. (39)] in the units of Section 1. The hazard scales as $x$ rather than a constant per unit $x$; dropping that factor would change the inverse problem substantially.

\newpage

## 5. A shared curve for three distinct fields

We now construct exact ambiguities for $s=1$. Use $d=(6,6+h,6+j)^\top$ and
$$
 K=\begin{pmatrix}
 -3/2 & k & a\\
 b & -b-l & l\\
 c & e & -c-e
 \end{pmatrix},\qquad
 a=3/2-k,\qquad e=\frac{lkc}{ab}.
$$
Assume $0<h<j,\ 0<k<3/2,\ b,c,l>0$. With
$$
 r=\frac{(1,k/b,a/c)^\top}{6+(6+h)k/b+(6+j)a/c}
$$
we have the required normalization and balance. Here $l$ is the variable called s in **box.py**, distinct from the fixed injection coordinate.

Put $B=D-6I$, $A=K+(3/2)I-B$, $u=Ad$, $v=Au$ and $C=v_1/2$ (one-based indices). Impose five scalar equations:
$$
 \begin{aligned}
 v_2&=h d_2,& v_3&=j d_3,& bC&=h u_2,& cC&=j u_3,\\
 M_1&=6+4/5.
 \end{aligned} \tag{5}
$$
The last equation is evaluated after clearing the normalization denominator. Write $t=x-1$ and use the first coordinate vector $e_1$. Then
$$
 y_1(x)=e^{-3(x^2-1)-(3/2)t}\left(d+t u+t^2 C e_1\right) .
 \tag{6}
$$
Here the subscript on $y_1$ specifies the injection. Indeed the vector polynomial has derivative equal to $(A-t B)$ times itself. The constant term is $u$, the linear term condition is $v-Bd=2C e_1$, the quadratic one is $CAe_1=Bu$ and the cubic one uses $Be_1=0$.

In particular the scalar polynomial multiplying the exponential in $S_1$ has constant 1 and linear coefficient $3/2-4/5=7/10$ by (4) and the slope. Its quadratic coefficient is forced as well: $S_1'(0)=0$ by (2). For $P=1+7t/10+Lt^2$ this means $P'(-1)=(3/2)P(-1)$, so $L=1/14$. Therefore all admissible roots of (5) give exactly
$$
 S_1(x)=e^{-3(x^2-1)-(3/2)(x-1)}
 \left[1+\tfrac7{10}(x-1)+\tfrac1{14}(x-1)^2\right]. \tag{7}
$$

\newpage

## 6. Existence of entire families

We give a uniform contraction certificate for (5). The entries below are the centers of the five unknowns $X=(j,k,b,c,l)$; the independent parameter $h$ lies within $10^{-13}$ of the value in the first row.

| Parameter | Family A | Family B |
|:--|--:|--:|
| $h$ center | 0.5 | 1 |
| $j$ | 1.233071778068 | 1.265867419388 |
| $k$ | 0.216569919348 | 0.766100219161 |
| $b$ | 2.669019254754 | 2.174101124639 |
| $c$ | 0.810827466181 | 0.576825635746 |
| $l$ | 2.303597693497 | 5.357941248959 |

Let $F$ be the five left sides minus right sides in (5), using the cleared last equation. The box for $X$ has uniform radius $10^{-9}$ in max norm. For each family take the exact midpoint matrix $P_0$ of the ball inverse of $F_X$ at the center $(h_0,X_0)$. This defines a fixed preconditioner. Ball arithmetic with first derivative series gives on the boxes
$$
 \sup\|I-P_0 F_X(h,X)\|_\infty<0.1,\qquad
 \sup_h\|P_0 F(h,X_0)\|_\infty<5\cdot10^{-10}.
$$
The first norm uses absolute row sums. Thus $X\mapsto X-P_0 F(h,X)$ maps the box into itself and is contractive. Both matrices in the product are nonsingular. For every allowed $h$ there is a unique root in that box, depending analytically on $h$ by the implicit function theorem and local uniqueness. All physical inequalities are strict throughout the boxes. Varying $h$ changes an ordered field strength, so a whole continuum of different models yields (7).

The construction also works for a different single injection $s>0$ by changing the medium: substitute $x/s$ for $x$ in the unit-line solution, scaling $D$ by $s^{-2}$ and $K$ by $s^{-1}$. In (2) also scale $y$ by $s^{-2}$ and $r$ by $s^2$; the physical generator becomes $s Q$. This does not give identical responses at two fixed injections in a common medium.

\newpage

## 7. The second line resolves these examples

Define $H=\sum_i\pi_i(d_i-6)^2$. Since $M_1$ is fixed in (5), $M_2$ varies exactly as $H$. Ball evaluation on the two boxes gives
$$
 H_{\rm A}-H_{\rm B}>0.00003
$$
for any cross-pair. Also on each branch
$$
 \frac{dH}{dh}=H_h-H_X F_X^{-1}F_h<-10^{-5}.
$$
The interval solve uses the derivatives of the same cleared equations; it is not a finite difference of two approximate roots. Hence $M_2$ distinguishes every two points in the union. Equation (4) at $s=1$ shows that $\mathcal D+M_2$ is common because (7) is common. At a different positive $s$ the difference in curvatures is exactly $s(s-1)$ times the difference in $M_2$. In particular the two specified injections distinguish these examples.

### Independent numerical reconstruction

**direct.py** uses the physical probability coordinates of (1), with a different set of equations. At each central $h$, solve for matching the first five nonconstant Taylor coefficients of (7) by high-precision root finding. The recursion for coefficients in powers of $x-s$ is
$$
 p_{-1}=0,\quad p_0=\pi,\quad
 (k+1)p_{k+1}=(K^\top-sD)p_k-Dp_{k-1}.
$$
Check balance again in physical time and compare the recovered output with (7) through order 24. At 70-digit precision the maximum absolute differences in Taylor coefficients were below $2\cdot10^{-66}$. The curvatures at the second injection were approximately
$$
 179.737120952059,\qquad 179.737047102029.
$$
These decimal checks do not prove identity. The exact assertion rests on (5), the box inequalities, and the polynomial solution. The relative difference in the second curvatures is small, illustrating the gap between exact identification and stability.

The boxes have positive rates; none of the ambiguity comes from an unreachable state, repeated field strength or relabeling.

\newpage

## 8. An exact finite equality test

Consider a polynomial system $v'=A(x)v$ with $A$ affine of size $N$ and scalar observation $f=c v$ for a constant nonzero row $c$. Put
$$
 c_0=c,\qquad c_{k+1}=c'_k+c_k A .
$$
The rows have degree at most $k$. Take the maximal independent prefix $c_0,\ldots,c_{r-1}$ over the rational functions. All later rows lie in its span: the span is closed under $b\mapsto b'+bA$ by the first dependence and the product rule.

**Claim.** Unless $f$ is identically zero, its order of vanishing at any point is at most $r(r-1)/2+r-1$.

Indeed let $Y$ be an entire fundamental matrix, invertible everywhere by uniqueness. All $r$-row minors of the prefix have degree at most $r(r-1)/2$, and at least one is nonzero. After right multiplication by $Y$ some minor still has vanishing order at most this bound: otherwise multiplying back by the analytic inverse and expanding minors contradicts the degree bound. The minor is a Wronskian of $r$ scalar outputs. They form a basis of the space of scalar outputs over constants, since the first row dependence supplies an order-$r$ equation on any regular interval. By analytic continuation the dimension bound holds globally.

Any nonzero output may be put into this basis, changing the Wronskian by a nonzero constant. If its zero order is $m\ge r-1$, the determinant vanishes to order at least $m-r+1$. This proves the claim including at possible singularities of a scalar reduction.

### Applying the test

Use the block diagonal system of two candidates and subtract their outputs. With $N=2n$, equality of derivatives of the two curves at the specified injection point through order
$$
 N(N+1)/2-1
$$
including order zero implies exact equality of the curves. For $n=3$ the order is 20. This is a sufficient bound, not claimed minimal. The recurrence in Section 7 computes the tests exactly with algebraic parameters. Together with the balance, normalization, strict inequalities and a nonzero parameter difference these are finite real algebraic constraints for a counterexample.

\newpage

## 9. When scalar curves retain full information

Use $m$ distinct injections for the same model and form the $n$ by $m$ analytic matrix $Y$ with columns $y_s$. Call it full if its $n$ rows are linearly independent **over rational functions**. This makes sense even with a single column. It is stronger than requiring that one trajectory span the state space over constants.

**Theorem.** For a fixed known $n$, a full model is identified by those output curves among all admissible models of that size.

Let $c_k$ be the rows of Section 8 for (2), starting at $r^\top$, and let $O$ stack the first $n$ rows. Its leading determinant coefficient is the determinant of the rows $r^\top(-D)^k$, $0\le k<n$. This is nonzero by the Vandermonde formula and positive entries of $r$. If another model gives the same outputs,
$$
 \widetilde O\widetilde Y=O Y,\qquad
 \widetilde Y=T Y,\qquad T=\widetilde O^{-1} O .
$$
Here the equalities are meromorphic identities; $T$ is invertible over rational functions. Differentiation and fullness give
$$
 T'=(\widetilde K-x\widetilde D)T-T(K-xD),\qquad
 \widetilde r^\top T=r^\top .
 \tag{8}
$$
The first equation precludes a finite pole of $T$: the derivative of a leading pole would have strictly higher order than the right side. Thus $T$ is polynomial.

For its leading matrix $T_k$, (8) forces $\widetilde D T_k=T_kD$. Each column therefore has at most one nonzero entry. If $k>0$, then $\widetilde r^\top T_k=0$, impossible by positivity. Thus $T$ is constant. Invertibility and the sorting of distinct $d_i$ imply $\widetilde D=D$ and $T$ diagonal. The injection conditions $Td=d$ imply $T=I$. Then $K$ and $Q$ agree as well.

This rigidity uses the observation row. A rational change of state variables in a linear differential system need not be constant without the constraints in (8).

\newpage

## 10. An exceptional integer condition

For a nonempty proper subset $I$ of the state indices define
$$
 \chi(I)=\sum_{i\in I,\ j\notin I}
 \frac{K_{ij}K_{ji}}{d_j-d_i}.
$$
Keep the signs of the denominators. We claim that if $m$ distinct injections fail fullness then **some proper $I$ containing 1** satisfies
$$
 \chi(I)\in\{m,m+1,m+2,\ldots\}. \tag{9}
$$

### An invariant space over rational functions

Write $A(x)=K-xD$. The rational rows $a$ with $aY=0$ form a linear space stable under $a\mapsto a'+aA$. Its annihilator $V$ in the rational column space therefore satisfies $v'-Av\in V$ for each $v\in V$, by differentiating $av=0$. If fullness fails then $1\le k=\dim V<n$. For ordinary points the columns of $Y$ take values in this moving space, as is seen by evaluating a rational basis of the annihilating rows away from its poles and rank drops.

Take the exterior product of a rational basis of $V$ and rescale to a polynomial vector $P$ with no common polynomial factor. Write $A^{[k]}$ for the additive action of $A$ on a wedge, summing the results of acting on one factor at a time. The product rule and invariance give
$$
 P'=(K^{[k]}-x D^{[k]})P-g(x)P . \tag{10}
$$
Here $g$ is rational: the contributions of the in-space derivatives are a scalar multiple of the wedge, and rescaling changes only this multiple. It has no finite pole since $P$ never vanishes as a vector, so $g$ is polynomial. Degree comparison bounds its degree by one.

For each injection column $y_s$, $P\wedge y_s=0$ off a finite exceptional set and hence everywhere. This removes any issue with evaluating the rational basis at the injection points. The identity also holds at infinity in the sense of limiting directions.

\newpage

## 11. Reading the integer from the highest coefficients

Write $P=P_L x^L+\cdots$. The leading coefficient is nonzero and decomposable. For example choose a nonzero coordinate minor of $P_L$ and work in the corresponding graph chart: all graph entries are ratios of minors with finite limits, so the limit is again a wedge. Equation (10) makes $P_L$ an eigenvector of $D^{[k]}$.

Its underlying $k$-plane is therefore invariant under $D$. Indeed applying $\exp(tD)$ to all factors scales the wedge, preserving the plane. Since $D$ has distinct diagonal entries, the plane is a coordinate plane, even if some **sums** of entries coincide. Write $P_L=e_I$ after constant scaling, with the indices in increasing order. By Section 3 the limiting direction $e_1$ belongs to that plane, hence $1\in I$.

Put $d_I=\sum_{i\in I}d_i$. The leading equation yields $g(x)=g_0-xd_I$. Now $P\wedge d$ has leading coefficient $e_I\wedge d\ne0$ and vanishes at every injection because $y_s(s)=d$. Thus $L\ge m$. At order $x^L$, the $I$ component gives $g_0=\sum_{i\in I}K_{ii}$. For a single swap $J=I-\{i\}+\{j\}$ the same order gives
$$
 (P_{L-1})_J=\frac{K^{[k]}_{J I}}{d_j-d_i}.
$$
Only swaps couple to $I$ off the diagonal, and their denominators are nonzero. At order $x^{L-1}$ the $I$ component is therefore
$$
 L=\sum_{J\text{ a swap}} K^{[k]}_{I J}(P_{L-1})_J
   =\chi(I).
$$
The two reordering signs from swapping a wedge index cancel. This proves (9).

**Consequences.** For $n=3$ check only $I=\{1\},\{1,2\},\{1,3\}$. For a pair of injections, absence of integers at least two in these three values is sufficient for identification. By Section 9 a nonidentical competing pair would require an exception for **both** models. A simple stronger test valid in any dimension is
$$
 \sum_{i<j}K_{ij}K_{ji}/(d_j-d_i)<m .
$$
It can be conservative. The integer condition is necessary for rank loss, not sufficient for ambiguity.

\newpage

## 12. Genericity and a sharper test for one trajectory

For any fixed $n$ the exceptional sets in (9) have empty interior and measure zero in the ordinary parameter space. Use ordered $d$, positive physical equilibrium probabilities summing to one and positive undirected conductances $\pi_i Q_{ij}$. Each equality to a positive integer is algebraic after clearing denominators and is not an identity: scaling all rates scales $\chi$ quadratically. There are countably many, locally finite since the denominators stay separated locally. Thus one injection generically suffices. This statement concerns all competitors with the same number of states.

### Polynomial line of degree one

Suppose the invariant space in Section 10 has dimension one and $P$ has degree one for just one injection $s>0$. Then $P=e_1(x-s)+c d$ with $c\ne0$, as $P(s)$ is proportional to $d$. Here $g=-\alpha-xd_1$. Put $\Delta_i=d_i-d_1$. For $i>1$ equation (10) at linear order gives $K_{i1}=c\Delta_i d_i$, so $c>0$. At $x=s$ the $i$th equation reads
$$
 \sum_{j>1,\ j\ne i}K_{ij}(d_j-d_i)
 = d_i(c\Delta_i^2+s\Delta_i-\alpha).
$$
The left side is nonnegative at $i=2$ and nonpositive at $i=n$. The factor in parentheses increases strictly with $\Delta_i$. For $n\ge3$ these signs cannot hold together. Thus this type of rank loss requires degree at least two. The examples (6) attain that degree: their polynomial vector has no common zero, since a nonzero homogeneous solution cannot vanish in every coordinate at one point.

For **two** distinct injections, dimension one and degree two are also impossible for $n\ge3$. The leading term is $x^2 e_1$, so for $i>1$ the functions $P_i/d_i$ are linear and agree at both injections, hence are the same polynomial. At an injection $s$,
$$
 \frac{P_i'(s)}{P_i(s)}
 =\frac{(Kd)_i}{d_i}+\alpha-s\Delta_i\qquad(i>1).
$$
The left side agrees for indices 2 and 3, whereas the two right sides cannot agree at two distinct $s$. Rank loss in a plane, or at higher degree, is not ruled out by this argument.

\newpage

## 13. Only finitely many exceptional injection energies per medium

For fixed $K,D$ there is at most one rational invariant plane of the type in Section 10 for any given leading index set $I$. Here we use “plane” for any dimension $k$.

To see this, put the $I$ coordinates first. Near infinity the plane is a graph with bottom coordinates $Z(x)$ times the top coordinates. This rational matrix tends to zero by the limiting coordinate plane. Invariance under $\partial_x-(K-xD)$ gives
$$
 Z'=K_{21}+K_{22}Z-ZK_{11}-ZK_{12}Z
       -x(D_2 Z-ZD_1).
$$
In this paragraph the subscripts on $K$ denote **blocks**. If two such graphs differ, let $x^{-h}W$, $h\ge1$, be the first nonzero term of their difference at infinity. Subtraction forces $D_2W-WD_1=0$ at order $x^{1-h}$. Disjoint diagonal entries imply $W=0$, a contradiction.

For a given $I$ the primitive wedge $P$ is thus unique up to a nonzero constant. The nonzero polynomial vector $P\wedge d$ has at most $\deg P$ common roots. By (9) the number of positive injection coordinates at which a single curve might fail to identify this fixed medium within its size is at most
$$
 \sum_{\substack{1\in I,\ I\ne\{1,\ldots,n\}\\
                  \chi(I)\text{ a positive integer}}}\chi(I) .
$$
This is a bound depending on the medium, not a uniform guarantee for prescribed energies.

### A stronger result for the two example families

The polynomial line (6) has leading index 1 and gives $\chi(\{1\})=2$ by Section 11. For two injections that possibility is excluded by Section 12. The two other cuts have interval bounds in **box.py**. For family A they are both below two. For family B the cut $\{1,2\}$ is strictly between 30 and 31 and $\{1,3\}$ is below one. No eligible plane remains. Thus **any two distinct lines** identify each of these models against all three-state competitors, including those outside the boxes. This is stronger than the curvature separation within the examples.

\newpage

## 14. Checks, scope and open cases

### What would settle the question

The positive direction requires an argument encompassing the integer cases in (9). A counterexample needs unequal ordered triples or unequal physical switching laws in the same units, with identical spectra at **both** injections. One way to certify a counterexample would be to give algebraic parameters and use Section 8 twice. A numerical match at many energies is not an equality certificate.

For three states, both candidate models must fail fullness if they are different. Each would need either
$$
 \chi(\{1\})\in\{3,4,\ldots\}
$$
or a two-index cut containing 1 with value in $\{2,3,\ldots\}$. For the singleton, failure over a line has degree equal to that cut value, and Section 12 disposed of degree two. This condition is not asserted sufficient. The ability to distinguish models at generic injection energies does not eliminate the possibility of a prescribed exceptional pair.

### Reproduction and controls

- **box.py** uses 160-bit working precision in Arb. Each field in **centers.json** is an integer in units of $10^{-12}$. A first-order coefficient in a separate formal variable for each of the six inputs gives the corresponding derivative column. Applying the same calculation to the whole input box encloses the Jacobian. The preconditioned residual is evaluated at the five-variable center with $h$ still ranging across its interval.
- **direct.py** uses a different basis, the probability recurrence and 70-digit floating arithmetic. Its outputs are consistency checks, not interval enclosures.
- **reject.py** tests 28 changes, including swapping the two centers (they have different $h$ ranges), replacing single coefficients and malformed data.

The results apply to the ideal loss and decay model, with no stochastic reacceleration or state-dependent polarization. A daughter's spectrum is taken before flavor mixing, detector response and any merging of sources. These assumptions are meant to test exact information loss in the transport itself. They are not a model of the full observing pipeline.

\newpage

## 15. Sources

1. P. Lipari, M. Lusignoli and D. Meloni, [Flavor composition and energy spectrum of astrophysical neutrinos](https://doi.org/10.1103/PhysRevD.75.123005), [preprint](https://arxiv.org/abs/0704.0718v1) (2007). See the parent energy at decay, the daughter distributions in Eqs. (13), (20)–(21), and continuous losses in Eqs. (37)–(40). We take zero polarization and the quadratic loss law.
2. T. Kashti and E. Waxman, [Astrophysical Neutrinos: Flavor Ratios Depend on Energy](https://doi.org/10.1103/PhysRevLett.95.181101), [preprint](https://arxiv.org/abs/astro-ph/0507599v4) (2005), on electromagnetic losses of secondaries and energy-dependent flavor signatures.
3. S. Hümmer, M. Maltoni, W. Winter and C. Yaguna, [Energy dependent neutrino flavor ratios from cosmic accelerators on the Hillas plot](https://doi.org/10.1016/j.astropartphys.2010.07.003), [preprint](https://arxiv.org/abs/1007.0006v3). Transport, cooling and source classification.
4. J. M. Sanchez Zaballa et al., [Neutrinos from magnetized Seyfert coronae: Probing magnetic reconnection with IceCube](https://arxiv.org/abs/2612.39446v1) (2026), on a coronal source model and IceCube comparison accounting for pion and muon cooling.
5. H. Albrecher and M. Bladt, [Inhomogeneous phase-type distributions and heavy tails](https://doi.org/10.1017/jpr.2019.60), [preprint](https://arxiv.org/abs/1812.04139v2). See the time-dependent absorption framework; simple time scaling is not imposed in (1).
6. T. Rydén, [On identifiability and order of continuous-time aggregated Markov chains, Markov-modulated Poisson processes, and phase-type distributions](https://doi.org/10.1017/S0021900200100087) (1996). Background on observability of Markov models, not a result invoked for the varying diagonal killing here.

The reversible switching model, the specified injection pair and the identification problem are posed here. We found no resolution in our screen. Our theorems and box certificates are submitted for review. Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST) share proposer credit equally, including guidance and computing resources. See the guide for software and workflow.
