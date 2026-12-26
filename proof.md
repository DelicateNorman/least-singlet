# The least singlet weight at zero mean spin

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)  
Equal proposers. Research notes and partial results for review, 26 December 2026.

## The finite question

Prepare $N=4k$ distinguishable spin-$1/2$ particles independently in pure states with unit Bloch vectors $u_1,\ldots,u_N\in S^2$. Require $\sum_i u_i=0$. Measure the squared total spin. Let $p$ be the probability of obtaining zero, **summed over the entire singlet subspace**. Repetitions of directions are allowed.

For every integer $k\ge3$, is $p$ minimized uniquely up to rotations and permutations by using each vertex of a regular tetrahedron $k$ times? Equivalently, with
$$
 F_k=\sum_{j=0}^k {k\choose j}^2 {2j\choose j},\qquad
 p_k^\triangle=\frac{(2/3)^{2k}(k!)^2 F_k}{(2k+1)!},
$$
is $p\ge p_k^\triangle$ with exactly these equality cases?

This asks about finite preparations. A nonquantitative large-$k$ theorem is not enough to decide it. The exclusion of $k=2$ is essential.

## Partial results for review

1. At four spins the tetrahedron is optimal. At eight spins a polar pair and a doubled equatorial trine beat the doubled tetrahedron by $17/51840$.
2. For **every** $k\ge3$ the tetrahedral preparation is a strict local minimum modulo rotations and permutations. There is no zero Hessian direction on the balanced tangent space other than rotations.
3. For **all sufficiently large** $k$ it is the unique global minimum up to the same symmetries. The proof allows the entire configuration to change with $k$. We obtain a uniform comparison near the tetrahedron and treat nearly collinear arrays separately.

The proof gives no effective threshold for the third statement. The finite question and results here concern products of pure spin states; entangled inputs and mixtures are outside the comparison.

\newpage

# 1. Two exact descriptions of the same measurement

For a pure qubit write $\rho_i=(I+u_i\cdot\sigma)/2$ with the three Pauli matrices. Let $J=\tfrac12\sum_i\sigma^{(i)}$ and $\Pi_0$ project onto the kernel of $J^2$. Then $p=\operatorname{Tr}(\Pi_0\bigotimes_i\rho_i)$. Balance is vanishing mean total spin, which does not imply a sharp spin value.

## Haar projection

The average of $g^{\otimes N}$ over normalized Haar measure of $SU(2)$ is the orthogonal projection onto invariant vectors: it fixes those vectors, has invariant range by translation and is self-adjoint by inversion. This range is the common kernel of the three infinitesimal generators, hence precisely the kernel of their sum of squares. Parametrize $g=sI+i x\cdot\sigma$ by a uniform point $(s,x)$ on the real unit three-sphere. Multiplication preserves this measure. Thus
$$
 p=\mathbb E_{S^3}\prod_{i=1}^N(s+i x\cdot u_i). \tag{1}
$$
This is the coherent-state norm problem in [1] specialized to spin half; it uses the squared norm of the projected product, without normalizing the output vector.

## Pairings

For $N=2m$, replace the point by four independent standard normals. The radius is independent of its direction and its $2m$-th moment is $2^m(m+1)!$. Wick pairing of the linear factors, with **no complex conjugation** between them, gives $1-u_i\cdot u_j$ per pair. Therefore
$$
 p=\frac1{(m+1)!}\sum_{\mathcal M}\prod_{\{i,j\}\in\mathcal M} q_{ij},
 \qquad q_{ij}=\frac{1-u_i\cdot u_j}{2}. \tag{2}
$$
Here $\mathcal M$ runs over unordered perfect pairings of labeled sites. Formula (2) also shows invariance under orthogonal transformations of the Bloch vectors. For the tetrahedron a reflection is equivalent to a rotation followed by a permutation, since the unordered set has an orientation-reversing symmetry.

## A general lower bound

The matrix $H=(q_{ij}/m)$ is symmetric, nonnegative, has zero diagonal and row sums one by balance. It is nonpositive on the orthogonal complement of the all-ones vector by the Gram representation, so has exactly one positive eigenvalue. For sets of size $r\le m$ the internal sum is at most $r(r-1)/m\le r-1$ for $r\ge1$. Larger proper sets have the same cut weight as their complements, hence cut weight at least one. These are sufficient for (1.2) in [Friedland, Theorem 2.2](https://arxiv.org/pdf/1102.2542v2). Thus (2) gives
$$
 p=\frac{m^m}{(m+1)!}\operatorname{haf} H
 \ \ge\ \frac{m^m}{(m+1)!}(1-1/m)^{m(m-1)} .
$$
By Stirling the bound times $N^{3/2}$ tends to $2\sqrt{e/\pi}$, strictly below the tetrahedral limit $3\sqrt{3/\pi}$. It does not resolve the comparison.

\newpage

# 2. Tetrahedral value and a small counterexample

For four balanced directions, equal squared lengths of opposite pair sums give $q_{12}=q_{34}$, $q_{13}=q_{24}$, $q_{14}=q_{23}$. Call the three numbers $r,s,t$. They sum to two. Repeating each direction $k$ times, a pairing with no within-group edge has equal counts on opposite edges, say $a,b,c$ with $a+b+c=k$. There are
$$
 \frac{(k!)^4}{(a!b!c!)^2}
$$
such pairings: partition each group by partner group, then match the designated blocks bijectively. All other pairings have weight zero. With $Z=(2k+1)!\,p$,
$$
 \frac{Z}{(k!)^2}
 = \sum_{a+b+c=k}{k\choose a,b,c}^2 r^{2a}s^{2b}t^{2c}
 = \mathbb E|r e^{i\alpha}+s e^{i\beta}+t e^{i\gamma}|^{2k}. \tag{3}
$$
The phases here are independent uniform angles. At $r=s=t=2/3$ the multinomial square sum is $F_k$ by first choosing $j=b+c$ and summing the squared binomials on that pair.

The last expression in (3) is symmetric and strictly convex in $(r,s,t)$: distinct coefficient vectors give different random sums on a set of positive probability, and $|z|^{2k}$ is strictly convex. Averaging permutations gives unique minimal weights $2/3$ on this three-variable slice. The corresponding Gram matrix is tetrahedral. This proves the full claim at $k=1$, since then every balanced configuration belongs to the slice. For each $k$ it also proves optimality among repetitions of balanced quadruples.

## Why start the conjecture at twelve spins?

At $k=2$ use two opposite poles and two copies of each vertex of an equatorial equilateral triangle. The weights are $1$ for the polar edge, $1/2$ from pole to equator, $3/4$ across equatorial groups, and zero within a group. The polar edge leaves eight equatorial pairings. If the poles match into the equator, the two partners are in the same group in six ordered choices (two residual matchings), and in different groups in 24 choices (two residual matchings). Hence
$$
 p=\frac{8(3/4)^3+60(1/2)^2(3/4)^2}{5!}
 =\frac{63}{640}<\frac8{81}=p_2^\triangle.
$$
We do not assert optimality of this eight-spin competitor.

\newpage

# 3. Local comparison: two types of motion

At the tetrahedral array the differential of the balance constraint on $(S^2)^N$ is onto: a vector perpendicular to every tangent plane would have to be parallel to every vertex. Thus balance cuts out a smooth manifold nearby. The gradient of (2) on the product of spheres is zero, even without balance. Indeed permutation symmetry within each group identifies the site gradients there, and the threefold rotation around its vertex, with the other groups permuted, fixes each such tangent gradient.

Consequently the constrained Hessian is just the restriction of the sphere-product Hessian. Split tangent vectors into the mean displacement of each group and the within-group deviations summing to zero. The latter satisfy the linearized balance condition automatically. There are no cross terms between these two types or between deviations of different groups: average over permutations in one group. For the deviations within a group the quadratic form is a scalar times the sum of squared lengths. Indeed the diagonal blocks are all equal, as are the off-diagonal blocks, the latter symmetric by exchange. Each such symmetric two-dimensional matrix commutes with rotation by $120$ degrees and is scalar. All groups are equivalent.

## Collective displacements

Under collective motion we can work on the balanced four-vector manifold. The Hessian of the last expression in (3) at $(2/3,2/3,2/3)$ is positive definite: the Hessian of $|z|^{2k}$ is positive definite away from zero, and neither the base sum nor a nontrivial first variation vanishes except on a set of phase measure zero. The linear term is constant times the variation of $r+s+t$, which stays fixed.

The differential of the three weights on the balanced manifold has kernel precisely infinitesimal rotations. Indeed zero differential gives stationary Gram matrix. The first three vertices form a basis, and the linear map sending each to its velocity is skew by the Gram conditions. The fourth velocity then agrees by balance. Thus the collective part is positive modulo rotations.

## Splitting one pair

It remains to test an opposite split of two copies of a single vertex $u$ into $u\cos h\pm e\sin h$, for a unit tangent $e$. This curve stays on the spheres and satisfies balance to first order. Its second derivative of the objective is valid for the constrained Hessian because the full sphere gradient vanishes.

\newpage

# 4. Exact splitting coefficient

Use $k\ge2$ and $q=2/3$. Let $Z$ stand for the tetrahedral pairing sum before division by $(2k+1)!$. Use the following sums with fixed labeled sites removed:
$$
\begin{array}{c|l}
 U & \text{two in group 1}\\
 V & \text{one in group 1 and one in group 2}\\
 R & \text{two in group 1 and two in group 2}\\
 T & \text{two in group 1 and one each in groups 2 and 3}.
\end{array}
$$
All surviving nonzero edge weights in a sum equal $q$. Matching one site gives $Z=3kqV$ and $V=q[(k-1)R+2kT]$. In the $U$ sum, $k-2$ edges meet group 1, so $k+1$ edges join two of the other three groups. Counting those edges gives
$$
 3k^2 qT=(k+1)U . \tag{4}
$$

## Coefficient of the squared angle

Split the two chosen group-1 sites as in Section 3. Their mutual weight contributes $h^2+O(h^4)$. Each weight from one of them to another group-1 copy contributes $h^2/4+O(h^4)$. Together the single-edge terms inside that group contribute $kU/2$ to the quadratic coefficient. For an edge to another group the second-order coefficient is $-1/12$, contributing $-kV/2$ in total.

The opposite linear terms for the two sites against an outside direction $u_j$ are $\pm d_j$, $d_j=e\cdot u_j/2$ up to a common sign. Over the three outside directions $\sum d_j=0$ and $\sum d_j^2=1/3$ by the tetrahedral second moment. Pairing the two sites with distinct partners in the same or different groups therefore contributes $-[k(k-1)R-k^2T]/3$. In all, the coefficient of $h^2$ divided by $Z$ is
$$
 C_k=\frac{k(U-V)/2-[k(k-1)R-k^2T]/3}{Z}
 =\frac{(2k+1)U/V-2k}{4k}. \tag{5}
$$
It is zero for $k=2$ and $1/124$ for $k=3$. We next show positivity for every $k\ge3$.

\newpage

# 5. A recurrence gives the sign at every size

For this page use unit weights on edges joining different groups, zero otherwise, writing $U_k,V_k,T_k$ for those sums. The ratio $U_k/V_k$ is unchanged. We have $V_k=(k!)^2 F_k/(3k)$. The sizes in $T_k$ are $(k-2,k-1,k-1,k)$. Matching a specified last-group site gives
$$
 T_k=(k-2)U_{k-1}+2(k-1)V_{k-1}
$$
with the first term omitted at $k=2$. By (4) at unit weight, $G_k=F_k U_k/V_k$ satisfies
$$
 G_k=\frac{3k}{k^2-1}[(k-2)G_{k-1}+2(k-1)F_{k-1}]
 =\frac{3k^2}{2(k^2-1)}(F_k-3F_{k-1}). \tag{6}
$$
The second equality follows by induction from $G_2=12$ using
$$
 n^2 F_n=(10n^2-10n+3)F_{n-1}-9(n-1)^2 F_{n-2}\quad(n\ge2).
$$
For verification set $W_j={n\choose j}^2{2j\choose j}$. Multiply the recurrence residual by $n^2$ and combine equal $j$. The coefficient of $W_j$ becomes
$$
 n^4-(10n^2-10n+3)(n-j)^2+9(n-j)^2(n-j-1)^2 .
$$
Its product with $W_j$ equals $D_{j+1}-D_j$ with $D_j=j^3(3j-4n)W_j$ by the successive-term ratio. Both boundary terms vanish.

## A strict ratio estimate

Equations (5)–(6) give $C_k>0$ exactly when
$F_k/F_{k-1}>b(k)=9k(2k+1)/(2k^2+3k+4)$. At 2 there is equality. The recurrence is increasing in the preceding positive ratio and
$$
 \frac{10k^2+10k+3-9k^2/b(k)}{(k+1)^2}-b(k+1)
 =\frac{24k(k-1)}{(k+1)(2k+1)(2k^2+7k+9)}>0
$$
for $k\ge2$. This proves strict positivity. The balanced Hessian is therefore positive transverse to rotations. A local slice, for instance aligning the first vertex and the plane through the first two distinct vertices, gives strict local minimality modulo rotations. Permutations are discrete.

\newpage

# 6. Ruling out a nearly collinear escape

For a probability measure $\mu=N^{-1}\sum_i\delta_{u_i}$ write
$$
 M=\int u u^\top d\mu(u),\qquad A=I-M,\qquad \int u\,d\mu=0.
$$
The next arguments concern the rescaled probability $N^{3/2}p$. Merely using the fixed-profile saddle expansion of [1, Section 3.2] would leave a gap if $A$ becomes singular.

For a uniformly random measurement axis $e$, independently measure each spin along $e$ and count the positives $K$. Its success probabilities $(1+e\cdot u_i)/2$ sum to $m=N/2$. For a fixed axis let
$$
 D_e=\mathbb P_e(K=m)-\tfrac12[\mathbb P_e(K=m+1)+\mathbb P_e(K=m-1)].
$$
Then $p=\mathbb E_e D_e$. Indeed, in each spin-$j$ irreducible component averaging over axes makes the projection onto any one magnetic weight a scalar of trace one, hence $1/(2j+1)$ times identity if the weight occurs. All spins are integers here. The weights $0,\pm1$ cancel except for spin zero. Multiplicity spaces give identical copies of this argument.

## The integrand is nonnegative

This is a special case of the integer-mean mode property [2]. Here is a proof. Minimize $D_e$ over all Bernoulli parameters with sum $m$ and choose a minimizer with the fewest parameters in $(0,1)$. With the sum of any two such parameters held fixed, the function is symmetric and affine in each variable separately, hence constant plus a coefficient times their product. If the two parameters differed, an interior minimum would require that coefficient to vanish, and one could move to a boundary, impossible. Thus all fractional parameters coincide. This reduces to an integer shift of a binomial with integer mean, or a constant. The ratio of consecutive probabilities gives $D_e\ge0$.

## A pointwise limit suffices

Suppose $M\to M_\infty$ along a sequence, and fix $e$ with $a_e=1-e^\top M_\infty e>0$. The variance $\sigma^2$ of $K$ satisfies $\sigma^2/N\to a_e/4$. Then
$$
 \sigma^3 D_e\to\frac1{2\sqrt{2\pi}}.
$$

\newpage

# 7. Uniform expansion away from degeneracy

To verify the last limit use Fourier inversion on $[-\pi,\pi]$ for the centered count with the multiplier $1-\cos t$. Its characteristic function $\phi$ has
$$
 |\phi(t)|\le e^{-2\sigma^2\sin^2(t/2)},\qquad
 \phi(s/\sigma)\to e^{-s^2/2}.
$$
The first inequality follows by multiplying the Bernoulli moduli. For the second, Taylor expand the centered factors: the sum of absolute third moments is at most $\sigma^2$, so the total third-order remainder tends to zero. Rescale the inversion variable by $\sigma$ and use dominated convergence with bound $C s^2 e^{-2s^2/\pi^2}$. This gives the asserted constant.

If $I-M_\infty$ is singular, then $M_\infty=vv^\top$ for a unit $v$ since $M_\infty$ is positive semidefinite with trace one. By nonnegativity and Fatou,
$$
 \liminf N^{3/2}p\ \ge\ \frac4{\sqrt{2\pi}}\int_{S^2}
        \frac{d\omega(e)}{[1-(e\cdot v)^2]^{3/2}}=\infty ,
$$
where $d\omega$ has total mass one. This argument allows a finite number of outliers or an arbitrarily slow drift toward collinearity.

## Expansion on a compact elliptic region

For $A\ge\eta I$, $\eta>0$, let $m_j(y)=\int(u\cdot y)^j\,d\mu(u)$ and $Y\sim\mathcal N(0,A^{-1})$. The expansion we need is
$$
 \begin{aligned}
 N^{3/2}p&=L(M)+N^{-1}B(\mu)+R_N(\mu)+T_N,\\
 L(M)&=(2\pi)^{3/2}/(\pi^2\sqrt{\det A}),\\
 B(\mu)&=L(M)\,\mathbb E\left[
 \frac{|Y|^4-m_4(Y)}4-2|Y|^2-\frac{m_3(Y)^2}{18}\right].
 \end{aligned} \tag{7}
$$
Here $R_N=O_\eta(N^{-2})$ is a smooth central remainder in the precise sense below. The outer part $T_N$ is exponentially small. It will be important to bound **differences** of both errors, not just their absolute values.

\newpage

# 8. Control of the central remainder

Use coordinates $(s,x)=(1,t)/\sqrt{1+|t|^2}$ on the positive hemisphere in (1), doubling by evenness. The surface element is $(1+|t|^2)^{-2}\,dt$, and $|S^3|=2\pi^2$. For $|t|>1/2$, the product modulus is at most
$$
 \exp\left(-\frac{N\, t^\top A t}{2(1+|t|^2)}\right)\le e^{-N\eta/10}.
$$
This follows by bounding each squared modulus $1-(|t|^2-(u\cdot t)^2)/(1+|t|^2)$ by an exponential. Call the contribution from this region to $N^{3/2}p$ the outer part.

In the central region set $h=N^{-1/2}$, $t=h y$. For the Taylor expansion only, reuse $s$ for a scalar scale parameter. For any centered probability measure the integrand after rescaling, apart from $1/\pi^2$, is the real part of
$$
 D(s,y)= (1+s^2|y|^2)^{-2}\exp\left\{
 \frac{\int[\log(1+i s u\cdot y)-i s u\cdot y]\,d\mu
       -\tfrac12\log(1+s^2|y|^2)}{s^2}\right\}
$$
evaluated at $s=h$, with continuous extension across zero. The real part is even in $s$. The exponential at zero is $e^{-y^\top A y/2}$. Its exponent has linear coefficient $-i m_3(y)/3$ and quadratic coefficient $(|y|^4-m_4(y))/4$. Multiplication by the prefactor gives exactly (7) after integration.

## Directional estimates

On signed measures use $\|\nu\|_*=\sup_{\|f\|_{C^2(S^2)}\le1}|\int f\,d\nu|$. For a segment of centered probability measures $\mu_s$ with $A_s\ge\eta I$ and difference $\nu$ of the endpoints, the central remainder satisfies
$$
 |R_N|\le C N^{-2},\qquad
 |R_N''(\mu_s)[\nu,\nu]|\le C N^{-2}\|\nu\|_*^2. \tag{8}
$$
Its first variation is integration against a function of $u$ with $C^2$ norm at most $C N^{-2}$. At a symmetric measure this function can be chosen invariant under every orthogonal symmetry of that measure. Here and below derivatives in the measure are taken along the segment.

\newpage

# 9. Why the derivative bounds are uniform

For fixed $N$ integrate on the fixed ball $|y|\le1/(2h)$. For $|s|\le h$ the same modulus estimate used for the outer integral gives $|D(s,y)|\le e^{-c_\eta |y|^2}$. The exponent's linear dependence on $\mu$ has kernel
$$
 \ell(s,y,u)=\frac{\log(1+i s u\cdot y)-i s u\cdot y}{s^2}.
$$
For $0\le j\le4$ the $C^2$ norm in $u$ of $\partial_s^j\ell$ is bounded by $C_j(1+|y|)^{2+j}$. Indeed expand the log starting at degree two; after the indicated differentiations the extra series weights grow polynomially while $|s||y|\le1/2$. The deterministic logarithm after division by $s^2$ has the same polynomial bound on its $s$ derivatives. The rational prefactor and its derivatives likewise cost only polynomials.

A first measure variation of $D$ inserts $\ell$ under the integral against the signed measure, and a second inserts the product of two such integrals. These expressions also provide a representative kernel for the first variation, even though only centered probability segments are needed. After up to four $s$ derivatives their bounds are polynomials times $e^{-c_\eta|y|^2}$ and the appropriate powers of $\|\nu\|_*$. For the first kernel one can take up to two derivatives in $u$ under the same type of bound. The real parts are still even in $s$ for real variations.

Taylor's theorem at zero through degree three now bounds all integrated remainders by $C h^4$, with the stated norm factors. Extending the degree-zero and degree-two coefficients to all $y$ costs exponentially small Gaussian tails, also after the variations. This proves (7)–(8). We use $R_N$ for the central integral minus the two full-space coefficients, **excluding** the true outer integral. Orthogonal invariance of the ball and kernels proves the symmetry assertion.

## The leading term

The positive eigenvalues of $A$ sum to two. Thus $L(M)$ has its unique minimum at $M_0=I/3$, with value $L_0=3\sqrt3/\sqrt\pi$. Near this point, writing $D_M=M-M_0$, one has
$$
 L(M)-L_0\ge c\|D_M\|_F^2
$$
by strict positive curvature of $-\log\det A$ on trace-free perturbations (second differential $\operatorname{tr}(A^{-1}D_M A^{-1}D_M)$).

\newpage

# 10. The next term distinguishes the tetrahedron

Write $C_j=\int u^{\otimes j}\,d\mu(u)$ and use the Frobenius norm on tensors. Freeze the Gaussian and the multiplier $L$ in $B$ at $M_0$, calling the resulting expression $B_0(\mu)$. Balance makes every trace of $C_3$ zero. Thus in the Gaussian average of $m_3^2$ only the six cross pairings survive, giving $6(3/2)^3\|C_3\|^2$. The averages of $|Y|^4$ and $m_4$ with this Gaussian are $15(3/2)^2$ and $3(3/2)^2$. Hence
$$
 B_0(\mu)/L_0=-9/4-(9/8)\|C_3\|^2 .
$$

## A defect with a rigid zero set

Let $\mu_*$ be the uniform measure on a regular tetrahedron. With $g(z)=(1-z)(z+1/3)^2$ define
$$
 \begin{aligned}
 D(\mu)&=\iint g(u\cdot v)\,d\mu(u)d\mu(v)\\
 &=2/9+\tfrac13\|D_M\|^2-\|C_3\|^2\ \ge 0 .
 \end{aligned} \tag{9}
$$
The identity uses $\iint(u\cdot v)^j=\|C_j\|^2$ and balance. If $D=0$ any two distinct support points have dot product $-1/3$ by continuity. Dotting the balance equation with each support point then forces its mass to be $1/4$. Thus the measure is tetrahedral, and conversely. In particular $B(\mu_*)/L_0=-5/2$.

## Compactness of competitors

Consider any sequence $N=4k\to\infty$ of balanced arrays with $p\le p_k^\triangle$. Pass to a subsequence of empirical measures converging weakly on the sphere. The limit is balanced. By Sections 6–7 it cannot have singular $A$, since the rescaled tetrahedral values stay bounded. By (7) and minimality of $L_0$, its second moment is $M_0$. Next multiply the rescaled comparison by $N$; the term $N(L-L_0)$ is nonnegative and can be dropped. Continuity of $B$ shows that the limit has $B_0\le B(\mu_*)$. Equation (9) forces it to be tetrahedral. A rotation therefore puts this subsequence in any prescribed weak neighborhood of a fixed $\mu_*$ eventually.

\newpage

# 11. A quantitative alignment estimate

Consider centered measures in a sufficiently small weak neighborhood of $\mu_*$. We show that for some oriented tetrahedron with vertices $v_a$, $1\le a\le4$, assigning each point to a nearest vertex $v_{a(u)}$ gives
$$
 \int |u-v_{a(u)}|^2\,d\mu(u)\le C D,\qquad
 \sum_a |w_a-1/4|\le C\sqrt D , \tag{10}
$$
where $w_a$ is the mass assigned to $a$. Resolve ties by a fixed ordering. This estimate permits points far from every vertex.

Choose four small disjoint open balls around the reference vertices, with separated closures. Each has mass at least $1/8$ in this neighborhood. Sample one anchor $z_a$ independently in each ball from the corresponding conditional measure. The expectation of
$$
 \sum_{a<b}g(z_a\cdot z_b)+\sum_a\int g(z_a\cdot u)\,d\mu(u)
$$
is at most $CD$ by nonnegativity and the mass bounds. Fix anchors satisfying that estimate. Separation gives
$|z_a\cdot z_b+1/3|\le C\sqrt D$ for distinct indices. The linear map taking the first three reference vertices to their anchors has Gram operator $I+O(\sqrt D)$ in orthonormal coordinates, because the reference triple is a fixed basis. Its polar rotation maps these vertices to within $C\sqrt D$ of their anchors; the small balls ensure positive orientation. Inner products with the first three determine the fourth vector with bounded inverse norm. Thus the rotated vertices satisfy $|v_a-z_a|\le C\sqrt D$ for all four.

For ideal vertices,
$$
 \sum_a g(v_a\cdot u)\ge c\min_a |u-v_a|^2 .
$$
Indeed the only zeros are the vertices: having all four inner products $-1/3$ contradicts their zero sum. Near each vertex its own term gives the quadratic bound, and the rest follows by compactness. Since
$\sqrt{g(v\cdot u)}=|u-v|\,|u\cdot v+1/3|/\sqrt2$
is uniformly Lipschitz in $v$, replacing the anchors by the vertices costs at most $CD$ after squaring, integrating and using the anchor bound. This proves the first part of (10).

By balance and Cauchy–Schwarz, $|\sum_a w_a v_a|\le C\sqrt D$. The second part follows by affine independence. Writing $\mu_*$ henceforth for this aligned tetrahedral measure, we obtain $\|\mu-\mu_*\|_*\le C\sqrt D$ by testing against Lipschitz functions of bounded norm. Every fixed moment tensor differs by $O(\sqrt D)$ as well.

\newpage

# 12. Comparing the corrections on the defect scale

Continue in that neighborhood, with the tetrahedron aligned by (10). From (9),
$$
 B_0(\mu)-B_0(\mu_*)=\tfrac98 L_0(D-\|D_M\|^2/3).
$$
The actual $B$ is a smooth function of three independent tensor arguments $M,C_3,C_4$ in this region; freezing the first gives $B_0$. The differential in the first argument at the tetrahedral triple is represented by a scalar matrix. Indeed it is symmetric and invariant under the tetrahedral rotations. In coordinates with vertices the four normalized sign triples of positive sign product, the coordinate half-turns kill the off-diagonals and cyclic permutations equalize the diagonals.

Since $D_M$ has trace zero, the linear term in this argument vanishes at the reference triple. The mean value bound on its differential and the moment estimates in Section 11 give
$$
 |B(\mu)-B_0(\mu)|\le C(\|D_M\|^2+\|D_M\|\sqrt D).
$$
Use $ab\le\epsilon b^2+a^2/(4\epsilon)$ with sufficiently small fixed $\epsilon$ to conclude
$$
 B(\mu)-B(\mu_*)\ \ge\ c D-C\|D_M\|^2,\qquad c>0. \tag{11}
$$

## Central error

Interpolate by the probability segment between $\mu_*$ and $\mu$. The measures are centered throughout and $A$ is uniformly positive by convexity. The first variation kernel $f_N$ of $R_N$ at $\mu_*$ from (8) has equal values at the four vertices and vanishing tangential gradient there, by transitivity and the threefold stabilizers. A sphere geodesic has length at most $\pi/2$ times the chord distance. Thus Taylor's theorem yields
$$
 |f_N(u)-f_N(v_{a(u)})|\le C N^{-2}|u-v_{a(u)}|^2 .
$$
The integral of $f_N(v_{a(u)})$ against $\mu$ is its integral against $\mu_*$ because the four values coincide, even for unequal assigned masses. Using (10) gives an $O(D/N^2)$ bound for the linear variation. The second-order error is bounded by $C N^{-2}\|\mu-\mu_*\|_*^2$ by (8). Together,
$$
 |R_N(\mu)-R_N(\mu_*)|\le C D/N^2. \tag{12}
$$

\newpage

# 13. The outer integral and the global conclusion

The logarithmic interpolation need not be used outside the central region. Work directly with the original product and the cutoff of Section 8, keeping the $N^{3/2}$ factor in $T_N$.

If some assigned group has size different from $k$, then $|w_a-1/4|\ge1/N$ for at least one $a$, and (10) implies $D\ge c/N^2$. The absolute exponential tail estimate at both endpoints therefore gives
$$
 |T_N-T_N^*|\le C D/N^2. \tag{13}
$$

Otherwise match each site to a copy of its assigned vertex. Move every copy to the site on a shortest great-circle arc at constant speed $b_i$ over the unit time interval. By (10), $\sum_i b_i^2\le CND$. The path need not be balanced, but the second moment stays within $C\sqrt D$ of $M_0$: bound the mean displacement by the root mean square and use the Lipschitz bound on $u u^\top$. Thus $A$ stays uniformly positive if the neighborhood is sufficiently small.

The outer integral is invariant under common rotations and permutations. Its derivative at the initial array vanishes in every sphere tangent direction by the stabilizer argument of Section 3. Each differentiated linear factor in (1) is bounded in modulus by $b_i$, and each twice differentiated factor by $b_i^2$. Omitting any one or two factors leaves a product bounded by $C e^{-cN}$ on the outer region: deleting two terms in the modulus exponent of Section 8 costs at most one. The second time derivative of the outer integral is therefore bounded by
$$
 C N^{3/2}e^{-cN}\Big(\sum_i b_i\Big)^2
 \le C N^{7/2}e^{-cN} D .
$$
This proves (13) also in the equal-size case, including arbitrarily small defects.

## Uniform strict comparison

Combine (7), (11)–(13) and the lower bound on $L-L_0$. For all sufficiently large $N$ in the fixed neighborhood,
$$
 N^{3/2}(p-p_k^\triangle)
 \ \ge\ c_1\|M-M_0\|^2+c_2 D/N,\qquad c_1,c_2>0.
$$
Equality of the probabilities requires a tetrahedral array by (9). Any unbounded sequence of nontetrahedral competitors would have a rotated subsequence eventually in this neighborhood by Section 10, a contradiction. This proves eventual global uniqueness. It gives neither a computable cutoff here nor the result for every $k\ge3$.

\newpage

# 14. A check using a different isotropic array

For $N=12m$ use the six signed coordinate axes, $d=2m$ copies apiece. This octahedral array has $M=M_0$ but $C_3=0$. Thus the same leading asymptotics as for the tetrahedron conceal different corrections: $B/L_0$ is $-9/4$ instead of $-5/2$. In particular $N(p_{\rm oct}/p_k^\triangle-1)\to1/4$.

\includegraphics[width=\linewidth]{compare.png}

The dots and squares use exact rational probabilities before display rounding; the dashed lines are limits from (7). The octahedral product in (1) is $\prod_{i=1}^3(s^2+x_i^2)^d$. Put $a_j=(2j-1)!!$ with $a_0=1$. Expanding this product against independent Gaussian coordinates gives
$$
 p_{\rm oct}=\frac{\sum_{\ell=0}^{3d}a_{3d-\ell}[z^\ell]
 \left(\sum_{j=0}^d {d\choose j}a_j z^j\right)^3}
 {2^{3d}(3d+1)!}.
$$
At twelve spins this gives $5/84$, exceeding $496/8505$ by $41/34020$. Comparing isotropic arrays alone does not suffice for the finite problem.

## References and scope

[1] E. R. Livine and S. Speziale, [A new spinfoam vertex for quantum gravity](https://arxiv.org/pdf/0705.0674v2), Sections 3.1–3.3. Their (25)–(26) give the determinant mechanism when fixed spin labels are scaled together. Varying the array, resolving the next term and comparing differences down to zero defect are needed here.

[2] J. N. Darroch, [On the Distribution of the Number of Successes in Independent Trials](https://doi.org/10.1214/aoms/1177703287) (1964). Section 6 proves the particular inequality used here independently.

See the accompanying guide for related work, exact checks and the limits of the numerical searches.
