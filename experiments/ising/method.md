# A two-pass calculation for crossed Ising interactions

[Results and reproduction](README.md) · [CPU solver](sweep.cpp) · [Interval replay](enclose.py) · [Representation limits](threshold.md)

## 1. Problem and normalization

Spins σᵢ are ±1. With zero field, use normalized edge factors 1+t σᵢσⱼ for t=tanh J, absorbing inverse temperature into J. If there are N spins, we compute

    Z = 2^(−N) Σ_σ ∏_{edges ij} (1+tᵢⱼ σᵢσⱼ).

To recover the conventional partition function multiply by 2^N ∏ cosh J. All relative error statements survive this rescaling. The geometry is an open square grid with side bonds and two diagonal bonds per cell. Negative weights t are allowed, with |t|<1. These are interacting cells with shared spins. The [independent-square TV guarantee](../planar/weak.md) does not bound the change of this normalizer.

In cyclic order on a cell let x=AC, y=BD, Q=xy. For a scan from top to bottom the labels are

    B  C       old row
    A  D       new row

The cell's diagonal weight is f=(1+r x)(1+s y). The method replaces f by a positive solvable weight g. Define

    J₁=atanh r, J₂=atanh s,
    ℓ = ¼ log[cosh(2(J₁+J₂))/cosh(2(J₁−J₂))],   δ=tanh ℓ,
    c=cosh(ℓ)(1−δrs),   a=(r−δs)/(1−δrs),   b=(s−δr)/(1−δrs).

Then

    g = f exp(−ℓQ) = c (1+a x+b y−ab xy).

Expanding verifies the identity using δ/(1+δ²)=2rs/[(1+r²)(1+s²)]. The sign on the last term allows evaluation by Gaussian contraction. The familiar free-fermion condition predates this work. The equal-coupling special case has ℓ=¼ log cosh(4J₁). This gives ℓ≈2r² when r=s is small. A single present diagonal needs no correction.

### Sharp local statement

Among all positive even four-spin matchgates in the same order, g uniquely minimizes the maximum absolute log error over all spin assignments. Arbitrary side interactions in the competitor are allowed. The optimum error is |ℓ|. This is a local result. It need not minimize the global partition error on a particular graph.

To prove it, let R flip A and C and let E₀ denote uniform expectation on four spins. For an even weight w the matchgate identity is E₀[Q w(σ)w(Rσ)]=0. See the [coefficient calculation](threshold.md#local-identity-and-lower-proof). Put F₊=E₀[1_{Q=1} f(σ)f(Rσ)] and define F₋ likewise. Summing the two parities gives F₊/F₋=exp(4ℓ). If |log(w/f)|≤ε, each parity sum for w lies between exp(−2ε) and exp(2ε) times its value for f. The two sums for w must agree, so ε≥|ℓ|. Equality forces every factor on the larger side to its lower bound and every factor on the smaller side to its upper bound. This gives precisely g, including the zero-error case.

## 2. Correcting the normalizer and bounding the remainder

Use g in each cell without changing side factors. Let G be the corresponding normalized Gibbs law, Z_G its normalizer, and put

    S = Σ_j ℓⱼ Qⱼ,    M = Σ_j |ℓⱼ|,    μ = E_G S.

The exact ratio Z/Z_G equals E_G exp S. Convexity gives the lower bound by Jensen and the upper bound by the chord on [−M,M].

    μ ≤ log Z − log Z_G ≤ log[cosh M+(μ/M)sinh M].

Both endpoints are zero for M=0. These are the sharp bounds given only the range and mean of a real random variable. The log gap is at most M²/2, since the second derivative of log E_G exp(vS) is the variance of S in the tilted distribution, bounded by M². Thus the geometric midpoint has relative error at most exp(M²/4)−1. For equal magnitudes |r|=|s|=1/[4(L−1)] this is below 0.4% for L≥7, since log cosh x≤x²/2 and atanh r≤r/(1−r²). This calculation covers any side couplings, including disorder. It is a sufficient bound, and may be very conservative at fixed r with large L.

The code also takes the smaller of the chord bound and a high-temperature upper bound when applicable. Let Dᵢ be the sum of |ℓⱼ| over cells incident on site i. Let κ be the largest site sum of absolute incident edge weights plus three times each incident |δⱼ|. If κ<1, the upper endpoint is at most μ+Σ Dᵢ²/[2(1−κ)]. See the [heat-bath argument](threshold.md#upper-proof). No mixing assumption is needed for the chord.

## 3. A scan with only pair correlations on the boundary

Store the current boundary's pair moments in the upper triangle of a skew matrix C. Every even moment on an ordered subset T equals Pf(C[T]), the Pfaffian of its principal submatrix. Odd moments vanish. This property holds at initialization with independent fair spins. Forgetting a spin takes a submatrix and inserting a fresh independent spin adds a zero row and column.

One elementary update uses indices i<j. For adjacent indices multiply by 1+a σᵢσⱼ. When j=i+2, set m=i+1. The three incoming spins at i,m,j are A,B,C. Insert a fresh fair D, multiply by 1+a AC+b BD−ab ABCD, then discard B, replacing its position by D. The scalar c from Section 1 is accounted for separately. With eᵢ the coordinate vector, set

    q=Cᵢⱼ,   d=1+a q,   x=C[:,i]+eᵢ,   y=C[:,j]−eⱼ,
    H=y xᵀ−x yᵀ,   U=C+(a/d)H,   C'=P U P.

Here P is identity with Pₘₘ=b in the three-spin update. In the adjacent update use identity. The multiplier of the normalizer is d.

**Proof.** For any even T, the new moment times d is the previous moment on T plus a times the moment on T with i,j toggled. When m is present, multiply the first term by b and the second by −b, by summing over D. To verify the matrix formula, append two indices to C[T] with columns x[T],y[T] and last mutual entry q. Expanding the Pfaffian along the two appended indices gives q Pf(C[T]) plus the directional derivative of that Pfaffian along H[T]. Move the appended indices into their natural positions, after any repeated label. For a repeated label subtract the old row and column from the new ones. The duplicate pair then contributes +1 at i or −1 at j. The permutation sign is (−1) to the power of the number of T indices strictly between i and j plus the indicator of j in T. Thus the appended Pfaffian is the old toggled moment times (−1) to the power of the number strictly between the two indices. Since H has rank at most two, Pf(C[T]+z H[T]) is affine in z. Substituting z=a/d and applying P proves the update.

At the start of a new row introduce its left spin and its first vertical link. Each face update is followed by the new bottom and right links. After the last face discard the last old spin. Each physical factor is used once. The boundary length is L+1.

## 4. All four-spin expectations in one reverse pass

The forward sweep finds log Z_G. We also need μ. Computing it by rerunning the entire calculation for each cell would add a factor of order L². Instead save x,y and, for a face, the row z=U[m,:] viewed as a column. Differentiate the scalar log partition in reverse. The following explains the mixed derivative inside [the code](sweep.cpp).

Let F(C') be the suffix contraction after a particular update and let G be the skew matrix whose upper entries are the derivatives of log F with respect to the corresponding independent entries of C'. Here G denotes a gradient, not a Gibbs law. The suffix as a function of its boundary spins also has Pfaffian moments after normalization. Reverse the order of elementary operations, interchanging B and D in each face, and use the same closure proof. Integrating out a fresh spin and forgetting an old spin are adjoints for the uniform measure. If R is the suffix moment matrix,

    F(C') / F(0) = Σ_T Pf(C'[T]) Pf(R[T]),
    [F(C') / F(0)]² = det(I−C'R).

The first equality is orthogonality of the spin characters. The second is the Pfaffian minor-sum identity, obtained by expanding the Pfaffian of the block matrix with diagonal blocks C', −R and off-diagonal blocks I, −I, then squaring. F is positive at the evaluation point. Consequently

    G=R(I−C'R)^(−1),    D² log F[V,W]=−tr(G V G W)/2.

Here V,W are skew perturbations. In particular a perturbation y xᵀ−x yᵀ contributes first derivative yᵀGx. These identities avoid a separate Hessian matrix.

Pull the gradient through the scaling by setting G₀=P G P. Write v=a/d. The gradient on the previous boundary is G₀ plus three skew updates, with wedge(u,v)=u vᵀ−v uᵀ.

    wedge(v G₀x,eⱼ) − wedge(v G₀y,eᵢ)
        + wedge((v−v² yᵀG₀x)eᵢ,eⱼ).

This follows by differentiating log d + log F(C') with respect to C. At a row change undo the shift, insert zero derivatives for discarded coordinates and drop the derivatives of the independently inserted spin.

For a face let W(a,b)=d F(C') with all surrounding factors fixed. Keep c external and constant during differentiation. The local weight makes W bilinear in a,b. Subscripts denote partial derivatives. Put X=P x, Y=P y, e=eₘ and h=H[m,:] as a column. Then

    W_a/W = q/d + yᵀG₀x/d²,
    W_b/W = eᵀGz,
    W_ab/W = (W_a/W)(W_b/W)
             + [eᵀGh + (XᵀGe)(YᵀGz) − (YᵀGe)(XᵀGz)]/d².

Indeed the two perturbations are wedge(Y,X)/d² and wedge(e,z), with mixed term wedge(e,h)/d². Use the Hessian formula. Finally multiplying the face factor by ABCD permutes the four monomials 1, AC, BD, ABCD. Comparing coefficients in W gives

    E_G[ABCD] = −ab + b(1+a²)W_a/W + a(1+b²)W_b/W
                      − (1+a²)(1+b²)W_ab/W.

No division by a or b is needed, so absent diagonals are allowed. Each update takes O(L²) operations and O(L) recorded numbers. There are O(L²) updates, for O(L⁴) arithmetic and O(L³) storage. These costs describe this implementation, without a claim of asymptotic optimality.

## 5. Numerical interpretation

The C++ code uses double precision. The inequalities control modeling error assuming exact arithmetic. Rounding is not enclosed there. The separate [Arb replay](enclose.py) uses rational or algebraic inputs, ball arithmetic and comparisons of disjoint enclosures. It recomputes the sweep with cyclic boundary indexing and matrix operations. Its guarantees rely on the derivation and on the correctness of the code and library. No formal proof assistant was used.

## 6. A tighter bound from row fluctuations

An interval that is adequate for estimating Z may still overlap a decision threshold. This refinement was developed after seeing the ambiguous cases. It is implemented separately in the homogeneous [interval verifier](enclose.py). It uses pair moments of the four-spin observables. There is no claim that second-order expansion about free fermions is new.

Let Rᵢ be the sum of the Q products in strip i between two consecutive rows. Then

    V = (L−1) ℓ² Σᵢ Var_G(Rᵢ) ≥ Var_G(S)

by Cauchy–Schwarz, with no independence assumption. Write B=M−μ. For B>0,

    log Z ≤ log Z_G + μ + log(1 + V (exp B−1−B)/B²).

Indeed (exp z−1−z)/z² is increasing, by its integral form ∫₀¹(1−s)exp(sz)ds. Apply this bound at z=S−μ and average. If B=0 the first-moment answer is exact. Both lower bounds still use Jensen.

### Computing the variance within one strip

Split the grid immediately above and below the strip's inter-row links. Each half includes the horizontal links in its exposed row. The forward sweep supplies their two normalized boundary covariance matrices X,Y. Reflection gives the bottom half from the same list of prefix states in the homogeneous case. Before gluing the halves, those boundary laws are independent.

List all vertical and diagonal links between the two rows. There are 3L−2. Assign each endpoint its own slot, making copies of a physical spin when necessary. Order the top slots left to right, breaking ties by increasing lower column. Order the bottom slots right to left, breaking ties by decreasing upper column. Chords between paired slots now cross only for the two diagonals of the same cell. In particular chords meeting the same original vertex do not cross. Let C be the skew matrix of boundary moments in this order, with zero cross-half entries and unit pair moments for distinct copies of the same spin. Copying preserves the Pfaffian rule. Two adjacent copies in a minor cancel by row and column subtraction, leaving their mutual entry one. Reversing a boundary also preserves the rule since a reversal and a change of skew sign cancel for every even minor.

Form a skew matrix H with an upper entry t for each vertical pair and u for each diagonal pair, where a=b=u in the homogeneous tilt. For an even subset I of slots, Pf(H[I]) is zero unless the slots comprise whole links. Otherwise it equals the product of selected link weights times a sign for each crossing. Expanding Σ_I Pf(C[I]) Pf(H[I]) therefore contracts exactly the desired inter-row factors. The minus sign on the doubly selected diagonal term is crucial.

Put D=(I−CH)⁻¹ C. Perturb H by a skew matrix Δ on the vertical pairs. By the same squared determinant identity as in Section 4, the relative partition polynomial in Δ is

    Σ_I Pf(D[I]) Pf(Δ[I]).

Both sides square to det(I−DΔ) and have constant coefficient one. Let vⱼ be the vertical spin product in column j. Multiplying a vertical factor by vⱼ changes 1+t vⱼ into t+vⱼ, equivalently a new weight 1/t and external scalar t. Thus the moment of a set of vⱼ is the corresponding principal Pfaffian of

    W = (1−t²) D_vertical + t J,

where J has upper entry one on each vertical pair. Expand in subsets of the requested vertical links to check the identity. Every subset is nested, with positive matching sign, and the expression at t=0 follows by continuity. A face product is vⱼvⱼ₊₁. Two such products use the symmetric difference of their column pairs. Pfaffians of size at most eight therefore give each strip's mean and variance. The verifier checks that the means also agree with the reverse sweep.

This takes O(L⁴) arithmetic for all strips via dense solves of dimension 6L−4 and O(L³) storage with saved rows. These operation counts do not include the dependence of bit complexity on interval precision. The full interval calculation is substantially slower than the double-precision first pass.
