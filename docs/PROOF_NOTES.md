# Compositions of PPT diagonal orthogonal covariant maps

## Results

Let \(p_i=\sqrt{A_{ii}D_{ii}}\), and let \(G=AD\) be the population matrix of a composition. In dimensions four **and five**, the entrywise inequality \(G_{ij}\ge 2p_i p_j\) implies entanglement breaking, for arbitrary complex PPT DOC inputs. The same proof works through six active indices. In every dimension a sufficient coefficient is \(5/2\). A separate theorem proves entanglement breaking through six active indices whenever both population matrices satisfy \(A_{ij}A_{ji}\ge A_{ii}A_{jj}\) and \(D_{ij}D_{ji}\ge D_{ii}D_{jj}\), even if a diagonal entry of \(G\) violates the coefficient-two condition. Both unitary projections of this latter class are separable in **all** dimensions.

For arbitrary inputs, damping the output coherences by \(d/[2(d-1)]\) gives a factor-width-two TCP decomposition. This constant is optimal for that decomposition class. A nonnegative Gram matrix of coordinate weights gives a further undamped certificate. In dimension four its search, with the external gauge fixed, is a semidefinite feasibility problem. An exact example certifies the square of a non-EB extreme PPT ray with two complex rank-two coherence blocks.

An explicit non-EB extreme DOC4 ray has an EB square outside Theorem 6 for every coordinate-weight matrix and every diagonal gauge. Sixteen Gaussian-rational product twirls give its TCP decomposition. The same failure occurs for a rational TP square, an unequal rational TP pair of non-EB channels, an infinite family of squares and a connected five-site square. In higher dimensions diagonal two works through eight coordinates when one pair is real after diagonal phases, and through ten when both are. For arbitrary complex inputs the seven-site coefficient improves to \(31/14\), and Section 11 lowers the sufficient coefficient in every fixed larger size. An explicit 24-coordinate example strictly requires a coupled-core diagonal greater than 2. Sections 10–12 give the proofs and the adversarial search.

The full deterministic DOC4 conjecture remains unresolved in this work. Section 8 gives an exact reduction to pairs of extreme rays and necessary properties of any remaining exception. Section 9 gives the finite numerical search and its negative controls.

## 1. Conventions, filtering and the witness cone

We use the output-first Choi convention. Write \(X^0=X-\operatorname{Diag}(\operatorname{diag}X)\). The population matrix \(A\) is real and the Hermitian matrices \(B,C\) share its diagonal. The DOC action is
\[
 \Phi(X)=\operatorname{Diag}(A\,\operatorname{diag}X)+B^0\odot X+C^0\odot X^T .
\]
The Choi matrix has central block \(B\) on the span of \(|ii\rangle\), and blocks \(\left(\begin{smallmatrix}A_{ij}&C_{ij}\\\bar C_{ij}&A_{ji}\end{smallmatrix}\right)\) on \((|ij\rangle,|ji\rangle)\). Partial transpose exchanges \(B,C\). Thus PPT is exactly entrywise nonnegative \(A\), positive semidefinite \(B,C\), and \(A_{ij}A_{ji}\ge\max(|B_{ij}|^2,|C_{ij}|^2)\). On the two coherences \(X_{ij},X_{ji}\) the map acts by \(\left(\begin{smallmatrix}b&c\\\bar c&\bar b\end{smallmatrix}\right)\). Multiplication of these two-by-two matrices gives, off the diagonal,
\[
 H_{ij}=B_{ij}E_{ij}+C_{ij}\bar F_{ij},\qquad
 K_{ij}=B_{ij}F_{ij}+C_{ij}\bar E_{ij}.
\]
The diagonal sector acts by \(G=AD\), and \(H_{ii}=K_{ii}=G_{ii}\). We reserve \(S_H,S_K\) for the two Schur sums *before* this diagonal replacement. Composition preserves PPT since both \(\Phi\Psi\) and \(\Phi(\Psi T)\) are completely positive. These identifications and the TCP–EB equivalence are due to Singh and Nechita. [Primary source](https://doi.org/10.22331/q-2021-08-09-519)

A TCP atom from vectors \(u,v\) has population \(|u|^2(|v|^2)^T\), and coherence matrices \(hh^*,kk^*\) with \(h=u\odot v,\ k=u\odot\bar v\). Equivalently, prescribe nonnegative vectors \(s,t\) and \(h,k\) with \(|h_i|^2=|k_i|^2=s_it_i\). When \(s_it_i>0\), choose phases of \(u_i,v_i\) to be the half-sum and half-difference of the phases of \(h_i,k_i\), with magnitudes \(\sqrt{s_i},\sqrt{t_i}\). Zeros impose no phase requirement. The resulting atom has population \(st^T\). Any nonnegative population residual with vanishing off-diagonal coherences is TCP by the basis products \(|ij\rangle\langle ij|\), including \(i=j\).

For diagonal filters with vectors \(l,r\), the map \({\rm Ad}_l\Phi{\rm Ad}_r\) has population \(\operatorname{Diag}(|l|^2)A\operatorname{Diag}(|r|^2)\) and coherence blocks obtained from \(B,C\) by diagonal congruences with \(l\odot r,\ l\odot\bar r\), respectively. This follows on each matrix unit. The Choi action is local congruence by \(l\otimes r\), in diagonal-operator notation. Invertible filters and their inverses preserve DOC, PPT and EB. Middle filters in a pair cancel. In particular, on positive diagonals choose the squared moduli of the three successive filters as \(1/p_i,\sqrt{D_{ii}/A_{ii}},1/p_i\), using the inverse middle filter on the inner map. Both new population diagonals equal one and the new product has entries \(G_{ij}/(p_i p_j)\). If \(p_i=0\), positivity forces both Schur sums to vanish in row and column \(i\). Restrict both inputs to the active indices. Paths through excluded indices contribute only extra nonnegative population in the active square. All entries with at least one excluded endpoint are classical. In applying a lower bound on the *full* \(G\) one can equivalently retain these extra populations after normalizing the active coordinates.

**Trace-preserving reduction.** Let \(c_j=\sum_i A_{ij}\) and \(e_j=\sum_i(AD)_{ij}\). For positive \(c,e\), the pair
\[
 \Phi\,{\rm Ad}_{c^{-1/2}},\qquad {\rm Ad}_{c^{1/2}}\Psi\,{\rm Ad}_{e^{-1/2}}
\]
is trace preserving by column sums. Its composition is \(\Phi\Psi\,{\rm Ad}_{e^{-1/2}}\). Adding \(\epsilon J\) to each population matrix and \(\epsilon I\) to each corresponding coherence matrix approximates a singular pair by positive-column pairs. All PPT inequalities persist. The finite-dimensional separable cone is closed by compactness of normalized product projectors. This proves equivalence of the all-pairs TP and general-map assertions in the *same dimension*. A non-EB pair stays non-EB for sufficiently small perturbations. For a square, positive \(A\) has a strictly positive left Perron eigenvector \(w\) with eigenvalue \(\rho\). The population similarity \(\rho^{-1}\operatorname{Diag}(w)A\operatorname{Diag}(w)^{-1}\) yields a TP single factor, and its square is externally filtered from the original square. The same perturbation handles boundary squares. These are algebraic filters for algebraic inputs. Column normalization of each factor in isolation has no middle-cancellation guarantee.

An LDOI witness has real population coefficients \(X\) and Hermitian coherences \(Y,Z\), with common diagonal. Its product expectation is
\[
 \sum_{ij}X_{ij}|u_i|^2|v_j|^2+
 (u\odot v)^*Y^0(u\odot v)+(u\odot\bar v)^*Z^0(u\odot\bar v).
\]
There are two complex \(d\)-vectors. For fixed \(v\) this is positivity of a \(d\)-dimensional Hermitian form in \(u\). The separating-hyperplane theorem and averaging any separator over all \(2^d\) simultaneous diagonal signs give the exact LDOI dual. Every summand of the average is block positive, and the expectation on an invariant target is preserved. A strict trace gap allows addition of a sufficiently small rational \(\epsilon I\) for strictly positive expectation on all nonzero products.

## 2. Edge certificates and a sharp attenuation theorem

Write \(m_{ij}=\max(|H_{ij}|,|K_{ij}|)\) for \(i\ne j\). A two-site triple with vertex populations \(x,y\) and directed populations \(z,w\) is TCP exactly when all four are nonnegative and \(xy,zw\ge m^2\). Necessity follows by positivity and partial transpose. Here is a constructive converse. For \(m>0\) spend \(x,m^2/x,z,m^2/z\) and leave the surplus classical. These four numbers form a rank-one population square. Fix the magnitude of the two desired coherences to be \(m\) in each atom. Independently choose the two edge phases to have means \(H_{ij}/m,K_{ij}/m\). Any point of the unit disk is a convex combination of two antipodal phases. Section 1 lifts each of the four phase choices to one atom. At \(m=0\) the triple is classical.

Define the real comparison matrix
\[
 M_{ii}=G_{ii},\qquad M_{ij}=-m_{ij}\quad(i\ne j).
\]
For a PPT triple, \(M\succeq0\) is necessary and sufficient for a TCP decomposition with coherent support of size at most two per atom. Indeed, on each irreducible component of \(M\), a minimum-eigenvalue eigenvector can be taken positive. Replacing a real minimizer by its entrywise absolute value lowers the Rayleigh quotient, and the eigenvector equation propagates a zero along every nonzero edge. For such a positive vector \(v\), charge vertex \(i\) the amount \(m_{ij}v_j/v_i\) on edge \(ij\). The charges sum to at most \(G_{ii}\), have edge product \(m_{ij}^2\), and the directed populations satisfy \(G_{ij}G_{ji}\ge m_{ij}^2\) by PPT. Apply the two-site construction. Conversely, group any width-two atoms by their coherent edge, retaining unused population classically. Cauchy–Schwarz makes each corresponding two-by-two comparison block positive semidefinite, including after cancellations within the group. Their sum and the diagonal surplus give \(M\succeq0\). This is the common-budget version of the factor-width mechanism used by Singh–Nechita and Nechita–Park. [Singh–Nechita](https://arxiv.org/abs/2011.03809), [Nechita–Park, Proposition 6.2](https://doi.org/10.1007/s00023-025-01558-y)

**Theorem 1.** For \(d\ge2\), keep all populations and multiply both off-diagonal coherence sectors by \(\eta_d=d/(2(d-1))\). The result is universally TCP of factor width two. No larger uniform multiplier works for factor width two in that dimension.

**Proof.** Set \(r_{ij}=A_{ij}D_{ji}\), \(b_{ij}=\max(|B_{ij}|,|C_{ij}|)\), \(e_{ij}=\max(|E_{ij}|,|F_{ij}|)\). Positivity of the central blocks and both cross-bounds give
\[
 m_{ij}\le2b_{ij}e_{ij},\qquad
 b_{ij}e_{ij}\le p_ip_j,\quad b_{ij}e_{ij}\le\sqrt{r_{ij}r_{ji}}.
\]
Give edge \(ij\) vertex budgets \(r_{ij}+p_i^2/(d-1)\) and \(r_{ji}+p_j^2/(d-1)\). Their geometric mean is at least \(\sqrt{r_{ij}r_{ji}}+p_ip_j/(d-1)\), by the identity \((a^2+c^2)(b^2+d^2)-(ab+cd)^2=(ad-bc)^2\). Thus it dominates \(\eta_d m_{ij}\). Vertex budgets sum to \(G_{ii}\), and the original directed budgets suffice by PPT. For sharpness take all six input matrices equal to \(J\). Then \(G=dJ\) and every \(m_{ij}=2\). On the constant vector the attenuated comparison matrix has eigenvalue \(d-2(d-1)\eta\). This changes sign at the asserted value. In this example the undamped composition itself is separable. ∎

For an individual PPT triple on the positive-diagonal support, the exact maximum width-two multiplier in \([0,1]\) is \(\min(1,1/\rho(T))\), where \(T_{ii}=0\), \(T_{ij}=m_{ij}/\sqrt{G_{ii}G_{jj}}\) for \(i\ne j\), and \(1/0=+\infty\). Congruence of the comparison matrix gives \(I-\eta T\). Its lowest eigenvalue is \(1-\eta\rho(T)\) since \(T\) is symmetric and nonnegative. Zero diagonal rows have no coherence by PPT.

In particular the universal half-coherence result also follows immediately by averaging the two outputs where the outer factor retains only \(B^0\) or only \(C^0\), with the original common diagonal in both factors. Each is PPT and its composition with the DOC input is EB by Nechita–Park. Theorem 1 strengthens this inference for every finite \(d\). For undamped atoms there is another quick sufficient test. Write \(b'_{ij}=\min(|B_{ij}|,|C_{ij}|)\), \(e'_{ij}=\min(|E_{ij}|,|F_{ij}|)\). Rearrangement gives \(m_{ij}\le b_{ij}e_{ij}+b'_{ij}e'_{ij}\). If \(\operatorname{Diag}(p_i^2)\) with off-diagonals \(-b'_{ij}e'_{ij}\) is positive semidefinite, add the positive edge blocks with diagonals \(r_{ij},r_{ji}\) and off-diagonal \(-b_{ij}e_{ij}\). Reducing off-diagonal magnitudes preserves positivity of a symmetric comparison matrix by the absolute-value Rayleigh argument. This proves the undamped criterion, including all cases with \(b'_{ij}e'_{ij}=0\) on every edge.

## 3. Simultaneous Gram decompositions of the two Schur sums

Use unit input diagonals on the active indices. For nonunit diagonals undo the filters of Section 1. A *coupled Gram representation* of two matrices is a pair of random vectors \(h,k\) with those Gram expectations and \(|h_i|=|k_i|\) in each realization. A representation with constant second moment \(c\) on each coordinate produces off-diagonal coherences at population cost \(cJ\). Indeed use the atom with \(s_i=|h_i|^2,t_i=1\). The same observation works if the two represented matrices have prescribed off-diagonals and diagonal \(c\).

**Lemma 2.** On any set of at most three coordinates of a complex correlation matrix \(B\), one can sample a centered vector \(b\) with \(\mathbb E bb^*=B\) and \(|b_i|=1\) on that set.

**Proof.** At an extreme correlation matrix of rank \(r\), write \(B=VV^*\) with unit rows and full column rank. Every Hermitian \(r\)-square \(T\) with \(\operatorname{diag}(VTV^*)=0\) gives a two-sided perturbation by \(V(I\pm\epsilon T)V^*\). Thus \(r^2\le n\) for \(n\) coordinates. On up to three coordinates all extremes have rank one, so the compressed matrix is a finite mixture of phase-vector Grams. To extend this distribution, let \(V_I\) denote the selected rows and \(z_I\) the drawn phases. Almost surely \(z_I\) lies in \(\operatorname{ran}V_I\), by testing its covariance on the orthogonal complement. Set \(\xi=V_I^\dagger z_I+\xi_\perp\), where \(\xi_\perp\) is independent and centered with covariance the orthogonal projector onto \(\ker V_I\). Random signs in an orthonormal basis suffice. Center \(z_I\) by an independent common sign before extension. The covariance of \(\xi\) is the identity, \(V_I\xi=z_I\), and \(b=V\xi\) has all required properties. ∎

**Theorem 3.** With \(n\le6\) active coordinates, \(S_H,S_K\) have a coupled Gram representation of diagonal 2. In all dimensions their off-diagonals have such a representation of diagonal
\[
 c_r=2+\frac{2(r-1)^2}{(2r-1)^2}\le\frac52,\qquad r=\lfloor\sqrt n\rfloor
\]
for \(n\ge1\). Diagonal 2 also works in arbitrary dimension when one can partition the coordinates into \(I,J\) such that \(B,C\) have modulus-one Gram samplers on \(I\) and \(E,F\) have modulus-one Gram samplers on \(J\). In particular a fully toroidal pair in one factor suffices.

**Proof.** Sample four independent centered Gram vectors \(b,c,e,f\) for the four input correlations. For each coordinate define
\[
 h_i=b_i e_i+c_i\bar f_i,\qquad k_i=b_i f_i+c_i\bar e_i .
\]
Independence and centering give \(\mathbb E hh^*=S_H\), \(\mathbb E kk^*=S_K\). The mixed scalar terms cancel in
\[
 |h_i|^2-|k_i|^2=(|b_i|^2-|c_i|^2)(|e_i|^2-|f_i|^2).       \tag{1}
\]
Take \(I,J\) each of size at most three when \(n\le6\), and use Lemma 2 independently for the relevant factors. The right side is zero coordinatewise. More generally the stated matching hypothesis gives the same conclusion. Means on either subset may always be centered by a common independent sign.

For the dimension-free estimate, first decompose each correlation into extremes as in Lemma 2. The joint average can use independent choices of these four extreme matrices because both Schur sums are bilinear in the two factors. This step only constructs a Gram representation of the Schur sums. Population inequalities are applied to the original matrices. For each extreme matrix embed its unit Gram rows in \(\mathbb C^r\), and multiply by \(\sqrt r\) times a uniform complex unit vector. Take independent draws for the four matrices. The squared modulus \(X\) of a single output coordinate has survival probability \((1-t/r)^{r-1}\) on \(0\le t\le r\) for \(r>1\). For example the squared moduli of a uniform complex unit vector are uniform on the simplex. To see this, start from independent standard complex Gaussians, which give independent exponential squared moduli before normalization. The change to radius and simplex coordinates has a Jacobian depending only on the radius. Cutting the simplex by the first-coordinate constraint gives the displayed polynomial. At \(r=1\) the modulus is constant.

For independent copies \(X,Y\), the exact polynomial integral gives
\[
 \mathbb E\min(X,Y)=\int_0^r(1-t/r)^{2r-2}\,dt=\frac{r}{2r-1},\qquad
 \mathbb E|X-Y|=\frac{2(r-1)}{2r-1}.
\]
Consequently (1) and independence of the two input groups give
\(\mathbb E\max(|h_i|^2,|k_i|^2)=2+\tfrac12(\mathbb E|X-Y|)^2=c_r\).
Conditionally on \(h,k\), set \(M_i=\max(|h_i|,|k_i|)\). Choose two independent phases at each coordinate so the complex numbers of modulus \(M_i\) have respective means \(h_i,k_i\), independently across coordinates. Two antipodal phases per mean suffice, with the zero case assigned zero. This preserves both off-diagonal Gram expectations and equalizes every pair of moduli. Compact support and the finite-dimensional convex-hull theorem turn the expectation into a finite TCP decomposition. All constants above follow from the polynomial antiderivative. For algebraic inputs finite atom existence is a real-closed-field statement with polynomial equalities and inequalities, so finite algebraic atoms exist as well. The concrete certificates in Section 7 give directly checkable data. ∎

**Corollary 4.** If \(G_{ij}\ge c p_ip_j\) for all active \(i,j\), the unattenuated composition is EB, with \(c=2\) through six active coordinates or under the matching hypothesis, and \(c=c_r\) in any dimension. More generally \(G_{ij}\ge c p_i p_j w_i/w_j\) for any single positive vector \(w\) suffices. Use the atoms of Theorem 3 with external reciprocal scalings on the two population vectors and add the nonnegative classical residual. Only the off-diagonal Schur coherences are prescribed. For \(n=0\) the product is classical. The value 2 is sharp for a *uniform Gram-core diagonal* representing the unscaled Schur coherences because four correlations equal to \(J\) give off-diagonals 2, forcing diagonal at least 2 by a principal minor whenever \(n\ge2\). This establishes sharpness of that construction. The improved diagonals of Theorem 9 may be substituted in this corollary and in Theorem 6.

Márquez González's sufficient coefficient is \(2\lfloor\sqrt d\rfloor\), with a rank refinement for the normalized output Schur sums. At \(d=4\), the certificate in Section 7 has \(G_{ii}=43/16,\ G_{ij}=21/8\) for \(i\ne j\), and Schur-sum rank greater than one. It passes Corollary 4 and misses both the universal and rank-refined conditions of that paper. One may still take the minimum with its rank-sensitive coefficient. [Márquez González, Theorem 1 and Corollary 2](https://arxiv.org/abs/2609.32979)

The coefficient-two conclusion also holds in every dimension when one input pair itself has any coupled Gram representation, for example \(C=PBP^*\) or \(C=P\bar B P^*\) for a diagonal unitary \(P\). Take that coupled sampler and multiply its second vector by an independent common sign. This preserves its Gram and moduli and makes the two cross covariances vanish. With the other input group independent, the covariance and modulus arguments in (1) still apply. For either unitary projection alone, an ordinary Gram sample of \(S_H\) or \(S_K\) and a copy with independent centered coordinate phases give a diagonal-two core in every dimension.

**An undamped one-sector refinement.** Suppose the outer coherence pair is coupled and the input diagonals are one. Use \(h_i=b_i e_i,\ k_i=c_i\bar e_i\) with \(e\) independent of the coupled \(b,c\). This realizes \(B\odot E,C\odot\bar E\) with a single unit of diagonal. Give its population the gauge \(w_i/w_j\). The remaining coherences have maximum magnitude \(t_{ij}=\max(|B_{ij}|,|C_{ij}|)|F_{ij}|\). The return budgets \(r_{ij},r_{ji}\) from Section 2 have product at least \(t_{ij}^2\). Thus it suffices that \(G_{ij}-w_i/w_j\ge0\) off the diagonal and that its product with the reverse residual is at least \(t_{ij}^2\). In particular, \(G_{ij}\ge(1+t_{ij})w_i/w_j\) off the diagonal suffices, with **no additional diagonal hypothesis**. Interchange \(E,F\) by transposing the input to obtain the complementary choice. For the direct projection alone the same argument always works, with \(h_i=b_i e_i\), a separately dephased companion, and residual magnitude \(|C_{ij}F_{ij}|\). The proof for the flipped projection exchanges the inner sectors.

## 4. Reciprocal population products and deficient diagonal entries

**Theorem 5.** Suppose, on the positive active coordinates,
\[
 A_{ij}A_{ji}\ge A_{ii}A_{jj},\qquad
 D_{ij}D_{ji}\ge D_{ii}D_{jj}\qquad (i\ne j).              \tag{2}
\]
Then the product is EB when \(n\le6\), or in any dimension when Theorem 3 supplies a diagonal-two coupled core. Without either restriction both projections \((G,H)\) and \((G,K)\) are PCP in every dimension.

**Proof.** Work on the active compression in unit diagonals. Intermediate paths outside it can be added back at the end. For every directed simple cycle with vertex set \(S\), cyclic successor \(\pi\), and length \(\ell\ge2\), AM–GM within each entry gives
\[
 \prod_{i\in S}G_{i,\pi(i)}
 \ \ge\ \ell^\ell
 \left(\prod_{i,k\in S}A_{ik}\prod_{k,i\in S}D_{k,\pi(i)}\right)^{1/\ell}
 \ \ge\ \ell^\ell .
\]
The last two products each consist of the diagonal and reciprocal pairs. Thus directed weights \(G_{ij}/2\), \(i\ne j\), have no cycle of product below one. Fix a root. The minimum product \(w_i\) of the weights of paths from \(i\) to the root is positive and attained on a simple path, allowing the empty path. Appending paths gives \(G_{ij}\ge2w_i/w_j\) off the diagonal. This argument does not impose a bound on a self-loop.

Put \(u_{ij}=A_{ij}D_{ji}\) for \(i\ne j\). Then \(u_{ij}u_{ji}\ge1\) and \(G_{ii}=1+\sum_{j\ne i}u_{ij}\). If all \(G_{ii}\ge2\), Corollary 4 applies. Otherwise there is a unique deficient vertex \(s\), since for each \(j\ne s\), \(u_{sj}<1\) implies \(u_{js}>1\). A single active index is classical, so assume there is an edge. Let \(S_0=\sum_{j\ne s}u_{sj}\in(0,1)\) and set
\[
 \lambda_s=\frac{2S_0}{1+S_0},\qquad \lambda_j=1\ (j\ne s).
\]
Multiply both Gram vectors in the coupled core coordinatewise by \(\lambda_i\), using population factors \(\lambda_i w_i\) and \(\lambda_i/w_i\) on the original atoms. The core spends \(2\lambda_i\lambda_jw_i/w_j\) and realizes \(\lambda_i\lambda_j(H_{ij},K_{ij})\). Only incident edges at \(s\) have residual coherence. Its modulus is bounded by \(m=2(1-\lambda_s)\). Spend directed populations \(mw_s/w_j,mw_j/w_s\) per incident edge. Total edge-plus-core cost fits the off-diagonal bounds just proved.

Write \(y_j=G_{jj}-2\ge 1/u_{sj}-1>0\). For edge \(sj\) spend \(y_j\) at the leaf and \(m^2/y_j\) at the center. Since \(\sum_j 1/y_j\le\sum_j u_{sj}/(1-u_{sj})\le S_0/(1-S_0)\), the center cost fits by the exact identity
\[
 1+S_0-2\lambda_s^2-
 4(1-\lambda_s)^2\,\frac{S_0}{1-S_0}
 =\frac{(1-S_0)^2}{1+S_0}\ge0 .
\]
The two-site and classical constructions finish the proof. For either projection use a single ordinary Gram vector of the PSD matrix \(S_H\) or \(S_K\) of diagonal 2. A second vector of the same moduli with independent centered coordinate phases realizes a diagonal companion. The entire cycle and star construction applies unchanged. Transposition exchanges the unitary projections. ∎

This covers both factors attaining the full diagonal Cauchy bound on every pair, including low-rank saturated faces with arbitrarily asymmetric reciprocal entries. Condition (2) is weaker than requiring rank one. Saturation of the PPT *cross*-bound alone allows \(|B_{ij}|^2<A_{ii}A_{jj}\), which is the principal distinction for the remaining search.

## 5. Completely positive coordinate weights

**Theorem 6.** In unit diagonals suppose Theorem 3 gives a core of diagonal \(c\). Let \(L=\sum_a l_a l_a^T\) be classically completely positive with \(l_a\ge0\), let \(w>0\), and set
\[
 U_{ij}=G_{ij}-cL_{ij}w_i/w_j,\qquad t_{ij}=|1-L_{ij}|m_{ij}\quad(i\ne j).
\]
The following tests suffice for EB.

1. \(U_{ij}\ge0\) and \(U_{ij}U_{ji}\ge t_{ij}^2\) off the diagonal.
2. The real matrix with diagonal \(G_{ii}-cL_{ii}\) and off-diagonals \(-t_{ij}\) is positive semidefinite.

**Proof.** For each \(l_a\) use one copy of the core with both coherent random vectors multiplied coordinatewise by \(l_a\), and scale the two population factors as in Theorem 5. The total population is \(cL_{ij}w_i/w_j\) and the off-diagonal coherences are \(L_{ij}(H_{ij},K_{ij})\). The common diagonal of the residual is \(U_{ii}\). The two tests are precisely the budgets needed in the constructive sufficiency proof for width two in Section 2. This gives the desired decomposition. ∎

For \(d=4\), \(\mathcal{CP}_4=\mathcal{DNN}_4\) makes the search over \(L\) exact *within this construction*. Use variable upper bounds \(t_{ij}\ge \pm(1-L_{ij})m_{ij}\), test 2 above, and impose the two-by-two PSD constraints with diagonals \(U_{ij},U_{ji}\) and off-diagonal \(t_{ij}\). Together with symmetric \(L\succeq0,L\ge0\) these constraints are affine LMIs at fixed \(w,c\). Increasing any \(t_{ij}\) cannot help feasibility since reducing off-diagonal magnitudes of the comparison matrix preserves PSD. Thus there is no loss in the upper-bound formulation. Choosing \(L=0\) gives the ordinary width-two test and \(L=J\) gives the uniform core. A one-vertex defect uses \(L=\lambda\lambda^T\). Vectors \(l_a\) may also select overlapping subsets. On dimension five the same certificate is valid with actual CP weights. An exact obstruction to replacing that condition by DNN is given below. [Britz–Laurent, discussion of CP cones](https://arxiv.org/abs/2512.06551)

**An adjoint class in dimension four.** The adjoint triple is \((A^T,\bar B,C)\). If \(C_{ij}=\zeta_i\bar\zeta_j\bar B_{ij}\), \(|\zeta_i|=1\), the product with the adjoint on the right has \(G=AA^T\), \(H_{ij}=2|B_{ij}|^2\), \(K_{ij}=\zeta_i\bar\zeta_j H_{ij}\) off the diagonal. Its actual \(H\) is PSD by CP, real, and entrywise nonnegative, hence CP in dimension four. Write \(H=\sum v_a v_a^T\) with \(v_a\ge0\). Use atoms with population \(v_av_a^T\) and coherence vectors \(v_a,\zeta\odot v_a\). PPT and symmetry give \(G_{ij}\ge H_{ij}\), so the remaining population is classical. The same argument holds in every dimension where this particular \(H\) is CP.

## 6. Local support classes

If each connected component of the union of the nonzero off-diagonal supports of \(H,K\) has size at most three, the composition is EB. On one such set \(S\), the principal restrictions of the two factors are PPT maps on \(M_{|S|}\). Their product has the desired coherences and population \(A_{SS}D_{SS}\), entrywise dominated by \(G_{SS}\). Apply the dimension-three PPT composition theorem and add all missing population classically, inside and between components. In particular any inactive index suffices in dimension four. [Chen–Yang–Tang](https://arxiv.org/abs/1807.03636)

There is also an all-dimensional input-side class. If any one of \(B,C,E,F\) is a sum of positive rank-one matrices supported on at most two coordinates, the composition is EB. To see this first take \(B\) of that form. The central CP block of the outer map is a sum of diagonal Kraus operators supported on pairs. The remaining CP blocks have Kraus operators supported on a single pair, interchanging its two basis labels. For any such Kraus operator supported on \(S\times S\), compress the middle output of the inner PPT map to \(S\). On the input columns in \(S\) the compressed Choi matrix is a PPT two-qubit matrix, hence separable. Input columns outside \(S\) supply only basis populations, by the DOC support pattern. Postcomposition with this individual Kraus operator thus gives a separable Choi matrix. Summing proves the claim. For \(C\), insert two middle transposes, which exchange the coherence blocks of the outer factor and leave the other factor DOC and PPT. Taking adjoints exchanges the order of the inputs and preserves EB. This proves the other two cases. [Two-by-two PPT separability](https://doi.org/10.1016/S0375-9601(96)00706-2)

## 7. Exact positive certificates and a negative control

The files in \(\texttt{certificates/}\) encode Gaussian rationals as pairs of rational strings. Their SHA-256 list is checked before mathematical evaluation. Five individual examples and a separate integer search ledger exercise the criteria above.

**Asymmetric, complex, deficient diagonal.** Let \(B=E=J,\ C=F=VV^*\) for
\[
 V=\begin{pmatrix}1&0\\0&1\\3/5&4/5\\3/5&4i/5\end{pmatrix},\qquad
 A=\begin{pmatrix}1&1&1&1\\1&1&2&1/2\\1&1/2&1&2\\1&2&1/2&1\end{pmatrix}.
\]
Let \(D\) equal \(A\) except that \(D_{1j}=4,\ D_{j1}=1/4\) for \(j=2,3,4\), using one-based matrix indices. Both factors are PPT on the reciprocal boundary. Neither is EB. On the last three coordinates the pair projection has coherence \(J_3\) and the cyclic population with \(2,1/2\). For a PCP decomposition of this pair, rank one forces the coherent vector of every nonzero term to be a multiple of the constant vector. Write its coordinate magnitudes as \(|u_i|=\sqrt{|h_i|}t_i,\ |v_i|=\sqrt{|h_i|}/t_i\). The three cyclic entries of size \(1/2\) have sum at least \(3\sum |h_i|^2=3\) by AM–GM on the three ratios in each term. Their actual sum is \(3/2\). Extra purely classical terms only increase population. The same argument applies to both inputs.

The correlation \(VV^*\) is nontoroidal. A Hermitian two-square orthogonal to the four row projectors has both diagonals zero from the first two rows, then both parts of its off-diagonal zero from the other two. The rank-two Gram is therefore extreme by the two-sided face argument of Lemma 2 and cannot be a mixture of rank-one correlations. The product population is
\[
 G=\begin{pmatrix}7/4&15/2&15/2&15/2\\15/8&7&33/4&9\\
 15/8&9&7&33/4\\15/8&33/4&9&7\end{pmatrix}.
\]
In particular \(G_{11}=7/4<2\). To reproduce the finite certificate choose independent uniform signs \(\sigma,\tau,\alpha,\beta\) and set \(c=\alpha V(1,i\sigma)^T,\ f=\beta V(1,\tau)^T,\ b=e=\mathbf 1\). The first three coordinates of \(c\) and the last coordinate of \(f\) have modulus one. Equation (1) applies. Use \(w=(2,1,1,1)\), \(\lambda=(6/7,1,1,1)\) and the 16 equiprobable atoms of Section 4. For each edge \(1j\) use vertex budgets \(1/28,16/7\) and directed budgets \(4/7,1/7\). Both products equal \(4/49\), and both residual coherences have modulus at most \(2/7\). The stored classical residual, all 16 atoms and their sum are verified entry by entry. The TP filters of Section 1 are checked on this example. [Exact ledger](../certificates/asymmetric-complex-4.json)

**Strict improvement of the classical mixing bound.** Take \(A=D=B=E=(I+3J)/4\) and \(C=F=(I+3zz^*)/4\), \(z=(1,-1,i,-i)^T\). The central blocks are positive definite, the PPT cross-bounds hold, and multiplying the population matrices gives the values in Section 3. The exact rank test on \(S_H\) gives rank at least two, which forces the prior rank-sensitive common coefficient to be four. [Exact mixing certificate](../certificates/mixing-4.json)

**Full-support extreme inputs below the uniform bound.** Put \(u=99/101,\ v=20/101,\ w=40/401,\ z=399/401\), take the four Gram rows
\[
 (1,0),\ (u,v),\ (u,iv),\ (w,z),
\]
set \(B=VV^*, C=P\bar B P^*, P=\operatorname{Diag}(1,1,1,i)\), and take a unit-diagonal \(A\). In lexicographic upper-triangle order choose its six positive entries \(u,u,w,1,uw+vz,1/5\). Each reverse entry is \(|B_{ij}|^2/A_{ij}\). Thus both cross-bounds are equalities on all six edges. The exact face calculation in Section 8 has nullity one. The input is PPT and non-EB. Indeed, on the leading triple equality throughout
\[
 |B_{ij}|\le\sum_a |h_{ia}h_{ja}|\le\sqrt{A_{ij}A_{ji}}
\]
forces every contributing atom on an edge to have the phase of \(B_{ij}\). An atom nonzero at all three vertices would force \(B_{12}B_{23}B_{31}\) to have phase zero, whereas it has nonzero imaginary part. The restriction would consequently have width at most two. Its comparison quadratic form on the constant vector is \(3-2\sum_{i<j\le3}|B_{ij}|<0\), since just the first two moduli sum to \(198/101\).

For the square, \(G_{14}G_{41}=336597591401316772/677703902935181701<1\). Even an external gauge cannot give a uniform coefficient of one here. Theorem 6 succeeds with \(L=(1,1,1,0)(1,1,1,0)^T\), \(w_i=1\), and rational upper bounds \(2(1-L_{ij})|B_{ij}|^2\). The exact verifier checks both directed residuals, all principal minors and the input face nullity. [Exact extreme-ray certificate](../certificates/extreme-selector-4.json)

**Five-dimensional Horn control.** Let \(X=I+\tfrac35 A(C_5)\) and \(Y=J-2 A(C_5)\), with \(A(C_5)\) the undirected adjacency matrix. \(X\) is DNN, checked by all principal minors, but \(\langle Y,X\rangle=5-6=-1\). To see copositivity of \(Y\), maximize \(\sum_{ij\in E,\ i<j}x_ix_j\) on the nonnegative unit simplex. Whenever two nonadjacent coordinates are positive, redistribute their combined mass to whichever has greater neighbor sum. The objective cannot decrease, and the support shrinks. On a clique of a triangle-free graph the objective is at most \(1/4\). Hence \(x^TYx\ge0\). In particular \(X\notin\mathcal{CP}_5\). The PPT triple \((X,X,X)\) is entangled. Equality in the two inequalities of the preceding paragraph would force \(X_{ij}=\sum_a|h_{ia}h_{ja}|\) on all pairs, giving a nonnegative Gram factorization. The same conclusion follows from the explicit product witness in Section 9. This tests a single state. Its square or any other composition requires its own analysis. [Exact Horn certificate](../certificates/horn-control-5.json)

**Two five-dimensional TP channels.** Use the same \(X\) as the population of the outer map, before multiplying its triple by \(5/11\). In the inner map take population diagonal 1, directed cycle entries \(3/2\), reverse entries \(6/25\), and all other entries zero, before multiplying its triple by \(50/137\). For each of the four unscaled coherence blocks take a different diagonal unitary conjugate of \(X\). The file lists all phases as Gaussian rationals. Both factors are TP since the respective unscaled column sums are \(11/5,137/50\). Both are PPT since the active cross-products equal \(9/25\). Both are non-EB. Any atom with three common nonzero coordinates would put population on a nonedge of the triangle-free cycle. The pair comparison quadratic form on the constant vector equals \(5-2(5)(3/5)=-1\) before normalization, excluding width two. The product has diagonal \(511/250\) before scaling. Every active output coherence has magnitude at most \(18/25\), and the directed populations there are at least \(3/5+6/25=21/25\). Spend \(18/25\) at both endpoints and in both directions of each cycle edge. Each vertex is charged \(36/25<511/250\). The stored five edge blocks and classical residual include both TP normalization factors. [Exact five-cycle channels](../certificates/five-cycle-channels.json)

**924 exact integer pairs.** An independent nearest-integer construction starts from each discovery record. It rounds real and imaginary coherence entries at scale 10,000, sets the common input diagonals to \(10{,}000+d\), rounds directed populations upwards, and increases a reverse population if needed for the cross-bound. All matrices are stored in the certificate, making regeneration of the floating inputs unnecessary for verification. The diagonal increment can change Gram ranks and boundary equalities. The sharp-face examples above handle those claims exactly.

For a real symmetric integer matrix \(M\), positivity is equivalent to nonnegativity of all coefficients of \(\det(xI+M)\). A negative eigenvalue would give a positive root, whereas a monic polynomial with nonnegative coefficients is positive on the positive axis. Realifying the Hermitian inputs gives the same test for their positivity. The verifier checks these characteristic polynomials with FLINT, the two input cross-bounds on every edge, and the integer product coherences. For width two it rounds \(m_{ij}\) **upwards** to an integer in the comparison test. For a coordinate-weight certificate it checks the rank-one nonnegative Gram weights, rational gauge, residual comparison polynomial and both exact directed budgets. For all 66 additional cases the comparison matrix remains indefinite even with every \(m_{ij}\) rounded *down*. A negative test vector can be replaced by its absolute values, so the true comparison matrix is also indefinite. Thus these 66 compositions genuinely need coherent support larger than two. All 924 matrix pairs are distinct as stored.

| Dimension | Exact PPT pairs | Width-two certificates | Additional coordinate-weight certificates | Certified EB |
|---|---:|---:|---:|---:|
| 4 | 438 | 413 | 25 | 438/438 |
| 5 | 486 | 445 | 41 | 486/486 |

The population and coherence units in each integer input coincide. The core cost is therefore multiplied by the product of the two input diagonal units. These conclusions refer to the stored integer matrices. [Integer matrices and exact certificates](../certificates/integer-neighbors.json)

## 8. Exact reduction of the outstanding problem

**Proposition 7.** It suffices, and is necessary, to test pairs generating extreme rays of the PPT DOC cone. For any nonzero PPT triple the following linear test characterizes such a ray exactly, including simultaneous ties and zero patterns.

Use a real infinitesimal population matrix \(a\) with \(a_{ij}=0\) at zero populations. Write \(b=V T V^*, c=U S U^*\), with \(V,U\) bases of the ranges of \(B,C\) and \(T,S\) arbitrary Hermitian matrices. Impose their common diagonal with \(a\). For each unordered pair impose
\[
 \begin{pmatrix}a_{ij}&h_{ij}\\\bar h_{ij}&a_{ji}\end{pmatrix}
 \ker\begin{pmatrix}A_{ij}&q_{ij}\\\bar q_{ij}&A_{ji}\end{pmatrix}=0
 \quad\text{for both }(q,h)=(B,b),(C,c).
\]
The solution space has real dimension one precisely on extreme rays.

**Proof.** For any PSD matrix \(M\), a Hermitian direction \(N\) allows \(M\pm\epsilon N\succeq0\) for some \(\epsilon>0\) exactly when \(\ker M\subseteq\ker N\). Necessity follows by testing kernel vectors and the equality case of positivity. Sufficiency follows from positive definiteness on the range and finite dimension. Apply this to the finitely many central and edge blocks and impose the diagonal equalities. The radial direction always belongs to this space. A second independent direction splits the ray, and any nonproportional cone splitting gives such a direction. The slice \(\sum A_{ij}=1\) is compact since the populations and both PSD blocks are bounded by their diagonals. It is the convex hull of its extreme points. Bilinearity of composition and convexity of TCP prove the reduction. A violating arbitrary pair would have at least one violating extreme constituent pair. ∎

The following restrictions further narrow that test in dimension four.

- Both input diagonals must be fully active and the union of output coherence supports must connect all four vertices, by Section 6. Each of the four input coherence matrices must fail width two. The output comparison matrix must have a negative eigenvalue.
- Each nonclassical extreme input has minimal populations on every edge. A positive one-way edge with zero reverse has both coherences zero and splits off a classical atom. Two positive populations with strict slack in both cross-bounds also admit removal of a small classical atom. Thus every active edge saturates at least one bound, and edges with both coherences zero have both populations zero. Equating the two coherence moduli on all edges would omit part of this boundary.
- A remaining pair must violate (2) on at least one edge of at least one factor. The uniform mixing criterion, including its external gauges, and all feasible CP coordinate-weight certificates exclude additional pairs.
- In a dense extreme input let \(s\) edges have a single tight block and \(t\) have both tight, \(s+t=6\). With \(d\) active coordinates one necessarily has \(r_B^2+r_C^2\le 1+d+s+3t\). Indeed on a rank-one nonzero edge block a two-sided direction is a real multiple of that block. A singly tight edge imposes one real phase constraint on the coherent perturbation, after which the two population perturbations are determined. A doubly tight edge imposes reality of both ratios and equality of the ratios, hence at most three constraints. The common diagonal contributes at most \(d\) constraints. If \(z\) edges vanish in both directions, adding \(4z\) on the right accounts for the two complex zeros on each such edge. Nullity, rather than this rank count alone, is the exact test. For all six edges singly tight in \(d=4\) the rank-square sum is at most 11.

These reductions specify where an extreme-pair proof or refutation still has to act. They give neither an EB equivalence for the coordinate-weight test nor evidence that every extreme pair outside a listed simpler class is entangled.

## 9. Counterexample search

The primary Britz–Laurent benchmark uses three cyclic asymmetric population matrices, five real Gram matrices, and 45 same-population unordered pairs. Their footnote also reports unequal-population tests. Their level limits differ for full LDOI and projected hierarchies. The search here uses independent complex Gram pairs, dense full-rank factors, ranks one and two, simultaneous modulus saturation with conjugate phases, near-rank-one rows, one-way zero patterns, blocks, stars, and four- or five-cycles. The five-cycle family includes edge magnitude \(3/5\). The six pair constructions are independent sampling, a square, Hilbert–Schmidt adjoint, input transpose, joint basis permutation, and local diagonal phases. The optimized descendants vary the two factors independently, including descendants initialized at a square. [Britz–Laurent, implementation and Appendix](https://arxiv.org/abs/2512.06551)

For \(t\) copies of the input register the numerical variables are complex moments \(L_{ij;a,b}\) with \(|a|=|b|=t\) and Hermitian identification \(L_{ji;b,a}=\overline{L_{ij;a,b}}\). For each \(s=0,\ldots,t\) form the partial-transpose moment block indexed by \((i,a,b)\) with \(|a|=t-s, |b|=s\). Its entry against \((j,c,e)\) is \(L_{ij;a+e,b+c}\). The LDOI character is \(e_i-a+b\) modulo two. For CLDUI keep the full integer character. Only equal-character entries survive. LDUI is tested by exchanging \(H,K\) under partial transpose and applying the CLDUI model. This gives both PCP projections. The marginal at \((i,k;j,l)\) is
\[
 \sum_{|\alpha|=t-1}\binom{t-1}{\alpha}L_{ij;\alpha+e_k,\alpha+e_l}.
\]
Each solve enforces all cuts and the trace-one marginal. The independent tests reconstruct these moments from nonreal product vectors, inspect every cut and compare block sizes against the primary source. The largest complex LDOI blocks at levels \(2,3,4\) are \(10,28,58\) in dimension four and \(13,45,99\) in dimension five. [Reduced moment implementation](../src/docppt/dps.py)

The initial scan contains \(432+480=912\) seeded pairs. Twelve additional L-BFGS-B records maximize the realignment trace norm over pair orientations and the relative phases of the inner flipped sector. The absolute realignment upper test is \(\|G\|_*+2\sum_{i<j} m_{ij}\le\sum G_{ij}\) for separable outputs. Indeed the realigned matrix consists of \(G\) and pair blocks with singular values \(|H_{ij}|+|K_{ij}|\) and \(\big||H_{ij}|-|K_{ij}|\big|\). Independent tests compare that expression with a direct realignment. The largest numerical ratios are 0.947769 or less in dimension four and 0.946808 or less in dimension five. The normalized comparison matrix had minimum eigenvalue below \(-10^{-8}\) on 25/438 and 41/486 records respectively. These are candidates to test beyond width two.

A second search optimizes an indecomposable-witness candidate family on cycle supports. Give each nonedge both directed population coefficients 1 and put 1 on each vertex diagonal. On each cycle edge put a single unit-modulus negative phase coefficient in either coherence sector. For a product vector put \(x_i=|u_i v_i|\). Each nonedge contributes at least \(2x_i x_j\) by AM–GM, and each cycle edge contributes at least \(-2x_i x_j\). Section 7's triangle-free inequality proves block positivity for every such exact phase choice. Taking all the negative coefficients in the direct sector detects the Horn control with exact expectation \(-1\). For discovery, choose the sector and phase adverse to the current product, then alternate linear objectives over the two full PPT input cones with diagonals one and \(0\le A_{ij},D_{ij}\le6\). The bounds define the numerical search region. Twelve starts, five sweeps apiece, led to 120 factor SDPs, of which CLARABEL reported 101 optimal and 19 optimal_inaccurate. The minimum updated objective was approximately 2.0 in dimension four and 3.0 in dimension five. [Alternating search and final factors](search/alternating.jsonl)

Each of the 924 original or gradient records was tested in all three symmetry settings at level two. Higher levels use a family-stratified sample plus **every** negative-comparison and gradient record. Counts include repeated tests at different levels. All 3,295 main SCS runs returned optimal. The maximum absolute marginal residual was below \(1.35\times10^{-7}\), and the lowest evaluated block eigenvalue exceeded \(-6.49\times10^{-7}\). A feasibility status and its floating residuals are numerical screening results. The exact EB results in Section 7 use separate integer data.

| Dimension and model | Level 2 | Level 3 | Level 4 |
|---|---:|---:|---:|
| 4, full LDOI | 438 | 38 | 34 |
| 4, CLDUI projection | 438 | 34 | 34 |
| 4, LDUI projection | 438 | 34 | 34 |
| 5, full LDOI | 486 | 56 | 51 |
| 5, CLDUI projection | 486 | 53 | 51 |
| 5, LDUI projection | 486 | 53 | 51 |

Control runs use a known level-two-infeasible three-cycle padded to four dimensions. SCS rejected it in both models, and CLARABEL rejected the CLDUI projection. CLARABEL returned a solver error on the full negative control, including a retry with changed tolerances and chordal decomposition disabled. Both solvers accepted the two feasible comparison controls in both models. The control ledger retains the errors. The main run ledger gives the equality residual and minimum evaluated block eigenvalue for each returned solution. [Control runs](search/controls.json), [search counts, numerical residuals and SHA-256 hashes](search/summary.json)

## 10. An extreme square beyond every coordinate-weight certificate

**Theorem 8.** There is a non-EB extreme PPT DOC ray on four sites whose square is in the interior of the LDOI separable cone and fails Theorem 6 for every \(L\in\mathcal{DNN}_4\) and every positive gauge. The separation persists in an explicit neighborhood. Indices in this section start at zero.

Put
\[
 (t,s)=(40,399)/401,\qquad (u,v)=(10^8-1,20000)/(10^8+1).
\]
Both pairs have squared norm one. Let \(V\) have rows \((1,0),(u,iv),(0,1),(t,s)\). Set \(B=VV^*\), \(C=P\bar B P^*\), where \(P=\operatorname{Diag}(\omega_i^2)\) and \(\omega=(1,(3+4i)/5,1,(4-3i)/5)\). Set \(A_{ii}=1\). Its upper triangle in lexicographic order is \(u,0,t,v,2ut,s\). For a positive upper entry set \(A_{ji}=|B_{ij}|^2/A_{ij}\), and set \(A_{20}=0\). Each active edge is doubly tight. Both central blocks are Gram matrices of rank two.

**Extremality and input entanglement.** A two-sided perturbation of \(B\) has the form \(VTV^*\). The missing edge \(02\) forces \(T\) diagonal. The same holds for the conjugate frame of \(C\), and the shared diagonals on \(0,2\) identify the two diagonal pairs. If \(T=\operatorname{Diag}(a,b)\), tightness at \(13\) requires \((aut+ibvs)/(ut+ivs)\) real. Since \(utvs>0\), this gives \(a=b\). Each nonzero population perturbation is now fixed by its tight edge block. Proposition 7 gives nullity one. On the triangle \(013\) the product \(B_{01}B_{13}B_{30}\) has nonzero imaginary part. Equality of both ends of \(|B_{ij}|\le\sum_\alpha|h_{\alpha i}h_{\alpha j}|\le\sqrt{A_{ij}A_{ji}}\) forces phase agreement on each contributing edge. An atom meeting the entire triangle would make that cycle product positive real. Every atom on the restriction would thus have coherent support at most two. Its input comparison form on \((1,1,t)\) is bounded above by \(2(1-u)-t^2<0\), excluding width two.

**Excluding all gauges.** Write \(g_i=G_{ii}\) for the diagonal populations of the square. Its coherence moduli have the rational lower bounds
\[
 b_{01}=2u^2,\quad b_{23}=2s^2,\quad b_{03}=2t^2,\quad
 b_{13}=2u^2t^2,\qquad b_{02}=b_{12}=0 .
\]
Indeed \(H_{ij}=2\operatorname{Re}(B_{ij})B_{ij}\) and \(K_{ij}=2\operatorname{Re}(B_{ij})C_{ij}\) off the diagonal. Write \(x_i=L_{ii}\), \(\ell_{ij}=L_{ij}\) and \(D_{ij}=x_i+x_j-2\ell_{ij}\). Since \(L\) is a real Gram matrix, \(D_{ij}\) is a squared distance. Since every directed cost is nonnegative, \(4\ell_{i2}^2\le G_{i2}G_{2i}\) for \(i=0,1\), with the gauges canceled. The residual comparison matrix on \(e_2+e_3\) gives
\[
 D_{23}\le (g_2+g_3-2b_{23})/2+(b_{23}-2)\ell_{23}
 \le \delta,\qquad \delta=(g_2+g_3-2b_{23})/2.
\]
Here \(-m|1-\ell|\le-b(1-\ell)\) for \(0\le b\le m\). Its diagonal gives \(x_i\le g_i/2\). Thus Cauchy–Schwarz in the Gram representation yields
\[
 \ell_{i3}\le \ell_{i2}+\sqrt{x_iD_{23}}
 \le \tfrac12\sqrt{G_{i2}G_{2i}}+\sqrt{g_i\delta/2}
 \le \tfrac1{16}+\tfrac3{20}=\tfrac{17}{80}.
\]
For replication, the two squared comparisons are \(64G_{i2}G_{2i}<1\) and \(100g_i(g_2+g_3-2b_{23})<9\). Finally, the residual form on the constant vector is bounded above by
\[
 \sum_i g_i-2\sum_{i<j} b_{ij}-2(D_{01}+D_{23})
   +2(b_{01}-2)\ell_{01}+2(b_{23}-2)\ell_{23}
   +2b_{03}\ell_{03}+2b_{13}\ell_{13}.
\]
Dropping the three nonpositive terms and using the last upper bounds gives exactly
\[
 -\frac{4799614717600000480}{1608010032160200160801}<0.
\]
This contradicts the required PSD condition. The proof allows every DNN matrix and eliminates the entire continuous gauge, including unbounded ratios.

**Exact TCP decomposition.** Start with the product vectors \((\omega\odot a,\bar\omega\odot a)\) for \(a=(1,1,0,t)\) of weight \(2\), and \(a=(0,0,1,1)\) of weight \(2s^2\). Take their LDOI twirls. The first uses the coherent triangle \(013\), and the second the edge \(23\). These amplitudes can be chosen independently on the two supports. To reconstruct the small remaining coherences, split each complex correction on edge \(ij\) into signed real and imaginary parts. For one direct-sector term \(cz\), where \(c>0\) and \(z\in\{1,-1,i,-i\}\), take two products of weight \(c/2\). Both local vectors have entry 1 at \(i\), and their entries at \(j\) are respectively \((\bar z,1)\) and \((-i\bar z,i)\). All other entries vanish. Their direct terms add and their flipped terms cancel. Conjugating the second local vector exchanges the two sectors. This gives 14 correction atoms. The 16 rationally weighted product twirls and the remaining basis populations reconstruct every entry. The least remaining population exceeds \(1/250\). The certificate lists both local Gaussian-rational vectors of every product. [Square, product vectors and exact inequalities](../certificates/all-gauge-gap-4.json)

The same calculation certifies the entire ball of radius \(\epsilon=10^{-6}\), using the maximum absolute population or complex coherence entry difference from this square. The exclusion even allows instance-specific optimization over the uniform core diagonal \(c\). A two-by-two Gram minor forces \(c\ge m'_{01}\ge b_{01}-\epsilon>c_0=199999/100000\) throughout the ball. For \(c\ge2\), feasibility persists when the cost is reduced to two. For \(c<2\), feasibility at \(c\) implies feasibility at two with the population multiplied by \(2/c\) because the directed residuals grow by that factor and the increased comparison diagonal preserves PSD. Thus it suffices to use \(2(G+\epsilon J)/c_0\) in the upper estimates and \(\max(0,b_{ij}-\epsilon)\) in the lower estimates. The two squared bounds and the final strict inequality still hold by integer cross multiplication. For separability the four signed-axis corrections spend at most \(4\epsilon\) on each edge in each direction and at most \(12\epsilon\) on each vertex. Every classical entry exceeds \(13\epsilon\), allowing for the change in population. This proves separability of the whole LDOI ball. For compositions the comparison with Theorem 6 uses unit input diagonals and \(c=2\). Continuity gives relatively open classes of unequal pairs and of squares, including strictly PPT perturbations. For example mix each input with a positive definite classical DOC triple of unit diagonal, or perturb the two factors independently. Section 1 transfers their EB assertion to channels. A small perturbation of the input ray itself also preserves its non-EB property.

**An infinite family and a rational channel realization.** The weak-path mechanism gives a parametric separation even for symmetric populations. In the construction of Theorem 8 set \(u=1,v=0\), allow any diagonal unitary \(P\) including \(I\), use \(t=2n/(1+n^2)\), \(s=(n^2-1)/(1+n^2)\), and replace \(A_{13}\) by \(qt\) and \(A_{31}\) by \(t/q\). Every real \(n\ge6\) and \(q>0\) gives an EB square outside every Theorem 6 gauge. At \(q=1\) the population is symmetric. At \(q\ne1\) the input is non-EB. Indeed any atom on all of \(013\) must, by equality in the three edgewise Cauchy–Schwarz inequalities, have local population ratios whose quotients equal \(A_{ij}/A_{ji}\) on each edge. Their cycle product has to be one, whereas the given cycle product is \(q^2\). Width two on that triangle fails on \((1,1,t)\) as above.

To prove exclusion let \(v_i\) now denote real Gram vectors of \(L\). Put \(x=(2+t^2)/2\), so \(\|v_i\|^2\le x\) for \(i=0,1\). The only path from either of these sites to site 2 goes through site 3, in both directions, and the products of the reverse directed populations on those paths are \(t^2s^2\). Hence \(\ell_{02}+\ell_{12}\le ts\). Test the residual form on \((1,1,\alpha,\alpha)\) and set \(z=v_3-s^2v_2\). The baseline contribution is \(t^2(2+4\alpha^2-8\alpha)\). The change on the first pair is at most \(-2\|v_0-v_1\|^2\). On the second pair it is at most
\[
 -2\alpha^2(\|v_2\|^2+\|v_3\|^2-2s^2\ell_{23})\le-2\alpha^2\|z\|^2.
\]
The cross contribution is at most \(4\alpha t^2(\ell_{03}+\ell_{13})\le4\alpha t^2(ts^3+2\sqrt{x}\|z\|)\). Complete the square in \(\|z\|\) and set \(\alpha=1-ts^3/2>0\). The resulting upper bound divided by \(t^2\) is
\[
 P=2-4(1-ts^3/2)^2+4t^2(2+t^2).
\]
The polynomial \(-(1+n^2)^8 P\) in \(n-6\) has 17 strictly positive integer coefficients, with leading coefficient 2 and constant term \(321478586690\). The certificate stores and recomputes all 17. The two starting product twirls in Theorem 8 already account for the whole coherence in this unperturbed family. Their population at each of \(03,13\) is \(2t^2\), while both available directions are at least \(t\) and \(t<1/2\). On \(23\) the cost is \(2s^2\le2s\), on \(01\) it is \(2\), and the residual diagonals are \(t^2,t^2,t^2,3t^2-2t^4\). Thus the square is EB. For rational \(n,q\) all atoms and populations are Gaussian rational.

An unequal pair of **exact Gaussian-rational TP channels**, both non-EB, realizes the strict gap near the extreme square. Choose positive rational \(r_j\) by rounding \(1/\sqrt{\sum_i A_{ij}}\) downward to a grid of denominator \(10^{12}\). Form \(\Phi\,{\rm Ad}_r\). For the second channel start with \({\rm Ad}_{1/r}\Phi\), choose \(z_j\) by the same downward rounding from its column sums, and apply \({\rm Ad}_z\) on its input. In both channels add each remaining column deficit to row 2, or to row 0 in column 2. These classical additions give exact column sums one, preserve PPT, and leave the non-EB principal triangle \(013\) intact after undoing the filters. Undoing the outer right filter and both inner filters recovers two unit-diagonal factors with exactly the original coherences. The verified product population increment is nonnegative and strictly below \(10^{-6}\) entrywise. This unit normalization differs from Section 1's canonical one only by a population ratio \(z_j/z_i\), absorbed in \(w\), and both normalizations have the same coherences. The 16 product atoms with their second local vector multiplied by \(z\), plus a strictly positive classical remainder, reconstruct the TP composition exactly.

There is also a single **exact Gaussian-rational TP channel** with this property for its square. Use the positive similarity amplitude \(l=(10^{12},983456893869,1118586751727,1179181163633)/10^{12}\). Conjugate \(\Phi\) by \({\rm Ad}_l\) and its inverse, multiply by the reciprocal \(\alpha\) of the largest resulting column sum, and complete the remaining deficits as above. This choice of \(l\) came from rational power iteration. Its proof uses only the stored rational entries. Undo the similarity and divide by \(\alpha\). All coherences and the original non-EB triangle are recovered exactly, and the square's population increment is entrywise below \(10^{-6}\). Returning to TP coordinates sends the 16 product factors \((u_a,v_a)\) to \((l\odot u_a,v_a/l)\) and multiplies their weights by \(\alpha^2\). The certificate checks the square entry by entry. The completed TP channel is a nearby non-EB map. Extremality was established for the original ray.

In dimension five append a classical identity on the fifth site to the extreme ray, with all cross entries zero. Mix this factor with the EB triple \((J,J,J)\) at weight \(10^{-9}\). The resulting five-site square is EB by expanding the square. Its block-diagonal starting square is EB, and every other term contains an EB factor. Its coherence between each original site and the fifth one is nonzero. Exact calculation places the leading four-site output inside the exclusion ball. Every five-site feasible weight would restrict to a four-site DNN weight with the same restricted gauge, a contradiction. [Parametric polynomial, rational TP pair and connected five-site square](../certificates/boundary-family.json)

**Another unconditional support class.** For normalized inputs use \(b'_{ij},e'_{ij}\) from Section 2 and let \(N_i=\{j\ne i:b'_{ij}e'_{ij}>0\}\). Suppose for every \(i\) that in one of \(B,C\) the Gram rows indexed by \(N_i\) are mutually orthogonal, and in one of \(E,F\) the same is true. The chosen sectors may vary with \(i\). Bessel's inequality applied to the unit row at \(i\) gives \(\sum_{j\in N_i}(b'_{ij})^2\le1\) and \(\sum_{j\in N_i}(e'_{ij})^2\le1\). Hence \(\sum_{j\ne i}b'_{ij}e'_{ij}\le1\) by Cauchy–Schwarz. The comparison matrix with diagonal one and off-diagonal \(-b'_{ij}e'_{ij}\) is diagonally dominant and PSD. Section 2 now gives an undamped width-two decomposition in every dimension. In particular this covers two inputs each having triangle-free bidirectional population support, including distinct sparse extreme rays. Singular inputs follow by compression to the active indices.

**A rank-one sector.** On unit diagonals let \(B=pp^*\) with \(|p_i|=1\). The map is EB exactly when \(C\) is toroidal and every directed cycle of populations has product at least one. In a TCP decomposition each nonzero direct vector is \(z_a p\), with \(\sum_a|z_a|^2=1\). Its flipped vector therefore has the same constant modulus on every site, which makes \(C\) toroidal. On atom \(a\) the population factors have the form \(|z_a|r_{ai}\) and \(|z_a|/r_{ai}\) for \(r_{ai}>0\). Atoms with vanishing direct vector add only classical populations. Along a cycle of length \(\ell\), generalized Hölder gives \(\prod A_{i,\pi(i)}\ge(\sum_a|z_a|^2)^\ell=1\), since the product of each atom's ratios is one. Conversely the path argument of Section 4 supplies a single gauge \(r_i/r_j\le A_{ij}\). Use direct vector \(p\), flipped vector drawn from a unit-phase representation of \(C\), and populations \(r_i/r_j\), then fill the surplus classically. Partial transpose exchanges the roles of \(B,C\). In particular, symmetric populations and one rank-one sector make the factor itself EB through five sites whenever its other sector is real after diagonal phases. Reciprocal populations already follow from the PPT bound in this case, so \(A_{ij}\ge1\) and the unit gauge suffices. For example, the four tomographic lines of Theorem 10 instead give a rank-two complex extreme correlation \(C\), which is not toroidal. With \(A=B=J\) this gives a non-EB input whose square is EB by Theorem 5.

If both sectors of the outer factor have rank one, say \(B=pp^*,C=qq^*\), then \(K=D\bar H D^*\) for \(D=\operatorname{Diag}(p\odot q)\). Thus TCP of the composition is *equivalent* to PCP of \((G,H)\) in every dimension. In any PCP decomposition choose the second coherent vector of each atom to be \(D\bar h\). If both inner sectors have rank one, \(E=ee^*,F=ff^*\), one instead has \(K=DHD^*\) for \(D=\operatorname{Diag}(f\odot\bar e)\), and the same equivalence follows. If just one sector in each factor is rank one, both reciprocal inequalities follow immediately. Theorem 5 then gives undamped EB through six coordinates, including all such four- and five-site pairs. If one of these factors has both sectors rank one, its coupled sampler extends that conclusion to every dimension.

**Symmetric populations and two independent coherence magnitudes in dimension four.** Suppose a four-site PPT output has \(G=G^T\), \(H\) real entrywise nonnegative, and
\[
 K_{ij}=p_i\bar p_j H_{ij}R_{ij},\qquad |p_i|=1 ,
\]
where \(R\) is any real correlation matrix. Then it is TCP. Indeed \(H\) is DNN and hence admits a nonnegative Gram decomposition \(\sum_a v_a v_a^T\). The real-correlation argument in Theorem 9 gives a phase vector \(\xi\) with covariance \(R\). Take \(h=v_a,\ k=p\odot\xi\odot v_a\), with population \(v_a v_a^T\). PPT and symmetry imply \(G_{ij}\ge H_{ij}\). Add the remaining basis populations. Invertible external filters transfer this criterion to outputs that can be balanced and dephased into this form.

For an explicit unrestricted-magnitude square class, take **any** symmetric \(A\) and real PSD \(B\) with shared diagonal, \(A\ge0\) entrywise and \(A_{ij}\ge |B_{ij}|\). Choose arbitrary positive \(s_i\) and phases \(p_i\), and set
\[
 C_{ij}=p_i\bar p_j B_{ij}\frac{\min(s_i,s_j)}{\max(s_i,s_j)}.
\]
This defines a PPT DOC input. For a direct Gram proof of the multiplier, sort the \(s_i\). Start with a unit vector \(z_1\), and recursively take \(z_{i+1}=r_i z_i+\sqrt{1-r_i^2}\,e_{i+1}\) with \(r_i=s_i/s_{i+1}\) and \(e_{i+1}\) a fresh orthogonal unit vector. The Gram entries telescope to the displayed ratios. In the square, \(G=A^2\) is symmetric, \(H_{ij}=B_{ij}^2+|C_{ij}|^2\) off the diagonal, and \(K_{ij}=2B_{ij}C_{ij}\). The relative correlation is \(R_{ij}=2s_i s_j/(s_i^2+s_j^2)\). It is PSD since it is the Gram matrix of the real functions \(\sqrt2\,s_i\exp(-s_i^2 x)\) on \(x\ge0\). Equivalently every principal determinant on \(I\) is the exact Cauchy product \(\prod_{i<j,\ i,j\in I}[(s_i^2-s_j^2)/(s_i^2+s_j^2)]^2\). This proves EB for the whole class, including different ranks and nonconstant edgewise ratios between the sectors. It uses no lower population mixing threshold.

## 11. The diagonal of a coupled Gram core

**Theorem 9 (real restrictions and a finite-rank improvement).** Diagonal two suffices through eight active coordinates if the two correlations of one factor are individually diagonal-unitarily equivalent to real matrices. It suffices through ten if both factors have this property. The constant is sharp on these classes when the active size is at least two. For unrestricted complex inputs a universal sufficient diagonal is \(31/14\) at seven active coordinates. At eight coordinates a sufficient diagonal strictly below \(20/9\) is
\[
 c^{(2)}(n)=2+\frac12\left(\frac23-\frac1{30000n^8}\right)^2 .
\]

For the first statement, on a real correlation elliptope the perturbation in Lemma 2 can be taken real symmetric. Its dimension in rank \(r\) is \(r(r+1)/2\). Therefore every real extreme correlation on at most five coordinates has rank at most two. Each such Gram row \((x_i,y_i)\) admits the unit-modulus sample \(x_i\pm i y_i\) with a common equiprobable sign for the whole vector. Its covariance is the original real Gram matrix. Mix the extreme representations, restore any diagonal phases, and extend off the selected set by Lemma 2. Partition the coordinates into sets of sizes at most five and three, or five and five, respectively. Equation (1) now gives equality of the two moduli. The all-ones example in Corollary 4 proves sharpness. This argument only requires the respective selected principal submatrices to be real after diagonal congruences. [Li–Tam, correlation extreme points](https://doi.org/10.1137/S0895479892240683)

Here is an elementary seven-site bound. For any two specified rows of a rank-at-most-two complex correlation, choose a nonzero traceless two-by-two Hermitian matrix \(T\) whose expectations on both rows vanish. The two real equations leave a nonzero solution in a three-dimensional space. Normalize its eigenvalues to \(\pm1\) and sample either unit eigenvector multiplied by \(\sqrt2\) with equal probability. This sample has identity covariance in Gram space. On a unit row the squared amplitude is \(1\pm p_i\), with \(|p_i|\le1\), and on both specified rows it equals one. Draw two such samplers independently for \(B,C\). Away from their two specified sites the expected absolute squared-modulus difference is \((|p_i-q_i|+|p_i+q_i|)/2=\max(|p_i|,|q_i|)\le1\). Center each vector by an independent global sign. Choose disjoint uniform two-element sets for the two input groups and perform the same construction for \(E,F\). Conditional Gram moments do not depend on the sets. In (1) the absolute mismatch vanishes at the four selected sites and has conditional expectation at most one elsewhere. The equalization cost is therefore at most \(2+(n-4)/(2n)\). At \(n=7\) this is \(31/14<20/9\). The extreme-rank argument below makes this unconditional.

For the unrestricted bound first consider a pair of rank-at-most-two correlations. Represent their coordinates by unit qubit vectors \(v_i,w_i\), so the sampled coordinates can be written \(v_i^*z,w_i^*U^*z\), with \(z\) uniform on the complex sphere of radius \(\sqrt2\). The two marginals have the prescribed Grams. For fixed \(U\in SU(2)\) set
\[
 f_i(U)=\sqrt{1-|v_i^*Uw_i|^2}=|(v_i^\perp)^*Uw_i|.
\]
The traceless difference of the two rank-one projectors has eigenvalues \(\pm f_i(U)\). The squared modulus of one coordinate of a uniform unit qubit is uniform on \([0,1]\). It follows that the expected absolute difference of the two squared sampled amplitudes is \(f_i(U)\). Haar averaging \(U\) gives \(\int f_i=2/3\).

We quantify the benefit of tailoring the law of \(U\) to finitely many rows. For nonnegative weights summing to one let \(F=\sum_i\lambda_i f_i\). Choose \(j\) with \(\lambda_j\ge1/n\). Identify \(SU(2)\) with the real unit quaternions \(S^3\). Quaternion distance equals the operator norm of the difference of the corresponding matrices, hence \(F\) is 1-Lipschitz in chord distance. Choose \(U_0 w_j=v_j\) and a unit tangent quaternion \(V\) with \(Vw_j=v_j^\perp\). This is possible because evaluation at \(w_j\) is a real isometry of quaternion space onto \(\mathbb C^2\). For \(U_\pm=U_0\cos\theta\pm V\sin\theta\), the triangle inequality on each complex linear amplitude gives
\[
 [F(U_+)+F(U_-)]/2\ge \cos\theta F(U_0)+(\sin\theta)/n .
\]
The \(j\)-term vanishes at \(U_0\) and equals \(\sin\theta\) at both probes. Take \(\tan(\theta/2)=1/(2n)\). Since \(F\le1\), the range of \(F\) is at least \(\Delta=2/(5n^2)\). On the chord ball of radius \(\Delta/2\) about a maximum one has \(F\ge\min F+\Delta/2\). The graph \((\sqrt{1-|x|^2},x)\) for \(|x|\le\Delta/4\) lies in this ball after rotation. Its surface Jacobian is at least one. Dividing its Euclidean three-ball volume by \(|S^3|=2\pi^2\) gives normalized measure at least \((\Delta/4)^3/6\), using \(\pi<4\). Thus \(\min F\le2/3-\Delta^4/768=2/3-1/(30000n^8)\).

The compact convex hull of \((f_i(U))_{i=1}^n\) meets the lower orthant with this last common upper bound. Otherwise strict separation from that closed orthant yields nonnegative weights \(\lambda_i\) contradicting the bound on \(\min F\). Sample \(U\) from a finite mixture witnessing this intersection. Multiply one Gram vector by an independent centered global sign to kill mixed covariances within this pair. Repeat independently for the second pair. Equation (1) and the modulus equalization in Theorem 3 give diagonal at most \(c^{(2)}(n)\) at each coordinate. Independent centered single-coordinate atoms fill any diagonal shortfall. This rotation bound holds for four rank-at-most-two inputs in any size. One may take its minimum with the two-set bound when \(n\ge4\). For \(n=7,8\), all extreme complex correlations have rank at most two by Lemma 2, so independent extreme decompositions prove the unrestricted claim. The estimate is a strict finite-dimensional improvement. The exact unrestricted optimum in dimensions seven and eight is open here.

The same method strictly improves the original \(c_r\) in *every fixed dimension* \(n\ge9\). Put \(r=\lfloor\sqrt n\rfloor\),
\[
 \mu_r=\frac{2(r-1)}{2r-1},\qquad
 \kappa_{r,n}=\frac{1}{5n^2(1+10rn^2)^{2r^2}}.
\]
A universal sufficient diagonal is \(2+(\mu_r-\kappa_{r,n})^2/2\). Here are the details needed in higher rank. With \(z\) uniform on the complex sphere of radius \(\sqrt r\), the two nonzero eigenvalues of the difference of rank-one projectors are again \(\pm f_i(U)\). The expected absolute squared-amplitude difference remains \(f_i(U)\) because, in a uniform simplex vector, the first two coordinates have mean sum \(2/r\) and their relative split is uniform conditional on the sum. For coinciding projectors the difference vanishes. For Haar \(U\in U(r)\) the first squared coordinate has the survival law used in Theorem 3. Integration of \(\sqrt{1-|v_i^*Uw_i|^2}\) gives \(\mu_r\).

At \(U_0w_j=v_j\) rotate by \(\pm\theta\) in the plane spanned by \(v_j\) and an orthogonal unit vector, fixing its complement. The average of these two rotations differs from the identity by operator norm \(1-\cos\theta\). Since \(f_i(U)=\|P_{v_i^\perp}Uw_i\|\), the triangle inequality bounds the average of the two evaluations below by \(f_i(U_0)-(1-\cos\theta)\). The \(j\)-term increases by \(\sin\theta\). With the same choice of \(\theta\) as above, every weighted \(F\) has range at least \(\Delta=2/(5n^2)\). It is 1-Lipschitz in Frobenius norm. A maximal \(\Delta/2\)-separated subset of \(U(r)\) has at most \((1+4\sqrt r/\Delta)^{2r^2}\) members by packing disjoint ambient Euclidean balls of radius \(\Delta/4\) inside the ball of radius \(\sqrt r+\Delta/4\) in \(\mathbb R^{2r^2}\). Its \(\Delta/2\)-balls cover the group and have the same Haar mass. Integrating in one such ball centered instead at a maximum gives \(\min F\le\mu_r-\kappa_{r,n}\), using \(\sqrt r\le r\). Convex separation, independent group sampling and modulus equalization complete the proof. This improvement tends to zero with \(n\) and hence leaves the dimension-independent upper endpoint at \(5/2\).

**Theorem 10 (diagonal two fails in dimension 24).** There are four Gaussian-rational correlations for which the two Schur sums admit no diagonal-two coupled Gram representation. The optimal constant for this instance is strictly greater than two.

Use the four qubit rows \(e_1,e_2,(3,4)/5,(3,4i)/5\). Index coordinates by pairs of these rows \((x,y)\). Include one coordinate with phase \(\omega=1\) for every pair. For the four pairs where both are standard basis rows also include \(\omega=-1,i\). This gives 24 coordinates. Take \(B=E=J\), \(C=XX^*\), \(F=YY^*\), where each row of \(X,Y\) is respectively \(\omega x,y\). These are PPT input data with \(A=D=J\). At diagonal two the prescribed matrices are uniquely \(J+C\odot\bar F\) and \(C+F\).

The vectors in any proposed Gram ensemble belong almost surely to the ranges of their respective kernels, as seen by testing null vectors. By the explicit Gram frames they must have coordinates of the form
\[
 h=a+\omega xM\bar y^T,\qquad k=\omega xb+yc
\]
for a scalar \(a\), a two-by-two matrix \(M\) and two column vectors \(b,c\) depending on the atom. Equality of squared moduli at phases \(1,-1,i\) recovers the constant and both real components of the mixed coefficient on each basis pair. In particular \(\bar a M=bc^*\). For every one of the 16 pairs the mixed terms now agree identically, so the single available phase suffices to give
\[
 |a|^2+|xM\bar y^T|^2=|xb|^2+|yc|^2 .
\]
If \(a\ne0\), multiply by \(|a|^2\) and use the mixed relation. This yields \((|a|^2-|xb|^2)(|a|^2-|yc|^2)=0\) for every pair. Either \(|xb|^2=|a|^2\) for all four \(x\), or \(|yc|^2=|a|^2\) for all four \(y\). The four projectors span the real Hermitian two-by-two matrices. Their measurement determinant in the diagonal, real and imaginary coordinates is \(-576/625\). The first alternative forces \(bb^*=|a|^2I_2\) and the second forces \(cc^*=|a|^2I_2\). Both contradict rank when \(a\ne0\). Hence \(a=0\) in every atom. But averaging the \(h\)-coordinates at the first basis pair with phases \(1,-1\) extracts \(a\), and its second moment \(\mathbb E|a|^2\) is exactly one by the first kernel.

There is also an explicit *rational gap*. Write the proposed diagonal as \(2+\delta\). Positivity on the raw kernels' null spaces requires \(\delta\ge0\). We show
\[
 \delta\ge\frac1{298120642560000}.
\]
For \(0\le\delta\le1\), let \(T=48(2+\delta)\le144\) be the sum of the two traces. Normalize each nonzero atom \((h,k)\) to combined Euclidean norm one and give it probability proportional to its original squared norm. All its quadratic moments are then divided by \(T\). Let \(h',k'\) be its orthogonal projections onto the original frame ranges of ranks five and four. Set \(\eta^2=\|h-h'\|^2+\|k-k'\|^2\). The two enlarged covariance matrices are their original kernels plus \(\delta I\), giving \(\mathbb E\eta^2=39\delta/T\). Write \(h',k'\) in the displayed frame form. The same averaging functional extracts \(a\) and gives \(\mathbb E|a|^2\ge1/T\).

Every projected coordinate has magnitude at most one. From \(|h_i|=|k_i|\), each projected squared-modulus mismatch is at most \(e=4\eta\). At the three phase probes these mismatches have the form \(d+2\operatorname{Re}(\omega z)\). The sums of the absolute values in the three rows of the inverse measurement matrix are \(1,1/2,1\). Therefore each entry of \(N=\bar a M-bc^*\) has modulus at most \(2e\), and \(|xN\bar y^T|\le4e\) for every pair. At the single phase for that pair, the constant mismatch \(d=|a|^2+|xM\bar y^T|^2-|xb|^2-|yc|^2\) has absolute value at most \(9e\). The sums and differences at the basis probes give \(|a|,|M_{ij}|,|b_i|,|c_j|\le1\). Consequently \(|\bar a xM\bar y^T|\) and \(|(xb)\overline{yc}|\) are each at most two, and the difference of their squared magnitudes is at most \(16e\). The elimination identity now gives
\[
 \big|(|a|^2-|xb|^2)(|a|^2-|yc|^2)\big|\le25e .
\]
Taking the maximum over all 16 pairs, one whole four-row system has deviations at most \(v=5\sqrt e\). If it is the first system, apply tomography to \(bb^*-|a|^2 I\). For the second system use \(cc^*-|a|^2 I\). The two diagonal absolute values are at most \(v\). The real and imaginary parts of the off-diagonal entry are bounded by \(25v/12\), as follows from the last two rows of the inverse tomography matrix. Its modulus is therefore at most \(3v\). The operator norm is at most \(4v\) by the maximum row sum, and the rank-one term has a null vector. This proves \(|a|^2\le4v\le40\sqrt\eta\). Averaging and applying Hölder gives
\[
 1/T\le40(39\delta/T)^{1/4},
 \qquad 1\le40^4\,39\,144^3\,\delta.
\]
The same lower bound is immediate for \(\delta>1\). The certificate checks the two inverse matrices and the codimensions. Principal restriction transfers the lower bound to all larger sizes. The actual population of this example is \(24J\), so its product is EB by Corollary 4. The obstruction concerns the coupled core. The optimal universal diagonal now satisfies \(2+1/298120642560000\le c_{\mathrm{univ}}\le5/2\). The upper endpoint remains unresolved. [Exact frames, rational gap and interpolation determinants](../certificates/coupled-core-gap-24.json)

## 12. Adversarial search on extreme rays

Each initial factor is an exactly verified Proposition 7 ray. The archive includes independent input choices, a duplicate-row five-dimensional extension of Theorem 8, and variants of the directed entries. Adjoint, simultaneous permutation and local unitary twists preserve faces. For example, in dimension four the sparse seed has four singly tight edges, one doubly tight edge and one absent edge. All six reciprocal population inequalities of Theorem 5 fail. In dimension five its counts are eight singly tight, one doubly tight and one absent. Materializing the exact face equations gives nullity one on all 14 archived seed specifications. Twelve are used as untransformed factors or sources of the stated transforms in the alternating runs. [Extreme seeds](../certificates/extreme-search-seeds.json)

Let \(K\) be the full LDOI or projected CLDUI level-two Bose-PPT cone from Section 9, \(T\) the trace-normalized target and \(\tau=I/d^2\). The search maximizes \(s\) subject to \(T-s\tau\in K\). The dual minimizes \(\langle W,T\rangle\) over the entire dual cone slice \(\langle W,\tau\rangle=1\). The second search additionally requires \(\langle W,Q\rangle\le-1/100\) on a fixed trace-normalized PPT entangled control. Its primal maximizes \(s+\lambda/100\) with \(\lambda\ge0\), \(T-s\tau+\lambda Q\in K\). The white state has a strictly positive moment extension on every cut. Independent uniform local vectors give the Gram form of distinct homogeneous monomials, and a polynomial with zero squared integral vanishes identically. A sufficiently negative white shift thus supplies strict feasibility on the moment space. The affine-marginal multipliers provide the coefficients of \(W\) in both cases. Swapping the coherence sectors tests the other unitary projection. At a fixed \(W\) each factor step minimizes the exact bilinear objective with the other factor held fixed, over the bounded unit-diagonal PPT cone \(0\le A_{ij},D_{ij}\le6\). For square runs both derivative contributions enter the same linear minimization, followed by minimization of the true quadratic along the feasible segment. These runs preserve equality of the two factors at each step.

The control uses the three-cycle with forward populations \(1/2\), reverse populations \(2\), diagonal one, and a phase-conjugated all-ones central triple block in both sectors. Pad with unit diagonal entries and zero cross edges. The complex Choi witness on its principal triple has diagonal and forward population coefficients one, negative phase-conjugated unit off-diagonals in one coherence sector, and unnormalized pairing \(-3/2\). For block positivity remove the phases and apply weighted Cauchy–Schwarz. With \(a_i=|v_i|^2\) the required scalar inequality is \(\sum_i a_i/(2a_i+a_{i+1})\le1\), cyclically on the triple. Clearing denominators leaves \(a_0^2a_2+a_0a_1^2+a_1a_2^2-3a_0a_1a_2\ge0\) by AM–GM. Zeros follow by continuity. Its negative pairing on a PPT state also proves indecomposability. Selected unanchored trajectories receive a Choi step before subsequent full DPS dual updates. The anchored program imposes strict negativity on the PPT control at every dual update. [Choi's original biquadratic forms](https://doi.org/10.1016/0024-3795(75)90058-0)

| Search and dimension | Trajectories | Square trajectories | Full dual updates | Factor SDPs | Smallest normalized dual value |
|---|---:|---:|---:|---:|---:|
| Unanchored, 4 | 18 | 6 | 72 | 90 | \(-5.36\times10^{-8}\) |
| Unanchored, 5 | 18 | 6 | 72 | 90 | \(-2.59\times10^{-8}\) |
| Anchored, 4 | 12 | 6 | 48 | 54 | \(1.47\times10^{-10}\) |
| Anchored, 5 | 12 | 6 | 48 | 54 | \(1.57\times10^{-11}\) |

Each row covers all three symmetry settings. SCS returned 38 inaccurate statuses among 240 dual updates. The largest absolute primal–dual gap was below \(4.53\times10^{-5}\), the largest marginal residual below \(1.11\times10^{-4}\), and the least evaluated primal block eigenvalue above \(-1.18\times10^{-4}\). The small negative values occur within these numerical residuals. The 60 final pairs were separately rounded to integer data and verified by checking the PPT factors and the width-two comparison matrix. Thirty of thirty four-dimensional and thirty of thirty five-dimensional endpoints have certified EB integer neighbors. The stored ordered matrix pairs have 28 distinct four-site values and 30 distinct five-site values. These certificates apply to the stored integers. The floating iterates give no separated composition or unitary projection. [Dual traces](search/pass2/dual.jsonl), [anchored traces](search/pass2/anchored.jsonl), [controls and residuals](search/pass2/summary.json), [exact endpoint certificates](../certificates/adversarial-neighbors.json)

Levels three and four were run independently on three exact targets per dimension and symmetry setting. These were the boundary square and the archived integer neighbors of the lowest final dual pairing from each of the two alternating campaigns. The five-site square was the connected extension in Section 10. Of 36 SCS runs, 27 returned \(\mathrm{optimal}\) and nine \(\mathrm{optimal\_inaccurate}\). The largest absolute marginal residual was below \(2.64\times10^{-8}\) and the lowest evaluated cut eigenvalue exceeded \(-1.61\times10^{-6}\). The exact EB certificates for these targets also supply mathematical feasibility at every level by tensoring the second local vector of each normalized product atom. [Higher-level targets, statuses and residuals](search/pass2/higher-levels.json)

The independent Theorem 6 search tested 25 ordered extreme-seed pairs, 15 squares on the weak two-step-path family, and 30 adversarial endpoints in dimension four. The fixed-gauge SDP uses all ten real independent entries of \(L\), with no restriction on its rank. Two initial gauges and directional searches in logarithmic coordinates yielded 1,822 fixed-gauge solves. As a global necessary test, the geometric-mean inequality for nonnegative pairs gives \(2L_{ij}+|1-L_{ij}|m_{ij}\le\sqrt{G_{ij}G_{ji}}\) at every edge. This removes the external gauge while retaining the full DNN matrix and residual comparison LMI. At numerical tolerance \(10^{-5}\), 57 of 70 targets passed the fixed-gauge search and the other 13 failed even the global relaxation. Theorem 8 gives exact rejections for all 13, comprising the perturbed extreme square and the 12 parameter choices with \(n=6,12,20,40\). All 40 exact structured cases are therefore classified. Of the 27 that meet Theorem 6, 22 have exact width-two certificates and five have explicit rational rank-one weights and gauges. The other 30 rows are floating alternating endpoints with separately certified integer neighbors. [Feasible structured cases](../certificates/weights-positive-4.json) [Full weights, gauges and margins](search/pass2/weights.jsonl)

## 13. Reproduction and scope of machine checks

From the repository root, the following commands verify the exact archive, exercise the algebra and independent numerical controls, and check the Lean kernel.

~~~sh
PYTHONPATH=src .venv/bin/python -m docppt.certificates
(cd certificates && sha256sum -c SHA256SUMS)
.venv/bin/python -m pytest -v
ruff check src tests
ruff format --check src tests
cd lean
export PATH="/home/ran/问题/.elan/toolchains/leanprover--lean4---v4.36.0/bin:$PATH"
lake clean && lake build && lake env lean Audit.lean
~~~

The Lean project imports only the standard distribution of Lean 4.36.0. It formalizes the off-diagonal composition and gauge laws over abstract scalar operations, polynomial identities over Gaussian integers with cleared denominators, finite-index population composition, the full complex off-diagonal composition block, local and middle filters, the modulus identity, the edge-budget and defect identities, and the integer kernels for the complex four-dimensional ledger and the Horn control. The Gaussian-integer identities represent homogeneous rational formulas after clearing denominators. The kernel checks both coordinate magnitudes of all 16 atoms, their two Gram moments, all population entries, and the residual inequalities. The second-pass kernel checks the extreme square’s Gram factors, all PPT edge equalities, every entry of the 16 new product twirls and the rational inequalities excluding all gauges throughout the stated neighborhood. Two integer kernels check the TP column sums, filtered coherence blocks, three non-EB triangle restrictions and both normalized product population gaps of the rational channel realizations. The audit rejects any exported theorem with a transitive axiom outside its allowlist. It also checks the 17 positive polynomial coefficients of the infinite square family and the Fourier, rank-one and tomography identities used in Section 11. The audit enumerates all 54 exported theorems. Its kernel dependencies are contained in propositional extensionality and quotient soundness. The convex-geometric and probabilistic existence arguments in Sections 2–11 are given as mathematical proofs here. The finite instance checks are independent of SDP solvers. [Lean source](../lean/DocPpt.lean), [axiom audit](../lean/Audit.lean), [certificate manifest](../certificates/SHA256SUMS)

The following commands reproduce the discovery records from the project root. A fresh copy of the project can be used for an independent rerun. The three models have separate ledgers. Repeated invocations of a hierarchy command resume its matching prefix. The final summary checks that all selected high-risk records were evaluated. The first-pass session label is **11-27-12_四五维DOC复合** and the second-pass label is **11-27-13_DOC极端射线与对偶**.

~~~sh
export PYTHONPATH=src OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 RAYON_NUM_THREADS=1
.venv/bin/python -m docppt.search scan --output docs/search/scan.jsonl --repetitions 8
for d in 4 5; do
  for mode in ldoi cldui ldui; do
    for t in 2 3 4; do
      limit=10
      if [ "$t" = 2 ]; then limit=500; fi
      if [ "$t" = 3 ]; then
        if [ "$mode" = ldoi ]; then limit=20; else limit=12; fi
      fi
      .venv/bin/python -m docppt.search dps --dimension "$d" --level "$t" \
        --mode "$mode" --limit "$limit" --target-tail \
        --output "docs/search/d$d-t$t-$mode.jsonl"
    done
  done
done
.venv/bin/python -m docppt.alternate
.venv/bin/python -m docppt.controls
.venv/bin/python -m docppt.report
.venv/bin/python -m docppt.adversarial
.venv/bin/python -m docppt.adversarial --anchored
.venv/bin/python -m docppt.weight_search
.venv/bin/python -m docppt.pass2_levels
.venv/bin/python -m docppt.pass2_report
~~~
