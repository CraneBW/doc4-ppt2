# Problem Brief: The PPT-Squared Conjecture for Four-Dimensional Diagonal Orthogonal Covariant (DOC) Channels

## 1. Core Target & Literature Baseline (Verified up to 2026-11-27)

- **Primary References (stored read-only under `references/`)**:
  1. Samuel A. Márquez González, *"Toroidal-Core Certificates for PPT-Squared Diagonal Orthogonal Covariant Channels"*, `arXiv:2609.32979v1` (2026-09-26; source at `references/2609.32979_src/main.tex` and PDF `references/2609.32979v1.pdf`).
  2. Jonas Britz and Monique Laurent, *"Semidefinite hierarchies for diagonal unitary invariant bipartite quantum states"*, `arXiv:2512.06551` (Dec 2025 / May 2026; sources at `references/2512.06551_src/P-PPT_2-conjecture.tex`, `P-Implementation.tex`, `P-conclusion.tex`).
- **Known Results (Do NOT re-prove as new; build upon / cite accurately)**:
  - **General $d \le 3$**: The full $\mathrm{PPT}^2$ conjecture holds for all PPT linear maps on $M_d(\mathbb{C})$ with $d \le 3$ (Christandl–Müller-Hermes–Wolf 2019; Chen–Yang–Tang 2019).
  - **DUC/CDUC $\circ$ DOC (all $d$)**: Singh–Nechita (2022) proved $\mathrm{PPT}^2$ when both maps are DUC/CDUC (i.e., $C=0$ or $B=0$); Nechita–Park (*Ann. Henri Poincaré* 2026) extended this to one DUC/CDUC map and one DOC map in arbitrary dimension $d$, and showed generic random DOC pairs satisfy $\mathrm{PPT}^2$.
  - **Deterministic DOC in $d = 4$ (FIRST UNRESOLVED DETERMINISTIC DIMENSION)**:
    - Britz–Laurent (`2512.06551`) tested only 45 real symmetric padded-$3\times 3$ LDOI compositions up to DPS level $t=5$ and found no counterexample; they left the DOC/LDOI $\mathrm{PPT}^2$ conjecture explicitly open (`Conjecture conj:LDOIstates` / Singh–Nechita Conjecture 5.1).
    - Márquez González (`2609.32979v1`, Sep 2026) derived a sufficient toroidal-core condition in dimension $d$: $(AD)_{ij} \ge 2\lfloor\sqrt{d}\rfloor \sqrt{A_{ii}A_{jj}D_{ii}D_{jj}}$ for all $i,j$ (coefficient $4$ in $d=4$), plus a rank-sensitive refinement $2\kappa$ with $\kappa = \min\{\lfloor\sqrt{d}\rfloor, \max(\operatorname{rank} R, \operatorname{rank} S)\}$.
- **Novelty Check (Sep–Nov 2026)**: Checked arXiv (`quant-ph`, `math.OC`, `math-ph`) and web up to 2026-11-27. No follow-up paper has resolved the $d=4$ DOC $\mathrm{PPT}^2$ conjecture (either proving it or exhibiting a counterexample), nor closed the gap beyond `2609.32979v1`.

---

## 2. Exact Mathematical Definitions (`2609.32979v1` §2 & `2512.06551` Appendix)

A linear map $\Phi_{A,B,C}: M_d(\mathbb{C}) \to M_d(\mathbb{C})$ is **Diagonal Orthogonal Covariant (DOC)** ($\Phi(OXO)=O\Phi(X)O$ for all diagonal $O$ with $O_{ii}\in\{\pm 1\}$) iff it is parametrized by $(A,B,C) \in M_d(\mathbb{R}) \times \mathrm{Herm}_d(\mathbb{C}) \times \mathrm{Herm}_d(\mathbb{C})$ with common diagonal $\operatorname{diag}(A) = \operatorname{diag}(B) = \operatorname{diag}(C)$:
$$\Phi_{A,B,C}(X) = \operatorname{Diag}(A \operatorname{diag} X) + \widetilde{B} \odot X + \widetilde{C} \odot X^T,$$
where $\widetilde{B} = B - \operatorname{Diag}(\operatorname{diag} B)$ and $\widetilde{C} = C - \operatorname{Diag}(\operatorname{diag} C)$. Its Choi matrix is the LDOI matrix
$$J(\Phi_{A,B,C}) = \sum_{i,j=1}^d A_{ij} |i\rangle\langle i|\otimes |j\rangle\langle j| + \sum_{i\ne j} B_{ij} |i\rangle\langle j|\otimes |i\rangle\langle j| + \sum_{i\ne j} C_{ij} |i\rangle\langle j|\otimes |j\rangle\langle i|.$$

1. **Trace Preservation & Unitality**: TP $\iff \sum_i A_{ij} = 1$ ($\forall j$); Unital $\iff \sum_j A_{ij} = 1$ ($\forall i$).
2. **PPT Characterization**: $\Phi_{A,B,C}$ is CP and co-CP (i.e., PPT) iff
   $$A \ge 0 \text{ entrywise}, \qquad B \succeq 0, \qquad C \succeq 0, \qquad A_{ij} A_{ji} \ge \max\{|B_{ij}|^2, |C_{ij}|^2\} \quad (\forall i,j).$$
3. **Composition Law**: $\Phi_{A,B,C} \circ \Phi_{D,E,F} = \Phi_{G,H,K}$ where
   $$G = AD, \qquad H_{ij} = B_{ij} E_{ij} + C_{ij} \overline{F_{ij}} \quad (i\ne j), \qquad K_{ij} = B_{ij} F_{ij} + C_{ij} \overline{E_{ij}} \quad (i\ne j), \qquad H_{ii}=K_{ii}=G_{ii}.$$
4. **Entanglement Breaking (EB) $\iff$ Triplewise Completely Positive ($\mathrm{TCP}_d$)**:
   $$\Phi_{G,H,K} \in \mathrm{EB} \iff (G,H,K) \in \mathrm{TCP}_d \iff \exists V, W \in M_{d\times r}(\mathbb{C}):$$
   $$G = (V\odot \overline{V})(W\odot \overline{W})^*, \qquad H = (V\odot W)(V\odot W)^*, \qquad K = (V\odot \overline{W})(V\odot \overline{W})^*.$$
   Equivalently, $J(\Phi_{G,H,K}) \in \mathrm{SEP}(\mathbb{C}^d \otimes \mathbb{C}^d)$.

---

## 3. Core Mission & Anti-Tunnel-Vision Two-Pronged Strategy

### Primary Target
Determine definitively whether the **$\mathrm{PPT}^2$ conjecture holds for all DOC PPT maps/channels on $M_4(\mathbb{C})$** (and clarify the exact boundary in $d=4$ and general $d \ge 4$, including $d=5$ where $\mathcal{CP}_5 \subsetneq \mathcal{DNN}_5$!).

### Crucial Anti-Tunnel-Vision Insights (Explore BOTH Truth and Falsity Early!)
1. **Prong A — Exhaustive, Symmetry-Breaking Counterexample Search ($d=4$ and $d=5$)**:
   - Britz–Laurent ONLY tested 45 real symmetric padded-$3\times 3$ matrices (`X_a` with $Y=J_4$ and real Gram $Z$). Do NOT get trapped in that tiny slice!
   - Systematically search over **full complex Hermitian** $B,C,E,F \succeq 0$, **asymmetric & sparse/zero-entry** $A,D \ge 0$, **extremal PPT boundary points** ($A_{ij}A_{ji} = |B_{ij}|^2 = |C_{ij}|^2$, low-rank $B,C,E,F$), both $\Phi = \Psi$ and $\Phi \ne \Psi$ (including $\Psi = \Phi^*$, $\Phi^T$, permutation-twisted pairs, and $d=5$ Horn-matrix-inspired faces!).
   - Use **LDOI-adapted DPS hierarchies** ($t=2,3,4$) and **CLDUI/LDUI projections** (checking first whether $(G,H)$ can ALREADY fail $\mathrm{PCP}_d$ — a huge speedup!) with `cvxpy` (`CLARABEL`/`SCS`) + alternating/gradient search over feasible PPT pairs.
   - **If a counterexample is found**: round to **exact rational / Gaussian-rational** $(A,B,C)$ and $(D,E,F)$, check local diagonal filtering to **exact TP PPT channels**, and certify non-EB by an **exact integer/rational DPS dual SOS witness** (positive on all complex product states, strictly negative on $J(\Phi\circ\Psi)$ — ZERO floating-point proof reliance!).
2. **Prong B — Universal Proof Mechanism & Sharp Structural Theory ($d=4$ and general $d$)**:
   - **Key structural observation (factor-2 universality via Nechita–Park)**: Because $\Phi_{A,B,0} \circ \Phi_{D,E,F}$ and $\Phi_{A,0,C} \circ \Phi_{D,E,F}$ are BOTH $\mathrm{TCP}_d$ for EVERY dimension $d$ (Nechita–Park 2026), averaging them ALREADY proves $(G, \frac{1}{2}H^0 + \operatorname{Diag}(G), \frac{1}{2}K^0 + \operatorname{Diag}(G)) \in \mathrm{TCP}_d$ universally in **every dimension $d$** — with factor $2$, completely eliminating $\lfloor\sqrt{d}\rfloor$!
   - **Local diagonal filtering & gauge invariance**: For invertible diagonal $S_1, S_2, S_3$,
     $$\Phi\circ\Psi \sim (\mathrm{Ad}_{S_1}\circ\Phi\circ\mathrm{Ad}_{S_2}) \circ (\mathrm{Ad}_{S_2^{-1}}\circ\Psi\circ\mathrm{Ad}_{S_3})$$
     preserves DOC, CP, PPT, and EB (acting on $(A,B,C)$ via positive diagonal scalings on $A$ and phase/magnitude scalings on $B,C$). Use this to put $A,D$ into canonical normal forms (e.g., doubly stochastic / Sinkhorn form, unit diagonals, or normalized off-diagonal gauge) and check whether TP is equivalent to general CP maps up to closure/filtering!
   - **Exploit $d=4$ low-dimensional miracles & PPT cross-bounds**:
     - $\mathcal{CP}_4 = \mathcal{DNN}_4$ (Maxfield–Minc 1962 / Diananda 1962);
     - Use the actual PPT cross-bounds $A_{ij}A_{ji} \ge \max\{|B_{ij}|^2, |C_{ij}|^2\}$ (which Márquez González threw away!) together with the off-diagonal terms $\sum_{k\ne i} A_{ik} D_{ki}$ in $(AD)_{ii}$ and $\sum_k A_{ik} D_{kj}$ in $(AD)_{ij}$!
     - Investigate whether **every** PPT DOC4 composition is $\mathrm{TCP}_4$ (full affirmative proof!), OR prove full $\mathrm{PPT}^2$ for the largest possible natural DOC4/DOC$d$ classes while strictly sharpening/generalizing `2609.32979v1` (e.g., universal dimension-independent criteria, exact factor-2/factor-1 criteria, symmetric/real/complex/rank-constrained strata, and exact $d=4$ vs $d=5$ comparison!).
   - **Also check exact duality**: What does an LDOI entanglement witness look like? For LDOI matrices, separability witnesses can always be taken LDOI: $W = J(\Phi_{X,Y,Z})$ with $\langle u\otimes v | W | u\otimes v\rangle \ge 0$ for all $u,v \in \mathbb{C}^d$ — a remarkably compact **biquadratic polynomial in $d$ complex variables**!

---

## 4. Verification & Deliverable Standards

1. **Zero Floating-Point Proof Reliance**:
   - Every theorem, counterexample witness, separable/TCP decomposition, or inequality certificate MUST be verified in **exact symbolic / rational / integer / algebraic-number arithmetic** (`sympy`, `python-flint`, `fractions`, or GMP C++). Numerical SDP (`cvxpy` + `CLARABEL`/`SCS`) is encouraged for **discovery**, never as the final proof.
2. **Clean Code, Certificates, and Lean 4.36.0 Formalization**:
   - Clean Python package under `src/` and comprehensive `pytest` suite under `tests/` passing `.venv/bin/python -m pytest -v`.
   - Machine-readable exact certificates under `certificates/` with SHA-256 manifest.
   - Standalone pure Lean 4.36.0 formalization under `lean/` (`PATH="/home/ran/问题/.elan/toolchains/leanprover--lean4---v4.36.0/bin:$PATH" lake build && lake env lean Audit.lean`) with zero `sorry`, zero warnings, zero `Classical.choice`, zero `ofReduceBool`, auditing `#print axioms` on every exported theorem.
   - Complete publication-ready mathematical proofs in `docs/PROOF_NOTES.md`. Do NOT run `git commit` or `git push`.

---

## 5. Local Environment

- Python: `/home/ran/问题/doc4-ppt2/.venv/bin/python` (`pytest`, `sympy`, `mpmath`, `numpy`, `scipy`, `python-flint`, `cvxpy`, `clarabel`, `scs`, `highspy`, `osqp` installed).
- Lean 4.36.0: `/home/ran/问题/.elan/toolchains/leanprover--lean4---v4.36.0/bin/{lean,lake}`.
- C++ / GMP (`g++`, `-lgmpxx -lgmp -fopenmp`) is available if needed.
- Read-only references: `references/2609.32979_src/main.tex` and `references/2512.06551_src/` (do NOT modify `references/`).
