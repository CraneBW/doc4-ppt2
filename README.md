# Dimension-Free Coupled-Gram Certificates, All-Gauge Separations, and Sharp Bounds for PPT-Squared DOC Channels

Exact algebraic theorems, machine-checkable Gaussian-rational certificates, adversarial LDOI/CLDUI DPS-dual screening, and a standalone Lean 4.36.0 formalization for compositions of positive-partial-transpose (PPT) diagonal orthogonal covariant (DOC) quantum channels in dimensions $d = 4, 5$, and arbitrary finite dimension $d$, advancing beyond Márquez González ([arXiv:2609.32979v1](https://arxiv.org/abs/2609.32979)) and Britz–Laurent ([arXiv:2512.06551](https://arxiv.org/abs/2512.06551)).

## Main Results

Let $\Phi_{A,B,C}$ and $\Phi_{D,E,F}$ be PPT DOC maps on $M_d(\mathbb{C})$ with composition $\Phi_{G,H,K}$ ($G = AD$), and set $p_i = \sqrt{A_{ii}D_{ii}}$.

1. **Optimal Factor-Width-Two Attenuation (Theorem 1)**: Scaling both off-diagonal coherence sectors of any PPT DOC composition in dimension $d \ge 2$ by $\eta_d = \frac{d}{2(d-1)}$ always yields a factor-width-two triplewise completely positive (TCP) map, and $\eta_d$ is **strictly sharp** for factor width two (attained when all six input matrices equal $J_d$).
2. **Dimension-Free Coupled-Gram Certificates Breaking the $\Theta(\sqrt{d})$ Barrier (Lemma 2, Theorem 3, Corollary 4)**:
   - Using the coupled-modulus identity $|h_i|^2 - |k_i|^2 = (|b_i|^2 - |c_i|^2)(|e_i|^2 - |f_i|^2)$ and a $\le 3$-coordinate toroidal extension lemma, we prove that $G_{ij} \ge c\, p_i p_j w_i/w_j$ (for any positive gauge $w > 0$) implies entanglement breaking (EB) with:
     - **$c = 2$** through **$n \le 6$ active indices** (halving Márquez González's $d = 4, 5, 6$ coefficient $4$ to $2$), and in **arbitrary dimension** whenever the coordinates split into $I \sqcup J$ with modulus-one Gram samplers on $I$ (outer) and $J$ (inner), or when one coherence pair is coupled (e.g., $C = PBP^*$ or $P\bar B P^*$);
     - **Universal dimension-free constant** $c_r = 2 + \frac{2(r-1)^2}{(2r-1)^2} \le \frac{5}{2}$ ($r = \lfloor\sqrt{n}\rfloor$) in **every dimension $d$**, replacing the unbounded $2\lfloor\sqrt{d}\rfloor$ barrier of `arXiv:2609.32979v1`.
3. **Sharp Bounds on Coupled-Gram Cores (Theorems 9 & 10)**:
   - Under real-up-to-diagonal-phases correlations, $c = 2$ extends to $n \le 8$ (one factor) and $n \le 10$ (both factors).
   - For unrestricted complex correlations, $c_r$ is strictly improved in **every fixed dimension $n \ge 7$** ($31/14 < 20/9$ at $n=7$; $c^{(2)}(8) < 20/9$ at $n=8$; explicit $U(r)$ packing gain for all $n \ge 9$).
   - **Strict lower bound $> 2$ (Theorem 10)**: An explicit $24$-dimensional Gaussian-rational four-correlation instance (`coupled-core-gap-24.json`) proves that $c=2$ **fails** for coupled Gram cores in dimension $24$, establishing
     $$2 + \frac{1}{298120642560000} \le c_{\mathrm{univ}} \le \frac{5}{2}.$$
4. **Reciprocal Population Products with Deficient Diagonals (Theorem 5)**: Whenever $A_{ij}A_{ji} \ge A_{ii}A_{jj}$ and $D_{ij}D_{ji} \ge D_{ii}D_{jj}$ ($i \ne j$), the composition is **unconditionally EB** for all $n \le 6$ (even when a diagonal entry satisfies $G_{ii} < 2p_i^2$, proved via directed-cycle AM–GM, shortest-path gauge, and exact star scaling $\lambda_s = 2S_0/(1+S_0)$), and both unitary projections $(G,H)$ and $(G,K)$ are PCP in **every** dimension.
5. **Completely Positive Coordinate-Weight LMI & Exact All-Gauge Separation (Theorems 6 & 8)**:
   - Weighting coupled cores by a classically completely positive matrix $L \in \mathcal{CP}_d$ gives an exact SDP certificate in $d = 4$ (where $\mathcal{CP}_4 = \mathcal{DNN}_4$) at fixed gauge $w$.
   - **Theorem 8 (Strict Separation Beyond Every Gauge)**: We construct an explicit non-EB extreme PPT DOC4 ray (`all-gauge-gap-4.json`) whose square lies strictly in the **interior** of the LDOI separable cone (certified by $16$ explicit Gaussian-rational product atoms + classical residual $> 1/250$), yet **provably violates Theorem 6 for every $L \in \mathcal{DNN}_4$ and every positive gauge $w > 0$** throughout an explicit $\ell_\infty$ ball of radius $10^{-6}$. The same strict separation is realized on an infinite parametric family ($n \ge 6, q > 0$), a single exact Gaussian-rational TP non-EB channel square, an unequal pair of exact Gaussian-rational TP non-EB channels, and a connected five-site square (`boundary-family.json`).
6. **Additional Unconditional EB Subclasses & Exact Extreme-Ray Reduction (Sections 6, 8, 10)**:
   - Exact equivalence of all-pairs TP and general-map DOC $\mathrm{PPT}^2$ in the same dimension (Section 1).
   - Unconditional EB for: local support components of size $\le 3$; any input coherence block of factor width $\le 2$; mutually orthogonal active neighborhoods (including triangle-free bidirectional support in every $d$); rank-1 coherence sectors (complete classification + exact TCP$\iff$PCP equivalence); and symmetric-population $d=4$ outputs with $K_{ij} = p_i\bar p_j H_{ij} R_{ij}$ ($R$ real correlation), including unrestricted-magnitude Cauchy-determinant squares with no mixing threshold.
   - Exact linear nullity-1 extreme-ray characterization (Proposition 7) isolating the exact remaining boundary of unconditional DOC4 $\mathrm{PPT}^2$.
7. **Exact Certification & Adversarial DPS-Dual Screening ($d = 4, 5$)**:
   - $924$ rounded integer pairs ($438/438$ in $d=4$, $486/486$ in $d=5$; $66$ provably requiring coherent support $>2$) and $60/60$ adversarial-endpoint integer neighbors all carry exact EB certificates; $3,295$ Pass-1 LDOI/CLDUI/LDUI DPS solves (levels $2$–$4$), $60$ adversarial alternating DPS-dual trajectories ($240$ full dual updates, $288$ factor SDPs, unanchored and Choi-anchored), $36$ Pass-2 level-$3$/$4$ checks, and $1,822$ fixed-gauge Theorem-6 SDPs found **no counterexample** in $d=4$ or $d=5$ (while negative controls on known entangled states were cleanly detected).

## Repository Structure

- [paper/main.pdf](paper/main.pdf) & [paper/main.tex](paper/main.tex) — Self-contained manuscript summarizing all theorems, proofs, and certificates.
- [docs/PROOF_NOTES.md](docs/PROOF_NOTES.md) — Complete section-by-section proofs, exact calculations, and search tables.
- [docs/search/](docs/search/) — Reproducible Pass-1 and Pass-2 numerical discovery logs, controls, and SHA-256 summaries.
- [src/docppt/](src/docppt/) — Pure-exact SymPy/FLINT verification modules plus `cvxpy` discovery/adversarial DPS modules.
- [tests/](tests/) — 51 `pytest` checks covering exact symbolic identities, tamper-tested certificates, block dimensions, controls, and Lean audit parity.
- [certificates/](certificates/) — 12 SHA-256-indexed exact Gaussian-rational / integer certificates ([certificates/SHA256SUMS](certificates/SHA256SUMS)).
- [lean/](lean/) — Standalone pure Lean 4.36.0 formalization (`DocPpt.lean`, `DocPpt/TPData.lean`, `Audit.lean`) auditing **54 exported theorems**.

## Reproduction & Verification

```bash
python3 -m venv .venv
.venv/bin/pip install -e . pytest
PYTHONPATH=src .venv/bin/python -m docppt.certificates
(cd certificates && sha256sum -c SHA256SUMS)
.venv/bin/python -m pytest -v
```

### Lean 4.36.0 Formalization Audit

Requires Lean `v4.36.0` (no Mathlib dependency):

```bash
cd lean
lake clean && lake build && lake env lean Audit.lean
```

All **54 exported theorems** build cleanly (`8/8` jobs) and pass both `#print axioms` and an automated `run_cmd` meta-check restricting every transitive kernel dependency strictly to `{propext, Quot.sound}` (**zero `sorry`, zero warnings, zero `Classical.choice`, zero `ofReduceBool`**).

## License

MIT License (see [LICENSE](LICENSE)).
