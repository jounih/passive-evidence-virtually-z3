# Passive Vacuum Evidence Classifies Virtually $\mathbb{Z}^3$ Cayley Networks

Standalone mathematical-physics manuscript proving that an infinite finitely generated Cayley graph equipped with a massless harmonic field supports both finite isolated-source self-energy and persistent far-field vacuum evidence in fixed-ratio shells if and only if the underlying group $G$ is virtually $\mathbb{Z}^3$.

## Contents

- [`main.tex`](main.tex): Complete self-contained LaTeX manuscript containing:
  - **Theorem 1** (Passive-evidence classification: finite self-energy eliminates $d \le 2$; Nash/Varopoulos heat-kernel bounds and a finite-range Fejér-polynomial exterior bound eliminate $d \ge 4$, intermediate-growth groups, and gapless or gapped exponential-growth groups; Kleiner's theorem + Bass–Guivarc'h conclude $G$ is virtually $\mathbb{Z}^3$).
  - **Corollary 2** (Exact active broadcast time $T_{\mathrm{broadcast}}(N) = \Theta(N^{1/3}/B)$ under bounded complementary-record disturbance rate $B$).
  - **Honest scope statement** clarifying the exact input assumptions (homogeneous Cayley network and massless harmonic Laplacian stiffness).

## Reproducibility in This Repository

- Proof notes & numerical checks: [`papers/quantum_load/passive_dimension.md`](passive_dimension.md)
- Independent hostile referee verification: [`analysis/1665_hostile_referee_codex_spin_div_and_z3.py`](1665_hostile_referee_codex_spin_div_and_z3.py)
