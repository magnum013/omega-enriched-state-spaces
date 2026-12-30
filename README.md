# Enriched State Spaces with Horizon Memory ($\mathcal{E} = \mathcal{M} \times \mathcal{P}_2(\mathcal{X})$)

[![Zenodo DOI v2.0](https://img.shields.io/badge/Zenodo-10.5281%2Fzenodo.24798749-blue.svg)](https://doi.org/10.5281/zenodo.24798749)
[![Quantum Kernel v2 DOI](https://img.shields.io/badge/Quantum%20Kernel%20v2-10.5281%2Fzenodo.25777842-blue.svg)](https://doi.org/10.5281/zenodo.25777842)
[![AIDH Provenance](https://img.shields.io/badge/AIDH%20Provenance-10.5281%2Fzenodo.22802518-informational.svg)](https://doi.org/10.5281/zenodo.22802518)
[![CI Numerical Audit](https://github.com/magnum013/omega-enriched-state-spaces/actions/workflows/ci_audit.yml/badge.svg)](https://github.com/magnum013/omega-enriched-state-spaces/actions/workflows/ci_audit.yml)
[![License: CC BY-NC-ND 4.0](https://img.shields.io/badge/License-CC%20BY--NC--ND%204.0-lightgrey.svg)](https://creativecommons.org/licenses/by-nc-nd/4.0/)

**Author:** Luan Borges Fernandes — *Ocean Systems Research Division / Projeto Ômega* (Guarulhos, SP, Brazil)  
**Primary Monograph (Zenodo v2.0):** [`10.5281/zenodo.24798749`](https://doi.org/10.5281/zenodo.24798749) · **Quantum Kernel v2 (Zenodo):** [`10.5281/zenodo.25777842`](https://doi.org/10.5281/zenodo.25777842)  
**Discrete Provenance (AIDH):** [`10.5281/zenodo.22802518`](https://doi.org/10.5281/zenodo.22802518) · **$\Omega$-M.2:** [`10.5281/zenodo.21709145`](https://doi.org/10.5281/zenodo.21709145) · **Causal Bridge Clock:** [`10.5281/zenodo.23019172`](https://doi.org/10.5281/zenodo.23019172)

---

## Overview

Classical phase spaces, Hilbert spaces, and memoryless Wasserstein gradient flows define physical states purely through instantaneous configurations, discarding the causal history that produced them. This repository hosts the **continuous Enriched State Space** $\mathcal{E} = \mathcal{M} \times \mathcal{P}_2(\mathcal{X})$ with state pairs $\xi(t) = \big(L(\rho_t), \, M(\Theta_t)\big)$, together with its reproducible numerical ablations and discrete AIDH provenance.

### Key Verified Results
1. **Continuous Limit Theorem ($B^* \to \mathcal{M}$):** Discrete AIDH history sums over Lipschitz-continuous observables converge at $\mathcal{O}(\Delta s)$ (slope `1.0156`, error `3.996e-4` at $N=1024$) and $\mathcal{O}(\Delta s^2)$ (slope `2.0002`, error `4.789e-7` at $N=1024$) to $\Theta_{\mu\nu}(x,t) = \int_0^t \mathcal{K}(t-s)\,\mathbb{T}_{\mu\nu}[\rho(x,s)]\,ds$.
2. **Controlled $W_2$-Wasserstein PDE Ablation (`src/auditoria_estados_enriquecidos.py`):** Two opposing causal histories reach virtually identical marginals at $t^* = 2.0$ ($W_2 = 8.77 \times 10^{-4}$, $\Theta = \mp 0.3360$). Under zero external forcing ($t > t^*$), the memoryless Markovian flow ($\mathcal{K} \equiv 0$) collapses to $W_2 = 1.19 \times 10^{-6}$, while the enriched flow ($\mathcal{K} \neq 0$) splits up to $W_2 = 0.9792$ (**$8.2 \times 10^5$-fold empirical separation**).
3. **Covariant Schwarzschild Causal Triad (`src/simulacao_contraste_cone_vs_mare_nao_markoviana_v2_covariante.py`):** Bianchi-enforced orthogonal four-force projection $F^\sigma_{\mathrm{mem}} = -\gamma H n^\sigma$ ($U_\sigma F^\sigma_{\mathrm{mem}} \equiv 0$) preserves mass-shell normalization ($\|U^2 + 1\| \le 2.9 \times 10^{-11}$) and enforces strict subluminal protection $u_{\mathrm{cone}} - dr/dv = 1/[2(U^v)^2] > 0$ up to $\gamma = 5.0$ and $E_0 = 50.01$, delaying horizon crossing by $1.70\times$ at baseline ($v_h: 10.225\,M \to 17.377\,M$) while recovering local GR ($1.02\times$) in ultra-relativistic infall.
4. **Non-Markovian GKSL Quantum Kernel v2 & AIDH Scar Rule ([`10.5281/zenodo.25777842`](https://doi.org/10.5281/zenodo.25777842), `quantum_kernel_v2/`):** Rotation-invariant circular $W_1(\mathbb{S}^1)$, non-negative Spohn NESS entropy production ($\dot{\Sigma}_{\mathrm{Spohn}} \ge 0$), $O(1)$ AIDH scar rule $\Delta(H) = |H| + N(H)$ (`5/5` tests), `24/24` pre-registered multi-shock wins across prime and composite rings $M \in \{7, 11, 12, 13, 17, 24\}$, and NVIDIA L4 CUDA `complex128` verification (`21.1%–22.4%` recovery speedup up to $M = 96$ under $\lambda = 3/M$; `100.00%` win rate over `512` random trajectories in $M = 17, 24$ with $Z > +670\sigma$).

---

## Repository Structure

```text
omega-enriched-state-spaces/
├── treatise/
│   ├── ENRICHED_STATE_SPACES_TREATISE.pdf          # Typeset monograph (7 pages)
│   ├── ENRICHED_STATE_SPACES_TREATISE.md           # Full Markdown source
│   ├── ENRICHED_STATE_SPACES_TREATISE.html         # Standalone HTML
│   ├── MANIFESTO_ESTADOS_ENRIQUECIDOS_SHA256.txt   # Zenodo v2.0 SHA-256 manifest
│   └── figures/                                    # Diagnostic figures
├── src/
│   ├── auditoria_estados_enriquecidos.py           # Continuous limit & W2 PDE ablation
│   ├── audit_metrics.json                          # Verified W2 metrics
│   ├── simulacao_contraste_cone_vs_mare_nao_markoviana_v2_covariante.py
│   └── audit_metrics_schwarzschild_v2_covariante.json
├── provenance/
│   ├── AIDH_Harmonic_Inflection_Algebra_Provenance_Treatise.pdf
│   └── AIDH_Harmonic_Inflection_Algebra_Provenance_Treatise.md
├── quantum_kernel_v2/
│   ├── src/                                        # GKSL Quantum Kernel v2, AIDH (q,r) & GPU L4 notebooks
│   ├── docs/DOSSIE_CONSOLIDADO_KERNEL_QUANTICO_V2.md
│   └── data/                                       # SHA-256 pre-registration, telemetry & plots
├── .github/workflows/ci_audit.yml                  # Automated CI verification
├── CITATION.cff
├── LICENSE
└── requirements.txt
```

---

## Quick Verification

```bash
pip install -r requirements.txt
python src/auditoria_estados_enriquecidos.py
python src/simulacao_contraste_cone_vs_mare_nao_markoviana_v2_covariante.py
python quantum_kernel_v2/src/kernel_omega_gksl_repulsao_anel_v2.py
python quantum_kernel_v2/src/verificacao_aidh_delta_qr.py
python quantum_kernel_v2/src/braco_peierls_holonomia_u1.py
```
