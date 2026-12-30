# Projeto Ômega — Non-Markovian GKSL Quantum Feedback Kernel v2

**Author:** Luan Borges Fernandes (*Ocean Systems Research Division*, Guarulhos, SP, Brazil — `somos.omega12@gmail.com`)  
**Version:** `2.0.0` (Clean-Room Release, December 2026)  
**License:** `CC-BY-NC-ND-4.0` *(Attribution-NonCommercial-NoDerivatives 4.0 International)*  
**Copyright:** © 2026 Luan Borges Fernandes — *Ocean Systems Research Division / Projeto Ômega*. Open for academic citation and reproducible audit; commercial use and redistribution of derivative works require prior written authorization (`somos.omega12@gmail.com`).

---

## Overview

This clean-room software package contains the **Quantum Kernel v2** (`OmegaQuantumFeedbackKernelV2`) for non-Markovian open quantum dynamics on finite rings $\mathbb{Z}_M$ coupled to a repulsive causal memory field $\Delta_n(t)$, along with its discrete algebraic counterpart in **AIDH** ($\Delta(H) = |H| + N(H)$ on $\mathbb{Z} \times \mathbb{Z}_{12}$) and CUDA `complex128` GPU notebooks.

### Key Verified Results
1. **Exact Mathematical & Numerical Audit (`7/7` CPU checks):**
   - Rotation-invariant circular Wasserstein-1 metric $W_1(\mathbb{S}^1)$ (`spread = 5.55e-17` on $\mathbb{Z}_{12}$).
   - Non-negative Spohn relative entropy rate $\dot{\Sigma}_{\mathrm{Spohn}} = -\mathrm{Tr}(\mathcal{L}_\Delta[\rho](\ln\rho - \ln\rho_{\mathrm{ss}}(\Delta))) \ge 0$ capturing off-diagonal coherence dissipation ($J > 0, \mathcal{A} \neq 0$).
   - Second-order trapezoidal entropy quadrature, decoupled `step_rk4` / `diagnostics()`, and zero-division-safe unitary limit ($\gamma_0 = 0$, `||rho - U rho0 U^dag||_F = 1.28e-10`).
2. **Functional Form Demarcation (`log` vs. `linear`):**
   - At equal total entropy budget $\Sigma_T$, $V_n = \alpha\ln(1+\Delta_n)$ and $V_n = \alpha_{\mathrm{lin}}\Delta_n$ match within `< 1.5%` in recovery time (`t_rec`), showing the adaptive gain is not fine-tuned to the logarithm (which acts as a sublinear regularizer).
3. **SHA-256 Pre-Registered Multi-Shock Universality ($M \in \{7, 11, 12, 13, 17, 24\}$):**
   - `24/24` individual shock victories across both prime (`7, 11, 13, 17`) and composite (`12, 24`) rings (`-11.2%` to `-23.5%` faster recovery at equal $\Sigma_T$).
4. **GPU (`NVIDIA L4`, CUDA `complex128`) Scaling & Massive Ensemble:**
   - **Phase 3d scaling ($\lambda = 3/M$):** sustains a **`21.1%`–`22.4%`** recovery-time reduction up to $M = 96$ (`z_kernel = 1.958` vs. `z_markov = 1.990`), whereas fixed $\lambda = 0.25$ decays from `16.2%` to `7.4%`.
   - **512-trajectory stochastic ensemble:** **`100.00%`** win rate (`512/512`) in both $M = 17$ (`Z = +1641.21σ` vs. constant Markov, `+671.89σ` vs. temporal Markov) and $M = 24$ (`Z = +1240.01σ` / `+1030.17σ`).
5. **Discrete AIDH Closed Scar Rule (`5/5` unit tests):**
   - Verifies $\Delta(H) = |H| + N(H)$ with typed Euclidean division $(q_k, r_k) \in \mathbb{Z}_{\le 0} \times \mathbb{Z}_{12}$, preserving the Non-Inverse Mirror Theorem across all `144/144` pairs in $\mathbb{Z}_{12}^2$ and up to `10,000` random steps.

---

## Package Structure

* `src/kernel_omega_gksl_repulsao_anel_v2.py` — Core GKSL + repulsive memory kernel v2 & 7-check audit suite.
* `src/experimentos_v2_universalidade_spohn_peierls.py` — Log-vs-linear demarcation, pre-registered multi-shock universality, and open-chain Peierls arm.
* `src/braco_peierls_holonomia_u1.py` — Isolated closed-ring $U(1)$ Aharonov–Bohm holonomy interference test.
* `src/verificacao_aidh_delta_qr.py` — Exhaustive 5-test verification for $\Delta(H) = |H| + N(H)$ and $(q, r)$.
* `src/OMEGA_KERNEL_QUANTICO_V2_GPU_L4.ipynb` — PyTorch CUDA `complex128` notebook (Check 0, GPU-1 scaling, GPU-2 512-trajectory ensemble).
* `src/OMEGA_KERNEL_V2_LAMBDA_1_OVER_M_GPU.ipynb` — Fast GPU L4 notebook confirming the $\lambda = 3/M$ plateau up to $M = 96$.
* `docs/DOSSIE_CONSOLIDADO_KERNEL_QUANTICO_V2.md` — Full technical dossier (in Portuguese), including SI bench-scale mapping (`transmons` & optical ring traps).
* `data/` — SHA-256 pre-registration JSON, experiment outputs, telemetry CSV, and diagnostic plot.

## Quick Reproduction (CPU)

```bash
pip install -r requirements.txt
python src/kernel_omega_gksl_repulsao_anel_v2.py
python src/verificacao_aidh_delta_qr.py
python src/braco_peierls_holonomia_u1.py
python src/experimentos_v2_universalidade_spohn_peierls.py
```

## Explicit Scope & Caveats
* With a known cold-start pulse at $t = 0$, a pre-scheduled Markovian rate $\gamma_0(t)$ can outperform spatial memory; the structural advantage of $\Delta_n(t)$ applies to **unannounced perturbations / hot-engine regimes** at equal total $\Sigma_T$.
* SI mappings in `docs/` are dimensional order-of-magnitude translations, not microscopic hardware simulations.
