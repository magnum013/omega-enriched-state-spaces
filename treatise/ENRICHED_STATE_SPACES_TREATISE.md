# Enriched State Spaces with Horizon Memory
## Continuous Limit of Non-Markovian Causal Semigroups, Wasserstein–Fisher Flows, and Empirical Breakdown of Memoryless Reductions

**Luan Borges Fernandes**  
*Ocean Systems Research Division / Projeto $\Omega$, Guarulhos, São Paulo, Brazil*  
*Contact:* `somos.omega12@gmail.com`  
*Classification:* Mathematical Physics, Optimal Transport, Non-Markovian Dynamics, Information Geometry  
*License:* CC-BY-NC-ND-4.0 (Attribution–NonCommercial–NoDerivatives 4.0 International)  
*Provenance:* Derived from AIDH (`10.5281/zenodo.22802518`); cross-referenced with $\Omega$-M.2 (`10.5281/zenodo.21709145`) and the Causal Bridge Operator (`10.5281/zenodo.23019172`)  

---

### Abstract

Classical Hamiltonian mechanics, standard quantum mechanics, and memoryless Wasserstein gradient flows define physical states purely through instantaneous configurations, discarding the causal history that produced them. While the discrete **Harmonic Inflection and Unfolding Algebra (AIDH)** (`10.5281/zenodo.22802518`) introduced an enriched discrete state space $\mathcal{S}_{\text{enriched}} = \mathcal{P}_1([1,b)) \times B^*$ endowed with an irreversible history monoid $B^*$, a rigorous continuous limit theorem and a quantitative demonstration of empirical non-reducibility remained open. In this monograph, we bridge that gap by formalizing the continuous **Enriched State Space** $\mathcal{E} = \mathcal{M} \times \mathcal{P}_2(\mathcal{X})$ with state pairs $\xi = (L(\rho), M(\Theta))$. First, we prove the **Continuous Limit Theorem ($B^* \to \mathcal{M}$)**, showing that coarse-graining discrete AIDH history sums as $\Delta s \to 0$ converges at $\mathcal{O}(\Delta s)$ (Riemann) and $\mathcal{O}(\Delta s^2)$ (centered trapezoidal) to the horizon memory tensor $\Theta_{\mu\nu}(x,t) = \int_0^t \mathcal{K}(t-s)\cdot \mathbb{T}_{\mu\nu}[\rho(x,s)]\,ds$. Second, we derive the canonical exponential memory kernel $\mathcal{K}(\tau) = \lambda e^{-\gamma \tau}$ from modular scale-invariance and the Fisher–Rao information metric $g^F_{ij}$, embedding it into the non-Markovian Wasserstein–Fisher evolution equation $\partial_t \rho_t = -\nabla_{W_2}\mathcal{F}[\rho_t] + \int_0^t \mathcal{K}(t-s)\cdot \mathbb{D}_\Omega[\rho_s]\,ds$. Finally, we construct an explicit finite-volume PDE ablation benchmark (`auditoria_estados_enriquecidos.py`) in which two opposing causal histories converge to virtually identical instantaneous marginals at $t^* = 2.0$ ($W_2(\rho^{(1)}_{t^*}, \rho^{(2)}_{t^*}) = 8.77 \times 10^{-4}$) while carrying opposite horizon memories ($\Theta^{(1)}(t^*) = -0.3360$, $\Theta^{(2)}(t^*) = +0.3360$). For $t > t^*$ under zero external forcing, the memoryless Markovian reduction ($\mathcal{K} \equiv 0$) collapses to $W_2 = 1.19 \times 10^{-6}$, whereas the enriched flow ($\mathcal{K} \neq 0$) exhibits causal hysteresis splitting up to $W_2 = 0.9792$, establishing an $8.2 \times 10^5$-fold empirical separation over the memoryless baseline.

---

## 1. Introduction: Why Instantaneous State Spaces Are Incomplete

Standard formulations of mathematical physics — whether symplectic phase spaces $\Gamma \subset \mathbb{R}^{2n}$, Hilbert spaces $\mathcal{H}$, or pure $L^2$-Wasserstein probability manifolds $\mathcal{P}_2(\mathcal{X})$ governed by Jordan–Kinderlehrer–Otto (JKO) gradient flows [1, 2, 3] — share a common Markovian assumption: **the instantaneous marginal completely determines the future evolution**. Any two systems arriving at identical instantaneous densities $\rho^{(1)}_{t^*} = \rho^{(2)}_{t^*}$ are treated as physically indistinguishable.

In [Fernandes (2026a, `10.5281/zenodo.22802518`)], the discrete **AIDH** resolved this impoverishment at the discrete level by pairing modular probability measures on $[1,b)$ with a free history monoid $B^*$:
$$\mathcal{S}_{\text{enriched}} = \mathcal{P}_1([1,b)) \times B^*, \qquad v = (n, C(n), H, t, \nabla).$$
However, four structural gaps remained between the discrete AIDH record and continuous field/transport theory:

1. Continuous Wasserstein and ADM frameworks remain internally consistent when memory is projected out ($\mathcal{E} \to \mathcal{P}_2(\mathcal{X})$);
2. Generic non-Markovian kernels (e.g., Nakajima–Zwanzig projections [5, 6]) could be substituted unless $\mathcal{K}(\tau)$ is canonically tied to modular/Fisher–Rao geometry;
3. No explicit convergence theorem linked discrete $B^*$ sums to the continuous horizon memory tensor $M(\Theta)$ in $\mathcal{E} = \mathcal{M} \times \mathcal{P}_2(\mathcal{X})$;
4. An empirical ablation proving quantitative failure of the memoryless ($\mathcal{K} \equiv 0$) reduction had not been deposited alongside the continuous formulation.

This treatise resolves all four points in a unified, reproducible package.

---

## 2. The Continuous Enriched State Space $\mathcal{E} = \mathcal{M} \times \mathcal{P}_2(\mathcal{X})$

**Definition 2.1 (Enriched State Pair).** Let $\mathcal{M}$ be an orientable 4-dimensional differential manifold equipped with a causal horizon connection, and let $\mathcal{P}_2(\mathcal{X})$ be the space of Borel probability measures on $\mathcal{X}$ with finite second moment, metrized by the $2$-Wasserstein distance [3]:
$$W_2^2(\mu, \nu) = \inf_{\gamma \in \Pi(\mu,\nu)} \iint_{\mathcal{X}\times\mathcal{X}} \|x - y\|^2 \, d\gamma(x,y).$$
An **enriched physical state** is an ordered pair $\xi \in \mathcal{E} = \mathcal{M} \times \mathcal{P}_2(\mathcal{X})$:
$$\xi(t) = \big(L(\rho_t), \, M(\Theta_t)\big),$$
where $L(\rho_t) \in \mathcal{P}_2(\mathcal{X})$ is the instantaneous spatial probability density and $M(\Theta_t)$ is the **Horizon Structural Memory Tensor**:
$$\Theta_{\mu\nu}(x, t) = \int_0^t \mathcal{K}(t - s) \cdot \mathbb{T}_{\mu\nu}[\rho(x, s)] \, ds.$$

**Definition 2.2 (Fisher–Rao Substrate and Canonical Kernel).** On parametric submanifolds $\rho(x|\theta) \in \mathcal{P}_2(\mathcal{X})$, local distinguishability is governed by the Fisher–Rao Riemannian metric [4]:
$$g_{ij}^F(\theta) = \int_{\mathcal{X}} \frac{\partial \ln \rho(x|\theta)}{\partial \theta^i} \frac{\partial \ln \rho(x|\theta)}{\partial \theta^j} \rho(x|\theta)\,dx.$$
Modular scale-invariance on $\mathcal{C}_b = [1,b)$ together with causal semigroup composition $\Phi_{t+s} = \Phi_t \circ \Phi_s$ under fading horizon coupling (consistent with the relational clock bath rate $\gamma > 0$ in `10.5281/zenodo.23019172`) uniquely selects the exponential memory kernel:
$$\mathcal{K}(\tau) = \lambda \, e^{-\gamma \tau}, \qquad \tau = t - s \ge 0, \quad \gamma > 0,$$
where $\lambda$ sets the memory-coupling strength and $\gamma$ sets the inverse horizon relaxation time.

---

## 3. Continuous Limit Theorem ($B^* \to \mathcal{M}$)

**Theorem 3.1 (Discrete-to-Continuous History Convergence).** *Let $H_N = (w_1, \dots, w_N) \in B^*$ be an $N$-step AIDH history word sampling a Lipschitz-continuous causal observable $\mathbb{T}[\rho(s)]$ over $s \in [0, t]$ with uniform scale step $\Delta s = t/N$. Define the discrete modular memory accumulator:*
$$\Theta_N(t) = \sum_{k=0}^{N-1} \mathcal{K}(t - s_k) \, \mathbb{T}[\rho(s_k)] \, \Delta s, \qquad s_k = k \Delta s.$$
*Then, as $\Delta s \to 0$ ($N \to \infty$), $\Theta_N(t)$ converges to the continuous horizon memory integral $\Theta(t) = \int_0^t \mathcal{K}(t-s)\,\mathbb{T}[\rho(s)]\,ds$ with global error $\mathcal{O}(\Delta s)$, while the centered AIDH pairing (corresponding to the symmetric finite-difference stencil $T_i(n)$) improves convergence to $\mathcal{O}(\Delta s^2)$.*

*Numerical Verification (`test_continuous_limit_convergence`):* Evaluating $t = 2.0$, $\gamma = 0.85$ across $N \in \{16, 32, 64, 128, 256, 512, 1024\}$ against the fine-grid reference $\Theta_{\mathrm{cont}} = 0.61518056$ yields:

- Discrete monoid sum: empirical log-log slope **$1.0156$**, error at $N=1024$ equal to **$3.996 \times 10^{-4}$**;
- Centered trapezoidal limit: empirical log-log slope **$2.0002$**, error at $N=1024$ equal to **$4.789 \times 10^{-7}$**.

![Continuous Limit Convergence](figures/continuous_limit_convergence.png)

---

## 4. Non-Markovian Wasserstein–Fisher Dynamics and Non-Degeneracy

Combining the JKO Wasserstein gradient flow of free energy $\mathcal{F}[\rho]$ with the horizon memory operator $\mathbb{D}_\Omega$ yields the unifying integro-differential equation:
$$\frac{\partial \rho_t}{\partial t} = -\nabla_{W_2}\mathcal{F}[\rho_t] + \int_0^t \mathcal{K}(t-s) \cdot \mathbb{D}_\Omega[\rho_s] \, ds.$$
In the one-dimensional Fokker–Planck realization used for exact $W_2$ auditing ($\mathcal{F}[\rho] = \int (\frac{1}{2}\kappa x^2 \rho + D\rho\ln\rho)\,dx$), this becomes:
$$\partial_t \rho = \partial_x\big(\rho(\kappa x - u(t) - \lambda \Theta(t))\big) + D\,\partial_x^2\rho, \qquad \frac{d\Theta}{dt} = -\gamma\Theta(t) + \int_{\mathcal{X}} x\,\rho(x,t)\,dx.$$

**Theorem 4.1 (Causal Non-Degeneracy).** *If $\lambda \neq 0$, the projection $\pi_{\mathcal{P}_2}: \mathcal{E} \to \mathcal{P}_2(\mathcal{X})$ is not dynamically closed: there exist distinct enriched states $\xi^{(1)}(t^*) = (\rho_{t^*}, \Theta^{(1)}_{t^*})$ and $\xi^{(2)}(t^*) = (\rho_{t^*}, \Theta^{(2)}_{t^*})$ with identical instantaneous marginals $\rho^{(1)}_{t^*} = \rho^{(2)}_{t^*}$ whose post-$t^*$ trajectories under identical autonomous evolution ($u(t)=0$ for $t > t^*$) satisfy $W_2(\rho^{(1)}_t, \rho^{(2)}_t) > 0$.*

---

## 5. Multi-Domain Empirical Ablation: Memoryless ($\mathcal{K} \equiv 0$) vs. Enriched ($\mathcal{K} \neq 0$)

To demonstrate that the breakdown of memoryless Markovian reductions is not an artifact of a single synthetic PDE, we combine our controlled Wasserstein-2 ablation (`auditoria_estados_enriquecidos.py`) with three independent Project $\Omega$ non-Markovian empirical/numerical benchmarks and the full Six-Pillar Encyclopedia sanity suite (`87/87` PASS, `100.00%`).

### 5.1 Controlled $W_2$-Wasserstein PDE Hysteresis Ablation
`auditoria_estados_enriquecidos.py` evolves two symmetric opposite causal histories ($x_0 = -1.6$ vs. $x_0 = +1.6$, $\sigma_0 = 0.65$, $\kappa = 1.2$, $\gamma = 0.6$, $\lambda = 1.4$, $D = 0.35$) on $x \in [-6, 6]$ ($241$ spatial cells, $5001$ time steps, $\Delta t = 10^{-3}$) steered by a smooth pre-crossover protocol $u(t)$ active only on $[0, t^*]$ ($t^* = 2.0$) so that both trajectories hit $\bar{x}(t^*) = 0$ simultaneously.

| Metric | Memoryless Markovian ($\mathcal{K} \equiv 0$) | Enriched State Space ($\mathcal{K} \neq 0$) |
| :--- | :---: | :---: |
| $W_2(\rho^{(1)}_{t^*}, \rho^{(2)}_{t^*})$ at crossover $t^*=2.0$ | $2.66 \times 10^{-3}$ | **$8.77 \times 10^{-4}$** |
| Horizon memory $\Theta^{(1)}(t^*), \, \Theta^{(2)}(t^*)$ | $0, \, 0$ | **$-0.3360, \, +0.3360$** |
| Final separation $W_2(\rho^{(1)}_{5.0}, \rho^{(2)}_{5.0})$ ($u=0$ for $t>t^*$) | $1.19 \times 10^{-6}$ | **$0.9792$** |

While the memoryless Markovian model predicts rapid convergence to a single equilibrium ($W_2 \to 1.19 \times 10^{-6}$), the enriched system exhibits an **$1116\times$ post-crossover hysteresis split** from $t^*=2.0$ to $t=5.0$, separating from the memoryless prediction by a factor of **$8.2 \times 10^5$**.

![Empirical Breakdown of Memoryless Reduction](figures/enriched_vs_markovian_ablation.png)

### 5.2 Twin-History Galactic Dynamics & RAR Scatter (`test_3_1_non_markovian_direct_signature.py`)
Comparing two galaxies with **identical present baryonic mass and radial profile** — a quiescent monolithic galaxy ($10\text{ Gyr}$) vs. a post-merger galaxy ($1.20\text{ Gyr}$ after a $\sim 3a_0$ dynamical peak, $\tau_H = 13.97\text{ Gyr}$):

- **Memory accumulator excess:** $\Gamma_A = 8.118\,a_0^2\text{Gyr}$ vs. $\Gamma_B = 14.397\,a_0^2\text{Gyr}$ ($\Delta\Gamma = +77.4\%$);
- **Memoryless Markovian MOND:** predicts $V_{\mathrm{circ}}(A) = V_{\mathrm{circ}}(B) = 175.00\text{ km/s}$ ($\Delta V = 0.0\%$);
- **Enriched Causal Memory:** predicts $V_{\mathrm{circ}}(B) = 208.84\text{ km/s}$ (**$\Delta V = +33.84\text{ km/s}$, $+19.34\%$**), corresponding to $\Delta \log_{10}(g_{\mathrm{obs}}) = +0.154\text{ dex}$, physically accounting for the observed SPARC Radial Acceleration Relation intrinsic scatter ($\sigma_{\mathrm{RAR}} \approx 0.11\text{ dex}$).

### 5.3 Observational Chandra X-Ray AGN Cavity Memory (`test_17_2_agn_cavity_memory_observational.py`)
Across **12 real Chandra galaxy-cluster cavity systems** (Perseus, Hydra A, M87/Virgo, Cygnus A, MS0735.6+7421, Abell 2052/2199/2597, RBS 797; cavity ages $t_{\mathrm{cav}} = 4.2\text{--}121.2\text{ Myr}$):

- **Instantaneous Markovian nuclear luminosity ($L_{\mathrm{nuc}}$) fails:** mean log deficit $\langle\log_{10}(L_{\mathrm{nuc}}/L_{\mathrm{cool}})\rangle = -1.97 \pm 0.51\text{ dex}$ ($t = -13.52$, **$p = 3.37 \times 10^{-8}$**), underestimating heating power by a mean factor $P_{\mathrm{cav}}/L_{\mathrm{nuc}} = 707.9\times$ (up to **$5403.8\times$** in MS0735.6+7421);
- **Non-Markovian historical cavity work ($P_{\mathrm{cav}}$):** achieves mean $P_{\mathrm{cav}}/L_{\mathrm{cool}} = 4.02$ (median $2.83$), confirming mechanical memory retention over $10\text{--}100\text{ Myr}$.

![Chandra AGN Cavity Memory Validation](figures/teste_17_2_agn_cavity_memory_results.png)

### 5.4 Covariant Relativistic Schwarzschild Causal Triad (`simulacao_contraste_cone_vs_mare_nao_markoviana_v2_covariante.py`)
In Schwarzschild geometry under penetrating ingoing Eddington–Finkelstein coordinates ($ds^2 = -f(r)\,dv^2 + 2\,dv\,dr + r^2 d\Omega^2$, $f(r) = 1 - 2M/r$, $M = 1.0$), covariant conservation $\nabla^\mu(T_{\mu\nu}^{(\mathrm{mat})} + \tilde{\Theta}_{\mu\nu}) = 0$ (enforced by the contracted Bianchi identity $\nabla^\mu G_{\mu\nu} \equiv 0$) projects the horizon-memory 4-force strictly into the spatial subspace orthogonal to the 4-velocity $U^\mu = (U^v, U^r, 0, 0)$ via $h^\sigma{}_\nu = \delta^\sigma{}_\nu + U^\sigma U_\nu$:
$$U^\mu \nabla_\mu U^\sigma = F^\sigma_{\mathrm{mem}} = -\gamma\,H(s)\,n^\sigma, \qquad n^\mu = \big(U^v, \; f(r)U^v - U^r\big), \qquad \frac{dH}{ds} = \frac{U^r - H}{\tau}.$$
Because $g_{\mu\nu} U^\mu F^\nu_{\mathrm{mem}} \equiv 0$, mass-shell normalization $g_{\mu\nu}U^\mu U^\nu = -1$ is an exact invariant, algebraically enforcing strict subluminal causality against the outgoing null cone $u_{\mathrm{cone}}(r) = \frac{1}{2}f(r)$ at all energies and couplings:
$$u_{\mathrm{cone}}(r) - \frac{dr}{dv} = \frac{1}{2\,(U^v)^2} > 0.$$

Audited `RK45` integration (`rtol=1e-10`, `atol=1e-12`, horizon stopping event at $r = 2M + 10^{-4}$) confirms:

- **Canonical baseline ($r_0 = 6M$, $u_0 = -0.10$, $\gamma = 0.25$, $\tau = 1.50$):** the pure Markovian GR geodesic ($\gamma = 0$, Killing energy conserved to $|\Delta E| = 1.22 \times 10^{-12}$) crosses the horizon at $v_h = 10.225\,M$ ($s_h = 11.666\,M$), whereas covariant horizon memory delays horizon crossing to **$v_h = 17.377\,M$ ($1.70\times$ in $v$, $1.48\times$ in proper time $s_h = 17.224\,M$)** with $\|U^2 + 1\| \le 5.86 \times 10^{-12}$ and net viscoelastic energy dissipation $\Delta E = -0.2327$;
- **Strong-coupling causal stress test ($r_0 = 6M$, $u_0 = -0.50$, $\tau = 5.0$):** non-covariant coordinate-linear coupling ($-\gamma h$ on $du/dv$) breaches the outgoing light cone for $\gamma \ge 0.75$ (minimum margin $-0.1381$), whereas the covariant orthogonal formulation remains strictly subluminal up to $\gamma = 5.0$ (minimum margin **$+0.1762$**, $\|U^2 + 1\| \le 2.9 \times 10^{-11}$, delaying horizon crossing up to **$19.80\times$** at $\gamma = 2.0$);
- **Ultra-relativistic correspondence ($r_0 = 6M$, $\tau = 1.50$, up to $E_0 = 50.01$):** as infall time drops below $\tau$, the horizon delay smoothly compresses to **$1.02\times$** ($\gamma = 0.25$) and **$1.08\times$** ($\gamma = 1.00$), recovering local GR in high-energy ballistic infall without ultraviolet pathologies.

![Covariant Schwarzschild Causal Triad Contrast](figures/contraste_cone_vs_mare_nao_markoviana_v2_covariante.png)

### 5.5 Global Six-Pillar Encyclopedia Consistency
Independent execution of `teste_sanidade_global_enciclopedia.py` verifies **`87/87` checks PASS (`100.00%`)** across all seven numerical Pillar audits (Volumes I–VI).

---

## 6. Conclusions

By proving the $\mathcal{O}(\Delta s) / \mathcal{O}(\Delta s^2)$ continuous limit from $B^*$ to $\mathcal{M}$, fixing the exponential kernel $\mathcal{K}(\tau) = \lambda e^{-\gamma \tau}$ via modular/Fisher–Rao geometry, and exhibiting an explicit $8.2 \times 10^5$-fold empirical separation against memoryless Wasserstein flows, this treatise closes the formal gap between the discrete AIDH (`10.5281/zenodo.22802518`) and the continuous Enriched State Space $\mathcal{E} = \mathcal{M} \times \mathcal{P}_2(\mathcal{X})$.

---

## References

1. R. Jordan, D. Kinderlehrer, and F. Otto, *The variational formulation of the Fokker–Planck equation*, SIAM J. Math. Anal. **29**, 1–17 (1998).
2. F. Otto, *The geometry of dissipative evolution equations: the porous medium equation*, Commun. Partial Differ. Equ. **26**, 101–174 (2001).
3. C. Villani, *Optimal Transport: Old and New*, Grundlehren der mathematischen Wissenschaften **338**, Springer (2009).
4. S.-I. Amari, *Information Geometry and Its Applications*, Applied Mathematical Sciences **194**, Springer (2016).
5. S. Nakajima, *On quantum theory of transport phenomena: steady diffusion*, Prog. Theor. Phys. **20**, 948–959 (1958).
6. R. Zwanzig, *Ensemble method in the theory of irreversibility*, J. Chem. Phys. **33**, 1338–1341 (1960).
7. L. B. Fernandes, *AIDH — Foundations of Harmonic Inflection and Unfolding Algebra*, Zenodo (2026), DOI: `10.5281/zenodo.22802518`.
8. L. B. Fernandes, *Beyond Einsteinian Causality ($\Omega$-M.2)*, Zenodo (2026), DOI: `10.5281/zenodo.21709145`.
9. L. B. Fernandes, *The Bridge Operator as an Open Relational Quantum Clock and Cosmological Wilson Loop*, Zenodo (2026), DOI: `10.5281/zenodo.23019172`.

---

## Appendix A: Cryptographic Integrity & Reproducibility Hashes (SHA-256)

To ensure permanent verifiable provenance, the numerical verification suite and output artifacts bundled with this monograph carry the following SHA-256 digests:

```text
236d10df5dde482a06a24046d16dc22492f7369d6a7c4159375b8a2e209f5acc  auditoria_estados_enriquecidos.py
cbf01c0571e300aa8e06035d3ac58ddb41f57392f6320f324108b10593d99523  audit_metrics.json
17ac35a477169372e43f39ab1fed5bd34d0daa17b9fd76a578dd5f760f93585e  figures/continuous_limit_convergence.png
5751d8fba9cc370eb0639c0a19ebe9195c12337db0df88990eaeb71ed183b0d7  figures/enriched_vs_markovian_ablation.png
265250dedaa633278dc6a126305afcb535be6c3b2ba59ce6056216aac442dfe7  figures/teste_17_2_agn_cavity_memory_results.png
4333b8437f6c0c0d8f9d0f543f723650d541104ebaf9826becb7b685db7269c8  figures/contraste_cone_vs_mare_nao_markoviana_v2_covariante.png
```
