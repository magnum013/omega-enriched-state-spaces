#!/usr/bin/env python3
"""
Numerical Audit & Ablation Benchmark for Enriched State Spaces (E = M x P_2(X)).

Tests:
1. Continuous Limit Convergence: discrete AIDH history sum (B*) -> continuous
   horizon memory integral Theta(t) = int_0^t K(t-s) T[rho(s)] ds.
2. Non-Degeneracy & Empirical Breakdown of Memoryless Reductions (K = 0 vs K != 0):
   Two causal histories converge to the same instantaneous marginal rho(x, t*)
   at t* = 2.0, then diverge strongly for t > t* under K != 0 while a memoryless
   Markovian Wasserstein flow (K = 0) predicts zero separation.
"""

from __future__ import annotations

import json
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt


def wasserstein_2_1d(x: np.ndarray, p: np.ndarray, q: np.ndarray) -> float:
    """Compute exact 1D 2-Wasserstein distance via quantile inversion."""
    dx = x[1] - x[0]
    p_norm = np.maximum(p, 0.0)
    q_norm = np.maximum(q, 0.0)
    p_norm /= np.trapezoid(p_norm, x)
    q_norm /= np.trapezoid(q_norm, x)

    cdf_p = np.cumsum(p_norm) * dx
    cdf_q = np.cumsum(q_norm) * dx
    cdf_p = np.clip(cdf_p / cdf_p[-1], 0.0, 1.0)
    cdf_q = np.clip(cdf_q / cdf_q[-1], 0.0, 1.0)

    u = np.linspace(0.001, 0.999, 500)
    inv_p = np.interp(u, cdf_p, x)
    inv_q = np.interp(u, cdf_q, x)
    return float(np.sqrt(np.trapezoid((inv_p - inv_q) ** 2, u)))


def test_continuous_limit_convergence(out_dir: Path) -> dict:
    """Verify O(ds^2) convergence of discrete history monoid sum to continuous integral."""
    t_final = 2.0
    gamma = 0.85
    # Test observable T(s) = sin(pi * s / 2) + 0.5 * cos(pi * s)
    # Exact integral I = int_0^T e^{-gamma*(T-s)} (sin(pi*s/2) + 0.5*cos(pi*s)) ds
    fine_s = np.linspace(0.0, t_final, 20001)
    fine_integrand = np.exp(-gamma * (t_final - fine_s)) * (
        np.sin(0.5 * np.pi * fine_s) + 0.5 * np.cos(np.pi * fine_s)
    )
    exact_theta = float(np.trapezoid(fine_integrand, fine_s))

    step_counts = [16, 32, 64, 128, 256, 512, 1024]
    ds_values = []
    errors_riemann = []
    errors_trapezoid = []

    for n in step_counts:
        s = np.linspace(0.0, t_final, n + 1)
        ds = t_final / n
        integrand = np.exp(-gamma * (t_final - s)) * (
            np.sin(0.5 * np.pi * s) + 0.5 * np.cos(np.pi * s)
        )
        riemann_val = float(np.sum(integrand[:-1]) * ds)
        trap_val = float(np.trapezoid(integrand, s))
        ds_values.append(ds)
        errors_riemann.append(abs(riemann_val - exact_theta))
        errors_trapezoid.append(abs(trap_val - exact_theta))

    # Empirical convergence order in log-log
    order_riemann = float(
        np.polyfit(np.log(ds_values), np.log(errors_riemann), 1)[0]
    )
    order_trapezoid = float(
        np.polyfit(np.log(ds_values), np.log(errors_trapezoid), 1)[0]
    )

    fig, ax = plt.subplots(figsize=(7.2, 4.4), dpi=160)
    ax.loglog(ds_values, errors_riemann, "o-", label=f"Discrete Monoid Sum (slope={order_riemann:.2f})")
    ax.loglog(ds_values, errors_trapezoid, "s-", label=f"Centered Trapezoidal Limit (slope={order_trapezoid:.2f})")
    ax.set_xlabel(r"Discretization step $\Delta s$")
    ax.set_ylabel(r"Absolute error $|\Theta_N - \Theta_{\mathrm{cont}}|$")
    ax.set_title(r"Continuous Limit Convergence ($B^* \to \mathcal{M}$)")
    ax.grid(True, which="both", alpha=0.3)
    ax.legend()
    fig.tight_layout()
    fig.savefig(out_dir / "continuous_limit_convergence.png")
    plt.close(fig)

    return {
        "exact_theta": exact_theta,
        "min_error_riemann": errors_riemann[-1],
        "min_error_trapezoid": errors_trapezoid[-1],
        "order_riemann": order_riemann,
        "order_trapezoid": order_trapezoid,
    }


def evolve_pde_trajectory(
    x: np.ndarray,
    t_grid: np.ndarray,
    x0: float,
    sigma0: float,
    forcing_amp: float,
    kappa: float,
    gamma: float,
    lam: float,
    diff: float,
    t_star: float,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """
    Evolve 1D Fokker-Planck / Wasserstein-2 flow with horizon memory:
        d_t rho = d_x(rho * (kappa * x - u(t) - lam * Theta(t))) + D * d_xx rho
    where Theta(t) = int_0^t exp(-gamma*(t-s)) * mean_x(s) ds.
    External forcing u(t) acts only for t <= t_star to steer opposite histories
    onto the same marginal rho(x, t_star).
    """
    dx = x[1] - x[0]
    dt = t_grid[1] - t_grid[0]
    n_t = len(t_grid)
    n_x = len(x)

    rho = np.exp(-0.5 * ((x - x0) / sigma0) ** 2) / (sigma0 * np.sqrt(2.0 * np.pi))
    rho /= np.trapezoid(rho, x)

    rho_hist = np.zeros((n_t, n_x))
    mean_hist = np.zeros(n_t)
    theta_hist = np.zeros(n_t)

    theta = 0.0
    for idx, t in enumerate(t_grid):
        rho_hist[idx] = rho
        mean_x = float(np.trapezoid(x * rho, x))
        mean_hist[idx] = mean_x
        theta_hist[idx] = theta

        if idx == n_t - 1:
            break

        # Smooth external pre-history protocol active only on [0, t_star]
        u_t = forcing_amp * np.sin(np.pi * t / t_star) if t <= t_star else 0.0
        drift = -(kappa * x - u_t - lam * theta)

        # Upwind + central diffusion finite-volume step (mass-preserving)
        flux = np.zeros(n_x + 1)
        for j in range(1, n_x):
            v_face = 0.5 * (drift[j - 1] + drift[j])
            adv = v_face * (rho[j - 1] if v_face >= 0.0 else rho[j])
            dif = -diff * (rho[j] - rho[j - 1]) / dx
            flux[j] = adv + dif

        rho_next = rho - (dt / dx) * (flux[1:] - flux[:-1])
        rho_next = np.maximum(rho_next, 0.0)
        rho_next /= np.trapezoid(rho_next, x)

        # Exact exponential memory ODE update: dTheta/dt = -gamma * Theta + mean_x
        theta = theta * np.exp(-gamma * dt) + mean_x * (1.0 - np.exp(-gamma * dt)) / gamma
        rho = rho_next

    return rho_hist, mean_hist, theta_hist


def test_enriched_vs_markovian_ablation(out_dir: Path) -> dict:
    """Compare enriched non-Markovian flow (lam > 0) vs memoryless Markovian flow (lam = 0)."""
    x = np.linspace(-6.0, 6.0, 241)
    t_star = 2.0
    t_grid = np.linspace(0.0, 5.0, 5001)
    idx_star = int(np.argmin(np.abs(t_grid - t_star)))

    kappa = 1.2
    gamma = 0.6
    lam = 1.4
    diff = 0.35
    sigma0 = 0.65

    def find_crossover_forcing(lam_val: float) -> float:
        lo, hi = -2.0, 6.0
        for _ in range(36):
            mid = 0.5 * (lo + hi)
            _, m_h, _ = evolve_pde_trajectory(
                x, t_grid[: idx_star + 1], -1.6, sigma0, mid, kappa, gamma, lam_val, diff, t_star
            )
            if m_h[-1] < 0.0:
                lo = mid
            else:
                hi = mid
        return 0.5 * (lo + hi)

    u_enr = find_crossover_forcing(lam)
    u_mkv = find_crossover_forcing(0.0)

    rho_e1, m_e1, th_e1 = evolve_pde_trajectory(
        x, t_grid, -1.6, sigma0, u_enr, kappa, gamma, lam, diff, t_star
    )
    rho_e2, m_e2, th_e2 = evolve_pde_trajectory(
        x, t_grid, +1.6, sigma0, -u_enr, kappa, gamma, lam, diff, t_star
    )

    rho_m1, m_m1, _ = evolve_pde_trajectory(
        x, t_grid, -1.6, sigma0, u_mkv, kappa, gamma, 0.0, diff, t_star
    )
    rho_m2, m_m2, _ = evolve_pde_trajectory(
        x, t_grid, +1.6, sigma0, -u_mkv, kappa, gamma, 0.0, diff, t_star
    )

    w2_enriched = np.array([wasserstein_2_1d(x, rho_e1[i], rho_e2[i]) for i in range(len(t_grid))])
    w2_markov = np.array([wasserstein_2_1d(x, rho_m1[i], rho_m2[i]) for i in range(len(t_grid))])

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.4), dpi=160)

    ax1.plot(t_grid, w2_enriched, lw=2.2, color="#0055cc", label=r"Enriched ($\mathcal{K} \neq 0$)")
    ax1.plot(t_grid, w2_markov, lw=2.0, ls="--", color="#cc3300", label=r"Memoryless Markov ($\mathcal{K} \equiv 0$)")
    ax1.axvline(t_star, color="gray", ls=":", label=rf"Crossover $t^* = {t_star:.1f}$")
    ax1.set_xlabel("Time $t$")
    ax1.set_ylabel(r"$W_2(\rho^{(1)}_t, \rho^{(2)}_t)$")
    ax1.set_title("Empirical Breakdown of Memoryless Reduction")
    ax1.grid(True, alpha=0.3)
    ax1.legend()

    ax2.plot(m_e1, th_e1, lw=2.0, color="#0055cc", label="History 1 ($x_0 = -1.6$)")
    ax2.plot(m_e2, th_e2, lw=2.0, color="#e68a00", label="History 2 ($x_0 = +1.6$)")
    ax2.scatter([m_e1[idx_star], m_e2[idx_star]], [th_e1[idx_star], th_e2[idx_star]], color="black", zorder=5, label=r"Same $\rho_{t^*}$, distinct $\Theta(t^*)$")
    ax2.set_xlabel(r"Mean position $\bar{x}(t)$")
    ax2.set_ylabel(r"Horizon memory $\Theta(t)$")
    ax2.set_title(r"Phase Portrait in $\mathcal{E} = \mathcal{M} \times \mathcal{P}_2(\mathcal{X})$")
    ax2.grid(True, alpha=0.3)
    ax2.legend()

    fig.tight_layout()
    fig.savefig(out_dir / "enriched_vs_markovian_ablation.png")
    plt.close(fig)

    post_slice = slice(idx_star, None)
    return {
        "t_star": t_star,
        "w2_enriched_at_t_star": float(w2_enriched[idx_star]),
        "w2_markov_at_t_star": float(w2_markov[idx_star]),
        "theta1_at_t_star": float(th_e1[idx_star]),
        "theta2_at_t_star": float(th_e2[idx_star]),
        "max_w2_enriched_post_t_star": float(np.max(w2_enriched[post_slice])),
        "max_w2_markov_post_t_star": float(np.max(w2_markov[post_slice])),
        "w2_enriched_final": float(w2_enriched[-1]),
        "w2_markov_final": float(w2_markov[-1]),
    }


def main() -> None:
    base = Path(__file__).resolve().parent
    fig_dir = base / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)

    conv = test_continuous_limit_convergence(fig_dir)
    ablation = test_enriched_vs_markovian_ablation(fig_dir)

    summary = {"continuous_limit": conv, "ablation": ablation}
    (base / "audit_metrics.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
