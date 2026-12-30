# -*- coding: utf-8 -*-
"""
ETAPA 2 DO ROTEIRO v2:
  (A) Demarcacao fenomenologica: V_n = alpha * ln(1 + Delta_n) ['log'] vs V_n = alpha_lin * Delta_n ['linear']
      comparados pelo MESMO orcamento entropico total Sigma_T (e tambem reportando Sigma_Spohn),
      tanto em partida fria quanto sob choque surpresa em M in {12, 18, 24}.
  (B) Teste de Universalidade Multi-Choque Pre-Registrado em M in {7, 11, 12, 13, 17, 24}:
      - Congela o protocolo e o hash SHA-256 ANTES da execucao em PREREGISTRO_MULTICHOQUE_UNIVERSALIDADE_V2.json.
      - Aplica K = 4 choques surpresa em instantes e sitios sorteados por semente fixa (seed = 20261229),
        testando aneis primos (7, 11, 13, 17) e multiplos de 12 (12, 24) contra:
          1) Markoviano com cronograma temporal (g_base + 4.0 * exp(-0.15 * t)) de mesmo Sigma_T;
          2) Markoviano de taxa constante (g_0 fixo) de mesmo Sigma_T.
"""

import hashlib
import json
import math
import os
import time
from typing import Dict, List, Tuple

import numpy as np

from kernel_omega_gksl_repulsao_anel_v2 import (
    KernelConfigV2,
    OmegaQuantumFeedbackKernelV2,
    QuantumOmegaStateV2,
    circular_w1_uniform,
)


BASE_DIR = os.path.dirname(os.path.abspath(__file__))
OUT_DIR = os.path.join(BASE_DIR, "resultados_kernel_quantico_v2")
os.makedirs(OUT_DIR, exist_ok=True)


# =============================================================================
# AUXILIAR: SIMULADOR MULTI-CHOQUE PARA KERNEL v2 E CONCORRENTES MARKOVIANOS
# =============================================================================

def run_kernel_multishock(
    M: int,
    shocks: List[Tuple[float, int]],
    T_total: float,
    dt: float = 0.02,
    alpha: float = 3.0,
    lam: float = 0.25,
    g0: float = 1.0,
    J: float = 0.8,
    A: float = 0.4,
    potential_law: str = "log",
    peierls_gain: float = 0.0,
    w1_thresh: float = 0.05,
    compute_spohn: bool = False,
) -> Dict[str, object]:
    cfg = KernelConfigV2(
        M=M,
        J=J,
        alpha=alpha,
        lam=lam,
        affinity_A=A,
        gamma_0=g0,
        dt=dt,
        coherent_tick_edge=False,
        potential_law=potential_law,  # type: ignore[arg-type]
        peierls_gain=peierls_gain,
        track_spohn_in_step=False,
    )
    kn = OmegaQuantumFeedbackKernelV2(cfg)
    st = kn.initial_localized_state(0)

    # Ordena choques por instante
    shock_steps = sorted([(int(round(ts / dt)), site % M, ts) for ts, site in shocks], key=lambda x: x[0])
    n_tot = int(round(T_total / dt))

    shock_ptr = 0
    active_shock_idx = -1
    active_shock_t = 0.0
    t_recs: List[float] = [math.inf] * len(shock_steps)
    spohn_acc = 0.0
    sp_prev = kn.spohn_entropy_rate(st.rho, st.delta) if compute_spohn else 0.0
    t_sp_prev = 0.0

    for step in range(1, n_tot + 1):
        # Verifica se ocorre choque exatamente antes deste passo
        while shock_ptr < len(shock_steps) and step == shock_steps[shock_ptr][0] + 1:
            _, s_site, s_time = shock_steps[shock_ptr]
            rho_s = np.zeros((M, M), dtype=np.complex128)
            rho_s[s_site, s_site] = 1.0 + 0.0j
            st = QuantumOmegaStateV2(
                rho=rho_s,
                delta=st.delta.copy(),
                sigma_acc=st.sigma_acc,
                sigma_spohn_acc=st.sigma_spohn_acc,
                t=st.t,
                step=st.step,
            )
            if compute_spohn:
                sp_prev = kn.spohn_entropy_rate(st.rho, st.delta)
                t_sp_prev = st.t
            active_shock_idx = shock_ptr
            active_shock_t = s_time
            shock_ptr += 1

        st = kn.step_rk4(st)

        if compute_spohn and (step % 50 == 0 or step == n_tot):
            sp_now = kn.spohn_entropy_rate(st.rho, st.delta)
            spohn_acc += 0.5 * (sp_prev + sp_now) * (st.t - t_sp_prev)
            sp_prev = sp_now
            t_sp_prev = st.t

        if active_shock_idx >= 0 and not math.isfinite(t_recs[active_shock_idx]):
            if step % 2 == 0 or step == n_tot:
                w1 = circular_w1_uniform(st.populations())
                if w1 <= w1_thresh:
                    t_recs[active_shock_idx] = st.t - active_shock_t

    w1_final = circular_w1_uniform(st.populations())
    return {
        "t_recs": t_recs,
        "mean_t_rec": float(np.mean(t_recs)),
        "w1_final": w1_final,
        "sigma_acc": st.sigma_acc,
        "spohn_acc": spohn_acc,
    }


def run_markov_schedule_multishock(
    M: int,
    shocks: List[Tuple[float, int]],
    T_total: float,
    g_base: float,
    g_amp: float,
    mu: float,
    dt: float = 0.02,
    J: float = 0.8,
    A: float = 0.4,
    w1_thresh: float = 0.05,
) -> Dict[str, object]:
    H = np.zeros((M, M), dtype=np.complex128)
    for n in range(M - 1):
        H[n + 1, n] -= J
        H[n, n + 1] -= J
    ep = math.exp(0.5 * A)
    em = math.exp(-0.5 * A)
    idx = np.arange(M)
    idx_p1 = (idx + 1) % M
    idx_m1 = (idx - 1) % M

    rho = np.zeros((M, M), dtype=np.complex128)
    rho[0, 0] = 1.0 + 0.0j

    shock_steps = sorted([(int(round(ts / dt)), site % M, ts) for ts, site in shocks], key=lambda x: x[0])
    n_tot = int(round(T_total / dt))
    shock_ptr = 0
    active_shock_idx = -1
    active_shock_t = 0.0
    t_recs: List[float] = [math.inf] * len(shock_steps)
    sig_acc = 0.0

    def rhs_and_sig(r: np.ndarray, t_cur: float) -> Tuple[np.ndarray, float]:
        g0 = g_base + g_amp * math.exp(-mu * t_cur)
        gp = g0 * ep
        gm = g0 * em
        dr = -1j * (H @ r - r @ H) - (gp + gm) * r
        diag_r = np.maximum(np.real(np.diag(r)), 0.0)
        inflow = np.zeros(M, dtype=np.float64)
        np.add.at(inflow, idx_p1, gp * diag_r)
        np.add.at(inflow, idx_m1, gm * diag_r)
        dr[idx, idx] += inflow
        # Em V=0 uniforme: sum_n (gp*p_n - gm*p_{n+1}) * A = (gp - gm) * A * sum(p_n)
        s_dot = float(np.sum((gp * diag_r - gm * diag_r[idx_p1]) * A))
        return dr, s_dot

    for step in range(1, n_tot + 1):
        while shock_ptr < len(shock_steps) and step == shock_steps[shock_ptr][0] + 1:
            _, s_site, s_time = shock_steps[shock_ptr]
            rho = np.zeros((M, M), dtype=np.complex128)
            rho[s_site, s_site] = 1.0 + 0.0j
            active_shock_idx = shock_ptr
            active_shock_t = s_time
            shock_ptr += 1

        t0 = (step - 1) * dt
        k1, sig0 = rhs_and_sig(rho, t0)
        k2, _ = rhs_and_sig(rho + 0.5 * dt * k1, t0 + 0.5 * dt)
        k3, _ = rhs_and_sig(rho + 0.5 * dt * k2, t0 + 0.5 * dt)
        k4, _ = rhs_and_sig(rho + dt * k3, t0 + dt)

        rho_next = rho + (dt / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)
        rho_next = 0.5 * (rho_next + rho_next.conj().T)
        rho_next /= float(np.real(np.trace(rho_next)))

        _, sig1 = rhs_and_sig(rho_next, t0 + dt)
        sig_acc += 0.5 * (sig0 + sig1) * dt
        rho = rho_next

        if active_shock_idx >= 0 and not math.isfinite(t_recs[active_shock_idx]):
            if step % 2 == 0 or step == n_tot:
                p = np.maximum(np.real(np.diag(rho)), 0.0)
                if circular_w1_uniform(p) <= w1_thresh:
                    t_recs[active_shock_idx] = step * dt - active_shock_t

    p_f = np.maximum(np.real(np.diag(rho)), 0.0)
    return {
        "t_recs": t_recs,
        "mean_t_rec": float(np.mean(t_recs)),
        "w1_final": circular_w1_uniform(p_f),
        "sigma_acc": sig_acc,
    }


def match_markov_budget(
    M: int,
    shocks: List[Tuple[float, int]],
    T_total: float,
    target_sigma: float,
    g_amp: float,
    mu: float,
    dt: float = 0.02,
) -> Tuple[float, Dict[str, object]]:
    lo, hi = 0.02, 4.0
    for _ in range(13):
        mid = 0.5 * (lo + hi)
        res = run_markov_schedule_multishock(M, shocks, T_total, mid, g_amp, mu, dt=dt)
        if float(res["sigma_acc"]) < target_sigma:
            lo = mid
        else:
            hi = mid
    gb = 0.5 * (lo + hi)
    return gb, run_markov_schedule_multishock(M, shocks, T_total, gb, g_amp, mu, dt=dt)


def match_linear_alpha_budget(
    M: int,
    shocks: List[Tuple[float, int]],
    T_total: float,
    target_sigma: float,
    lam: float = 0.25,
    dt: float = 0.02,
) -> Tuple[float, Dict[str, object]]:
    """Ajusta alpha_lin da lei linear V_n = alpha_lin * Delta_n para igualar exatamente o Sigma_T da lei log."""
    lo, hi = 0.0, 8.0
    for _ in range(13):
        mid = 0.5 * (lo + hi)
        res = run_kernel_multishock(
            M, shocks, T_total, dt=dt, alpha=mid, lam=lam, potential_law="linear", compute_spohn=False
        )
        if float(res["sigma_acc"]) < target_sigma:
            lo = mid
        else:
            hi = mid
    a_lin = 0.5 * (lo + hi)
    return a_lin, run_kernel_multishock(
        M, shocks, T_total, dt=dt, alpha=a_lin, lam=lam, potential_law="linear", compute_spohn=True
    )


# =============================================================================
# EXECUCAO PRINCIPAL: ITEM 5 (LOG VS LINEAR) + ITEM 6 (MULTI-CHOQUE UNIVERSAL) + ITEM 2 (PEIERLS ISOLADO)
# =============================================================================

def main() -> None:
    t0_wall = time.perf_counter()

    # -------------------------------------------------------------------------
    # PARTE A: DEMARCACAO LOG vs LINEAR (MESMO ORCAMENTO Sigma_T, CHOQUE UNICO t=20)
    # -------------------------------------------------------------------------
    print("=" * 100)
    print("PARTE A — DEMARCACAO FENOMENOLOGICA: V_n = alpha*ln(1+Delta_n) [LOG] vs V_n = alpha_lin*Delta_n [LINEAR]")
    print("Protocolo: Choque surpresa antipoda em t_shock = 20.0, T = 40.0, W_1(S^1) <= 0.05, MESMO Sigma_T")
    print("=" * 100)
    hdr_a = f"{'M':>4} {'Lei de Potencial':<32} {'alpha':>8} {'t_rec':>8} {'W1_S1(T)':>10} {'Sig_elos':>10} {'Sig_Spohn':>10}"
    print(hdr_a)
    print("-" * len(hdr_a))

    log_vs_lin_rows = []
    for M in (12, 18, 24):
        shocks_single = [(20.0, M // 2)]
        res_log = run_kernel_multishock(
            M, shocks_single, T_total=40.0, alpha=3.0, lam=0.25, potential_law="log", compute_spohn=True
        )
        a_lin, res_lin = match_linear_alpha_budget(
            M, shocks_single, T_total=40.0, target_sigma=float(res_log["sigma_acc"]), lam=0.25
        )
        print(
            f"{M:>4d} {'LOG: alpha * ln(1 + Delta_n)':<32} {3.0:8.3f} {res_log['mean_t_rec']:8.2f} "
            f"{res_log['w1_final']:10.4f} {res_log['sigma_acc']:10.4f} {res_log['spohn_acc']:10.4f}"
        )
        print(
            f"{M:>4d} {'LINEAR: alpha_lin * Delta_n':<32} {a_lin:8.3f} {res_lin['mean_t_rec']:8.2f} "
            f"{res_lin['w1_final']:10.4f} {res_lin['sigma_acc']:10.4f} {res_lin['spohn_acc']:10.4f}"
        )
        print("-" * len(hdr_a))
        log_vs_lin_rows.append((M, res_log, a_lin, res_lin))

    # -------------------------------------------------------------------------
    # PARTE B: PRE-REGISTRO MULTI-CHOQUE EM M in {7, 11, 12, 13, 17, 24}
    # -------------------------------------------------------------------------
    rng = np.random.default_rng(20261229)
    ring_sizes = [7, 11, 12, 13, 17, 24]
    # 4 choques com intervalos amplos para cada M atingir W_1(S^1) <= 0.05 (T_total = 110.0)
    # Instantes sorteados em janelas [16..20], [40..44], [64..68], [88..92]
    base_windows = [(16.0, 20.0), (40.0, 44.0), (64.0, 68.0), (88.0, 92.0)]
    schedule_by_M: Dict[str, List[Tuple[float, int]]] = {}
    for M in ring_sizes:
        shocks_m: List[Tuple[float, int]] = []
        prev_site = 0
        for lo_w, hi_w in base_windows:
            t_s = round(float(rng.uniform(lo_w, hi_w)), 2)
            # Escolhe sitio aleatorio distinto do anterior (deslocamento nao-trivial)
            offset = int(rng.integers(max(2, M // 4), max(3, (3 * M) // 4 + 1)))
            site_s = (prev_site + offset) % M
            shocks_m.append((t_s, site_s))
            prev_site = site_s
        schedule_by_M[str(M)] = shocks_m

    prereg_payload = {
        "protocol": "OMEGA_KERNEL_V2_MULTISHOCK_UNIVERSALITY_OOS",
        "frozen_before_execution": True,
        "seed": 20261229,
        "ring_sizes": ring_sizes,
        "candidate_fixed_params": {
            "alpha": 3.0,
            "lambda": 0.25,
            "J": 0.8,
            "affinity_A": 0.4,
            "gamma_0": 1.0,
            "potential_law": "log",
            "peierls_gain": 0.0,
            "coherent_tick_edge": False,
        },
        "metric": "circular_W1_S1 <= 0.05 mean recovery time across 4 surprise shocks at equal total Sigma_T",
        "T_total": 115.0,
        "dt": 0.02,
        "shocks_by_M": schedule_by_M,
    }
    prereg_path = os.path.join(OUT_DIR, "PREREGISTRO_MULTICHOQUE_UNIVERSALIDADE_V2.json")
    with open(prereg_path, "w", encoding="utf-8") as fp:
        json.dump(prereg_payload, fp, indent=2, ensure_ascii=False)
    prereg_sha = hashlib.sha256(open(prereg_path, "rb").read()).hexdigest()

    print("\n" + "=" * 100)
    print("PARTE B — UNIVERSALIDADE MULTI-CHOQUE PRE-REGISTRADA EM M in {7, 11, 12, 13, 17, 24}")
    print(f"Pre-registro JSON congelado: {prereg_path}")
    print(f"SHA-256 Pre-Registro: {prereg_sha}")
    print("=" * 100)
    hdr_b = f"{'M':>4} {'Tipo':<9} {'Modelo':<33} {'<t_rec>':>9} {'t_recs (4 choques)':<26} {'Sig_T':>8} {'Ganho':>9}"
    print(hdr_b)
    print("-" * len(hdr_b))

    multishock_summary = []
    for M in ring_sizes:
        shocks_m = schedule_by_M[str(M)]
        T_tot = 115.0
        res_k = run_kernel_multishock(M, shocks_m, T_tot, alpha=3.0, lam=0.25, potential_law="log")
        sig_target = float(res_k["sigma_acc"])
        gb_t, res_mt = match_markov_budget(M, shocks_m, T_tot, sig_target, g_amp=4.0, mu=0.15)
        gb_c, res_mc = match_markov_budget(M, shocks_m, T_tot, sig_target, g_amp=0.0, mu=0.0)

        tipo = "12k" if (M % 12 == 0) else "PRIMO"
        tr_k_str = ",".join(f"{x:.2f}" for x in res_k["t_recs"])  # type: ignore[union-attr]
        tr_t_str = ",".join(f"{x:.2f}" for x in res_mt["t_recs"])  # type: ignore[union-attr]
        tr_c_str = ",".join(f"{x:.2f}" for x in res_mc["t_recs"])  # type: ignore[union-attr]

        mk_k = float(res_k["mean_t_rec"])
        mk_t = float(res_mt["mean_t_rec"])
        mk_c = float(res_mc["mean_t_rec"])
        gain_vs_const = 100.0 * (mk_c - mk_k) / mk_c
        gain_vs_temp = 100.0 * (mk_t - mk_k) / mk_t

        print(f"{M:>4d} {tipo:<9} {'Kernel v2 (a=3.0, lam=0.25)':<33} {mk_k:9.2f} {tr_k_str:<26} {sig_target:8.3f} {'(alvo)':>9}")
        print(f"{M:>4d} {tipo:<9} {f'Markov tempo (gb={gb_t:.2f}+4e^-.15t)':<33} {mk_t:9.2f} {tr_t_str:<26} {res_mt['sigma_acc']:8.3f} {f'-{gain_vs_temp:.1f}%':>9}")
        print(f"{M:>4d} {tipo:<9} {f'Markov const (g0={gb_c:.2f})':<33} {mk_c:9.2f} {tr_c_str:<26} {res_mc['sigma_acc']:8.3f} {f'-{gain_vs_const:.1f}%':>9}")
        print("-" * len(hdr_b))

        multishock_summary.append({
            "M": M,
            "tipo": tipo,
            "shocks": shocks_m,
            "mean_t_rec_kernel": mk_k,
            "mean_t_rec_markov_temp": mk_t,
            "mean_t_rec_markov_const": mk_c,
            "gain_pct_vs_temp": gain_vs_temp,
            "gain_pct_vs_const": gain_vs_const,
            "sigma_T": sig_target,
        })

    # -------------------------------------------------------------------------
    # PARTE C: BRACO EXPERIMENTAL SEPARADO — FASE U(1) DE PEIERLS / OPERADOR PONTE
    # -------------------------------------------------------------------------
    print("\n" + "=" * 100)
    print("PARTE C — BRACO SEPARADO: FASE U(1) DE PEIERLS J*exp(i*eta*(Delta_{n+1}-Delta_n)) EM M = 12")
    print("Protocolo: Isola o efeito da fase U(1) mantendo alpha=3.0, lam=0.25, choque unico em t=20, T=40")
    print("=" * 100)
    hdr_c = f"{'peierls_gain (eta)':>20} {'t_rec':>9} {'W1_S1(T)':>10} {'Sig_elos':>10} {'Sig_Spohn':>10} {'Pico AIDH |D^2 W1|':>20}"
    print(hdr_c)
    print("-" * len(hdr_c))

    for eta in (0.0, 0.25, 0.50, 1.00, 1.5708):
        cfg_p = KernelConfigV2(M=12, J=0.8, alpha=3.0, lam=0.25, affinity_A=0.4, dt=0.02, peierls_gain=eta)
        kn_p = OmegaQuantumFeedbackKernelV2(cfg_p)
        st_p = kn_p.initial_localized_state(0)
        st_p, _ = kn_p.evolve(st_p, n_steps=1000, sample_every=50, compute_spohn_on_sample=True)
        rho_s = np.zeros((12, 12), dtype=np.complex128)
        rho_s[6, 6] = 1.0 + 0.0j
        st_s = QuantumOmegaStateV2(
            rho=rho_s, delta=st_p.delta.copy(), sigma_acc=st_p.sigma_acc,
            sigma_spohn_acc=st_p.sigma_spohn_acc, t=st_p.t, step=st_p.step
        )
        _, h_s = kn_p.evolve(st_s, n_steps=1000, sample_every=20, compute_spohn_on_sample=True)
        t_rec_p = next((r.t - 20.0 for r in h_s if r.W1_circ <= 0.05), math.inf)
        max_aidh = max(r.aidh_curv_w1 for r in h_s)
        tf_p = h_s[-1]
        print(
            f"{eta:20.4f} {t_rec_p:9.2f} {tf_p.W1_circ:10.4f} "
            f"{tf_p.sigma_acc:10.4f} {tf_p.sigma_spohn_acc:10.4f} {max_aidh:20.5f}"
        )

    # Salva resumo JSON consolidado
    res_json_path = os.path.join(OUT_DIR, "RESULTADOS_EXPERIMENTOS_V2.json")
    with open(res_json_path, "w", encoding="utf-8") as fp:
        json.dump(
            {
                "prereg_sha256": prereg_sha,
                "multishock_summary": multishock_summary,
            },
            fp,
            indent=2,
            ensure_ascii=False,
        )

    print(f"\nTempo total da bateria completa em CPU: {time.perf_counter() - t0_wall:.2f} s")
    print(f"Resumo salvo em: {res_json_path}")


if __name__ == "__main__":
    main()
