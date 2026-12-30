# -*- coding: utf-8 -*-
"""
BRACO EXPERIMENTAL SEPARADO (ETAPA 3 — ITEM 2):
Isola dois efeitos fisicos distintos da fase U(1) de Peierls / Operador Ponte no Kernel v2:
  1. Invariancia de Gauge em cadeia aberta (coherent_tick_edge=False):
     A fase local phi_n = eta*(Delta_{n+1}-Delta_n) numa arvore aberta e quase puro gauge
     (altera apenas < 0.05% no orcamento entropico via nao-comutatividade com D_Delta).
  2. Holonomia de Wilson nao-trivial Phi_B = sum_n phi_n no anel coerente fechado (coherent_tick_edge=True):
     Quando os pacotes horario e anti-horario colidem no sitio antipoda (ex.: M=6, t_int ~ 1.5),
     o fluxo fechado Phi_B mod 2*pi controla a interferencia construtiva (Phi_B = 0) vs
     destrutiva (Phi_B = pi, cancelamento exato de Aharonov-Bohm p_antipoda) e a velocidade de homogeneizacao!
"""

import math
import numpy as np
from kernel_omega_gksl_repulsao_anel_v2 import (
    KernelConfigV2,
    OmegaQuantumFeedbackKernelV2,
    QuantumOmegaStateV2,
)


class OmegaHolonomyRingKernel(OmegaQuantumFeedbackKernelV2):
    def __init__(self, cfg: KernelConfigV2, flux_phi_B: float):
        super().__init__(cfg)
        self.flux_phi_B = flux_phi_B

    def build_H_and_rates(self, delta: np.ndarray):
        H, gp, gm = super().build_H_and_rates(delta)
        if self.cfg.coherent_tick_edge and self.cfg.J != 0.0:
            pe = self.flux_phi_B / self.M
            hop = self.cfg.J * complex(math.cos(pe), math.sin(pe))
            for n in range(self.M):
                np1 = (n + 1) % self.M
                H[np1, n] = -hop
                H[n, np1] = -hop.conjugate()
        return H, gp, gm


def run_holonomy_flux_sweep() -> None:
    print("=" * 102)
    print("BRACO SEPARADO — HOLONOMIA U(1) DE AHARONOV-BOHM / OPERADOR PONTE (ANEL COERENTE FECHADO, M = 6)")
    print("Parametros: J = 1.2, gamma_0 = 0.25 (regime sub-amortecido coerente), alpha = 2.0, lam = 0.25, A = 0.0")
    print("=" * 102)
    hdr = f"{'Phi_B / pi':>11} {'t_hit(<=.05)':>13} {'p_antipoda(t=1.4)':>19} {'||rho_off||(t=1.4)':>20} {'Sig_Spohn(T=8)':>16} {'Pico AIDH |D^2 W1|':>20}"
    print(hdr)
    print("-" * len(hdr))

    M = 6
    dt = 0.01
    n_steps = 800  # T = 8.0
    step_probe = 140  # t = 1.40

    for mult_pi in (0.0, 0.25, 0.50, 0.75, 1.00):
        phi_B = mult_pi * math.pi
        cfg = KernelConfigV2(
            M=M, J=1.2, alpha=2.0, lam=0.25, affinity_A=0.0, gamma_0=0.25, dt=dt, coherent_tick_edge=True
        )
        kn = OmegaHolonomyRingKernel(cfg, flux_phi_B=phi_B)
        st = kn.initial_localized_state(0)
        cur = st.copy()
        p_anti_probe = 0.0
        coh_probe = 0.0
        for s in range(1, step_probe + 1):
            cur = kn.step_rk4(cur)
        p_anti_probe = float(cur.populations()[M // 2])
        off = cur.rho - np.diag(np.diag(cur.rho))
        coh_probe = float(np.linalg.norm(off, ord="fro"))

        _, hist = kn.evolve(st, n_steps=n_steps, sample_every=5, compute_spohn_on_sample=True)
        t_hit = next((r.t for r in hist if r.W1_circ <= 0.05), math.inf)
        max_aidh = max(r.aidh_curv_w1 for r in hist)
        print(
            f"{mult_pi:11.2f} {t_hit:13.2f} {p_anti_probe:19.5f} "
            f"{coh_probe:20.5f} {hist[-1].sigma_spohn_acc:16.4f} {max_aidh:20.5f}"
        )


if __name__ == "__main__":
    run_holonomy_flux_sweep()
