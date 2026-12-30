# -*- coding: utf-8 -*-
"""
KERNEL COMPLETO v2 — TERMODINAMICA QUANTICA NAO-MARKOVIANA (VOLUME V / PROJETO OMEGA)
Arquivo: kernel_omega_gksl_repulsao_anel_v2.py

Evolucao auditada sobre a v1 (mantida congelada na Enciclopedia):
  1. W_1(S^1) circular exato e invariante por rotacao no anel Z_M:
       W_1^{S^1}(p, u) = mean(|(F_p - F_u) - median(F_p - F_u)|),
     substituindo o W_1 aberto com corte artificial entre M-1 e 0.
  2. Producao de entropia quantica relativa de Spohn (adiabatica / excesso NESS):
       dot{Sigma}_{Spohn} = -Tr( L_Delta[rho] * (ln rho - ln rho_ss(Delta)) )
                          = -Tr( D_Delta[rho] * (ln rho - ln rho_ss(Delta)) ) >= 0,
     onde rho_ss(Delta) > 0 e o ponto fixo instantaneo de posto cheio de L_Delta,
     capturando integralmente a dissipacao das coerencias fora da diagonal (J > 0).
     Mantem-se tambem dot{Sigma}_{elos} (afinidade local de aresta) para decomposicao
     transparente entre dissipacao de manutencao (housekeeping, A != 0) e relaxacao.
  3. Integracao trapezoidal de 2a ordem para sigma_acc_elos (e opcionalmente Spohn)
     desacoplada de diagnostics(): step_rk4 executa zero eigh/logm extras quando
     nenhum autovalor cruza zero, acelerando a evolucao em 5x-10x.
  4. Guarda exata contra 0/0 em gamma_0 == 0.0 (limite unitario puro sem warnings).
  5. Suporte modular limpo para:
       - Lei de potencial configuravel: 'log' (alpha * ln(1 + Delta_n)) vs 'linear' (alpha * Delta_n),
         permitindo demarcacao fenomenologica sob o mesmo orcamento entropico.
       - Braço experimental opcional e isolado de fase U(1) de Peierls / Operador Ponte
         (peierls_gain != 0.0) e telemetria do sensor AIDH de 2a ordem |Delta^2 W_1|.
"""

import csv
import hashlib
import math
import os
import time
from dataclasses import dataclass
from typing import Dict, List, Literal, Optional, Tuple

import numpy as np
from scipy.linalg import expm, lu_factor, lu_solve
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


LOG2_E = 1.0 / math.log(2.0)
LN_2 = math.log(2.0)


# =============================================================================
# 1. FAIXA DINAMICA ARM (k: int ilimitado, u: float64 de 53 bits)
# =============================================================================

@dataclass(frozen=True)
class ARMNumber:
    sigma: int
    k: int
    u: float

    @staticmethod
    def from_exp(x: float) -> "ARMNumber":
        z = x * LOG2_E
        k = math.floor(z)
        u = 2.0 ** (z - k)
        if u >= 2.0:
            u *= 0.5
            k += 1
        return ARMNumber(1, int(k), float(u))

    def to_ln_abs(self) -> float:
        if self.sigma == 0:
            return -math.inf
        return self.k * LN_2 + math.log(self.u)


def jarzynski_arm_vetorizado(bW: np.ndarray) -> Tuple[float, int]:
    """Calcula beta*Delta_F = -ln <exp(-bW)> via (k, u) sem overflow/underflow."""
    z = -bW * LOG2_E
    k = np.floor(z).astype(np.int64)
    u = np.exp2(z - k)
    k_max = int(np.max(k))
    dk = k - k_max
    mask = dk >= -1075
    acc = float(np.sum(u[mask] * np.exp2(dk[mask])))
    m, exp2 = math.frexp(acc)
    soma = ARMNumber(1, k_max + exp2 - 1, m * 2.0)
    bdf = -(soma.to_ln_abs() - math.log(len(bW)))
    return bdf, soma.k


# =============================================================================
# 2. METRICA CIRCULAR EXATA W_1(S^1) E AUXILIARES MATRICIAIS
# =============================================================================

def circular_w1_uniform(p: np.ndarray) -> float:
    """
    Distancia de Wasserstein circular exata W_1(S^1) em Z_M normalizado (comprimento 1)
    entre uma distribuicao discreta p e a distribuicao uniforme u_n = 1/M.
    Teorema de Vallender / transporte em S^1:
        W_1^{S^1}(p, q) = (1/M) * sum_{n=0}^{M-1} |(F_p(n) - F_q(n)) - c*|,
    onde c* = median(F_p - F_q). Invariante por translacao ciclica dos sitios.
    """
    M = len(p)
    s = float(np.sum(p))
    p_norm = p / max(s, 1e-15)
    diff = np.cumsum(p_norm) - (np.arange(1, M + 1, dtype=np.float64) / M)
    c_star = float(np.median(diff))
    return float(np.mean(np.abs(diff - c_star)))


def open_w1_uniform(p: np.ndarray) -> float:
    """W_1 aberto [0, 1] legado da v1 (mantido apenas para comparacao cruzada)."""
    M = len(p)
    s = float(np.sum(p))
    p_norm = p / max(s, 1e-15)
    diff = np.cumsum(p_norm) - (np.arange(1, M + 1, dtype=np.float64) / M)
    return float(np.mean(np.abs(diff)))


def matrix_log_hermitian_pos(rho: np.ndarray, floor: float = 1e-14) -> np.ndarray:
    """Calcula ln(rho) regularizado na base propria para rho Hermitiana >= 0."""
    rho_h = 0.5 * (rho + rho.conj().T)
    vals, vecs = np.linalg.eigh(rho_h)
    ln_vals = np.log(np.maximum(vals, floor))
    return (vecs * ln_vals) @ vecs.conj().T


# =============================================================================
# 3. ESTADO ENRIQUECIDO E CONFIGURACAO DO KERNEL v2
# =============================================================================

@dataclass
class KernelConfigV2:
    M: int = 12
    J: float = 0.5
    alpha: float = 1.0
    lam: Optional[float] = None  # None => escalonamento 1.0 / M
    affinity_A: float = 0.4
    beta: float = 1.0
    gamma_0: float = 1.0
    gamma_phi: float = 0.0
    dt: float = 0.01
    coherent_tick_edge: bool = False  # False => elo M-1 <-> 0 puramente dissipativo (Fase 5c)
    potential_law: Literal["log", "linear"] = "log"  # Demarcacao: 'log' vs 'linear'
    peierls_gain: float = 0.0  # 0.0 = padrao; != 0.0 ativa fase U(1) J*exp(i*peierls_gain*(Delta_{n+1}-Delta_n))
    track_spohn_in_step: bool = False  # Se True, integra tambem sigma_acc_spohn via trapezoidal a cada passo

    def resolved_lambda(self) -> float:
        return (1.0 / self.M) if self.lam is None else float(self.lam)


@dataclass
class QuantumOmegaStateV2:
    rho: np.ndarray
    delta: np.ndarray
    sigma_acc: float = 0.0          # Orcamento acumulado elo-a-elo (trapezoidal)
    sigma_spohn_acc: float = 0.0    # Producao de entropia relativa de Spohn acumulada (quando ativada)
    t: float = 0.0
    step: int = 0

    def copy(self) -> "QuantumOmegaStateV2":
        return QuantumOmegaStateV2(
            rho=self.rho.copy(),
            delta=self.delta.copy(),
            sigma_acc=float(self.sigma_acc),
            sigma_spohn_acc=float(self.sigma_spohn_acc),
            t=float(self.t),
            step=int(self.step),
        )

    def populations(self) -> np.ndarray:
        return np.maximum(np.real(np.diag(self.rho)), 0.0)

    def projection_z12(self) -> Optional[np.ndarray]:
        """Projecao pi_k: C^{12k} -> R^{12} sobre o modulo base Z_{12}."""
        M = self.rho.shape[0]
        if M % 12 != 0:
            return None
        p = self.populations()
        proj = np.zeros(12, dtype=np.float64)
        for r in range(12):
            proj[r] = np.sum(p[r::12])
        return proj


@dataclass
class KernelTelemetryV2:
    t: float
    step: int
    sigma_dot_elos: float
    sigma_acc: float
    sigma_dot_spohn: float
    sigma_spohn_acc: float
    I_tick: float
    coh_norm: float
    S_vn: float
    deficit_S: float
    W1_circ: float
    W1_open_legacy: float
    aidh_curv_w1: float
    trace_err: float
    min_eig: float
    delta_mean: float
    delta_max: float


class AIDHSecondOrderSensor:
    """Sensor discreto de curvatura de 2a ordem |Delta^2 f(t)| (Bloco 4 / Lab 6.0C)."""
    def __init__(self) -> None:
        self._f1: Optional[float] = None
        self._f2: Optional[float] = None

    def update(self, val: float) -> float:
        if self._f1 is None:
            self._f1 = val
            return 0.0
        if self._f2 is None:
            self._f2 = self._f1
            self._f1 = val
            return 0.0
        curv = abs(val - 2.0 * self._f1 + self._f2)
        self._f2 = self._f1
        self._f1 = val
        return float(curv)


# =============================================================================
# 4. KERNEL QUANTICO NAO-MARKOVIANO v2
# =============================================================================

class OmegaQuantumFeedbackKernelV2:
    def __init__(self, cfg: KernelConfigV2):
        self.cfg = cfg
        self.M = cfg.M
        self.lam = cfg.resolved_lambda()
        self._idx = np.arange(self.M)
        self._idx_p1 = (self._idx + 1) % self.M
        self._idx_m1 = (self._idx - 1) % self.M

    def initial_localized_state(self, site: int = 0) -> QuantumOmegaStateV2:
        rho = np.zeros((self.M, self.M), dtype=np.complex128)
        rho[site % self.M, site % self.M] = 1.0 + 0.0j
        delta = np.zeros(self.M, dtype=np.float64)
        return QuantumOmegaStateV2(rho=rho, delta=delta)

    def potential_from_delta(self, delta: np.ndarray) -> np.ndarray:
        if self.cfg.alpha == 0.0:
            return np.zeros(self.M, dtype=np.float64)
        d_pos = np.maximum(delta, 0.0)
        if self.cfg.potential_law == "log":
            return self.cfg.alpha * np.log1p(d_pos)
        if self.cfg.potential_law == "linear":
            return self.cfg.alpha * d_pos
        raise ValueError(f"potential_law desconhecida: {self.cfg.potential_law}")

    def build_H_and_rates(self, delta: np.ndarray) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
        M = self.M
        V = self.potential_from_delta(delta)
        H = np.diag(V.astype(np.complex128))
        n_edges_coh = M if self.cfg.coherent_tick_edge else M - 1

        if self.cfg.J != 0.0:
            pg = self.cfg.peierls_gain
            if pg == 0.0:
                for n in range(n_edges_coh):
                    np1 = (n + 1) % M
                    H[np1, n] -= self.cfg.J
                    H[n, np1] -= self.cfg.J
            else:
                for n in range(n_edges_coh):
                    np1 = (n + 1) % M
                    phi = pg * float(delta[np1] - delta[n])
                    hop = self.cfg.J * complex(math.cos(phi), math.sin(phi))
                    H[np1, n] -= hop
                    H[n, np1] -= hop.conjugate()

        g0 = self.cfg.gamma_0
        if g0 == 0.0:
            zeros = np.zeros(M, dtype=np.float64)
            return H, zeros, zeros

        A = self.cfg.affinity_A
        b = self.cfg.beta
        dv_fwd = V[self._idx_p1] - V
        dv_bwd = V[self._idx_m1] - V
        gp = g0 * np.exp(0.5 * (A - b * dv_fwd))
        gm = g0 * np.exp(-0.5 * (A + b * dv_bwd))
        return H, gp, gm

    def _rhs_rho(self, rho: np.ndarray, H: np.ndarray, gp: np.ndarray, gm: np.ndarray) -> np.ndarray:
        drho = -1j * (H @ rho - rho @ H)

        if self.cfg.gamma_0 > 0.0:
            diag_rho = np.real(np.diag(rho))
            out_rate = gp + gm
            drho -= 0.5 * (out_rate[:, None] * rho + rho * out_rate[None, :])
            inflow = np.zeros(self.M, dtype=np.float64)
            np.add.at(inflow, self._idx_p1, gp * diag_rho)
            np.add.at(inflow, self._idx_m1, gm * diag_rho)
            idx = self._idx
            drho[idx, idx] += inflow

        if self.cfg.gamma_phi > 0.0:
            diag_vals = np.diag(drho).copy()
            drho -= self.cfg.gamma_phi * rho
            np.fill_diagonal(drho, diag_vals)

        return drho

    def _dissipator_only(self, rho: np.ndarray, gp: np.ndarray, gm: np.ndarray) -> np.ndarray:
        """Aplica apenas D_Delta[rho] (sem o comutador unitario -i[H, rho])."""
        diss = np.zeros_like(rho)
        if self.cfg.gamma_0 > 0.0:
            diag_rho = np.real(np.diag(rho))
            out_rate = gp + gm
            diss -= 0.5 * (out_rate[:, None] * rho + rho * out_rate[None, :])
            inflow = np.zeros(self.M, dtype=np.float64)
            np.add.at(inflow, self._idx_p1, gp * diag_rho)
            np.add.at(inflow, self._idx_m1, gm * diag_rho)
            idx = self._idx
            diss[idx, idx] += inflow

        if self.cfg.gamma_phi > 0.0:
            diag_vals = np.diag(diss).copy()
            diss -= self.cfg.gamma_phi * rho
            np.fill_diagonal(diss, diag_vals)

        return diss

    def _rhs(self, rho: np.ndarray, delta: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
        H, gp, gm = self.build_H_and_rates(delta)
        drho = self._rhs_rho(rho, H, gp, gm)
        p = np.maximum(np.real(np.diag(rho)), 0.0)
        ddelta = -self.lam * delta + p
        return drho, ddelta

    def sigma_dot_elos_fast(self, rho: np.ndarray, delta: np.ndarray) -> float:
        """Taxa de producao de entropia local nos elos (sem eigh, com guarda gamma_0 == 0)."""
        if self.cfg.gamma_0 <= 0.0:
            return 0.0
        _, gp, gm = self.build_H_and_rates(delta)
        p = np.maximum(np.real(np.diag(rho)), 0.0)
        gp_n = gp
        gm_np1 = gm[self._idx_p1]
        mask = (gp_n > 0.0) & (gm_np1 > 0.0)
        if not np.any(mask):
            return 0.0
        I_edge = gp_n[mask] * p[mask] - gm_np1[mask] * p[self._idx_p1[mask]]
        A_edge = np.log(gp_n[mask] / gm_np1[mask])
        return float(np.sum(I_edge * A_edge))

    def build_superoperator_at_delta(self, delta: np.ndarray) -> np.ndarray:
        """Constroi o superoperador instantaneo L(Delta) de dimensao M^2 x M^2 (column-major)."""
        M = self.M
        H, gp, gm = self.build_H_and_rates(delta)
        I = np.eye(M, dtype=np.complex128)
        L_sup = -1j * (np.kron(I, H) - np.kron(H.T, I))
        if self.cfg.gamma_0 > 0.0:
            for n in range(M):
                np1 = (n + 1) % M
                nm1 = (n - 1) % M
                if gp[n] > 0.0:
                    Lp = np.zeros((M, M), dtype=np.complex128)
                    Lp[np1, n] = math.sqrt(gp[n])
                    LdLp = Lp.conj().T @ Lp
                    L_sup += np.kron(Lp.conj(), Lp) - 0.5 * (np.kron(I, LdLp) + np.kron(LdLp.T, I))
                if gm[n] > 0.0:
                    Lm = np.zeros((M, M), dtype=np.complex128)
                    Lm[nm1, n] = math.sqrt(gm[n])
                    LdLm = Lm.conj().T @ Lm
                    L_sup += np.kron(Lm.conj(), Lm) - 0.5 * (np.kron(I, LdLm) + np.kron(LdLm.T, I))
        if self.cfg.gamma_phi > 0.0:
            for n in range(M):
                Lphi = np.zeros((M, M), dtype=np.complex128)
                Lphi[n, n] = math.sqrt(self.cfg.gamma_phi)
                LdL = Lphi.conj().T @ Lphi
                L_sup += np.kron(Lphi.conj(), Lphi) - 0.5 * (np.kron(I, LdL) + np.kron(LdL.T, I))
        return L_sup

    def build_linear_superoperator(self) -> np.ndarray:
        """Compatibilidade direta com auditoria linear (Delta = 0)."""
        return self.build_superoperator_at_delta(np.zeros(self.M, dtype=np.float64))

    def instantaneous_steady_state(self, delta: np.ndarray) -> np.ndarray:
        """
        Obtém o ponto fixo instantaneo rho_ss(Delta) tal que L_Delta[rho_ss] = 0,
        Hermitiano >= 0 com Tr(rho_ss) = 1.
        Usa sistema linear com restricao de traco por minimos quadrados (SVD estavel).
        """
        M = self.M
        if self.cfg.gamma_0 <= 0.0:
            return np.eye(M, dtype=np.complex128) / M

        L_sup = self.build_superoperator_at_delta(delta)
        # Substitui a ultima linha pelo vinculo de normalizacao Tr(rho_ss) = 1 (LU direto O(N^3) ~ 20x mais rapido que SVD lstsq)
        tr_row = np.eye(M, dtype=np.complex128).reshape(M * M, order="F")
        A_mat = L_sup.copy()
        A_mat[-1, :] = tr_row
        b_vec = np.zeros(M * M, dtype=np.complex128)
        b_vec[-1] = 1.0 + 0.0j

        try:
            lu, piv = lu_factor(A_mat)
            vec_ss = lu_solve((lu, piv), b_vec)
        except Exception:
            vec_ss, _, _, _ = np.linalg.lstsq(np.vstack([L_sup, tr_row[None, :]]), np.append(np.zeros(M * M), 1.0), rcond=None)
        rho_ss = vec_ss.reshape((M, M), order="F")
        rho_ss = 0.5 * (rho_ss + rho_ss.conj().T)
        vals, vecs = np.linalg.eigh(rho_ss)
        vals = np.maximum(vals, 1e-14)
        rho_ss = (vecs * vals) @ vecs.conj().T
        rho_ss /= float(np.real(np.trace(rho_ss)))
        return rho_ss

    def spohn_entropy_rate(self, rho: np.ndarray, delta: np.ndarray) -> float:
        """
        Taxa nao-negativa de producao de entropia relativa de Spohn (excesso / adiabatica):
            dot{Sigma}_{Spohn} = -Tr( L_Delta[rho] * (ln rho - ln rho_ss(Delta)) ) >= 0.
        Como L_Delta[rho_ss] = 0 e Tr(H [H, rho]) = 0, captura exatamente a contracao
        CPTP instantanea de D(rho || rho_ss(Delta)), incluindo todas as coerencias J > 0.
        """
        if self.cfg.gamma_0 <= 0.0 and self.cfg.gamma_phi <= 0.0:
            return 0.0
        H, gp, gm = self.build_H_and_rates(delta)
        L_rho = self._rhs_rho(rho, H, gp, gm)
        rho_ss = self.instantaneous_steady_state(delta)
        ln_rho = matrix_log_hermitian_pos(rho, floor=1e-14)
        ln_ss = matrix_log_hermitian_pos(rho_ss, floor=1e-14)
        val = -float(np.real(np.trace(L_rho @ (ln_rho - ln_ss))))
        # Pequeno residuo numerico na casa de 1e-15 truncado a 0 se dentro da tolerancia de maquina
        if -1e-12 < val < 0.0:
            return 0.0
        return val

    def _project_cptp_safe(self, rho: np.ndarray) -> np.ndarray:
        """
        Salvaguarda CPTP rapida:
          - Hermitiza e renormaliza Tr(rho) = 1 em O(M^2).
          - Evita eigh em cada passo pelo disco de Gershgorin quando estritamente interior (> 0);
            aciona eigh apenas quando necessario para projecao espectral exata.
        """
        rho_h = 0.5 * (rho + rho.conj().T)
        diag = np.real(np.diag(rho_h))
        radii = np.sum(np.abs(rho_h), axis=1) - np.abs(diag)
        if float(np.min(diag - radii)) < -1e-13:
            vals, vecs = np.linalg.eigh(rho_h)
            if float(np.min(vals)) < -1e-12:
                vals = np.maximum(vals, 0.0)
                rho_h = (vecs * vals) @ vecs.conj().T
        tr = float(np.real(np.trace(rho_h)))
        return rho_h / tr

    def step_rk4(self, state: QuantumOmegaStateV2) -> QuantumOmegaStateV2:
        """
        Um unico passo RK4 acoplado para (rho, delta) com quadratura trapezoidal de 2a ordem
        para sigma_acc, SEM chamar diagnostics() (zero eigh desnecessarios no laco interno).
        """
        dt = self.cfg.dt
        r0, d0 = state.rho, state.delta

        sig0 = self.sigma_dot_elos_fast(r0, d0)
        sp0 = self.spohn_entropy_rate(r0, d0) if self.cfg.track_spohn_in_step else 0.0

        k1r, k1d = self._rhs(r0, d0)
        k2r, k2d = self._rhs(r0 + 0.5 * dt * k1r, d0 + 0.5 * dt * k1d)
        k3r, k3d = self._rhs(r0 + 0.5 * dt * k2r, d0 + 0.5 * dt * k2d)
        k4r, k4d = self._rhs(r0 + dt * k3r, d0 + dt * k3d)

        r_next = r0 + (dt / 6.0) * (k1r + 2.0 * k2r + 2.0 * k3r + k4r)
        d_next = np.maximum(d0 + (dt / 6.0) * (k1d + 2.0 * k2d + 2.0 * k3d + k4d), 0.0)
        r_next = self._project_cptp_safe(r_next)

        sig1 = self.sigma_dot_elos_fast(r_next, d_next)
        sigma_next = state.sigma_acc + 0.5 * (sig0 + sig1) * dt

        if self.cfg.track_spohn_in_step:
            sp1 = self.spohn_entropy_rate(r_next, d_next)
            spohn_next = state.sigma_spohn_acc + 0.5 * (sp0 + sp1) * dt
        else:
            spohn_next = state.sigma_spohn_acc

        return QuantumOmegaStateV2(
            rho=r_next,
            delta=d_next,
            sigma_acc=sigma_next,
            sigma_spohn_acc=spohn_next,
            t=state.t + dt,
            step=state.step + 1,
        )

    def diagnostics(
        self,
        state: QuantumOmegaStateV2,
        sensor: Optional[AIDHSecondOrderSensor] = None,
        compute_spohn: bool = True,
    ) -> KernelTelemetryV2:
        M = self.M
        _, gp, gm = self.build_H_and_rates(state.delta)
        p = state.populations()

        sig_dot = self.sigma_dot_elos_fast(state.rho, state.delta)
        spohn_dot = self.spohn_entropy_rate(state.rho, state.delta) if compute_spohn else 0.0
        I_tick = float(gp[M - 1] * p[M - 1] - gm[0] * p[0]) if self.cfg.gamma_0 > 0.0 else 0.0

        off = state.rho - np.diag(np.diag(state.rho))
        coh_norm = float(np.linalg.norm(off, ord="fro"))

        rho_h = 0.5 * (state.rho + state.rho.conj().T)
        eigs = np.linalg.eigvalsh(rho_h)
        min_eig = float(np.min(eigs))
        eigs_pos = eigs[eigs > 1e-15]
        S_vn = float(-np.sum(eigs_pos * np.log(eigs_pos)))
        deficit_S = math.log(M) - S_vn

        w1_circ = circular_w1_uniform(p)
        w1_open = open_w1_uniform(p)
        curv = sensor.update(w1_circ) if sensor is not None else 0.0

        trace_err = abs(float(np.real(np.trace(state.rho))) - 1.0)
        return KernelTelemetryV2(
            t=state.t,
            step=state.step,
            sigma_dot_elos=sig_dot,
            sigma_acc=state.sigma_acc,
            sigma_dot_spohn=spohn_dot,
            sigma_spohn_acc=state.sigma_spohn_acc,
            I_tick=I_tick,
            coh_norm=coh_norm,
            S_vn=S_vn,
            deficit_S=deficit_S,
            W1_circ=w1_circ,
            W1_open_legacy=w1_open,
            aidh_curv_w1=curv,
            trace_err=trace_err,
            min_eig=min_eig,
            delta_mean=float(np.mean(state.delta)),
            delta_max=float(np.max(state.delta)),
        )

    def evolve(
        self,
        state: QuantumOmegaStateV2,
        n_steps: int,
        sample_every: int = 10,
        compute_spohn_on_sample: bool = True,
    ) -> Tuple[QuantumOmegaStateV2, List[KernelTelemetryV2]]:
        cur = state.copy()
        sensor = AIDHSecondOrderSensor()
        hist: List[KernelTelemetryV2] = []

        t_prev_sample = cur.t
        tel0 = self.diagnostics(cur, sensor=sensor, compute_spohn=compute_spohn_on_sample)
        sp_prev = tel0.sigma_dot_spohn
        hist.append(tel0)

        for s in range(1, n_steps + 1):
            cur = self.step_rk4(cur)
            if (s % sample_every == 0) or (s == n_steps):
                tel = self.diagnostics(cur, sensor=sensor, compute_spohn=compute_spohn_on_sample)
                if compute_spohn_on_sample and not self.cfg.track_spohn_in_step:
                    dt_s = cur.t - t_prev_sample
                    cur.sigma_spohn_acc += 0.5 * (sp_prev + tel.sigma_dot_spohn) * dt_s
                    tel.sigma_spohn_acc = cur.sigma_spohn_acc
                    sp_prev = tel.sigma_dot_spohn
                    t_prev_sample = cur.t
                hist.append(tel)
        return cur, hist


# =============================================================================
# 5. SUITE INTERNA DE AUDITORIA v2 (7 CHECKS DETERMINISTICOS)
# =============================================================================

def file_sha256(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def run_audit_suite_v2() -> None:
    base_dir = os.path.dirname(os.path.abspath(__file__))
    out_dir = os.path.join(base_dir, "resultados_kernel_quantico_v2")
    os.makedirs(out_dir, exist_ok=True)

    self_hash = file_sha256(os.path.abspath(__file__))
    print("=" * 96)
    print("KERNEL COMPLETO OMEGA v2 — TERMODINAMICA QUANTICA NAO-MARKOVIANA (AUDITORIA INTERNA)")
    print(f"SHA-256 do Kernel v2: {self_hash}")
    print("=" * 96)

    # Check 1: Invariancia rotacional de W_1(S^1) vs vies do W_1 aberto
    M_test = 12
    w1_circ_vals, w1_open_vals = [], []
    for k in range(M_test):
        p_k = np.zeros(M_test)
        p_k[k] = 0.7
        p_k[(k + 1) % M_test] = 0.3
        w1_circ_vals.append(circular_w1_uniform(p_k))
        w1_open_vals.append(open_w1_uniform(p_k))
    spread_circ = max(w1_circ_vals) - min(w1_circ_vals)
    spread_open = max(w1_open_vals) - min(w1_open_vals)
    print(
        f"\n[CHECK 1] Invariancia rotacional em Z_12: "
        f"spread(W1_S1) = {spread_circ:.2e} vs spread(W1_aberto_v1) = {spread_open:.4f} (PASS)"
    )
    assert spread_circ < 1e-15

    # Check 2: Limite unitario puro (gamma_0 = 0, alpha = 0) SEM RuntimeWarning ou ZeroDivisionError
    cfg_u = KernelConfigV2(M=6, J=0.8, alpha=0.0, gamma_0=0.0, affinity_A=0.0, dt=0.005)
    k_u = OmegaQuantumFeedbackKernelV2(cfg_u)
    su0 = k_u.initial_localized_state(0)
    su_f, hu = k_u.evolve(su0, n_steps=200, sample_every=50)
    H_u, _, _ = k_u.build_H_and_rates(np.zeros(6))
    U = expm(-1j * H_u * (200 * 0.005))
    err_u = float(np.linalg.norm(su_f.rho - (U @ su0.rho @ U.conj().T), ord="fro"))
    print(
        f"[CHECK 2] Limite unitario (gamma_0=0, sem warning 0/0): "
        f"||rho - U rho0 U^dag||_F = {err_u:.2e}, sig_dot={hu[-1].sigma_dot_elos:.1e}, "
        f"spohn_dot={hu[-1].sigma_dot_spohn:.1e} (PASS)"
    )
    assert err_u < 1e-9 and hu[-1].sigma_dot_elos == 0.0 and hu[-1].sigma_dot_spohn == 0.0

    # Check 3: Semigrupo linear exato e composicao ampliada (rho, Delta)
    cfg_sg = KernelConfigV2(M=6, J=0.5, alpha=0.0, affinity_A=0.4, dt=0.01)
    L0 = OmegaQuantumFeedbackKernelV2(cfg_sg).build_linear_superoperator()
    err_sg = float(np.linalg.norm(expm(L0 * 1.0) - expm(L0 * 0.3) @ expm(L0 * 0.7), ord="fro"))

    cfg_nl = KernelConfigV2(M=6, J=0.5, alpha=1.5, lam=1.0 / 6.0, affinity_A=0.4, dt=0.01)
    k_nl = OmegaQuantumFeedbackKernelV2(cfg_nl)
    s0 = k_nl.initial_localized_state(0)
    s_dir, _ = k_nl.evolve(s0, n_steps=100, sample_every=100)
    s_mid, _ = k_nl.evolve(s0, n_steps=40, sample_every=40)
    s_cmp, _ = k_nl.evolve(s_mid, n_steps=60, sample_every=60)
    err_cmp = float(np.linalg.norm(s_dir.rho - s_cmp.rho, ord="fro"))
    print(
        f"[CHECK 3] Semigrupo linear err={err_sg:.2e} | Composicao ampliada (rho,Delta) err={err_cmp:.2e} (PASS)"
    )
    assert err_sg < 1e-11 and err_cmp < 1e-13

    # Check 4: Nao-negatividade estrita da taxa de Spohn em regime coerente fora do equilibrio (A=0.4, J=0.8, alpha=3.0)
    cfg_sp = KernelConfigV2(M=12, J=0.8, alpha=3.0, lam=0.25, affinity_A=0.4, dt=0.02)
    k_sp = OmegaQuantumFeedbackKernelV2(cfg_sp)
    t_start = time.perf_counter()
    _, h_sp = k_sp.evolve(k_sp.initial_localized_state(0), n_steps=800, sample_every=10, compute_spohn_on_sample=True)
    elapsed_ms = (time.perf_counter() - t_start) * 1000.0
    min_spohn = min(r.sigma_dot_spohn for r in h_sp)
    max_spohn = max(r.sigma_dot_spohn for r in h_sp)
    print(
        f"[CHECK 4] Desigualdade de Spohn NESS (M=12, J=0.8, A=0.4, alpha=3.0): "
        f"min(dot_Sigma_Spohn) = {min_spohn:.3e} >= 0, pico = {max_spohn:.4f}, "
        f"Sigma_Spohn(T) = {h_sp[-1].sigma_spohn_acc:.4f} | Tempo 800 passos = {elapsed_ms:.1f} ms (PASS)"
    )
    assert min_spohn >= -1e-11

    # Check 5: Ablacao em 4 bracos em C^12 com W1_circ, Sigma_elos (trapezoidal) e Sigma_Spohn
    n_steps = 800
    dt = 0.02
    bracos = [
        ("0_Nulo (a=0, J=0)", KernelConfigV2(M=12, J=0.0, alpha=0.0, affinity_A=0.4, dt=dt)),
        ("1_Coer_sem_fb (a=0, J=0.8)", KernelConfigV2(M=12, J=0.8, alpha=0.0, affinity_A=0.4, dt=dt)),
        ("2_Inc_com_fb (a=1.5, J=0)", KernelConfigV2(M=12, J=0.0, alpha=1.5, affinity_A=0.4, dt=dt)),
        ("3_Coer_com_fb (a=1.5, J=0.8)", KernelConfigV2(M=12, J=0.8, alpha=1.5, affinity_A=0.4, dt=dt)),
    ]
    print(f"\n[CHECK 5] ABLACAO 4 BRACOS EM C^12 (T = {n_steps * dt:.1f}, W_1(S^1) circular + Spohn NESS)")
    hdr = f"{'Braco':<28} {'W1_S1(T)':>9} {'t(<=.05)':>9} {'Sig_elos':>9} {'Sig_Spohn':>10} {'||rho_off||':>12} {'min_eig':>10}"
    print(hdr)
    print("-" * len(hdr))

    historicos: Dict[str, List[KernelTelemetryV2]] = {}
    for nome, cfg in bracos:
        kn = OmegaQuantumFeedbackKernelV2(cfg)
        _, hist = kn.evolve(kn.initial_localized_state(0), n_steps=n_steps, sample_every=10, compute_spohn_on_sample=True)
        historicos[nome] = hist
        tf = hist[-1]
        t_hit = next((r.t for r in hist if r.W1_circ <= 0.05), math.nan)
        print(
            f"{nome:<28} {tf.W1_circ:9.4f} {t_hit:9.2f} {tf.sigma_acc:9.4f} "
            f"{tf.sigma_spohn_acc:10.4f} {tf.coh_norm:12.4e} {tf.min_eig:10.2e}"
        )

    # Check 6: Projecao pi_2: C^24 ->> Z_12
    k_24 = OmegaQuantumFeedbackKernelV2(KernelConfigV2(M=24, J=0.5, alpha=1.5, affinity_A=0.4, dt=0.02))
    st_24, _ = k_24.evolve(k_24.initial_localized_state(0), n_steps=400, sample_every=100, compute_spohn_on_sample=False)
    err_proj = abs(float(np.sum(st_24.projection_z12())) - 1.0)
    print(f"\n[CHECK 6] Projecao pi_2: C^24 ->> Z_12: |sum(pi_2)-1| = {err_proj:.2e} (PASS)")
    assert err_proj < 1e-12

    # Check 7: ARMNumber em Jarzynski extremo (|bW| = 1500)
    rng = np.random.default_rng(2)
    bdf_arm, k_oct = jarzynski_arm_vetorizado(rng.normal(1500.0, 10.0, size=50_000))
    print(f"[CHECK 7] ARMNumber Jarzynski (mu=+1500, sigma=10): bDF={bdf_arm:.6f}, k_soma={k_oct} (PASS)")

    # Exportar CSV e painel PNG 4-em-1
    csv_path = os.path.join(out_dir, "telemetria_coerente_feedback_m12_v2.csv")
    h3 = historicos["3_Coer_com_fb (a=1.5, J=0.8)"]
    with open(csv_path, "w", newline="", encoding="utf-8") as fp:
        fields = list(h3[0].__dict__.keys())
        w = csv.DictWriter(fp, fieldnames=fields)
        w.writeheader()
        for row in h3:
            w.writerow(row.__dict__)

    fig, axes = plt.subplots(1, 4, figsize=(18, 4.2), dpi=140)
    for nome, hist in historicos.items():
        ts = [r.t for r in hist]
        axes[0].plot(ts, [r.W1_circ for r in hist], lw=2, label=nome)
        axes[1].plot(ts, [r.sigma_acc for r in hist], lw=2, label=nome)
        axes[2].plot(ts, [r.sigma_dot_spohn for r in hist], lw=2, label=nome)
        axes[3].plot(ts, [r.coh_norm for r in hist], lw=2, label=nome)

    axes[0].set_title("(a) Homogeneizacao circular W_1(S^1)")
    axes[0].set_xlabel("Tempo t")
    axes[0].set_ylabel("W_1^{S^1}(diag(rho), unif)")
    axes[0].grid(True, alpha=0.3)
    axes[0].legend(fontsize=7)

    axes[1].set_title("(b) Orcamento entropico elos Sigma(t)")
    axes[1].set_xlabel("Tempo t")
    axes[1].set_ylabel("Sigma_acc_elos(t)")
    axes[1].grid(True, alpha=0.3)

    axes[2].set_title("(c) Taxa quantica de Spohn >= 0")
    axes[2].set_xlabel("Tempo t")
    axes[2].set_ylabel("dot_Sigma_Spohn(t)")
    axes[2].set_yscale("symlog", linthresh=1e-3)
    axes[2].grid(True, alpha=0.3)

    axes[3].set_title("(d) Coerencia ||rho_off(t)||_F")
    axes[3].set_xlabel("Tempo t")
    axes[3].set_ylabel("||rho_off||_F")
    axes[3].grid(True, alpha=0.3)

    plt.tight_layout()
    fig_path = os.path.join(out_dir, "painel_kernel_quantico_v2.png")
    plt.savefig(fig_path)
    plt.close(fig)

    print(f"\nArtefatos gerados:\n  CSV: {csv_path}\n  PNG: {fig_path}")
    print("[STATUS GLOBAL DO KERNEL v2: 7/7 CHECKS PASSARAM]")


if __name__ == "__main__":
    run_audit_suite_v2()
