# -*- coding: utf-8 -*-
r"""
VERIFICACAO UNITARIA FORMAL — REGRA FECHADA AIDH: Delta(H) = |H| + N(H)
Arquivo: verificacao_aidh_delta_qr.py
Laboratorio: Lab_Kernel_Quantico_Termodinamica_v2
(Mantem AIDH_CANONICA_ORIGINAL_2024/ e ENCICLOPEDIA.../05_Volume.../ 100% congelados.)

Especificacao verificada:
  - Estado algebrico discreto: Z_{12} = {0, 1, ..., 11} com historico discreto H.
  - Estado inicial: H = (), |H| = 0, N(H) = 0, Delta(emptyset) = 0.
  - Adicao harmonica (oplus_H):
      r_k = (a + b) mod 12, q_k = 0  =>  |H'| = |H| + 1, N(H') = N(H), Delta(H') = Delta(H) + 1.
  - Subtracao harmonica tipada (\widehat{ominus}_H : X x X -> Z x Z_{12}):
      a - b - Delta(H) = 12 * q_k + r_k,  com r_k in {0, ..., 11} (divmod euclidiano).
      |H'| = |H| + 1, N(H') = N(H) + (-q_k), Delta(H') = Delta(H) + 1 - q_k = |H'| + N(H').

Teoremas auditados exaustivamente (todos os pares (a, b) in Z_{12} x Z_{12}):
  1. q_k <= 0 identicamente para todo (a, b) in Z_{12}^2 e todo Delta(H) >= 0.
  2. Invariante fechado Delta(H) == |H| + N(H) em sequencias aleatorias de 10.000 passos.
  3. Teorema 2 (O Espelho Nao-Inverso): (a oplus b) \widehat{ominus}_H b != (0, a) para todo (a, b),
     inclusive no primeiro passo (|H|=1) e mesmo quando a + b < 12!
  4. Nao-colapso em multiplos de 12 (Delta(H) == 12*m > 0 => r_k == (a-b) mod 12, mas q_k <= -m < 0).
  5. Consistencia da projecao canonica pi_k: Z_{12k} -> Z_{12} sob o par tipado (q, r).
r"""

import hashlib
import os
import random
from dataclasses import dataclass
from typing import Tuple


@dataclass
class AIDHHistoryState:
    length: int = 0   # |H|
    turns_N: int = 0  # N(H) = sum (-q_k)

    @property
    def delta(self) -> int:
        return self.length + self.turns_N

    def oplus(self, a: int, b: int) -> Tuple[int, int]:
        r"""Adicao harmonica em Z_12 com incremento irreversivel |H| -> |H| + 1.r"""
        assert 0 <= a < 12 and 0 <= b < 12
        r = (a + b) % 12
        q = 0
        self.length += 1
        return q, r

    def ominus_typed(self, a: int, b: int) -> Tuple[int, int]:
        r"""Subtracao harmonica tipada Z x Z_12: a - b - Delta(H) = 12*q + r.r"""
        assert 0 <= a < 12 and 0 <= b < 12
        q, r = divmod(a - b - self.delta, 12)
        assert q <= 0, f"Violacao de q <= 0: q={q}"
        assert 0 <= r < 12, f"Violacao de resto r in Z_12: r={r}"
        self.length += 1
        self.turns_N += -q
        return q, r


def file_sha256(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fp:
        for chunk in iter(lambda: fp.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def run_unit_tests() -> None:
    self_hash = file_sha256(os.path.abspath(__file__))
    print("=" * 88)
    print("VERIFICACAO UNITARIA AIDH — REGRA FECHADA Delta(H) = |H| + N(H) & EXTENSAO (q, r)")
    print(f"SHA-256: {self_hash}")
    print("=" * 88)

    # Teste 1: Limite reversivel em H = vazio (Delta = 0)
    st0 = AIDHHistoryState()
    assert st0.delta == 0
    for a in range(12):
        for b in range(12):
            q, r = divmod(a - b - st0.delta, 12)
            assert q <= 0 and 0 <= r < 12
    print("[TEST 1] Limite Delta(vazio)=0 e q_k <= 0 exaustivo em 144 pares (12x12): PASS")

    # Teste 2: Teorema 2 (Espelho Nao-Inverso) exaustivo em todos os 144 pares (a, b)
    # Verifica que (a oplus b) ominus_H b != (0, a) sempre, mesmo quando a + b < 12!
    checked = 0
    for a in range(12):
        for b in range(12):
            st = AIDHHistoryState()
            _, c = st.oplus(a, b)
            assert st.delta == 1, "oplus deve incrementar |H| para garantir Delta >= 1"
            q2, r2 = st.ominus_typed(c, b)
            assert (q2, r2) != (0, a), f"Colapso do Espelho Nao-Inverso em a={a}, b={b}: {(q2, r2)}"
            assert st.delta == 2 + (-q2)
            checked += 1
    print(f"[TEST 2] Teorema do Espelho Nao-Inverso exaustivo ({checked}/144 pares, incl. a+b < 12): PASS")

    # Teste 3: Nao-colapso em multiplos exatos de 12 (Delta(H) == 12*m)
    for m in (1, 2, 5, 12):
        st_m = AIDHHistoryState(length=12 * m, turns_N=0)
        assert st_m.delta == 12 * m
        for a in range(12):
            q, r = st_m.ominus_typed(a, 0)
            assert r == a, "Resto modular coincide com (a - 0) mod 12"
            assert q == -m < 0, f"Quociente deve carregar -m={-m}, obtido q={q}"
            assert (q, r) != (0, a), "Par tipado (q, r) impede colapso em multiplos de 12"
            # Restaura para testar proximo 'a' no mesmo m
            st_m = AIDHHistoryState(length=12 * m, turns_N=0)
    print("[TEST 3] Blindagem contra colapso em multiplos exatos de 12 (m in {1,2,5,12}): PASS")

    # Teste 4: Trajetoria longa aleatoria (10.000 operacoes mistas oplus / ominus)
    rng = random.Random(20261230)
    st_long = AIDHHistoryState()
    prev_delta = st_long.delta
    for step in range(10_000):
        a = rng.randrange(12)
        b = rng.randrange(12)
        if rng.random() < 0.5:
            q, r = st_long.oplus(a, b)
            assert q == 0
        else:
            q, r = st_long.ominus_typed(a, b)
            assert q <= 0
        assert 0 <= r < 12
        assert st_long.delta == st_long.length + st_long.turns_N
        assert st_long.delta > prev_delta, "Delta(H) deve crescer estritamente a cada operacao"
        prev_delta = st_long.delta
    print(
        f"[TEST 4] Trajetoria aleatoria de 10.000 passos: "
        f"|H|={st_long.length}, N(H)={st_long.turns_N}, Delta(H)={st_long.delta} (monotonicidade estrita): PASS"
    )

    # Teste 5: Compatibilidade com projecao pi_k: Z_{12k} -> Z_{12}
    for k in (2, 3, 5):
        M = 12 * k
        for x in range(M):
            for y in range(M):
                delta_h = 12 * 1 + 5  # qualquer Delta >= 0
                q_M, r_M = divmod(x - y - delta_h, M)
                # Projecao modular preserva congruencia mod 12
                assert (r_M % 12) == ((x % 12 - y % 12 - delta_h) % 12)
                assert q_M <= 0
    print("[TEST 5] Compatibilidade da divisao euclidiana sob pi_k: Z_{12k} -> Z_{12} (k=2,3,5): PASS")
    print("\n[STATUS GLOBAL: 5/5 TESTES UNITARIOS AIDH APROVADOS]")


if __name__ == "__main__":
    run_unit_tests()
