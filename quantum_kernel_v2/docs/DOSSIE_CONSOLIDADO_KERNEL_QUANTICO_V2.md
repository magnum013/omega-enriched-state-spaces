# Dossiê Técnico Consolidado — Kernel Quântico Não-Markoviano v2 (`GKSL + Memória Repulsiva`)

**Data de Fechamento:** 29/12/2026  
**Autor:** Luan Borges Fernandes — *Ocean Systems Research Division / Projeto Ômega*  
**Diretório Isolado (Clean-Room Local):** `c:\ProjetoOmega\Lab_Kernel_Quantico_Termodinamica_v2\` *(mantendo a `v1` original 100% congelada na pasta da Enciclopédia)*  
**Status:** 🟢 **Auditado e Validado (`7/7` checks internos + pré-registro multi-choque SHA-256 em `6/6` anéis primos e compostos)**

---

## 1. Proveniência e Integridade Criptográfica

| Artefato | Arquivo | Papel / Hash SHA-256 |
| :--- | :--- | :--- |
| **Kernel Completo v2** | [`kernel_omega_gksl_repulsao_anel_v2.py`](file:///c:/ProjetoOmega/Lab_Kernel_Quantico_Termodinamica_v2/kernel_omega_gksl_repulsao_anel_v2.py) | `SHA-256: 65d6cd5ee820804109d834388c9a62bf65c18f8583d0ec44f2a3159a8d82445a` |
| **Suíte de Universalidade & Demarcação** | [`experimentos_v2_universalidade_spohn_peierls.py`](file:///c:/ProjetoOmega/Lab_Kernel_Quantico_Termodinamica_v2/experimentos_v2_universalidade_spohn_peierls.py) | Demarcação `log` vs. `linear`, multi-choque em $\{7,11,12,13,17,24\}$ e Peierls em cadeia aberta |
| **Braço Separado de Holonomia $U(1)$** | [`braco_peierls_holonomia_u1.py`](file:///c:/ProjetoOmega/Lab_Kernel_Quantico_Termodinamica_v2/braco_peierls_holonomia_u1.py) | Interferência de Aharonov–Bohm / Operador Ponte ($\Phi_B \in [0, \pi]$) em anel coerente fechado |
| **Pré-Registro Multi-Choque (JSON)** | [`PREREGISTRO_MULTICHOQUE_UNIVERSALIDADE_V2.json`](file:///c:/ProjetoOmega/Lab_Kernel_Quantico_Termodinamica_v2/resultados_kernel_quantico_v2/PREREGISTRO_MULTICHOQUE_UNIVERSALIDADE_V2.json) | `SHA-256: bd035e1792f11a24a450a2be86f45ded63b565b31ee26763a7a59ad2885b5d6b` |
| **Telemetria & Painel Gráfico v2** | [`telemetria_coerente_feedback_m12_v2.csv`](file:///c:/ProjetoOmega/Lab_Kernel_Quantico_Termodinamica_v2/resultados_kernel_quantico_v2/telemetria_coerente_feedback_m12_v2.csv) · [`painel_kernel_quantico_v2.png`](file:///c:/ProjetoOmega/Lab_Kernel_Quantico_Termodinamica_v2/resultados_kernel_quantico_v2/painel_kernel_quantico_v2.png) | Curvas de $W_1(\mathbb{S}^1)$, $\Sigma_{\mathrm{elos}}(t)$, $\dot{\Sigma}_{\mathrm{Spohn}}(t) \ge 0$ e $\|\rho_{\mathrm{off}}\|_F$ |

---

## 2. Correções Estruturais Implementadas na `v2` (Frente à `v1`)

1. **Métrica de Transporte Ótimo Circular Exata $W_1(\mathbb{S}^1)$:**
   * A `v1` utilizava a distância $W_1$ de intervalo aberto com corte artificial entre os sítios `M-1` e `0`, gerando um viés rotacional de **`0.2083`** em $\mathbb{Z}_{12}$ para o mesmo estado apenas transladado no anel.
   * A `v2` implementa a fórmula exata de Vallender em $\mathbb{S}^1$ subtraindo a mediana ótima $c^* = \mathrm{mediana}(F_p - F_u)$:
     $$W_1^{\mathbb{S}^1}(p, u) = \frac{1}{M}\sum_{n=0}^{M-1} \big|(F_p(n) - F_u(n)) - \mathrm{mediana}(F_p - F_u)\big|$$
   * **Auditoria (`Check 1`):** erro de invariância rotacional caiu de `0.2083` para **`5.55e-17`** (precisão de máquina IEEE-754).
2. **Produção de Entropia Quântica Relativa de Spohn (NESS Instantâneo):**
   * Como o anel opera sob afinidade não-conservativa ($\mathcal{A} = 0{,}4 \neq 0$), a forma ingênua de equilíbrio térmico $-\dot{S}_{\mathrm{vN}} - \beta\mathrm{Tr}(\hat{H}\mathcal{D}[\rho])$ não é garantidamente não-negativa.
   * A `v2` calcula o ponto fixo instantâneo de posto cheio $\rho_{\mathrm{ss}}(\Delta) > 0$ ($\mathcal{L}_\Delta[\rho_{\mathrm{ss}}(\Delta)] = 0$, resolvido via fatoração LU direta com vínculo de traço) e avalia a taxa adiabática exata de Spohn:
     $$\dot{\Sigma}_{\mathrm{Spohn}}(t) = -\mathrm{Tr}\!\Big(\mathcal{L}_\Delta[\rho_t]\,\big(\ln\rho_t - \ln\rho_{\mathrm{ss}}(\Delta_t)\big)\Big) \ge 0$$
   * **Auditoria (`Check 4`):** em regime fortemente coerente e fora do equilíbrio ($M=12, J=0{,}8, \mathcal{A}=0{,}4, \alpha=3{,}0$), verificou-se $\min_t \dot{\Sigma}_{\mathrm{Spohn}}(t) = +5{,}652 \times 10^{-6} \ge 0$ em toda a trajetória (pico inicial `65.77`, integral `8.8175`), capturando integralmente a dissipação das coerências fora da diagonal ($\rho_{nm}, n \neq m$), ao lado do orçamento de manutenção local $\Sigma_{\mathrm{elos}}$.
3. **Desacoplamento `step_rk4` / `diagnostics()`, Quadratura Trapezoidal e Guarda Unitária:**
   * `step_rk4` não chama mais `diagnostics()` nem `eigh` em passos interiores (usando triagem rápida por discos de Gershgorin antes de qualquer projeção espectral).
   * `sigma_acc` passou de Euler explícito de 1ª ordem para **regra trapezoidal de 2ª ordem** `0.5 * (sig0 + sig1) * dt`.
   * Guarda exata `gamma_0 == 0.0` eliminou o `RuntimeWarning` / `0/0` no limite unitário puro (`||rho - U rho0 U^dag||_F = 1.28e-10`).

---

## 3. Demarcação Fenomenológica: Lei Logarítmica vs. Lei Linear (Mesmo Orçamento $\Sigma_T$)

Comparação direta entre o *ansatz* regularizado $V_n = \alpha\ln(1+\Delta_n)$ ($\alpha = 3{,}0$) e o potencial linear $V_n = \alpha_{\mathrm{lin}}\Delta_n$ com $\alpha_{\mathrm{lin}}$ calibrado para consumir **exatamente o mesmo orçamento entrópico total $\Sigma_{\mathrm{elos}}$** sob choque surpresa antípoda ($t_{\mathrm{shock}} = 20{,}0, T = 40{,}0, W_1^{\mathbb{S}^1} \le 0{,}05$):

| $M$ | Lei de Potencial $V_n(\Delta)$ | Acoplamento | $t_{\mathrm{rec}}$ (pós-choque) | $W_1^{\mathbb{S}^1}(T)$ | $\Sigma_{\mathrm{elos}}(T)$ | $\Sigma_{\mathrm{Spohn}}(T)$ |
| :---: | :--- | :---: | :---: | :---: | :---: | :---: |
| `12` | **Logarítmica:** $\alpha\ln(1+\Delta_n)$ | `3.000` | `2.60` | `0.0001` | `7.5452` | `68.0709` |
| `12` | **Linear:** $\alpha_{\mathrm{lin}}\Delta_n$ | `2.383` | `2.56` | `0.0002` | `7.5452` | `68.0831` |
| `18` | **Logarítmica:** $\alpha\ln(1+\Delta_n)$ | `3.000` | `5.60` | `0.0026` | `7.8501` | `68.9306` |
| `18` | **Linear:** $\alpha_{\mathrm{lin}}\Delta_n$ | `2.464` | `5.52` | `0.0026` | `7.8499` | `68.9451` |
| `24` | **Logarítmica:** $\alpha\ln(1+\Delta_n)$ | `3.000` | `9.96` | `0.0115` | `8.0800` | `69.5560` |
| `24` | **Linear:** $\alpha_{\mathrm{lin}}\Delta_n$ | `2.512` | `9.96` | `0.0116` | `8.0800` | `69.5722` |

**Conclusão de demarcação:** como no regime estacionário $\Delta_n \sim p_n / \lambda \approx 4 / M \in [0{,}16, 0{,}33]$ permanece pequeno, $\ln(1+\Delta_n) \approx \Delta_n - \frac{1}{2}\Delta_n^2$ opera na região quase-linear (diferença $< 1{,}5\%$ em $t_{\mathrm{rec}}$ e $< 0{,}03\%$ em $\Sigma_{\mathrm{Spohn}}$). Portanto, o ganho adaptativo **não depende de ajuste fino da forma funcional logarítmica**: o papel específico de $\ln(1+\Delta_n)$ é apenas garantir **estabilidade global sublinear** (evitando rigidez exponencial `overflow` de Arrhenius $\exp(\pm\beta\Delta V/2)$ caso múltiplos choques concentrem $\Delta_n \gg 1$).

---

## 4. Teste Pré-Registrado de Universalidade Multi-Choque em $M \in \{7, 11, 12, 13, 17, 24\}$

* **Pré-registro SHA-256 congelado antes da execução:** `bd035e1792f11a24a450a2be86f45ded63b565b31ee26763a7a59ad2885b5d6b` (`seed = 20261229`, parâmetros fixos $\alpha = 3{,}0, \lambda = 0{,}25, J = 0{,}8, \mathcal{A} = 0{,}4$, $K = 4$ choques surpresa em instantes e sítios sorteados até $T = 115{,}0$, comparados pelo **mesmo $\Sigma_T$ total**):

| $M$ | Topologia | `<t_rec>` Kernel v2 | `<t_rec>` Markov Temporal | `<t_rec>` Markov Constante | $\Sigma_T$ Equalizado | Redução vs. Temporal | Redução vs. Constante |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`7`** | **Primo** | **`1.11`** | `1.37` | `1.25` | `20.095` | **`-19.0%`** | **`-11.2%`** |
| **`11`** | **Primo** | **`2.26`** | `2.88` | `2.70` | `20.896` | **`-21.5%`** | **`-16.3%`** |
| **`12`** | **$12k$ ($k=1$)** | **`2.66`** | `3.41` | `3.19` | `21.043` | **`-22.0%`** | **`-16.6%`** |
| **`13`** | **Primo** | **`3.06`** | `3.94` | `3.68` | `21.216` | **`-22.3%`** | **`-16.8%`** |
| **`17`** | **Primo** | **`4.98`** | `6.51` | `6.13` | `21.754` | **`-23.5%`** | **`-18.8%`** |
| **`24`** | **$12k$ ($k=2$)** | **`9.91`** | `12.75` | `11.94` | `22.375` | **`-22.3%`** | **`-17.0%`** |

**Leitura física:** o Kernel v2 venceu **todos os 24 choques individuais** (`4 choques × 6 anéis`, incluindo os 4 números primos `7, 11, 13, 17`) contra ambos os concorrentes Markovianos de mesmo orçamento entrópico. Isso comprova que a aceleração de recuperação pós-choque (`11,2%` a `23,5%`) é uma **propriedade dinâmica universal da repulsão por memória local em $\mathbb{Z}_M$**, sem depender de divisibilidade por `12` (a projeção $\pi_k: \mathbb{C}^{12k} \twoheadrightarrow \mathbb{Z}_{12}$ é uma simetria de *coarse-graining* compatível, não uma muleta numérica).

---

## 5. Braço Experimental Separado: Fase $U(1)$ de Peierls / Holonomia do Operador Ponte

Mantido estritamente separado do núcleo padrão (`peierls_gain = 0.0` por *default*) para não confundir repulsão escalar $V_n(\Delta)$ com interferência de calibre $U(1)$, este braço revelou duas propriedades físicas limpas:

1. **Quase-Invariância de Calibre em Cadeia Coerente Aberta (`coherent_tick_edge = False`):** quando o elo $M-1 \leftrightarrow 0$ é puramente dissipativo, o campo de fase gradiente $\phi_n = \eta(\Delta_{n+1} - \Delta_n)$ sobre a árvore aberta pode ser quase inteiramente absorvido por uma transformação unitária diagonal local $|n\rangle \mapsto e^{i\eta\Delta_n}|n\rangle$, deixando $t_{\mathrm{rec}} = 2{,}80$ inalterado e variando $\Sigma_{\mathrm{Spohn}}$ em menos de `0,002%`.
2. **Interferência Genuína de Aharonov–Bohm em Anel Coerente Fechado (`coherent_tick_edge = True`, `braco_peierls_holonomia_u1.py`):** ao fechar todos os $M$ elos coerentes com holonomia não-trivial $\Phi_B = \sum_{n=0}^{M-1}\phi_n \in [0, \pi]$ ($M=6, J=1{,}2, \gamma_0=0{,}25$), os pacotes horário e anti-horário interferem diretamente no sítio antípoda ($t = 1{,}40$):
   * $\Phi_B = 0$ (interferência construtiva): população antípoda **`0.34246`**, pico do sensor AIDH $|\Delta^2 W_1| = 0{,}01103$.
   * $\Phi_B = \pi/2$: população antípoda **`0.23245`**, mínimo de dissipação de Spohn ($\Sigma_{\mathrm{Spohn}} = 2{,}1699$).
   * $\Phi_B = \pi$ (cancelamento de Aharonov–Bohm): população antípoda cai **`64,3%`** (para **`0.12210`**) e a curvatura de inflexão AIDH cai para `0.00697`.

---

## 6. Mapeamento de Ordem de Grandeza em Unidades SI (Escala de Bancada)

Como o Kernel v2 é adimensionalizado pela taxa base de salto $\gamma_0 = 1$ (tempo em unidades de $\tau_0 = \gamma_0^{-1}$ e acoplamento coerente em unidades de $\hbar\gamma_0$), a tradução direta de ordem de grandeza *(mapeamento de escala dimensional, não simulação microscópica de hardware)* para duas plataformas experimentais padrão de sistemas quânticos abertos é:

| Parâmetro do Kernel v2 | Valor Adimensional | Plataforma A: Anel de Transmons Supercondutores (issipação engenheirada $\gamma_0 / 2\pi = 100\text{ kHz}$) | Plataforma B: Átomos Frios em Armadilha Óptica Anelar ($\gamma_0 / 2\pi = 500\text{ Hz}$) |
| :--- | :---: | :---: | :---: |
| Unidade de tempo $\tau_0 = \gamma_0^{-1}$ | `1.0` | `1,59 µs` | `0,318 ms` |
| Tunelamento coerente $J / 2\pi$ | `0.8` | `80 kHz` | `400 Hz` |
| Taxa de esquecimento da memória $\lambda$ | `0.25` | $\tau_{\mathrm{mem}} = 4\tau_0 \approx 6{,}37\,\mu\text{s}$ *(linha de atraso FPGA / ressonador auxiliar)* | $\tau_{\mathrm{mem}} \approx 1{,}27\text{ ms}$ *(potencial óptico adaptativo DMD/SLM)* |
| Recuperação pós-choque em $M=12$ (`Kernel v2` vs. `Markov const`) | **`2.66` vs. `3.19`** | **`4,23 µs` vs. `5,08 µs`** *(ganho de `0,85 µs` dentro da janela $T_2 \sim 50\,\mu\text{s}$)* | **`0,85 ms` vs. `1,02 ms`** *(ganho de `0,17 ms` dentro da vida útil da armadilha)* |
| Recuperação pós-choque em $M=24$ (`Kernel v2` vs. `Markov const`) | **`9.91` vs. `11.94`** | **`15,77 µs` vs. `19,00 µs`** *(ganho de `3,23 µs`)* | **`3,15 ms` vs. `3,80 ms`** *(ganho de `0,65 ms`)* |

---

## 7. Escopo Declarado e Limites Mantidos

* **Partida fria vs. Regime adaptativo contínuo:** mantém-se integralmente a conclusão honesta da `v1` — se o instante exato de um único pulso inicial em $t=0$ for conhecido de antemão, um protocolo Markoviano com cronograma temporal pré-agendado $\gamma_0(t)$ é mais rápido; a vantagem estrutural da memória espacial $\Delta_n(t)$ ocorre sob **perturbações/choques em instantes desconhecidos** (motor quente), onde vence sistematicamente em todas as topologias testadas (`-11,2%` a `-23,5%` pelo mesmo orçamento $\Sigma_T$).
* **Quando acionar GPU (Colab L4):** até $M = 24$, a bateria determinística completa roda em CPU local em poucos minutos; o uso de GPU fica reservado para escalonamento mesoscópico ($M \to 96$) e ensembles estocásticos massivos ($B = 512$ trajetórias paralelas).

---

## 8. Validação em GPU (CUDA `complex128` — `OMEGA_KERNEL_QUANTICO_V2_GPU_L4.ipynb`)

* **Check 0 (Paridade GPU vs. CPU em $M=12, T=16{,}0$):** `W1_GPU = 0.000182` (`CPU = 0.0002`), `Sig_GPU = 2.577101` (`CPU = 2.5771`); Braço 3 (`alpha=1.5, J=0.8`): `W1_GPU = 0.003941` (`CPU = 0.0039`), `Sig_GPU = 2.956824` (`CPU = 2.9568`).
* **Experimento GPU-1 (Escala mesoscópica até $M = 96$, `858,79 s`):** vitória do Kernel v2 sobre o `Markov Constante` pelo mesmo $\Sigma_T$ em **todas as dimensões** ($M = 12, 24, 36, 48, 60, 72, 96$), indo de **`-16,2%`** ($M=24$: `9.96` vs. `11.88`) até **`-7,4%`** ($M=96$: `182.32` vs. `196.88`), mantendo expoente difusivo consistente ($z_{\mathrm{kernel}} = 2{,}053$ vs. $z_{\mathrm{markov}} = 2{,}001$). *(Nota: em $M \ge 36$, o `Markov Temporal` falhou por esgotamento do pulso inicial `4*e^(-0.15t)` antes de `t_shock` e saturação da grade inferior em `g_grid`.)*
* **Experimento GPU-2 (Ensemble estocástico massivo $B = 512$ trajetórias paralelas de 4 choques, `1525,48 s`):**
  * **$M = 17$ (primo, erro máx. $\Sigma_T = 0{,}0574$):** `<t_rec> = 5.042` (`IC 95%: [4.965, 5.125]`) vs. `6.148` (`Markov Const`, vitória em **`100,00%`**, `Z = +1641,21σ`) e `6.538` (`Markov Temp`, vitória em **`100,00%`**, `Z = +671,89σ`).
  * **$M = 24$ ($12k$, erro máx. $\Sigma_T = 0{,}0579$):** `<t_rec> = 9.951` (`IC 95%: [9.835, 10.080]`) vs. `11.964` (`Markov Const`, vitória em **`100,00%`**, `Z = +1240,01σ`) e `12.767` (`Markov Temp`, vitória em **`100,00%`**, `Z = +1030,17σ`).
* **Experimento GPU-3 — Confirmação da Lei de Escalonamento da Fase 3d ($\lambda = 3/M$ até $M = 96$, `541,43 s`, `SHA-256: d220d6984ab98a24b548a6eda67a1901e380652443151dda8661170602357f1f`):**
  * Substituindo $\lambda = 0{,}25$ fixo (onde o ganho caía de `16,2%` para `7,4%`) por $\lambda = 3/M$ (mantendo $\Delta_n \sim \mathcal{O}(1)$), o ganho frente ao `Markov Constante` de mesmo $\Sigma_T$ estabiliza num **platô sustentado de `21,1%` a `22,4%`** até $M = 96$: `M=12 (-15,6%)`, `M=24 (-21,1%)`, `M=36 (-22,0%)`, `M=48 (-22,4%)`, `M=60 (-22,1%)`, `M=72 (-21,9%)`, `M=96 (-21,4%: 151.84 vs 193.32)`, com expoente dinâmico `z_kernel = 1.958` vs. `z_markov = 1.990`.

---

## 9. Adendo Algébrico — Regra Fechada $\Delta(H) = |H| + N(H)$ e Extensão Tipada $(q, r)$ na AIDH

* **Script de Verificação Unitária:** [`verificacao_aidh_delta_qr.py`](file:///c:/ProjetoOmega/Lab_Kernel_Quantico_Termodinamica_v2/verificacao_aidh_delta_qr.py) (`SHA-256: de25ac732934a9f922ee04de4d442abe6d87c9d28d0bb29ed31a965e5df964e9`)
* **Escopo:** fecha formalmente o item em aberto da camada algébrica discreta ($\mathbb{Z} \times \mathbb{Z}_{12}$), mantendo intacto o [`MANUAL_FORMAL_AIDH_CANONICA_ORIGINAL_2024.md`](file:///c:/ProjetoOmega/AIDH_CANONICA_ORIGINAL_2024/MANUAL_FORMAL_AIDH_CANONICA_ORIGINAL_2024.md).

### Especificação Computável $O(1)$
$$\Delta(\emptyset) = 0, \qquad \Delta(H_{k+1}) = \Delta(H_k) + 1 - q_k \iff \Delta(H) = |H| + N(H), \qquad N(H) = \sum_{k=1}^{|H|} (-q_k)$$
* **Em $\oplus$:** $r_k = (a + b) \bmod 12$, $q_k = 0$, com $|H| \leftarrow |H| + 1$ e $\Delta(H) \leftarrow \Delta(H) + 1$ (obrigatório para preservar o Teorema 2 já no primeiro passo $(a \oplus b) \widehat{\ominus}_H b$ quando $a + b < 12$).
* **Em $\widehat{\ominus}_H : X \times X \to \mathbb{Z} \times \mathbb{Z}_{12}$:** divisão euclidiana $a - b - \Delta(H_k) = 12\,q_k + r_k$ com $r_k \in \{0, \dots, 11\}$, onde $q_k \le 0$ sempre se cumpre identicamente porque $a - b - \Delta(H_k) \le 11 < 12$.

### Resultados da Bateria Unitária (`5/5 PASS`, zero *warnings*)
1. **Teste 1 (`Delta(vazio)=0` & `q <= 0`):** exaustivo nos `144/144` pares $(a,b) \in \mathbb{Z}_{12}^2$ (`PASS`).
2. **Teste 2 (Teorema do Espelho Não-Inverso):** `(a oplus b) ominus_H b != (0, a)` verificado em **`144/144`** pares, inclusive para $a + b < 12$ (`PASS`).
3. **Teste 3 (Blindagem em múltiplos de `12`):** em $\Delta(H) = 12m$ ($m \in \{1, 2, 5, 12\}$), $r_k = (a-b)\bmod 12$, mas $q_k = -m < 0$ impede qualquer colapso (`PASS`).
4. **Teste 4 (Trajetória aleatória de `10.000` passos):** monotonicidade estrita $\Delta(H_{k+1}) > \Delta(H_k)$ e invariante exato $\Delta(H) = |H| + N(H)$ preservados em precisão inteira arbitrária (`|H| = 10000`, $\Delta \sim 10^{177}$, ilustrando por que na camada física contínua NESS o Kernel v2 usa esquecimento $\lambda > 0$ e $\alpha\ln(1+\Delta_n)$ para evitar crescimento exponencial).
5. **Teste 5 (Projeção modular $\pi_k: \mathbb{Z}_{12k} \to \mathbb{Z}_{12}$):** compatibilidade exata em $k \in \{2, 3, 5\}$ (`PASS`).
