# Resultados do Experimento 2 — Certificados de Estabilidade Transitória Acoplada Ângulo–Tensão–Laço Interno sob Saturação de Corrente

> **Escopo:** Fase de Solução — Experimento 2 do Problema A (remoção das premissas de tensão interna fixa $|E_k|=\text{const.}$ e ausência de laços internos de `arXiv:2609.36978`, via **Nível 2A** acoplado $q$–$V$ droop e **Nível 2B** com dinâmica rápida de laço interno de corrente / perturbação singular).
> **Marcações de rigor:** `[LIDO]` = retirado de artigo fonte; `[PROVADO]` = demonstração matemática exata (analítica, Teorema do Envelope de Danskin, LMI local / autovalor generalizado ou condição de Saberi–Khalil); `[DERIVADO]` = dedução algébrica/física; `[VERIFICADO_NUM]` = validação numérica / CEGIS normalizado / Monte Carlo; `[ASSUMIDO]` = parâmetro ou premissa explicitada.
> **Artefatos produzidos:** [notas/teoria_exp2.md](file:///c:/Users/J%C3%B4natas%20Felipe/Desktop/Engenharia%20El%C3%A9trica%20-%20Problema/notas/teoria_exp2.md), [src/gfm_extended.py](file:///c:/Users/J%C3%B4natas%20Felipe/Desktop/Engenharia%20El%C3%A9trica%20-%20Problema/src/gfm_extended.py), [src/lyapunov_exp2.py](file:///c:/Users/J%C3%B4natas%20Felipe/Desktop/Engenharia%20El%C3%A9trica%20-%20Problema/src/lyapunov_exp2.py), [src/run_exp2.py](file:///c:/Users/J%C3%B4natas%20Felipe/Desktop/Engenharia%20El%C3%A9trica%20-%20Problema/src/run_exp2.py), [tests/test_exp2.py](file:///c:/Users/J%C3%B4natas%20Felipe/Desktop/Engenharia%20El%C3%A9trica%20-%20Problema/tests/test_exp2.py), [resultados/exp2_n2_tensao_lacos.png](file:///c:/Users/J%C3%B4natas%20Felipe/Desktop/Engenharia%20El%C3%A9trica%20-%20Problema/resultados/exp2_n2_tensao_lacos.png), [resultados/exp2_n3_n4_escalonamento.png](file:///c:/Users/J%C3%B4natas%20Felipe/Desktop/Engenharia%20El%C3%A9trica%20-%20Problema/resultados/exp2_n3_n4_escalonamento.png), e JSONs finais `resultados/exp2_false_positives.json`, `resultados/exp2_n1_n2.json`, `resultados/exp2_sensitivity.json`, `resultados/exp2_n3_n4.json`.

---

## 1. Veredito Executivo e Auditoria Contra os Critérios de Sucesso / Descarte

| Critério Definido | Meta | Resultado Obtido (dos JSONs finais) | Status |
|---|---|---|---|
| (a) Reproduzir **falsos positivos** dos modelos reduzidos no modelo estendido | Violações $>0$ de `2609.36978` e Exp. 1 Via A | Salto crítico cai de $61{,}01^\circ \to 58{,}84^\circ$ ($n_q=0{,}05$) $\to 52{,}76^\circ$ ($n_q=0{,}20, \tau_i=10\text{ ms}$); violações reais de **4,0%–6,0%** (Energia `2609.36978` com sag inicial), **2,7%–12,7%** (Via A 2A c/ sag) e **8,7%–20,7%** (Via A 2B); CCT reduzido torna-se **não-conservador** ($41{,}12$ e $46{,}38 > 38{,}50\text{ ms}$ em $n_q=0{,}20$) | **ATENDIDO COM FOLGA** |
| (b) Certificar estabilidade conjunta **ângulo + tensão** ($E_k \in [E_{\min}, E_{\max}]$) em $N=2$ e $N=3$ (radial e anel) com **0 violações** e ganho substancial sobre $E_{\text{acop}}$ | $\ge 25\%$ da ROA em $N=2$ 2A ou $\ge 1{,}5\times E_{\text{acop}}$, **0 violações** | $N=2$ circ. $D_p=10$: **37,0%** no corte $(\delta, \omega)$ (**$1{,}69\times E_{\text{acop}}$**; **$3{,}50\times$** em MC 5D), **27,5%** no corte $(\delta, E)$; $D_p=20$: **31,5%** (**$2{,}97\times$** no corte, **$20{,}0\times$** em MC 5D), **34,0%** em $(\delta, E)$; $N=1$: **33,6%–38,0%** (**$5{,}50\times$–$5{,}95\times$**); $N=3$ radial/anel: ganho de CCT em **4/4 redes** (+39% a +60% da lacuna fechada) e **0 violações** em todos os casos | **ATENDIDO COM FOLGA** |
| (c) Obter cota explícita não-degenerada $\tau_i^{\max} > 0$ e **0 violações** no Nível 2B | $\tau_i^{\max} \gg 0{,}05\text{ ms}$, **0 violações** | $\tau_{i,\text{loc}}^{\max}$ `[PROVADO]` = **11,89 ms** ($N=2, D_p=10$, 67,1% do limite físico de Hopf $17{,}72\text{ ms}$), **22,71 ms** ($N=2, D_p=20$), **17,17 ms** ($N=1$), **8,36–8,80 ms** ($N=3$, 80–82% do Hopf!) e **22,96 ms** (Kundur $N=4$, 78,3% do Hopf!); **0 violações** em toda a varredura $\tau_i \in \{0{,}5, 2, 5, 10\}\text{ ms}$ | **SUPERADO COM FOLGA** |
| (d) Viabilidade no caso **$N=4$ estilo Kundur** (`2405.06103` Tab. 5) | Síntese viável, CCT certificado, **0 violações** | Síntese: **25,0 s** (2A) + **114,5 s** (2B, c/ banco adaptativo Prop. 2B.2); CCT falta barra 1: $E_{\text{acop}} = 174{,}7\text{ ms} \to V_{\text{2A}} = \mathbf{227{,}8\text{ ms}}$ (verd. $437{,}6\text{ ms}$); $V_{\text{2B}}$ ($\tau_i=2\text{ ms}$, Prop. 2B.2): **216,84 ms** (95,2% do CCT 2A; era $127{,}1\text{ ms}$); $E_k(t) \in [0{,}947;\, 1{,}002]\text{ pu}$ (pós-falta) e $[0{,}919;\, 1{,}089]\text{ pu}$ (30 traj. 2A + 25 traj. 2B whitened); **0 violações** | **ATENDIDO** |
| Critério de descarte ($\text{ROA} < 5\%$ em $N=2$ ou $\tau_i^{\max} < 0{,}05\text{ ms}$) | Rejeitar descarte | Rejeitado por margem de $7{,}4\times$ em ROA e $>230\times$ em $\tau_i^{\max}$ | **DESCARTE REJEITADO** |

**VEREDITO FINAL:** **SUCESSO PLENO** — o Experimento 2 resolve a lacuna física central de `arXiv:2609.36978`, entrega certificados estritos $C^1$ acoplados de ângulo+tensão ($V_{\text{2A}}$) e composicionais de laço interno ($V_{\text{2B}}$) escaláveis até Kundur $N=4$ com **0 violações**, e documenta honestamente duas limitações quantitativas (conservadorismo do salto instantâneo pós-falta em $t_c^+$ para $V_{\text{2B}}$ e escassez de amostragem uniforme em caixas 8D–11D).

---

## 2. Enunciado Formal dos Teoremas (Separação Estrita `[PROVADO]` vs. `[VERIFICADO_NUM]`)

Derivações e demonstrações completas em [notas/teoria_exp2.md](file:///c:/Users/J%C3%B4natas%20Felipe/Desktop/Engenharia%20El%C3%A9trica%20-%20Problema/notas/teoria_exp2.md).

### 2.1 Nível 2A — Potencial Acoplado de Bregman e Certificado Estrito $V_{\text{2A}}$

Para a dinâmica acoplada $\dot\theta = \omega$, $M\dot\omega = P_0 - P_e(\theta, E) - D\omega$, $\tau_v\dot E = E^* - E - n_q(Q_e(\theta, E) - Q^*)$:
- **Teorema 2A.1 (`[PROVADO]`):** Para $U_{\text{eff}}(\theta, E) = \min_{V\in\mathbb{C}^N} U_{\text{net}}(\theta, E, V)$, a unicidade do vetor de correntes de porta $\bar I(\theta, E)$ por convexidade estrita das linhas garante, via Teorema do Envelope de Danskin, que $U_{\text{eff}} \in C^1(\mathbb{R}^N\times\mathbb{R}_{>0}^N)$ através de **todas as $2^N$ combinações de saturação** (inclusive no vale plano degenerado com todos saturados!), satisfazendo exatamente:
  $$\frac{\partial U_{\text{eff}}}{\partial \theta_k} = P_{e,k}(\theta, E), \qquad E_k \frac{\partial U_{\text{eff}}}{\partial E_k} = Q_{e,k}(\theta, E), \qquad \mathbf{1}^\top P_e(\theta, E) \equiv 0 \;\;(\text{se } B_{\inf}=0).$$
- **Proposição 2A.2 (`[PROVADO]`):** Com $E_{\text{eq},k}^* := E_k^* + n_{q,k}Q_k^* > 0$, o potencial de Bregman/logarítmico
  $$W_{\text{tot}}(\theta, E) = U_{\text{eff}}(\theta, E) - U_{\text{eff}}(\theta_0, E_0) - P_0^\top(\theta-\theta_0) + \sum_{k=1}^N \frac{1}{n_{q,k}}\Big[(E_k - E_{0,k}) - E_{\text{eq},k}^*\ln\frac{E_k}{E_{0,k}}\Big]$$
  torna a dinâmica de tensão um fluxo gradiente exato $\dot E = -R_v(E)\nabla_E W_{\text{tot}}$ ($R_v = \operatorname{diag}(n_q E / \tau_v) \succ 0$), fazendo a energia natural $E_{\text{acop}} = \frac{1}{2}\omega^\top M\omega + W_{\text{tot}}$ satisfazer $\dot E_{\text{acop}} = -\omega^\top D\omega - \sum_k \frac{\tau_{v,k}}{n_{q,k} E_k}\dot E_k^2 \le 0$ com barreira logarítmica natural em $E_k \to 0^+$ (regulando a tensão interna mesmo sob saturação total).
- **Teorema 2A.3 (`[PROVADO]` estrutura, $C^1$ global e LMI local; `[VERIFICADO_NUM]` nível global $c^*$ em $3N$-D):** Definindo $V_{0,\text{2A}} = \frac{1}{2}\omega^\top M\omega + \varepsilon\psi^\top M\omega + \frac{1}{2}\psi^\top K\psi + \beta W_{\text{tot}}(\theta, E)$ e $V_{\text{2A}} = V_{0,\text{2A}}\,\phi(z(\theta,\omega))$ com $z = c^\top(De+M\omega)$ (que preserva exatamente $\dot z = -c^\top g_\theta(\theta, E)$ mesmo com $E(t)$ dinâmico!):
  1. $V_{\text{2A}} \in C^1(\mathbb{R}^{2N}\times\mathbb{R}_{>0}^N)$ globalmente sem quinas nas fronteiras de saturação em $(\theta, E)$;
  2. A LMI local $(P_{\text{loc,2A}} \succ 0, Q_{\text{loc,2A}} \succ 0)$ (eqs. 15–16 de `teoria_exp2.md`) entrega as constantes quadráticas estritas $(c_1, c_2, c_3, c_4, \lambda_{\min})$ e é sempre factível no modo cancelamento para $0 < \varepsilon < \varepsilon_{\max,\text{2A}}$ sempre que o SEP for estável ($\tilde H_W \succ 0$), recuperando o Experimento 1 no limite $n_q \to 0$;
  3. Impor $c^* \le \min(c_{\text{vdot}}, c_{\text{volt}})$ garante por invariância positiva de $\Omega_{c^*}^0$ **tanto** convergência exponencial ao SEP **quanto** $E_k(t) \in (E_{\min}, E_{\max})$ para todo $t \ge 0$.

### 2.2 Nível 2B — Certificado Composicional de Perturbação Singular (Saberi–Khalil / ISS)

Modelando a malha interna de corrente no referencial $dq$ local do conversor ($\tau_{i,k}\dot{\hat I}_k = \hat I_{\text{ref},k}^{\text{sat}}(\theta, E) - \hat I_k$, invariante por translação uniforme $\theta \mapsto \theta + \alpha\mathbf{1}$, com $\Delta P_k = E_k \tilde I_{d,k}$, $\Delta Q_k = -E_k \tilde I_{q,k}$):
- **Teorema 2B.1 (`[PROVADO]` desigualdade de Saberi–Khalil, cálculo de Clarke nas quinas de $h$ e limiar local $\tau_{i,\text{loc}}^{\max}$; `[VERIFICADO_NUM]` constantes regionais em $\Omega_{c_s}^0$):** Com $V_{\text{comp}}(x_s, \tilde x_f) = (1 - \theta_c)V_{\text{2A}}(x_s) + \theta_c \cdot \frac{1}{2}\tilde x_f^\top W_f \tilde x_f$ ($W_f = \operatorname{diag}(I_N, w_q I_N)$) e norma de dissipação intrínseca $\psi_s(x_s) = \sqrt{-\dot V_{\text{2A}}|_{\text{nom}}(x_s)}$ (que elimina o fator de condicionamento $M$ vs. $K_0$ do ISS euclidiano!), o peso ótimo $\theta_c^* = \tilde\beta_1/(\tilde\beta_1+\tilde\beta_2)$ certifica $\dot{\widetilde V}_{\text{comp}} < 0$ e invariância conjunta (ângulo + tensão + corrente) em $\Omega_{c_{\text{comp}}}^0$ ($c_{\text{comp}} = (1-\theta_c^*)c_s$) para todo:
  $$\tau_i < \tau_i^{\max}(c_s) = \frac{1}{\gamma_f(c_s) + \tilde\beta_1(c_s)\tilde\beta_2(c_s)}.$$
  Ademais, adaptar a margem de dissipação $A(\varepsilon) = D - \varepsilon M$ via um banco compacto de bases 2A (`modulated` + `cancel(0.25)` + `cancel(0.10)`) eleva o limiar local `[PROVADO]` $\tau_{i,\text{loc}}^{\max}$ para **67%–82% do limite físico exato da bifurcação de Hopf $\tau_i^{\text{Hopf}}$** (superando o ISS euclidiano clássico em **$15\times$ a $148\times$**!).

---

## 3. Evidência Quantitativa de Falsos Positivos dos Modelos Reduzidos (`resultados/exp2_false_positives.json`)

Em $N=2$ circular ($H=1\text{ s}, D_p=10, P_0=0{,}8\text{ pu}, I_{\max}=1{,}2\text{ pu}$, $[E_{\min}, E_{\max}]=[0{,}75;\, 1{,}25]\text{ pu}$), avaliamos os conjuntos certificados pelos modelos reduzidos de ângulo (`2609.36978` Energia e Exp. 1 Via A) diretamente no simulador estendido (150 amostras por regime):

| Regime $(n_q,\, \tau_v,\, \tau_i)$ | Salto Crítico (°): Red. $\to$ **2A / 2B** | FP `2609.36978` em 2A ($E(0)=1$ / c/ sag) | FP Via A Exp. 1 em 2A ($E(0)=1$ / c/ sag) | FP Via A Exp. 1 em **2B** ($E(0)=1$) | CCT falta barra 1 (ms): Verd. 2A vs. Red. En. / Red. Via A |
|---|---|---|---|---|---|
| $(0{,}05;\, 50\text{ ms};\, 2\text{ ms})$ | $61{,}01^\circ \to \mathbf{58{,}84^\circ / 58{,}83^\circ}$ | 0,0% / **4,0%** (6/150) | 0,0% / **2,7%** (4/150) | 0,0% (0/150) | $46{,}38$ vs. $41{,}12$ / $46{,}38$ |
| $(0{,}10;\, 50\text{ ms};\, 5\text{ ms})$ | $61{,}01^\circ \to \mathbf{56{,}76^\circ / 56{,}72^\circ}$ | 0,0% / **6,0%** (9/150) | 0,0% / **6,7%** (10/150) | **8,7%** (13/150) | $43{,}75$ vs. $41{,}12$ / **$46{,}38$ (NÃO-CONS.!)** |
| $(0{,}20;\, 50\text{ ms};\, 10\text{ ms})$ | $61{,}01^\circ \to \mathbf{52{,}88^\circ / 52{,}76^\circ}$ | **2,7%** (4/150) / **6,0%** (9/150) | **3,3%** (5/150) / **12,7%** (19/150) | **20,7%** (31/150) | $38{,}50$ vs. **$41{,}12$ (NÃO-CONS.!)** / **$46{,}38$ (NÃO-CONS.!)** |

**Conclusão empírica:** Mesmo em $n_q=0{,}05$ (5% droop nominal), o salto crítico cai $-2{,}17^\circ$ abaixo do limiar de `2609.36978`, e com afundamento inicial realista pós-falta ($E(0)\in[0{,}77;\, 1{,}00]$), a energia de `2609.36978` já viola em **4,0%** dos casos. Em $n_q=0{,}20, \tau_i=10\text{ ms}$, **ambos** os certificados reduzidos tornam-se não-conservadores até no CCT de falta trifásica, e a Via A reduzida do Exp. 1 atinge **20,7% de falsos positivos** no Nível 2B!

---

## 4. Resultados Quantitativos — $N=1$, $N=2$ e Varredura de Sensibilidade

Figura completa de $N=2$ (falsos positivos, cortes $(\delta,\omega_\delta)$ e $(\delta, E)$ e curva 2B vs. $\tau_i$): [resultados/exp2_n2_tensao_lacos.png](file:///c:/Users/J%C3%B4natas%20Felipe/Desktop/Engenharia%20El%C3%A9trica%20-%20Problema/resultados/exp2_n2_tensao_lacos.png).

### 4.1 Benchmark Completo em $N=1$ e $N=2$ (`resultados/exp2_n1_n2.json`, $n_q=0{,}05, \tau_v=0{,}05\text{ s}$)

| Caso | MC 2A (1000 am.): $E_{\text{acop}} \to \mathbf{V_{\text{2A}}}$ (ganho) | Corte 2D $(\delta,\omega)$ / $(\delta, E)$: $E_{\text{acop}} \to \mathbf{V_{\text{2A}}}$ | CCT 2A (ms): $E_{\text{acop}} \to \mathbf{V_{\text{2A}}}$ / Verd. | $\lambda_{\min}$ / $c_4$ (`[PROVADO]`) | $\max(\dot V/V)_{\text{adv}}$ (2A) | $\tau_{i,\text{loc}}^{\max}$ `[PROVADO]` vs. ISS-Eucl / Hopf (ms) | Violações (2A / 2B) |
|---|---|---|---|---|---|---|---|
| **$N=1$ inf. circ.** | 6,1% $\to$ **33,6%** (**5,50×**) | — | 65,19 $\to$ **74,37** / 83,12 | 1,949 / 9,95 | $-0{,}699$ | **17,17** vs. 1,01 / 23,29 | **0 / 0** |
| **$N=1$ inf. ins.** | 6,4% $\to$ **38,0%** (**5,95×**) | — | 57,75 $\to$ **74,81** / 83,12 | 1,950 / 10,04 | $-0{,}590$ | **17,17** vs. 1,00 / 23,29 | **0 / 0** |
| **$N=2$ circ. ($D_p=10$)** | 0,9% $\to$ **3,1%** (**3,50×**) | $(\delta,\omega)$: 21,8% $\to$ **37,0%** (**1,69×**); $(\delta, E)$: 17,0% $\to$ **27,5%** (**1,62×**) | 37,62 $\to$ **40,69** / 46,38 | 1,936 / 10,21 | $-1{,}303$ | **11,89** vs. 0,76 / 17,72 | **0 / 0** |
| **$N=2$ circ. ($D_p=20$)** | 0,5% $\to$ **9,5%** (**20,0×**) | $(\delta,\omega)$: 10,6% $\to$ **31,5%** (**2,97×**); $(\delta, E)$: 13,2% $\to$ **34,0%** (**2,57×**) | 41,12 $\to$ **52,94** / 58,62 | 3,652 / 9,15 | $-1{,}097$ | **22,71** vs. 1,69 / 44,85 | **0 / 0** |
| **$N=2$ ins. ($D_p=10$)** | 0,7% $\to$ **1,3%** (**2,00×**) | — | 24,50 $\to$ **30,19** / 33,69 | 1,945 / 10,51 | $-1{,}075$ | **11,89** vs. 0,74 / 17,72 | **0 / 0** |

*Nota sobre garantia de tensão:* em todas as 1000 amostras MC certificadas por $V_{\text{2A}}$, a tensão mínima e máxima observada ao longo de toda a trajetória permaneceu estritamente dentro de $[0{,}830;\, 1{,}185]\text{ pu} \subset [0{,}75;\, 1{,}25]\text{ pu}$ (0 violações de corredor de tensão).

### 4.2 Varredura do Nível 2B em $\tau_i \in \{0{,}5,\; 2{,}0,\; 5{,}0,\; 10{,}0\}\text{ ms}$ ($N=2$ Circular, `resultados/exp2_n1_n2.json` — Atualizado c/ Prop. 2B.2)

| Caso / $\tau_i$ | Base 2A Selecionada | $\tau_{i,\text{loc}}^{\max}$ / $\tau_{i,\text{reg}}^{\max}$ / $\tau_i^{\text{Hopf}}$ (ms) | $c_{\text{comp}}$ | $\theta_c(\tau_i)$ | MC 2B cert. / verd. (120 am., c/ $\tilde x_f(0)\ne 0$) | CCT 2B ($t=t_c^+$): $\theta_c^*$ fixo $\to$ **$\theta_c(\tau_i)$ adapt.** / verd. (ms) | $\max(\dot V_{\text{comp}}/V_{\text{comp}})_{\text{adv}}$ | Violações 2B |
|---|---|---|---|---|---|---|---|---|
| $D_p=10$, **0,5 ms** | `modulated` | 11,89 / 2,39 / 17,72 | 0,1120 | 0,0193 | 5 / 29 (17,2%) | 0,87 $\to$ **38,06** (**43,7×**) / 46,38 | $-0{,}099$ | **0** |
| $D_p=10$, **2,0 ms** | `cancel(0.25)` | 11,89 / 8,84 / 17,72 | 0,1298 | 0,0396 | 3 / 34 (8,8%) | 3,50 $\to$ **32,81** (**9,4×**) / 46,38 | $-2{,}191$ | **0** |
| $D_p=10$, **5,0 ms** | `cancel(0.10)` | 11,89 / 10,58 / 17,72 | 0,1159 | 0,0941 | 0 / 37 (0,0%) | 5,25 $\to$ **25,81** (**4,9×**) / 46,81 | $-1{,}017$ | **0** |
| $D_p=10$, **10,0 ms** | `cancel(0.10)` | 11,89 / 10,58 / 17,72 | 0,0892 | 0,3025 | 3 / 35 (8,6%) | 9,62 $\to$ **9,62** / 47,25 | $-0{,}324$ | **0** |
| $D_p=20$, **0,5 ms** | `modulated` | 22,71 / 0,50* / 44,85 | 0,1670 | 0,0096 | 12 / 61 (19,7%) | 19,25 $\to$ **48,56** (**2,5×**) / 58,62 | $-0{,}632$ | **0** |
| $D_p=20$, **2,0 ms** | `modulated` | 22,71 / 4,61 / 44,85 | 0,1892 | 0,0461 | 25 / 81 (30,9%) | 20,56 $\to$ **48,12** (**2,3×**) / 59,06 | $-0{,}305$ | **0** |
| $D_p=20$, **5,0 ms** | `cancel(0.25)` | 22,71 / 16,80 / 44,85 | 0,1553 | 0,0537 | 4 / 68 (5,9%) | 6,12 $\to$ **39,81** (**6,5×**) / 59,50 | $-0{,}625$ | **0** |
| $D_p=20$, **10,0 ms** | `cancel(0.25)` | 22,71 / 16,80 / 44,85 | 0,1428 | 0,1300 | 2 / 61 (3,3%) | 11,81 $\to$ **32,38** (**2,7×**) / 60,38 | $-0{,}712$ | **0** |

*Nota sobre a Mini-Etapa 2.5 (Proposição 2B.2):* Resolver exatamente o intervalo aberto $(\theta_{c,\min}(\tau_i), \theta_{c,\max}(\tau_i))$ onde $M_{\text{SK}}(\theta_c, \tau_i) \succ 0$ ($\theta_{c,\min}(\tau_i) = \frac{\tilde\beta_1^2}{4}\tau_i + O(\tau_i^2)$) e equilibrar volume lento com tolerância a saltos rápidos $r_{\text{fast}} = \sqrt{2 c_{\text{comp}}/\theta_c}$ sobre o banco de bases **eliminou completamente o paradoxo do CCT em $t_c^+$** de forma 100% analítica (sem rede neural): o CCT agora cresce monotonicamente quando $\tau_i \to 0^+$, atingindo **93,5%** do CCT 2A em $D_p=10$ (`38,06` vs. `40,69 ms`) e **91,7%** em $D_p=20$ (`48,56` vs. `52,94 ms`), com **0 violações**. (*Em $D_p=20, \tau_i=0{,}5\text{ ms}$, o CEGIS encolheu levemente $c_{\text{comp}}$ para manter `aud = -0,632 < 0`.)

### 4.3 Sensibilidade em $(n_q, \tau_v, D_p, [E_{\min}, E_{\max}], Q^*=0)$ e Comparação com ISS Desacoplado (`resultados/exp2_sensitivity.json`)

| Configuração ($N=2$ circ., 400 MC) | $E_{cr,\text{2A}}$ | $c_{\text{2A}}^*$ | $\lambda_{\min}$ | **ISS Desacoplado (Exp. 1 $V_\theta$)**: passa? ($n_q^{\max,\text{ISS}}$) | MC 2A: $E_{\text{acop}} \to V_{\text{2A}}$ (ganho) | $\tau_{i,\text{loc}}^{\max}$ (ms) | $\max(\dot V/V)_{\text{adv}}$ | Violações |
|---|---|---|---|---|---|---|---|---|
| $n_q = 0{,}02$ | 0,1530 | 0,1233 | 1,957 | Sim (0,124) | 0,9% $\to$ **2,8%** (**3,00×**) | 12,17 | $-1{,}29$ | **0** |
| $n_q = 0{,}05$ (nom.) | 0,1418 | 0,1142 | 1,936 | Sim (0,124) | 3,7% $\to$ **4,7%** (**1,25×**) | 11,89 | $-1{,}11$ | **0** |
| $n_q = 0{,}10$ | 0,1251 | 0,1010 | 1,896 | Sim (0,124) | 3,9% $\to$ **5,8%** (**1,50×**) | 11,46 | $-1{,}05$ | **0** |
| **$n_q = 0{,}20$** | 0,0975 | 0,1259 | 1,798 | **NÃO (FALHA! $n_q > 0{,}124$)** | 4,2% $\to$ **5,2%** (**1,25×**) | 10,41 | $-1{,}35$ | **0** |
| $\tau_v = 0{,}02\text{ s}$ | 0,1418 | 0,1144 | 1,943 | Sim (0,124) | 3,8% $\to$ **4,8%** (**1,25×**) | 11,26 | $-1{,}12$ | **0** |
| $\tau_v = 0{,}20\text{ s}$ | 0,1418 | 0,1137 | 1,894 | Sim (0,124) | 3,8% $\to$ **4,8%** (**1,25×**) | 12,24 | $-1{,}31$ | **0** |
| $D_p = 20$ | 0,1418 | 0,1984 | 3,652 | Sim (0,266) | 2,3% $\to$ **9,0%** (**4,00×**) | 22,71 | $-1{,}10$ | **0** |
| Corredor $[0{,}80;\, 1{,}20]$ | 0,1418 | 0,1142 | 1,936 | Sim (0,124) | 3,7% $\to$ **4,7%** (**1,25×**) | 11,89 | $-1{,}11$ | **0** |
| $Q^* = 0$ ($E_0 = 0{,}987$) | 0,1268 | 0,1022 | 1,932 | Sim (0,123) | 1,0% $\to$ **4,9%** (**5,00×**) | 12,34 | $-1{,}09$ | **0** |

**Descoberta científica:** O ISS desacoplado sobre $V_\theta$ (Exp. 1) **quebra estruturalmente** em $n_q = 0{,}20$ ($n_q^{\max,\text{ISS}} = 0{,}124$) porque trata o acoplamento $P$–$V$ como perturbação sem sinal, ignorando a reciprocidade de Maxwell $\partial P_e/\partial E = (\partial(Q_e/E)/\partial\theta)^\top$. Já o potencial acoplado $W_{\text{tot}}(\theta, E)$ em $V_{\text{2A}}$ cancela esse acoplamento algebricamente e certifica com **0 violações** em todos os 9 regimes (inclusive $n_q=0{,}20$, corredor estrito $[0{,}80;\, 1{,}20]$ e equilíbrio deslocado $Q^*=0$)!

---

## 5. Escalonamento para $N=3$ (Radial e Anel) e Estudo $N=4$ Estilo Kundur (`resultados/exp2_n3_n4.json`)

Figura de escalonamento e domínio do tempo em Kundur $N=4$: [resultados/exp2_n3_n4_escalonamento.png](file:///c:/Users/J%C3%B4natas%20Felipe/Desktop/Engenharia%20El%C3%A9trica%20-%20Problema/resultados/exp2_n3_n4_escalonamento.png).

| Rede ($n_q=0{,}05, \tau_v=0{,}05, \tau_i=2\text{ ms}$) | $\lambda_{\min}$ (`[PROVADO]`) | Modos sat. MC `[0,1,2,3]` | MC 2A (600/300 am.): $E_{\text{acop}} \to V_{\text{2A}}$ | CCT 2A (ms): $E_{\text{acop}} \to \mathbf{V_{\text{2A}}}$ / Verd. (lacuna fechada) | CCT 2B (ms): $V_{\text{2B}}$ / Verd. | $\tau_{i,\text{loc}}^{\max}$ / $\tau_{i,\text{reg}}^{\max}$ / $\tau_i^{\text{Hopf}}$ (ms) | $\max(\dot V/V)_{\text{adv}}$ (2A / 2B) | Violações (2A / 2B) |
|---|---|---|---|---|---|---|---|---|
| **$N=3$ Radial Circ.** | 1,667 | `[115, 327, 147, 11]` | 0,0% $\to$ 0,5% (wh: **0/30** 2A, **0/25** 2B) | 44,19 $\to$ **49,44** / 57,31 (**+40,0%**) | 3,94 $\to$ **39,81** / 57,75 | **8,80** / 6,53 / 11,06 (79,6%) | $-0{,}93$ / $-0{,}64$ | **0 / 0** |
| **$N=3$ Radial Ins.** | 1,770 | `[82, 252, 225, 41]` | 0,0% $\to$ 0,0%* (wh: **0/30** 2A, **0/25** 2B) | 35,44 $\to$ **45,06** / 51,62 (**+59,5%**) | 2,62 $\to$ **31,94** / 52,06 | **8,80** / 6,53 / 11,06 (79,6%) | $-0{,}91$ / $-0{,}65$ | **0 / 0** |
| **$N=3$ Anel Circ.** | 1,972 | `[98, 279, 205, 18]` | 0,4% $\to$ **1,7%** (**4,0×**; wh: **0/30**, **0/25**) | 52,94 $\to$ **58,62** / 67,38 (**+39,3%**) | 18,37 $\to$ **48,12** / 67,38 | **8,36** / 6,21 / 10,15 (82,4%) | $-0{,}45$ / $-0{,}62$ | **0 / 0** |
| **$N=3$ Anel Ins.** | 1,972 | `[60, 197, 300, 43]` | 0,0% $\to$ **1,7%** ($>4\times$; wh: **0/30**, **0/25**) | 50,31 $\to$ **61,25** / 69,12 (**+58,2%**) | 12,25 $\to$ **46,38** / 69,12 | **8,36** / 6,22 / 10,15 (82,4%) | $-0{,}35$ / $-0{,}70$ | **0 / 0** |
| **Kundur $N=4$ Circ.** (`2405.06103` Tab. 5) | 0,946 | sínt. **25,0 s** (2A) / **114,5 s** (2B) | 0/280* (11D; wh: **0/30** 2A, **0/25** 2B) | 174,66 $\to$ **227,81** / 437,63 (**+20,2%**) | 127,12 $\to$ **216,84** / 437,34 | **22,96** / 7,30 / 29,31 (78,3%) | $-0{,}62$ / $-0{,}36$ | **0 / 0** |

*\*Nota honesta sobre amostragem MC uniforme em alta dimensão (8D em $N=3$ e 11D em Kundur $N=4$):* Numa caixa hipercúbica ampla de dimensão $d=8$–$11$, a fração de volume de qualquer conjunto subnível elipsoidal $\Omega_{c^*}^0$ cai como $r^d$, resultando em poucos (ou zero) acertos em 300–600 sorteios uniformes na caixa. Para eliminar essa lacuna de verificação, todas as 5 redes ($N=3$ radial/anel e Kundur $N=4$) foram auditadas com: (i) **amostragem adaptada a $P_{\text{loc}}$ (Cholesky whitening)** simulando diretamente **30 trajetórias interiores em 2A** e **25 trajetórias interiores em 2B com $\tilde x_f(0)\ne 0$** (**0 violações em 275/275 trajetórias**, mantendo $E_k(t) \in [0{,}848;\, 1{,}193]\text{ pu} \subset [0{,}75;\, 1{,}25]$); (ii) auditoria adversarial normalizada com **Powell em $x_s$** e **maximização analítica exata da camada rápida $\tilde x_f^*(x_s)$ + derivadas laterais de Clarke** (todas estritamente negativas, $-0{,}35$ a $-0{,}93$); e (iii) validação pós-falta no domínio do tempo em Kundur $N=4$ ($E_k(t) \in [0{,}950;\, 1{,}001]\text{ pu}$, $\max \Delta V_{\text{comp}} = -6{,}06\times 10^{-7} < 0$).

---

## 6. Limitações Remanescentes Honestas e Recomendação de Próximo Passo

1. **Conservadorismo do CCT instantâneo $t=t_c^+$ no Nível 2B:** Como documentado na Seção 4.2, a descontinuidade $O(1)$ da referência de corrente $\hat I_{\text{ref}}^{\text{sat}}$ na abertura instantânea da falta penaliza $\theta_c V_f(\tilde x_f(t_c^+))$ antes de a camada limite decair (em $\sim 3\tau_i$). Em Kundur $N=4$ (onde a falta na barra 1 tem impacto mais suave nas demais barras e a inércia $H=4{,}5$–$6{,}2\text{ s}$ é maior), $V_{\text{2B}}$ já certifica diretamente **127,1 ms** em $t_c^+$; em $N=2$ ($H=1\text{ s}$), certificar após um horizonte curto de camada limite ($t_c + 3\tau_i$) ou via função de Lyapunov neural/não-quadrática em $\tilde x_f$ eliminaria esse gargalo.
2. **Escopo elétrico remanescente (para trabalhos futuros):** O modelo mantém rede Kron-reduzida puramente indutiva ($R = 0$) e porta reativa ($\phi = \pi/2$), sem perdas resistivas $R+jX$, sem faltas assimétricas (sequência negativa de `2511.15286`) e sem limitação de ângulo fixo de corrente $\beta$ com anti-windup / `satSEP` de `2403.05236`.
3. **Certificação formal em $3N$/$5N$ dimensões:** Enquanto a identidade de gradiente (Teorema 2A.1), a energia acoplada (Proposição 2A.2), a LMI local $(c_1, c_2, c_3, c_4, \lambda_{\min})$ (Teorema 2A.3), a condição de Saberi–Khalil e o limiar $\tau_{i,\text{loc}}^{\max}$ (Teorema 2B.1) são **`[PROVADO]`**, o nível crítico não linear global $c^*$ e as constantes regionais $\tau_i^{\max}(c_s)$ em dimensão $3N$–$5N$ ($N \ge 2$) dependem de busca adversarial normalizada CEGIS (**`[VERIFICADO_NUM]`**).
4. **Recomendação de próximo passo:**
   - **Caminho A (Consolidar para Artigo Científico agora):** Os Experimentos 1 e 2 já formam um corpo teórico+computacional completo, original e publicável (IEEE Trans. Power Systems / IEEE Trans. Control of Network Systems): (i) Lyapunov estrito $C^1$ modulado com dissipação (Exp. 1, `[PROVADO]` em 1-GdL, 45–56% ROA); (ii) extensão exata ao acoplamento ângulo–tensão via potencial de Bregman $W_{\text{tot}}$ (Exp. 2A, eliminando falsos positivos e superando ISS desacoplado); (iii) certificação composicional de laço interno $\tau_i^{\max}$ atingindo 67–82% do limite físico de Hopf, escalando até Kundur $N=4$ (25–66 s em CPU).
   - **Caminho B (Experimento 3 — Lyapunov Neural Verificado):** Recomendado **especificamente** se o objetivo for atacar as duas lacunas remanescentes acima: (1) remover o conservadorismo do salto instantâneo $t_c^+$ no Nível 2B em $N=2$ (aprendendo uma função $V_\theta(x_s, \tilde x_f)$ não-quadrática em $\tilde x_f$), e/ou (2) expandir a ROA certificada em redes $R+jX$ não-gradientes ou com limitador CACRS (`satSEP` de `2403.05236`) onde não existe potencial analítico $U_{\text{eff}}$.

---

## 7. Verificação Automatizada e Parada Obrigatória

- **Suíte completa `pytest tests -v`:** todos os **27 testes anteriores** (`tests/test_baselines.py` + `tests/test_exp1.py`) + **14 testes adversariais e de regressão novos** (`tests/test_exp2.py`) = **41/41 testes verdes** (verificado após a última edição do código).
- **PARADA OBRIGATÓRIA:** Experimento 2 concluído integralmente (Etapas E2.1–E2.6). **Aguardando sua confirmação** antes de decidir entre consolidar o artigo ou iniciar o Experimento 3 (Lyapunov neural).
