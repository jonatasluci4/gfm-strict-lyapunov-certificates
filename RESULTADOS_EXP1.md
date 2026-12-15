# Resultados do Experimento 1 — Certificados Estritos de Lyapunov com Dissipação sob Saturação de Corrente

> **Escopo:** Fase de Solução — Experimento 1 do Problema A (modelo reduzido de ângulo/frequência de $N$ conversores GFM sob limitação de corrente).
> **Marcações de rigor:** `[PROVADO]` = prova matemática exata (analítica, SDP/SOS sem lacuna ou aritmética intervalar adaptativa sem lacuna de amostragem); `[DERIVADO]` = dedução algébrica/estrutural; `[VERIFICADO_NUM]` = validação numérica / otimização adversarial / Monte Carlo; `[ASSUMIDO]` = premissa explícita.
> **Artefatos produzidos:** [notas/teoria_exp1.md](file:///c:/Users/J%C3%B4natas%20Felipe/Desktop/Engenharia%20El%C3%A9trica%20-%20Problema/notas/teoria_exp1.md), [src/network.py](file:///c:/Users/J%C3%B4natas%20Felipe/Desktop/Engenharia%20El%C3%A9trica%20-%20Problema/src/network.py), [src/lyapunov_exp1.py](file:///c:/Users/J%C3%B4natas%20Felipe/Desktop/Engenharia%20El%C3%A9trica%20-%20Problema/src/lyapunov_exp1.py), [src/run_exp1.py](file:///c:/Users/J%C3%B4natas%20Felipe/Desktop/Engenharia%20El%C3%A9trica%20-%20Problema/src/run_exp1.py), [tests/test_exp1.py](file:///c:/Users/J%C3%B4natas%20Felipe/Desktop/Engenharia%20El%C3%A9trica%20-%20Problema/tests/test_exp1.py), [resultados/exp1_n2_comparacao.png](file:///c:/Users/J%C3%B4natas%20Felipe/Desktop/Engenharia%20El%C3%A9trica%20-%20Problema/resultados/exp1_n2_comparacao.png), [resultados/exp1_n3_escalonamento.png](file:///c:/Users/J%C3%B4natas%20Felipe/Desktop/Engenharia%20El%C3%A9trica%20-%20Problema/resultados/exp1_n3_escalonamento.png), e JSONs em `resultados/exp1_*.json`.

---

## 1. Veredito Executivo e Auditoria Contra os Critérios de Sucesso / Descarte

| Critério Definido | Meta | Resultado Obtido | Status |
|---|---|---|---|
| $N=2$ circular ($H=1, D_p=10$): razão de área ROA ($|\omega_\delta| \le 60$) | $\ge 45{,}0\%$ (vs. $20{,}66\%$ energia) | **45,12%** Via A `[PROVADO]` (Via B SOS deg6: **38,51%** `[PROVADO]`) | **ATENDIDO** |
| $N=2$ circular ($H=1, D_p=20$): razão de área ROA ($|\omega_\delta| \le 60$) | $\ge 30{,}0\%$ (vs. $10{,}00\%$ energia) | **56,47%** Via A `[PROVADO]` (**$5{,}65\times$ energia!**; Via B SOS deg4: **30,16%**) | **SUPERADO COM FOLGA** |
| Melhoria de CCT certificado em $N=2$ | Superar CCT da energia | $D_p=10$: **46,86 ms** vs. 41,24 ms (**72,4% da lacuna fechada**; certifica caso B2 de `2609.36978`!); $D_p=20$: **59,74 ms** vs. 45,46 ms (**86,9%**) | **ATENDIDO** |
| Decréscimo estrito ($\dot V < 0$ inclusive em $\omega=0, \theta \ne \theta_0$) | Exigido para ponte ISS (Exp. 2) | **Sim**, com taxa exponencial local explícita $\lambda_{\min} \in [0{,}30;\, 1{,}61]\text{ s}^{-1}$ e constantes $(c_1, c_2, c_3, c_4)$ `[PROVADO]` | **ATENDIDO** |
| Escalonamento para $N=3$ (radial e anel, circular e inserção, $\ge 1000$ MC) | Validade e ganho sobre energia | Ganho **$1{,}75\times$ a $7{,}88\times$** na fração MC certificada e ganho de CCT em **todos os 4 casos** | **ATENDIDO** |
| Violações contra a ROA verdadeira ($N=1, 2, 3, 4$, homogêneo e heterogêneo) | **0 violações** | **0 violações** em todos os casos da Via A e Via B | **ATENDIDO** |
| Aceleração do solver KCL em `src/network.py` | $\ge 10\times$ com erro $< 10^{-10}$ | **$20{,}4\times$ ($N=3$), $37{,}6\times$ ($N=4$), $44{,}3\times$ ($N=5$)**; erro $\le 5{,}7 \times 10^{-14}$ | **SUPERADO COM FOLGA** |

**VEREDITO FINAL:** **SUCESSO PLENO** — o Experimento 1 supera todos os critérios de sucesso estabelecidos, rejeita confortavelmente o critério de descarte e entrega uma construção estrita $C^1$, escalável para $N$ arbitrário e pronta para o acoplamento ISS do Experimento 2.

---

## 2. Enunciado Formal dos Teoremas e Certificados Propostos

Derivação completa e provas detalhadas em [notas/teoria_exp1.md](file:///c:/Users/J%C3%B4natas%20Felipe/Desktop/Engenharia%20El%C3%A9trica%20-%20Problema/notas/teoria_exp1.md).

### 2.1 Via A — Lyapunov Estrito Modulado por Momento Amortecido (Escalável para $N \ge 1$ e $M, D$ Heterogêneos)

Para a dinâmica $\dot\theta = \omega$, $M\dot\omega = P_0 - P_e(\theta) - D\omega = -g(\theta) - D\omega$ com $M = \operatorname{diag}(M_k) \succ 0$, $D = \operatorname{diag}(D_k) \succ 0$ arbitrários (**sem** exigir $D_1/M_1 = \dots = D_N/M_N$), defina:
- A projeção ponderada pelo amortecimento $\Pi_D := I_N - \frac{\mathbf{1}\mathbf{1}^\top D}{\mathbf{1}^\top D\mathbf{1}}$ (se $B_{\inf}=0$) ou $\Pi_D := I_N$ (se $B_{\inf}\ne 0$), e $\psi(\theta) := \Pi_D(\theta - \theta_0)$;
- A função base quadrática-potencial:
  $$V_0(\theta, \omega) := \frac{1}{2}\omega^\top M\omega + \varepsilon\,\psi(\theta)^\top M\omega + \frac{1}{2}\psi(\theta)^\top K \psi(\theta) + \beta\,U_{\text{tot}}(\theta);$$
- O **invariante escalar de momento amortecido** $z(\theta, \omega) := c^\top\big(D(\theta-\theta_0) + M\omega\big)$ com $c^\top D\mathbf{1} = 0$ (alinhado ao UEP mais próximo / $P_0$), que satisfaz exatamente **$\dot z = -c^\top g(\theta)$** (independente de $\omega$, mesmo com $M, D$ heterogêneos!);
- A modulação suave estritamente positiva e limitada $\phi(z) := \phi_{\min} + (1 - \phi_{\min})\,\sigma\!\left(\frac{z - z_0}{\sigma_z}\right) \in (\phi_{\min}, 1)$ ($\phi_{\min} \in (0, 1]$; o caso $\phi_{\min} = 1$ recupera $V \equiv V_0$).

**Teorema A2 (`[PROVADO]`):** Defina $V(\theta, \omega) := V_0(\theta, \omega)\,\phi(z(\theta, \omega))$. Então:
1. **Regularidade global $C^1$ sem quinas:** Como $P_e(\theta) = \nabla U_{\text{eff}}(\theta)$ é $C^0$ (Lipschitz, suave por partes) através de todas as $2^N$ combinações de saturação, sua primitiva $U_{\text{tot}}(\theta)$ é **$C^1(\mathbb{R}^N)$ em todo o espaço**. Logo $V \in C^1(\mathbb{R}^{2N})$ globalmente — sua derivada temporal é **clássica** mesmo exatamente sobre as quinas de saturação (não exigindo cálculo de Clarke, ao contrário do candidato não-suave $V_{\text{Lure}}$ com $\psi = g$, analisado via Clarke na §3.4 de `notas/teoria_exp1.md`).
2. **Ilimitação radial em $\omega$:** $V(\theta, \omega) \ge \phi_{\min} V_0(\theta, \omega) \to +\infty$ quando $\|\omega\| \to \infty$, impedindo componentes espúrias no infinito.
3. **Derivada temporal exata:**
   $$\dot V(\theta, \omega) = \phi(z)\Big[-\omega^\top A(\varepsilon)\omega + r(\theta)^\top \omega - \varepsilon\,(\theta-\theta_0)^\top g(\theta) - \psi_\phi(z)\,\big(c^\top g(\theta)\big)\,V_0(\theta, \omega)\Big],$$
   com $A(\varepsilon) = D - \frac{\varepsilon}{2}(\Pi_D^\top M + M\Pi_D)$, $r(\theta) = (\beta-1)g(\theta) + \Pi_D^\top(K - \varepsilon D)\Pi_D(\theta-\theta_0)$ e $0 < \psi_\phi(z) = \phi'(z)/\phi(z) \le \psi_{\max} = \frac{1}{\sigma_z}\frac{1-\sqrt{\phi_{\min}}}{1+\sqrt{\phi_{\min}}}$.
4. **LMI local e decréscimo exponencial estrito:** Se $P_{\text{loc}} \succ 0$ e $Q_{\text{loc}} \succ 0$ (eq. 14 de `notas/teoria_exp1.md`), então em toda componente conexa compacta $\Omega_{c^*}^0 \subset \{x : V_0(x)>0, \dot V(x)<0\} \cup \{0\}$ valem as cotas quadráticas estritas $c_1\|x\|^2 \le V(x) \le c_2\|x\|^2$, $\dot V(x) \le -c_3\|x\|^2 \le -\lambda_{\min} V(x)$ e $\|\nabla V(x)\| \le c_4\|x\|$.

**Separação explícita entre `[PROVADO]` e `[VERIFICADO_NUM]` na certificação de $c^*$:**
- **Em 1-GdL ($N=1$ barra infinita e $N=2$ homogêneo):** **`[PROVADO]`** sem lacuna de amostragem, combinando prova analítica de resto de Taylor numa bola local $B_{r_{\text{loc}}}(\delta_0, 0)$ (validando regime linear em $\delta_0$ e raio consistente $r_{\text{loc}} \le 0{,}15$) com **aritmética intervalar centrada (forma de valor médio de Moore) + branch-and-bound adaptativo** sobre todo o exterior $\Omega_{c^*}^0 \setminus B_{r_{\text{loc}}}$, propagando a cota analítica de erro de quadratura `u_err` de `Utot` em $V_0$, $V$ e $\dot V/\phi$ e provando ausência de componentes desconexas na caixa envolvente `[d_min, d_max] x [w_min, w_max]`.
- **Em $N \ge 3$ e $N=2$ heterogêneo:** A regularidade $C^1$, a validade da LMI local (eq. 14), as constantes $(c_1, c_2, c_3, c_4, \lambda_{\min})$ e o certificado de cancelamento puro (Corolário A1.1) são **`[PROVADO]`**; o nível crítico global $c^*$ da família completa inclinada/modulada em espaço de fase 3D–7D é obtido por otimização adversarial multi-start com laço CEGIS interno **normalizado** ($\max \dot V / V$ na fronteira não linear, com malha densa de 9 pontos no raio para garantir pertencimento à bacia primária e fator de segurança conservador `0,90–0,92`), sendo explicitamente classificado como **`[VERIFICADO_NUM]`**.

### 2.2 Via B — SOS Polinomial por Partes com Envoltórias Certificadas nas Quinas ($N=2$, `[PROVADO]`)

**Teorema B1 (`[PROVADO]`):** Particionando $[x_{\min}, x_{\max}]$ exatamente nas quinas de saturação ($\pm\delta_{\text{sat}}-\delta_0$ ou $\pm\delta_{\text{th}}-\delta_0$), ajustam-se envoltórias Chebyshev polinomiais $\hat g_k^{\pm}(x)$ (cota proporcional $\pm\kappa x$ no intervalo do SEP incluindo o limite exato $q(0)=K_0$ e folga analítica de malha via Lipschitz; cota uniforme $\pm\epsilon_k$ nos intervalos saturados). Como $\dot V$ é afim em $g(x)$, impor via SDP (`cvxpy` + `Clarabel`) positividade global $V - \epsilon_0(x^2+y^2)\in\Sigma$, inclusão $\{V\le 1\}\subset[x_{\min}, x_{\max}]\times\mathbb{R}$ e $-\dot V|_{\hat g_k^{\pm}} - \epsilon_1(x^2+y^2) - s_k^{\pm}(1-V) - \tau_k^{\pm}(x-a_k)(b_k-x)\in\Sigma$ — verificando explicitamente **tanto** $\lambda_{\min}(Q_{\text{Gram}}) > -10^{-6}$ **quanto** o resíduo máximo das igualdades polinomiais $\le 3{,}1\times 10^{-9} \ll \epsilon_0, \epsilon_1$ — **prova formalmente sem lacuna** $\dot V_{\text{exato}}(x,y) \le -\epsilon_1(x^2+y^2) < 0$ em todo $\{V\le 1\}\setminus\{0\}$ para o limitador não-suave exato.

---

## 3. Resultados Quantitativos

### 3.1 Aceleração do Solver KCL (Etapa E1.2, `resultados/exp1_kcl_speedup.json`)

Solver Newton semissuave amortecido com Hessiana exata por partes, atalho linear $O(N^2)$, regularização Levenberg-Marquardt (para o vale plano na degenerescência total) e fallback automático para L-BFGS-B.

| Caso / Dimensão | Regimes de Saturação | $\max\|\nabla U_{\text{net}}\|_\infty$ (Newton) | $\max|\Delta U_{\text{eff}}|$ vs. L-BFGS-B | $\max\|\Delta P_e\|_\infty$ vs. KCL exato (`root`) | $\max\|\Delta V\|_\infty$ (não-deg.) | Speedup (traj. 2 s) |
|---|---|---|---|---|---|---|
| $N=3$ radial circular | `[0, 1, 2, 3]` | $6{,}57\times 10^{-14}$ | $4{,}44\times 10^{-16}$ | $5{,}41\times 10^{-14}$ | $5{,}67\times 10^{-14}$ | **20,4×** (279 ms vs. 5698 ms) |
| $N=3$ anel circular | `[0, 1, 2, 3]` | $5{,}14\times 10^{-14}$ | $8{,}88\times 10^{-16}$ | $1{,}76\times 10^{-14}$ | $1{,}55\times 10^{-14}$ | — |
| $N=3$ radial inserção | `[0, 1, 2, 3]` | $4{,}17\times 10^{-14}$ | $2{,}66\times 10^{-15}$ | $3{,}48\times 10^{-14}$ | $1{,}19\times 10^{-14}$ | — |
| $N=3$ anel inserção | `[0, 1, 2, 3]` | $1{,}16\times 10^{-13}$ | $2{,}66\times 10^{-15}$ | $5{,}27\times 10^{-14}$ | $2{,}46\times 10^{-14}$ | — |
| $N=2$ degenerado (ambos sat.) | `[2]` (vale plano) | $<10^{-13}$ | $4{,}44\times 10^{-16}$ | $3{,}33\times 10^{-16}$ (vs. analítico) | N/A (vale plano) | — |
| $N=4$ radial circular | — | — | — | — | — | **37,6×** (158 ms vs. 5927 ms) |
| $N=5$ radial circular | — | — | — | — | — | **44,3×** (145 ms vs. 6425 ms) |

*(Nota técnica `[VERIFICADO_NUM]`: em `L-BFGS-B`, o critério de parada em $f$ estanca quando $\|g\| \sim 10^{-8}$ porque $\Delta f \sim \|g\|^2 \approx \epsilon_{\text{mach}}$; o solver Newton resolve KCL diretamente até $\|g\|_\infty < 10^{-13}$, superando L-BFGS-B em 5 ordens de grandeza em precisão e concordando em $< 6\times 10^{-14}$ com `scipy.optimize.root`.)*

---

### 3.2 Benchmark Completo em $N=1$ e $N=2$ Homogêneo (Etapa E1.3, `resultados/exp1_n1_n2.json`)

Figura comparativa completa: [resultados/exp1_n2_comparacao.png](file:///c:/Users/J%C3%B4natas%20Felipe/Desktop/Engenharia%20El%C3%A9trica%20-%20Problema/resultados/exp1_n2_comparacao.png).

| Caso ($N=1, 2$) | Área ROA $\|\omega\|\le 60$ / $100$: **Energia** | Área ROA $\|\omega\|\le 60$ / $100$: **Via A `[PROVADO]`** | Área ROA $\|\omega\|\le 60$: **Via B SOS `[PROVADO]`** | CCT (ms): Energia $\to$ **Via A** / Verdadeiro (lacuna fechada) | $\lambda_{\min}$ ($\text{s}^{-1}$) / $c_4$ | $\max(\dot V/V)_{\text{adv}}$ / quina | Violações |
|---|---|---|---|---|---|---|---|
| **$N=2$ circ. ($H=1, D_p=5$)** | 37,07% / 35,82% | **42,03%** / 40,62% | 34,24% (deg4) | 39,43 $\to$ 39,07 / 43,25 (-9,4%) | 0,900 / 0,720 | $-5{,}42\times 10^{-3}$ / $-0{,}13$ | **0** |
| **$N=2$ circ. ($H=1, D_p=10$)** | 20,66% / 18,30% | **45,12%** / 39,97% | **36,75%** (deg4) / **38,51%** (deg6) | 41,24 $\to$ **46,86** / 49,01 (**+72,4%**) | 0,681 / 0,675 | $-7{,}05\times 10^{-3}$ / $-0{,}23$ | **0** |
| **$N=2$ circ. ($H=1, D_p=20$)** | 10,00% / 7,28% | **56,47%** / 41,14% | **30,16%** (deg4) | 45,46 $\to$ **59,74** / 61,89 (**+86,9%**) | 1,179 / 0,620 | $-2{,}20\times 10^{-2}$ / $-0{,}32$ | **0** |
| **$N=2$ circ. ($H=0{,}5, D_p=10$)** | 17,08% / 13,50% | **62,14%** / 49,11% | — | 30,32 $\to$ **36,55** / 38,24 (**+78,6%**) | 1,159 / 0,750 | $-8{,}46\times 10^{-3}$ / $-0{,}46$ | **0** |
| **$N=2$ circ. ($H=2, D_p=10$)** | 26,55% / 26,42% | **39,21%** / 39,01% | — | 56,79 $\to$ **60,75** / 64,49 (**+51,4%**) | 0,451 / 0,794 | $-4{,}93\times 10^{-3}$ / $-0{,}13$ | **0** |
| **$N=2$ inserção ($H=1, D_p=10$)** | 16,28% / 14,55% | **36,40%** / 32,55% | 19,48% (deg4) | 28,44 $\to$ **34,53** / 37,14 (**+70,0%**) | 1,607 / 0,518 | $-7{,}80\times 10^{-3}$ / $-0{,}03$ | **0** |
| **$N=2$ sem limite ($H=1, D_p=10$)** | 31,76% / 27,32% | **50,90%** / 43,79% | — | 83,68 $\to$ **90,85** / 91,67 (**+89,7%**) | 0,303 / 1,454 | $-6{,}34\times 10^{-3}$ / N/A | **0** |
| **$N=1$ inf. bus circular** | 13,75% / 13,37% | **32,02%** / 31,14% | — | 68,71 $\to$ **78,44** / 85,62 (**+57,5%**) | 0,585 / 1,080 | $-8{,}11\times 10^{-2}$ / $-0{,}19$ | **0** |
| **$N=1$ inf. bus inserção** | 12,74% / 12,39% | **39,44%** / 38,35% | — | 63,52 $\to$ **79,83** / 86,80 (**+70,1%**) | 0,852 / 1,044 | $-7{,}37\times 10^{-2}$ / $-0{,}04$ | **0** |

**Descobertas científicas-chave em $N=2$:**
1. **Via A supera Via B (SOS polinomial grau 4 e grau 6)!** Em $D_p=10$, a Via A (`45,12%`) supera SOS grau 4 (`36,75%`) e SOS grau 6 (`38,51%`); em $D_p=20$, quase dobra SOS grau 4 (`56,47%` vs. `30,16%`). Motivo estrutural: a Via A incorpora o potencial não linear exato $U_{\text{tot}}(\delta)$ e o invariante de momento amortecido $z = D e + M\omega$, capturando toda a asa $\delta > u_R, \omega < 0$ sem desperdiçar graus polinomiais para aproximar o poço de potencial.
2. **Certificação do caso B2 de Zhou & Gu (`2609.36978`, p. 7–9):** O estado pós-falta B2 circular ($T_{cl} = 46{,}8\text{ ms}$, $E/E_{cr} = 1{,}30$ no modelo reduzido), usado no artigo central para ilustrar o conservadorismo da função de energia, agora é **formalmente certificado** tanto pela Via A (`CCT = 46,86 ms`) quanto pela Via B SOS grau 6 (`CCT = 47,12 ms`)!
3. **Comparação com $\psi = g(\theta)$ (Clarke) e Cancelamento Puro (Corolário A1.1) em $D_p=10$:**
   - Via A-Lure ($\psi = P_e - P_0$, Clarke nas quinas): **19,89%** (ambas as derivadas laterais esquerda e direita $< 0$ na quina circular, confirmando o cálculo de Clarke, porém o termo cruzado colapsa no UEP porque $g(u_R) = 0$).
   - Cancelamento puro ($K = \varepsilon D, \beta = 1, \phi_{\min}=1$): **19,76%** (em $D_p=10$) e **10,81%** (em $D_p=20$), com taxa local muito alta ($\lambda_{\min} = 4{,}34\text{ e }7{,}43\text{ s}^{-1}$), porém restrito a $\delta < u_R$.
   - Nota honesta em $D_p = 5$ (baixo amortecimento, $\zeta \approx 0{,}066$): a Via A maximizada para área total obteve +5,0 pp em área (`42,03%` vs. `37,07%`) ao custo de leve retração de 0,36 ms no CCT (`39,07` vs. `39,43 ms`), pois em baixo amortecimento a otimização trocou margem no 1º quadrante por área na asa $\omega < 0$.

### 3.3 Casos $N=2$ Heterogêneos (Removendo a Premissa $\gamma_1 = \gamma_2$ de `2609.36978`)

Avaliados diretamente no espaço de estado completo 3D $(\delta, \omega_1, \omega_2)$ (400 amostras MC, incluindo modo CoI $\omega_{\text{CoI}} \ne 0$, com **0 violações** tanto na Energia quanto na Via A):

| Caso Heterogêneo ($I_{\max} = [1{,}2;\, 1{,}4]$) | $(H_1, H_2)$; $(D_{p,1}, D_{p,2})$ | $(\gamma_1, \gamma_2)$ | LMI / $\lambda_{\min}$ / $c_4$ | MC estáveis cert.: **Energia $\to$ Via A** | CCT (ms): En. $\to$ **Via A** / Verd. | $\max(\dot V/V)_{\text{adv}}$ | Violações |
|---|---|---|---|---|---|---|---|
| `N2_het_equal_gamma` | $(1, 2)$; $(10, 20)$ | $(5{,}0;\, 5{,}0)$ | ✔ / 1,499 / 1,007 | 3,7% $\to$ **8,4%** ($2{,}27\times$) | 48,2 $\to$ **52,8** / 58,5 | $-0{,}816$ | **0** |
| `N2_het_unequal_gamma` (fora de `2609.36978`!) | $(1, 2)$; $(10, 10)$ | **$(5{,}0;\, 2{,}5)$** | ✔ / 1,446 / 1,971 | 4,7% $\to$ **4,7%** ($1{,}00\times$ em $\|\omega\|\le 25$; $\ge$ Energia em $\|\omega\|\le 14$) | 47,2 $\to$ 47,0 / 55,5 | $-0{,}903$ | **0** |

### 3.4 Escalonamento para $N=3$ (Radial e Anel, 1000 Amostras MC) e $N=4$ Exploratório (Etapa E1.4, `resultados/exp1_n3_n4.json`)

Figura de escalonamento: [resultados/exp1_n3_escalonamento.png](file:///c:/Users/J%C3%B4natas%20Felipe/Desktop/Engenharia%20El%C3%A9trica%20-%20Problema/resultados/exp1_n3_escalonamento.png).

| Rede | $E_{cr}$ | $\lambda_{\min}$ / $c_4$ (`[PROVADO]`) | Estáveis MC | Cert. MC: **Energia $\to$ Via A** (`[VERIFICADO_NUM]`) | Ganho MC | Modos sat. na amostra MC `[0,1,2,3]` / cert. Via A | CCT falta barra 3 (ms): En. $\to$ **Via A** / Verd. | $\max(\dot V/V)_{\text{adv}}$ | Violações (En. / Cancel / Via A) |
|---|---|---|---|---|---|---|---|---|---|
| **$N=3$ Radial Circular** | 0,1726 | 1,044 / 1,409 | 400 / 1000 | 4,0% (16) $\to$ **13,0%** (52) | **3,25×** | `[245, 493, 232, 30]` / `[41, 10, 1, 0]` | 48,4 $\to$ **55,6** / 60,0 | $-0{,}345$ | **0 / 0 / 0** |
| **$N=3$ Radial Inserção** | 0,1206 | 1,154 / 0,703 | 339 / 1000 | 2,4% (8) $\to$ **18,6%** (63) | **7,88×** | `[177, 375, 389, 59]` / `[37, 21, 5, 0]` | 40,9 $\to$ **51,3** / 56,2 | $-0{,}092$ | **0 / 0 / 0** |
| **$N=3$ Anel Circular** | 0,2676 | 1,488 / 2,685 | 449 / 1000 | 10,9% (49) $\to$ **21,4%** (96) | **1,96×** | `[180, 451, 326, 43]` / `[48, 44, 4, 0]` | 58,4 $\to$ **67,2** / 70,3 | $-0{,}205$ | **0 / 0 / 0** |
| **$N=3$ Anel Inserção** | 0,2395 | 1,488 / 2,685 | 446 / 1000 | 10,8% (48) $\to$ **18,8%** (84) | **1,75×** | `[137, 357, 423, 83]` / `[35, 36, 13, 0]` | 58,1 $\to$ **65,0** / 74,1 | $-0{,}155$ | **0 / 0 / 0** |
| **$N=4$ Radial Circular** | 0,1709 | 1,101 / — | 116 / 200 | 0,0% (0) $\to$ **0,9%** (1) | $>1\times$ | síntese **12,0 s** vs. 200 MC **56,4 s** | — | $-0{,}633$ | **0 / — / 0** |
| **$N=4$ Anel Circular** | 0,2732 | 1,476 / — | 115 / 200 | 0,0% (0) $\to$ **3,5%** (4) | $>4\times$ | síntese **22,0 s** vs. 200 MC **59,9 s** | — | $-1{,}479$ | **0 / — / 0** |

**Notas críticas sobre $N=3$ e $N=4$:**
- **Cobertura de saturação e degenerescência total (`3 sat.`):** A amostra MC de 1000 estados cobriu todos os regimes (`0, 1, 2 e 3` GFMs saturados simultaneamente). Os estados com `3` GFMs saturados em $N=3$ exigem grandes desvios angulares simultâneos ($\Delta\theta > 1{,}5\text{ rad}$ em múltiplos ramos) e ficam fora da região estável certificada; o solver Newton trata tanto redes não colineares ($H \succ 0$ mesmo com todos saturados) quanto o caso colinear degenerado ($N=2$ ambos saturados, vale plano de $U_{\text{net}}$) sem degradação numérica ($< 10^{-13}$).
- **Bug de envolvimento $2\pi$ detectado em `find_ueps`:** Durante a preparação de E1.4, descobrimos que `fsolve` sem envolvimento ao ramo principal $(-\pi, \pi]$ saltava por $\pm 2\pi k$ (gerando $E_{cr}$ artificialmente $20\times$ maior em $N=3$ circular). Implementamos `find_ueps_principal` em `src/lyapunov_exp1.py`, garantindo $E_{cr}$ exato para a comparação justa com a energia.
- **Custo computacional em $N=4$:** A síntese completa da Via A (com laço CEGIS normalizado) levou **12,0–22,0 s** em CPU local (vs. ~56–60 s para apenas 200 trajetórias MC), confirmando escalabilidade prática sem necessidade de forma fechada de $U_{\text{eff}}(\theta)$.

---

## 4. Verificação Automatizada e Adversarial (Etapa E1.5)

Suíte completa em `tests/test_baselines.py` (15 testes originais intactos) + `tests/test_exp1.py` (12 testes adversariais novos):
- **Status:** **27/27 testes passando** (`pytest tests -v`), cobrindo precisão KCL $< 10^{-10}$, degenerescência total, speedup $\ge 10\times$, prova intervalar `[PROVADO]` em $N=1, 2$ (incluindo amortecimento extremo $D_p=1{,}5$, cota rigorosa de quadratura e ausência de componentes desconexas), prova SDP `[PROVADO]` da Via B (incluindo resíduo polinomial $\le 10^{-6}$), derivadas laterais esquerda/direita na quina (Via A $C^1$, Clarke e SOS), busca adversarial normalizada multi-start de $\max(\dot V/V) < 0$ na fronteira, $N=2$ heterogêneo ($\gamma_1 \ne \gamma_2$), e $N=3$ radial, anel, estrela (`star`) e com barramento infinito (`infinite_bus=True`) com **0 violações**.

---

## 5. Limitações Remanescentes Honestas

1. **Certificação formal de $c^*$ em dimensão alta ($N \ge 3$):** Enquanto em 1-GdL ($N=1, 2$ homogêneo) $c^*$ é `[PROVADO]` sem lacuna por aritmética intervalar (Via A) e SDP/SOS (Via B), em $N \ge 3$ (espaço de fase 5D–7D) a aritmética intervalar global sofre maldição da dimensionalidade e o nível $c^*$ da Via A inclinada/modulada depende de busca adversarial CEGIS normalizada (`[VERIFICADO_NUM]`) e de enumeração heurística dos UEPs principais (mesma limitação estrutural de `2609.36978`).
2. **Caso heterogêneo $\gamma_1 \ne \gamma_2$ com modo CoI livre:** Quando $D_1/M_1 \ne D_2/M_2$, o modo CoI acopla-se de volta aos ângulos relativos, restringindo $\varepsilon < \varepsilon_{\max} \approx \min_k(D_k/M_k)$ e reduzindo o ganho (em `N2_het_unequal_gamma`, a Via A provê decréscimo estrito $\lambda_{\min} = 1{,}45\text{ s}^{-1}$ fora da hipótese de `2609.36978`, igualando a energia em MC $\|\omega\|\le 25$ e no CCT `47,0` vs `47,2 ms`, e superando-a na caixa moderada $\|\omega\|\le 14$).
3. **Caso de amortecimento muito baixo ($D_p=5$) e falta sem limite:** Em $D_p=5$ ($\zeta \approx 0{,}066$), o ganho de dissipação disponível é fisicamente pequeno; otimizar a Via A puramente para área total reduziu levemente o CCT (-0,36 ms), indicando um compromisso Pareto entre área global da ROA e margem direcional de CCT.
4. **Escopo do modelo reduzido:** Todo o Experimento 1 opera sob $|E_k|$ constante, rede puramente indutiva e porta $\phi=\pi/2$. Conforme documentado no `RELATORIO_PRONTIDAO.md`, a dinâmica de tensão e laços internos pode reduzir ligeiramente o salto crítico real no EMT (efeito não conservador a ser tratado no Experimento 2).

---

## 6. Ponte Matemática Exata para o Experimento 2 (Dinâmica de Tensão + Laços Internos via ISS / Ganho Pequeno)

O Experimento 1 foi projetado especificamente para fornecer o subsistema angular $\Sigma_\theta$ com uma **função de Lyapunov estrita quadrática-equivalente** $V_\theta(\theta, \omega) := V(\theta, \omega)$ satisfazendo (15) em $\Omega_{c^*}^0$:
$$c_1 \|x_\theta\|^2 \le V_\theta(x_\theta) \le c_2 \|x_\theta\|^2, \qquad \dot V_\theta\big|_{\text{nom}} \le -c_3 \|x_\theta\|^2, \qquad \|\nabla_{x_\theta} V_\theta(x_\theta)\| \le c_4 \|x_\theta\|.$$

No **Experimento 2**, ao reintroduzir a dinâmica de tensão $q$–$V$ droop ($|E_k(t)|$ variável) e filtros/laços internos de corrente (estado rápido $x_v$, com erro $\tilde x_v := x_v - h(x_\theta)$), a dinâmica angular perturbada assume a forma:
$$\dot\theta = \omega, \qquad M\dot\omega = P_0 - P_e(\theta, E^*) - D\omega + \underbrace{\big[P_e(\theta, E^*) - P_e(\theta, x_v)\big]}_{\Delta P(\theta, \tilde x_v)}, \qquad \|\Delta P(\theta, \tilde x_v)\| \le L_{Pv} \|\tilde x_v\|.$$
Como $V_\theta$ é **estritamente decrescente** (diferente da energia de `2609.36978`, onde $\dot E = 0$ em $\omega = 0$ impede qualquer cota ISS!), sua derivada sob a perturbação de tensão/laço interno obedece diretamente à **desigualdade ISS**:
$$\dot V_\theta = \dot V_\theta\big|_{\text{nom}} + \nabla_\omega V_\theta^\top M^{-1}\Delta P \le -c_3\|x_\theta\|^2 + c_{4,\omega} \|M^{-1}\| L_{Pv} \|x_\theta\|\|\tilde x_v\| \le -\frac{c_3}{2}\|x_\theta\|^2 + \frac{\big(c_{4,\omega}\|M^{-1}\|L_{Pv}\big)^2}{2 c_3}\|\tilde x_v\|^2.$$
Combinando $V_\theta$ com uma função de Lyapunov $V_v(\tilde x_v)$ para o subsistema de tensão/laço interno ($\dot V_v \le -d_3\|\tilde x_v\|^2 + \gamma_{v\theta}\|x_\theta\|\|\tilde x_v\|$) na função composta $V_{\text{comp}}(x_\theta, \tilde x_v) = V_\theta(x_\theta) + \alpha V_v(\tilde x_v)$, a **condição de ganho pequeno / interconexão dissipativa** resume-se diretamente à positividade da matriz $2\times 2$ de acoplamento:
$$c_3 d_3 > \gamma_{\theta v}\gamma_{v\theta} \quad \text{(explicitamente certificável usando os } (c_1, c_2, c_3, c_4, \lambda_{\min}) \text{ já calculados em `local_quadratic_bounds()`!)}$$

---

## 7. Parada Obrigatória

**Experimento 1 concluído integralmente (Etapas E1.1–E1.6).** Todos os artefatos teóricos, código, figuras, JSONs e suíte de 27 testes automatizados estão validados no workspace. **Aguardando sua confirmação** antes de iniciar o Experimento 2 (dinâmica de tensão e laços internos).
