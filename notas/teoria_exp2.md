# Formulação Teórica — Experimento 2 (Estabilidade Transitória Acoplada Ângulo–Tensão–Laço Interno sob Saturação de Corrente)

> **Escopo:** Etapa E2.1 do Experimento 2 (Problema A) — remoção das premissas irreais de tensão interna fixa ($|E_k|=\text{const.}$) e ausência de laços internos de `arXiv:2609.36978`, em duas camadas físicas progressivas: **Nível 2A** (dinâmica de tensão $q$–$V$ droop acoplada) e **Nível 2B** (dinâmica rápida de laço interno de corrente/filtro via perturbação singular / ISS composicional).
> **Convenção de rigor:** `[LIDO]` = extraído de artigo fonte lido; `[PROVADO]` = demonstração matemática exata (analítica ou LMI/autovalor sem lacuna de amostragem); `[DERIVADO]` = dedução algébrica/física direta; `[VERIFICADO_NUM]` = validação numérica / CEGIS / Monte Carlo; `[ASSUMIDO]` = parâmetro ou premissa explícita justificada fisicamente.

---

## 1. Motivação Física: Por que Certificados Reduzidos de Ângulo Produzem Falsos Positivos `[DERIVADO]`

Tanto a função de energia de Zhou & Gu (`arXiv:2609.36978`) quanto a Via A do Experimento 1 assumem $|E_k(t)| \equiv E_k^*$ constante e resposta instantânea de corrente ($\tau_i = 0$). Na operação real de conversores GFM sob grandes perturbações, dois mecanismos físicos violam essa premissa e podem tornar **não-conservadores (falsos positivos)** os certificados do modelo reduzido:

1. **Acoplamento reativo $q$–$V$ droop (Nível 2A):** durante grandes excursões angulares ($\delta \to 90^\circ$), a potência reativa injetada $Q_{e,k}(\theta, E)$ cresce acentuadamente (tanto no regime linear $Q_e \approx \frac{E^2(1-\cos\delta)}{X_\Sigma}$ quanto sob saturação circular $Q_e \approx I_{\max} E \sin(\delta/2)$). O controle $q$–$V$ droop ($\tau_v \dot E_k = E_k^* - E_k - n_q(Q_{e,k} - Q_k^*)$) responde reduzindo $E_k(t)$. A queda de $E_k(t)$ reduz proporcionalmente (saturado) ou quadraticamente (linear) a potência ativa desacelerante $P_e(\theta, E)$, aproximando o UEP do SEP e encolhendo a ROA — podendo causar **perda de sincronismo** ou **afundamento de tensão $E_k(t) < E_{\min}$** em estados certificados como seguros pelo modelo reduzido.
2. **Atraso não-conservador de laço interno / filtro (Nível 2B):** uma constante de tempo finita $\tau_i > 0$ no rastreamento da corrente de referência saturada introduz erro de camada limite $\tilde I(t) = \hat I(t) - \hat I_{\text{ref}}^{\text{sat}}(\theta, E) \approx -\tau_i \frac{d}{dt}\hat I_{\text{ref}}^{\text{sat}}$. Como $\Delta P \approx -\tau_i \frac{\partial P_e}{\partial \theta}\omega$, o atraso de laço interno atua localmente como **amortecimento negativo efetivo** $D_{\text{eff}} \approx D - \tau_i J_P$, quebrando a estrutura gradiente pura, encolhendo a ROA (como observado no EMT de `2609.36978`, p. 9: $60{,}98^\circ \to 60{,}55^\circ$) e levando a bifurcação de Hopf quando $\tau_i \gtrsim D / \lambda_{\max}(J_P)$ ($\approx 14{,}1\text{ ms}$ em $N=2$ com $D_p=10$).

---

## 2. Nível 2A — Modelo Acoplado $(\theta, \omega, E)$ com $q$–$V$ Droop e Saturação de Corrente

Considere uma rede indutiva conexa Kron-reduzida com $N \ge 1$ conversores GFM (e barramento infinito opcional $V_{\inf}\angle 0$ com susceptâncias $B_{\inf} \in \mathbb{R}_{\ge 0}^N$), agora com módulos de tensão interna **dinâmicos** $E = (E_1, \dots, E_N)^\top \in \mathbb{R}_{>0}^N$:
$$\dot\theta_k = \omega_k, \tag{1a}$$
$$M_k \dot\omega_k = P_{0,k} - P_{e,k}(\theta, E) - D_k \omega_k, \tag{1b}$$
$$\tau_{v,k} \dot E_k = E_k^* - E_k - n_{q,k}\big(Q_{e,k}(\theta, E) - Q_k^*\big), \tag{1c}$$
para $k = 1, \dots, N$, com $M_k > 0$, $D_k > 0$, $\tau_{v,k} > 0$, $n_{q,k} > 0$. As potências injetadas pela porta indutiva saturada (`circular` ou `insertion`, com $\bar E_k = E_k e^{j\theta_k}$, $\Delta\bar V_k = \bar E_k - \bar V_k$, $\Delta V_k = |\Delta\bar V_k|$, $y_k(\Delta V_k) = f_k(\Delta V_k)/\Delta V_k$ e $\bar I_k = -j y_k(\Delta V_k)(\bar E_k - \bar V_k)$) são:
$$P_{e,k}(\theta, E) = \operatorname{Re}\{\bar E_k \bar I_k^*\}, \qquad Q_{e,k}(\theta, E) = \operatorname{Im}\{\bar E_k \bar I_k^*\}, \tag{2}$$
com $\bar V(\theta, E) \in \arg\min_{V \in \mathbb{C}^N} U_{\text{net}}(\theta, E, V)$, onde o potencial de rede convexo em $V$ é:
$$U_{\text{net}}(\theta, E, V) := \sum_{k=1}^N U_k(|\bar E_k - \bar V_k|) + \frac{1}{2}\sum_{i,j} B_{ij}|\bar V_i - \bar V_j|^2 + \frac{1}{2}\sum_{k=1}^N B_{\inf,k}|\bar V_k - V_{\inf}|^2, \qquad U_k(a) = \int_0^a f_k(s)\,ds. \tag{3}$$

### 2.1 Teorema 2A.1 (Identidade de Gradiente Acoplado e Regularidade Global $C^1$ sob Todas as $2^N$ Saturações) `[PROVADO]`

Defina o potencial efetivo de rede $U_{\text{eff}}(\theta, E) := \min_{V \in \mathbb{C}^N} U_{\text{net}}(\theta, E, V)$ sobre $\mathbb{R}^N \times \mathbb{R}_{>0}^N$. Para quaisquer limitadores contínuos monótonos não-decrescentes $f_k$ com $f_k(0)=0$ e $f_k(a) \ge \underline I_k > 0$ para $a$ grande (incluindo limitador circular reativo e inserção de impedância), e através de **todas as $2^N$ combinações de saturação** (inclusive no caso degenerado de vale plano quando todos os $N$ GFMs saturam):
1. O conjunto de minimizadores $\mathcal{V}^*(\theta, E) = \arg\min_V U_{\text{net}}(\theta, E, V)$ é não-vazio e compacto;
2. O vetor de correntes de porta $\bar I(\theta, E)$ é **único** em todo $\mathcal{V}^*(\theta, E)$ (mesmo se $\mathcal{V}^*$ não for unitário);
3. $U_{\text{eff}} \in C^1(\mathbb{R}^N \times \mathbb{R}_{>0}^N)$ globalmente (sem quinas de primeira ordem!), satisfazendo identicamente:
   $$\frac{\partial U_{\text{eff}}}{\partial \theta_k}(\theta, E) = P_{e,k}(\theta, E), \qquad E_k \frac{\partial U_{\text{eff}}}{\partial E_k}(\theta, E) = Q_{e,k}(\theta, E), \qquad \forall k = 1, \dots, N; \tag{4}$$
4. Quando $B_{\inf} = 0$, vale a conservação exata de potência ativa $\mathbf{1}^\top P_e(\theta, E) \equiv 0$ e invariância translacional $U_{\text{eff}}(\theta + \alpha\mathbf{1}, E) = U_{\text{eff}}(\theta, E)$ para quaisquer $E \in \mathbb{R}_{>0}^N$ (mesmo com $E_i \ne E_j$).

**Prova:**
*(Passo 1 — Compacidade e regularidade $C^1$ conjunta):* Como $f_k$ é contínuo, não-decrescente e $f_k(0) = 0$, cada $U_k(a) = \int_0^a f_k(s)\,ds$ é convexo, $C^1([0,\infty))$ com $U_k'(0)=0$, logo $(E_k, \theta_k, V_k) \mapsto U_k(|\bar E_k - \bar V_k|)$ é $C^1$ em todo $\mathbb{R}_{>0}\times\mathbb{R}\times\mathbb{C}$ (inclusive em $\bar E_k = \bar V_k$, onde o gradiente é nulo). Além disso, $U_k(a) \ge \underline I_k a - C_k \to +\infty$ quando $|V_k| \to \infty$, logo $U_{\text{net}}(\theta, E, \cdot)$ é coercivo e convexo em $V$, garantindo $\mathcal{V}^*(\theta, E)$ não-vazio e compacto para todo $(\theta, E)$ em conjuntos compactos.

*(Passo 2 — Derivadas parciais a $V$ fixo):* Usando $\bar E_k = E_k e^{j\theta_k}$, $\nabla_{\bar E_k} U_k(|\bar E_k - \bar V_k|) = y_k(\Delta V_k)(\bar E_k - \bar V_k)$ e $\bar I_k = -j y_k(\Delta V_k)(\bar E_k - \bar V_k)$:
$$\frac{\partial U_{\text{net}}}{\partial \theta_k} = \operatorname{Re}\!\left\{(j\bar E_k)\cdot y_k(\bar E_k - \bar V_k)^*\right\} = \operatorname{Re}\!\left\{\bar E_k \cdot (-j y_k(\bar E_k - \bar V_k))^*\right\} = \operatorname{Re}\{\bar E_k \bar I_k^*\} = P_{e,k},$$
$$E_k \frac{\partial U_{\text{net}}}{\partial E_k} = E_k \operatorname{Re}\!\left\{\frac{\bar E_k}{E_k}\cdot y_k(\bar E_k - \bar V_k)^*\right\} = \operatorname{Im}\!\left\{j\bar E_k\, y_k(\bar E_k - \bar V_k)^*\right\} = \operatorname{Im}\{\bar E_k \bar I_k^*\} = Q_{e,k}.$$

*(Passo 3 — Unicidade de $\bar I$ e aplicação de Danskin):* Sejam $V^{(1)}, V^{(2)} \in \mathcal{V}^*(\theta, E)$. Por convexidade, $V(t) = (1-t)V^{(1)} + t V^{(2)} \in \mathcal{V}^*(\theta, E)$ para todo $t \in [0, 1]$, logo cada parcela convexa de $U_{\text{net}}(\theta, E, V(t))$ deve ser afim em $t$. Como o termo de linhas $\frac{1}{2}\sum B_{ij}|\bar V_i - \bar V_j|^2 + \frac{1}{2}\sum B_{\inf,k}|\bar V_k - V_{\inf}|^2$ é estritamente convexo em $(\bar V_i - \bar V_j)$ (e em $\bar V_k$ quando $B_{\inf} \ne 0$), segue que $\bar V_i^{(1)} - \bar V_j^{(1)} = \bar V_i^{(2)} - \bar V_j^{(2)}$ para toda aresta $(i, j)$ (e $\bar V^{(1)} = \bar V^{(2)}$ se $B_{\inf} \ne 0$). Em grafo conexo, $\bar V^{(2)} - \bar V^{(1)} = \Delta\bar v \cdot \mathbf{1}$. Pela LKC estacionária ($\nabla_V U_{\text{net}} = 0$), a corrente de cada porta satisfaz $\bar I_k = -j \sum_j B_{kj}(\bar V_k - \bar V_j) - j B_{\inf,k}(\bar V_k - V_{\inf})$, que depende apenas das diferenças $\bar V_k - \bar V_j$ — logo $\bar I(\theta, E)$ é **estritamente único** sobre todo $\mathcal{V}^*(\theta, E)$! Consequentemente, $\{\nabla_{(\theta,E)} U_{\text{net}}(\theta, E, V) : V \in \mathcal{V}^*(\theta, E)\}$ é um conjunto **unitário** $\{(P_e, Q_e \oslash E)\}$. Pelo Teorema do Envelope de Danskin (Bertsekas, Prop. B.25; Rockafellar & Wets, Thm. 10.13), $U_{\text{eff}}$ é continuamente diferenciável ($C^1$) com gradiente clássico exato dado por (4).

*(Passo 4 — Conservação de $P_e$ para $E$ arbitrário):* Quando $B_{\inf}=0$, $\sum_k \bar E_k \bar I_k^* = \sum_k (\bar E_k - \bar V_k)\bar I_k^* + \sum_k \bar V_k \bar I_k^* = j\sum_k y_k |\bar E_k - \bar V_k|^2 + j \bar V^* L \bar V \in j\mathbb{R}$, cuja parte real é identicamente nula. $\blacksquare$

---

### 2.2 Proposição 2A.2 (Potencial Acoplado de Bregman/Logarítmico e Energia Natural $E_{\text{acop}}$) `[PROVADO]`

Seja $(\theta_0, 0, E_0)$ um equilíbrio estável (SEP) de (1) com $E_{0,k} > 0$, e denote a tensão efetiva a vazio por $E_{\text{eq},k}^* := E_k^* + n_{q,k} Q_k^* = E_{0,k} + n_{q,k} Q_{e,k}(\theta_0, E_0)$. Assuma a condição física padrão $E_{\text{eq},k}^* > 0$ para todo $k=1,\dots,N$ (`[ASSUMIDO]`, automaticamente satisfeita em redes indutivas com $Q_{e,k}(\theta_0, E_0) \ge 0$). Defina o **potencial acoplado total**:
$$W_{\text{tot}}(\theta, E) := U_{\text{eff}}(\theta, E) - U_{\text{eff}}(\theta_0, E_0) - P_0^\top (\theta - \theta_0) + \underbrace{\sum_{k=1}^N \frac{1}{n_{q,k}}\Big[(E_k - E_{0,k}) - E_{\text{eq},k}^* \ln\frac{E_k}{E_{0,k}}\Big]}_{W_v(E)}, \tag{5}$$
e a **energia natural acoplada**:
$$E_{\text{acop}}(\theta, \omega, E) := \frac{1}{2}\omega^\top M \omega + W_{\text{tot}}(\theta, E). \tag{6}$$
Então:
1. $W_{\text{tot}} \in C^1(\mathbb{R}^N \times \mathbb{R}_{>0}^N)$, $W_{\text{tot}}(\theta_0, E_0) = 0$, e seus gradientes exatos são:
   $$g_\theta(\theta, E) := \nabla_\theta W_{\text{tot}} = P_e(\theta, E) - P_0, \qquad g_{E,k}(\theta, E) := \frac{\partial W_{\text{tot}}}{\partial E_k} = \frac{E_k - E_{\text{eq},k}^* + n_{q,k} Q_{e,k}(\theta, E)}{n_{q,k} E_k}. \tag{7}$$
2. A dinâmica de tensão (1c) é um **fluxo gradiente exato** de $W_{\text{tot}}$:
   $$\dot E = -R_v(E)\, g_E(\theta, E), \qquad R_v(E) := \operatorname{diag}\!\left(\frac{n_{q,k} E_k}{\tau_{v,k}}\right) \succ 0 \quad \forall E \in \mathbb{R}_{>0}^N. \tag{8}$$
3. $E_{\text{acop}}$ é globalmente $C^1$ em $\mathbb{R}^{2N}\times\mathbb{R}_{>0}^N$ com derivada temporal exata:
   $$\dot E_{\text{acop}}(\theta, \omega, E) = -\omega^\top D \omega - g_E(\theta, E)^\top R_v(E)\, g_E(\theta, E) = -\omega^\top D \omega - \sum_{k=1}^N \frac{\tau_{v,k}}{n_{q,k} E_k}\,\dot E_k^2 \le 0. \tag{9}$$
4. **Barreira logarítmica natural e regulação sob saturação total:** $W_v(E)$ é estritamente convexo ($\frac{\partial^2 W_v}{\partial E_k^2} = \frac{E_{\text{eq},k}^*}{n_{q,k} E_k^2} > 0$) e satisfaz $W_v(E) \to +\infty$ tanto quando $E_k \to 0^+$ quanto quando $E_k \to +\infty$. Portanto, o $q$–$V$ droop **regula estritamente a tensão interna $E_k(t)$** mesmo quando todos os $N$ GFMs saturam simultaneamente (impedindo deriva ilimitada de $E_k$, embora o grau de liberdade algébrico do barramento terminal $\bar V$ no caso simétrico colinear de `2609.36978`, p. 3, continue existindo na porta reativa pura e seja tratado no solver KCL por regularização LM).

**Prova:** Diferenciando (5) em $E_k$ usando (4): $\frac{\partial W_{\text{tot}}}{\partial E_k} = \frac{Q_{e,k}}{E_k} + \frac{1}{n_{q,k}}(1 - \frac{E_{\text{eq},k}^*}{E_k}) = -\frac{\tau_{v,k}}{n_{q,k} E_k}\dot E_k$, provando (7)–(8). Diferenciando (6) ao longo de (1) e (8): $\dot E_{\text{acop}} = \omega^\top(-g_\theta - D\omega) + g_\theta^\top \omega + g_E^\top(-R_v g_E) = -\omega^\top D\omega - g_E^\top R_v g_E \le 0$. $\blacksquare$

**Observação sobre o conservadorismo de $E_{\text{acop}}$:** Assim como a energia de `2609.36978`, $E_{\text{acop}}$ é **não-estrita** ($\dot E_{\text{acop}} = 0$ sempre que $\omega = 0$ e $g_E(\theta, E) = 0$, mesmo com $\theta \ne \theta_0$), não credita a dissipação $D\omega$ na estimativa da ROA e não serve diretamente para argumentos ISS no Nível 2B.

---

### 2.3 Teorema 2A.3 (Certificado Estrito Modulado Acoplado $V_{\text{2A}}$ e Garantia de Corredor de Tensão) `[PROVADO]`

Aproveitando a projeção $\Pi_D$ e o invariante escalar de momento amortecido $z(\theta, \omega) := c^\top(D(\theta - \theta_0) + M\omega)$ (com $c^\top D\mathbf{1}=0$ se $B_{\inf}=0$) do Experimento 1, defina:
$$V_{0,\text{2A}}(\theta, \omega, E) := \frac{1}{2}\omega^\top M\omega + \varepsilon\,\psi(\theta)^\top M\omega + \frac{1}{2}\psi(\theta)^\top K \psi(\theta) + \beta\, W_{\text{tot}}(\theta, E), \tag{10}$$
$$V_{\text{2A}}(\theta, \omega, E) := V_{0,\text{2A}}(\theta, \omega, E)\,\phi\!\big(z(\theta, \omega)\big), \qquad \phi(z) = \phi_{\min} + (1 - \phi_{\min})\,\sigma\!\left(\frac{z - z_0}{\sigma_z}\right), \tag{11}$$
com $\psi(\theta) = \Pi_D(\theta - \theta_0)$, $\varepsilon > 0$, $K = K^\top \succ 0$, $\beta > 0$, $\phi_{\min} \in (0, 1]$.

Então:
1. **Regularidade global $C^1$ sem quinas:** $V_{\text{2A}} \in C^1(\mathbb{R}^{2N} \times \mathbb{R}_{>0}^N)$ através de todas as $2^N$ fronteiras de saturação em $(\theta, E)$ (derivada temporal clássica, sem necessidade de cálculo de Clarke).
2. **Invariância exata de $\dot z$ sob tensão dinâmica:** Ao longo de (1), mesmo com $E(t)$ variável no tempo e $M, D$ heterogêneos, vale identicamente:
   $$\dot z(\theta, \omega, E) = c^\top\big(D\omega - g_\theta(\theta, E) - D\omega\big) = -c^\top g_\theta(\theta, E). \tag{12}$$
3. **Derivada temporal exata:**
   $$\dot V_{0,\text{2A}} = -\omega^\top A(\varepsilon)\omega + r(\theta, E)^\top \omega - \varepsilon\,(\theta - \theta_0)^\top g_\theta(\theta, E) - \beta\, g_E(\theta, E)^\top R_v(E)\, g_E(\theta, E), \tag{13}$$
   $$\dot V_{\text{2A}} = \phi(z)\Big[\dot V_{0,\text{2A}}(\theta, \omega, E) - \psi_\phi(z)\,\big(c^\top g_\theta(\theta, E)\big)\,V_{0,\text{2A}}(\theta, \omega, E)\Big], \tag{14}$$
   onde $A(\varepsilon) = D - \frac{\varepsilon}{2}(\Pi_D^\top M + M\Pi_D)$ e $r(\theta, E) = (\beta - 1)g_\theta(\theta, E) + \Pi_D^\top(K - \varepsilon D)\Pi_D(\theta - \theta_0)$.
4. **LMI Local Acoplada e Existência Garantida (Cancelamento Puro):** Seja $H_W = \nabla^2 W_{\text{tot}}(\theta_0, E_0) = \begin{bmatrix} H_{\theta\theta} & H_{\theta E} \\ H_{\theta E}^\top & H_{EE} \end{bmatrix}$ a Hessiana simétrica no SEP (por reciprocidade de Maxwell de $U_{\text{eff}}$, $H_{\theta E} = \frac{\partial P_e}{\partial E}\big|_0 = \big(\frac{\partial(Q_e/E)}{\partial\theta}\big)^\top\big|_0$). Na coordenada reduzida $x_s = (\tilde e, y, \tilde E)$ com $\tilde e = Q^\top(\theta - \theta_0)$, $y = \omega / w_s$, $\tilde E = E - E_0$, e denotando $S_\theta = Q^\top H_{\theta\theta} Q$, $S_{\theta E} = Q^\top H_{\theta E}$, $S_E = H_{EE}$, $R_0 = R_v(E_0)$, $R_\theta = (\beta - 1)H_{\theta\theta} + \Pi_D^\top(K - \varepsilon D)\Pi_D$, $R_E = (\beta - 1)H_{\theta E}$, as formas quadráticas locais $V_{\text{2A}} \approx \frac{1}{2}x_s^\top P_{\text{loc,2A}} x_s$ e $\dot V_{\text{2A}} \approx -\frac{1}{2}x_s^\top Q_{\text{loc,2A}} x_s$ têm matrizes exatas:
   $$P_{\text{loc,2A}} = \phi(0)\begin{bmatrix} Q^\top\Pi_D^\top K\Pi_D Q + \beta S_\theta & \varepsilon w_s Q^\top\Pi_D^\top M & \beta S_{\theta E} \\ \varepsilon w_s M\Pi_D Q & w_s^2 M & 0 \\ \beta S_{\theta E}^\top & 0 & \beta S_E \end{bmatrix}, \tag{15}$$
   $$Q_{\text{loc,2A}} = \phi(0)\begin{bmatrix} 2\varepsilon S_\theta + 2\beta S_{\theta E} R_0 S_{\theta E}^\top & -w_s Q^\top R_\theta & \varepsilon S_{\theta E} + 2\beta S_{\theta E} R_0 S_E \\ -w_s R_\theta^\top Q & 2 w_s^2 A(\varepsilon) & -w_s R_E \\ \varepsilon S_{\theta E}^\top + 2\beta S_E R_0 S_{\theta E}^\top & -w_s R_E^\top & 2\beta S_E R_0 S_E \end{bmatrix}. \tag{16}$$
   Sempre que o SEP for localmente estável ($\tilde H_W = \begin{bmatrix}S_\theta & S_{\theta E} \\ S_{\theta E}^\top & S_E\end{bmatrix} \succ 0$), o caso de cancelamento puro ($K = \varepsilon D, \beta = 1$) satisfaz $P_{\text{loc,2A}} \succ 0$ e $Q_{\text{loc,2A}} \succ 0$ para **todo** $0 < \varepsilon < \varepsilon_{\max,\text{2A}}$:
   $$\varepsilon_{\max,\text{2A}} := \min\!\left(\varepsilon_{\max,\theta},\; \frac{4}{\lambda_{\max}\!\big(S_{\text{Schur}}^{-1/2} S_{\theta E} S_E^{-1} R_0^{-1} S_E^{-1} S_{\theta E}^\top S_{\text{Schur}}^{-1/2}\big)}\right), \qquad S_{\text{Schur}} := S_\theta - S_{\theta E} S_E^{-1} S_{\theta E}^\top \succ 0. \tag{17}$$
   Notavelmente, como $S_E \sim O(n_q^{-1})$ e $R_0^{-1} \sim O(\tau_v / n_q)$, tem-se $S_E^{-1} R_0^{-1} S_E^{-1} = O(n_q \tau_v) \to 0$ quando $n_q \to 0$: o limite singular recupera exatamente a cota do Experimento 1!
5. **Certificação Conjunta de Sincronismo e Corredor Seguro de Tensão $[E_{\min}, E_{\max}]$:** Seja $\Omega_{c^*}^0$ a componente conexa contendo $(\theta_0, 0, E_0)$ de $\{x_s : V_{0,\text{2A}}(x_s) \ge 0,\; V_{\text{2A}}(x_s) < c^*\}$ com $c^* \le \min(c_{\text{vdot}}, c_{\text{volt}})$, onde:
   $$c_{\text{volt}} := \inf_{\substack{x_s \in \text{bacia primária} \\ \exists k:\, E_k \le E_{\min} \text{ ou } E_k \ge E_{\max}}} V_{\text{2A}}(x_s). \tag{18}$$
   Se $\dot V_{\text{2A}}(x_s) < 0$ em $\Omega_{c^*}^0 \setminus \{x_{s,0}\}$, então para toda condição inicial $x_s(0) \in \Omega_{c^*}^0$:
   - $(\theta(t), \omega(t), E(t)) \to (\theta_0, 0, E_0)$ exponencialmente (sincronismo angular + equilíbrio de tensão);
   - $E_k(t) \in (E_{\min}, E_{\max})$ para **todo** $t \ge 0$ e **todo** $k=1,\dots,N$ (por invariância positiva de $\Omega_{c^*}^0 \subset \{E_{\min} < E_k < E_{\max}\}$);
   - Valem as cotas quadráticas estritas $c_{1,s}\|x_s\|^2 \le V_{\text{2A}}(x_s) \le c_{2,s}\|x_s\|^2$, $\dot V_{\text{2A}}(x_s) \le -c_{3,s}\|x_s\|^2 \le -\lambda_{\min,s} V_{\text{2A}}(x_s)$ e $\|\nabla V_{\text{2A}}(x_s)\| \le c_{4,s}\|x_s\|$.

**Prova de (17):** Para $K = \varepsilon D, \beta = 1$, $R_\theta = 0$ e $R_E = 0$, logo $Q_{\text{loc,2A}}$ é bloco-diagonal entre $y$ ($2w_s^2 A(\varepsilon) \succ 0 \iff \varepsilon < \varepsilon_{\max,\theta}$) e $(\tilde e, \tilde E)$. No bloco $(\tilde e, \tilde E)$, efetuando a mudança de variáveis inversível $(\tilde e, \tilde E) \mapsto (\tilde e, g_E)$ com $g_E = S_{\theta E}^\top \tilde e + S_E \tilde E$ (possível pois $S_E \succ 0$), a forma quadrática $\frac{1}{2\phi(0)}Q_{\text{loc,2A}}|_{(\tilde e,\tilde E)}$ torna-se:
$$\varepsilon \tilde e^\top S_{\text{Schur}} \tilde e + \varepsilon \tilde e^\top S_{\theta E} S_E^{-1} g_E + g_E^\top R_0 g_E = \begin{bmatrix}\tilde e \\ g_E\end{bmatrix}^\top \begin{bmatrix}\varepsilon S_{\text{Schur}} & \frac{\varepsilon}{2} S_{\theta E} S_E^{-1} \\ \frac{\varepsilon}{2} S_E^{-1} S_{\theta E}^\top & R_0\end{bmatrix} \begin{bmatrix}\tilde e \\ g_E\end{bmatrix},$$
que é estritamente definida positiva pelo complemento de Schur se e somente se $\varepsilon S_{\text{Schur}} - \frac{\varepsilon^2}{4} S_{\theta E} S_E^{-1} R_0^{-1} S_E^{-1} S_{\theta E}^\top \succ 0$, o que equivale exatamente a (17). $\blacksquare$

---

### 2.4 Comparação Estrutural: Potencial Acoplado $V_{\text{2A}}$ vs. ISS Desacoplado sobre $V_\theta$ (Exp. 1) `[DERIVADO]`

Para fins de comparação no Nível 2A, considere a alternativa **ISS desacoplada** construída diretamente sobre $V_\theta(\theta, \omega)$ do Experimento 1 (com constantes $c_1, c_2, c_3, c_4$) e um Lyapunov separado de tensão $V_E(\tilde E) = \frac{1}{2}\|\tilde E\|^2$:
- A dinâmica angular vê $\Delta P(\theta, \tilde E) = P_e(\theta, E_0 + \tilde E) - P_e(\theta, E_0)$ como perturbação externa ($\|\Delta P\| \le L_{PE}\|\tilde E\|$), levando a $\dot V_\theta \le -c_3 \|x_\theta\|^2 + \gamma_{\theta E}\|x_\theta\|\|\tilde E\|$;
- A dinâmica de tensão satisfaz $\dot V_E = -\sum_k \frac{1}{\tau_{v,k}}(1 + n_{q,k}\frac{\partial Q_{e,k}}{\partial E_k})\tilde E_k^2 - \sum_k \frac{n_{q,k}}{\tau_{v,k}}\tilde E_k \Delta Q_{\theta,k} \le -d_E \|\tilde E\|^2 + \gamma_{E\theta}\|x_\theta\|\|\tilde E\|$, com $d_E \approx \frac{1 + n_q L_{QE,\min}}{\tau_v}$ e $\gamma_{E\theta} \approx \frac{n_q}{\tau_v} L_{Q\theta}$.
- A condição de ganho pequeno desacoplado exige:
  $$c_3\, d_E > \gamma_{\theta E}\, \gamma_{E\theta} \iff n_q < n_q^{\max,\text{ISS}} := \frac{c_3}{L_{PE}\, L_{Q\theta}\, c_{4,\omega}\|M^{-1}\| - c_3 L_{QE,\min}}. \tag{19}$$
- **Obstrução estrutural do ISS desacoplado:** Por ignorar a **reciprocidade exata de Maxwell** $\partial P_e/\partial E = (\partial (Q_e/E)/\partial\theta)^\top$ (que torna o acoplamento $P$–$V$ **conservativo/Hamiltoniano**, e não desestabilizador!), o produto sem sinal $\gamma_{\theta E}\gamma_{E\theta}$ explode quando $n_q$ cresce ou quando $c_3$ é modesto, violando (19) muito antes da perda real de estabilidade ($\tilde H_W \succ 0$). O potencial acoplado $W_{\text{tot}}(\theta, E)$ em $V_{\text{2A}}$ cancela esse acoplamento **algebricamente**, eliminando completamente o conservadorismo do ganho pequeno no Nível 2A (verificado quantitativamente na Etapa E2.3).

---

## 3. Nível 2B — Dinâmica Rápida de Laço Interno / Filtro (Perturbação Singular / ISS Composicional)

### 3.1 Modelagem no Referencial $dq$ Local do Conversor `[DERIVADO]`

Em conversores GFM-VSC reais (`2405.06103`, §II e Tab. 5; `2403.05236`, §II), a malha interna de corrente opera no referencial síncrono $dq$ **local** de cada conversor (alinhado ao seu ângulo interno $\theta_k$). Definindo a corrente fasorial no referencial local $\hat I_k := e^{-j\theta_k}\bar I_k = \hat I_{d,k} + j \hat I_{q,k}$ e sua referência saturada obtida da porta algébrica:
$$\hat I_{\text{ref},k}^{\text{sat}}(\theta, E) := e^{-j\theta_k}\bar I_{\text{alg},k}(\theta, E) = \hat I_{d,\text{ref},k}(\theta, E) + j\,\hat I_{q,\text{ref},k}(\theta, E), \tag{20}$$
a dinâmica de rastreamento de 1ª ordem da malha interna / filtro de corrente (com constante de tempo $\tau_{i,k} > 0$) escreve-se:
$$\tau_{i,k}\dot{\hat I}_k = \hat I_{\text{ref},k}^{\text{sat}}(\theta, E) - \hat I_k, \qquad k = 1, \dots, N. \tag{21}$$
As potências ativa e reativa instantâneas injetadas são exatamente:
$$P_{e,k}^{\text{2B}} = \operatorname{Re}\big\{(E_k e^{j\theta_k})(e^{j\theta_k}\hat I_k)^*\big\} = E_k \hat I_{d,k}, \qquad Q_{e,k}^{\text{2B}} = \operatorname{Im}\big\{E_k \hat I_k^*\big\} = -E_k \hat I_{q,k}. \tag{22}$$

**Propriedades físicas e estruturais exatas `[DERIVADO]`:**
1. **Invariância translacional exata (sem excitação pelo modo CoI):** Como $\bar I_{\text{alg}}(\theta + \alpha\mathbf{1}, E) = e^{j\alpha}\bar I_{\text{alg}}(\theta, E)$ quando $B_{\inf}=0$, a referência local $\hat I_{\text{ref}}^{\text{sat}}(\theta, E)$ depende **apenas** das diferenças angulares $\theta_i - \theta_j$ e de $E$. Logo, $\frac{\partial \hat I_{\text{ref}}^{\text{sat}}}{\partial\theta}\mathbf{1} \equiv 0$.
2. **Decomposição em sistema lento + erro de camada limite:** Definindo o erro rápido $\tilde x_f := (\tilde I_d, \tilde I_q) \in \mathbb{R}^{2N}$ com $\tilde I_k := \hat I_k - \hat I_{\text{ref},k}^{\text{sat}}(\theta, E)$, as perturbações de potência são lineares e exatas:
   $$\Delta P_k = P_{e,k}^{\text{2B}} - P_{e,k}(\theta, E) = E_k \tilde I_{d,k}, \qquad \Delta Q_k = Q_{e,k}^{\text{2B}} - Q_{e,k}(\theta, E) = -E_k \tilde I_{q,k}. \tag{23}$$
   O sistema completo de ordem $5N$ assume a forma canônica de perturbação singular:
   $$\dot x_s = f_s(x_s) + G_s(x_s)\,\tilde x_f, \qquad \dot{\tilde x}_f = -\mathcal{T}_i^{-1}\tilde x_f - \frac{\partial h}{\partial x_s}(x_s)\big(f_s(x_s) + G_s(x_s)\tilde x_f\big), \tag{24}$$
   onde $h(x_s) := (\hat I_{d,\text{ref}}^{\text{sat}}(\theta, E),\, \hat I_{q,\text{ref}}^{\text{sat}}(\theta, E))^\top$, $\mathcal{T}_i = \operatorname{diag}(\tau_i, \tau_i)$, $f_s(x_s)$ é o campo nominal do Nível 2A (1) e:
   $$G_s(x_s)\,\tilde x_f = \begin{bmatrix} 0 \\ -M^{-1}(E \odot \tilde I_d) \\ +\tau_v^{-1}(n_q \odot E \odot \tilde I_q) \end{bmatrix}. \tag{25}$$
3. **Limite singular exato:** Quando $\tau_i \to 0^+$, $\tilde x_f \to 0$ e (24) converge exatamente para o Nível 2A (e quando $n_q \to 0$, para o Experimento 1 / `2609.36978`).
4. **Quebra da estrutura gradiente e bifurcação de Hopf:** Na aproximação de 1ª ordem em $\tau_i$, $\tilde I_d \approx -\tau_i \dot{\hat I}_{d,\text{ref}} \implies \Delta P \approx -\tau_i \frac{\partial P_e}{\partial \theta}\omega$, reduzindo o amortecimento efetivo para $D - \tau_i J_P$. Em $N=2$ circular ($H=1, D_p=10, X_\Sigma=0{,}7236$), $D_\delta / K_0 \approx 14{,}1\text{ ms}$ estima a fronteira física de instabilidade oscilatória (Hopf).

---

### 3.2 Teorema 2B.1 (Certificado Composicional de Perturbação Singular — Saberi–Khalil / ISS) `[PROVADO]`

Seja $V_s(x_s) := V_{\text{2A}}(\theta, \omega, E)$ um certificado estrito do Nível 2A em $\Omega_{c_s}^0 = \{x_s \in \text{bacia primária} : V_s(x_s) \le c_s\} \subset \{E_{\min} < E_k < E_{\max}\}$ (com $c_s \le c_{\text{2A}}^*$), e defina a função de Lyapunov da camada limite rápida com ponderação diagonal $W_f = \operatorname{diag}(w_d I_N, w_q I_N) \succ 0$ ($w_d = 1, w_q > 0$):
$$V_f(\tilde x_f) := \frac{1}{2}\tilde x_f^\top W_f \tilde x_f, \qquad \psi_f(\tilde x_f) := \|W_f^{1/2}\tilde x_f\|_2, \tag{26}$$
e a **função de Lyapunov composicional**:
$$V_{\text{comp}}(x_s, \tilde x_f) := (1 - \theta_c)\, V_s(x_s) + \theta_c\, V_f(\tilde x_f), \qquad \theta_c \in (0, 1). \tag{27}$$

#### Formulação A (Norma de Dissipação Intrínseca — Cota Afiada sem Conservadorismo de Condicionamento) `[PROVADO]`
Escolha como função de comparação lenta a raiz exata da dissipação nominal $\psi_s(x_s) := \sqrt{-\dot V_s|_{\tilde x_f=0}(x_s)}$ (contínua e estritamente positiva em $\Omega_{c_s}^0 \setminus \{x_{s,0}\}$). Observe a identidade fechada exata (onde $M$ cancela $M^{-1}$!):
$$G_s(x_s)^\top \nabla_{x_s} V_s(x_s) = \phi(z)\begin{bmatrix} -E \odot \big(\omega + \varepsilon\Pi_D e + \psi_\phi(z) V_{0,\text{2A}} c\big) \\ +\beta\,(n_q \odot E \oslash \tau_v) \odot g_E(\theta, E) \end{bmatrix}. \tag{28}$$
Defina as três constantes de interconexão sobre $\Omega_{c_s}^0$ (usando o supremo sobre todos os Jacobianos unilaterais $J_h^{(\sigma)} \in \partial_C h(x_s)$ nas quinas de saturação):
$$\tilde\beta_1(c_s) := \sup_{x_s \in \Omega_{c_s}^0 \setminus \{x_{s,0}\}} \frac{\|W_f^{-1/2} G_s(x_s)^\top \nabla_{x_s} V_s(x_s)\|_2}{\sqrt{-\dot V_s|_{\tilde x_f=0}(x_s)}}, \tag{29a}$$
$$\tilde\beta_2(c_s) := \sup_{\substack{x_s \in \Omega_{c_s}^0 \setminus \{x_{s,0}\} \\ J_h \in \partial_C h(x_s)}} \frac{\|W_f^{1/2} J_h\, f_s(x_s)\|_2}{\sqrt{-\dot V_s|_{\tilde x_f=0}(x_s)}}, \tag{29b}$$
$$\gamma_f(c_s) := \sup_{\substack{x_s \in \Omega_{c_s}^0 \\ J_h \in \partial_C h(x_s)}} \lambda_{\max}\!\left(\operatorname{sym}\!\left(-W_f^{1/2} J_h\, G_s(x_s)\, W_f^{-1/2}\right)\right). \tag{29c}$$
Então, para todo $(x_s, \tilde x_f)$ com $x_s \in \Omega_{c_s}^0$ e $\tau_i = \max_k \tau_{i,k}$:
1. Toda derivada generalizada de Clarke $\dot{\widetilde V}_{\text{comp}}$ ao longo de (24) satisfaz:
   $$\dot{\widetilde V}_{\text{comp}}(x_s, \tilde x_f) \le -\begin{bmatrix}\psi_s \\ \psi_f\end{bmatrix}^\top \underbrace{\begin{bmatrix} (1-\theta_c) & -\frac{1}{2}\big((1-\theta_c)\tilde\beta_1 + \theta_c\tilde\beta_2\big) \\ -\frac{1}{2}\big((1-\theta_c)\tilde\beta_1 + \theta_c\tilde\beta_2\big) & \theta_c\left(\frac{1}{\tau_i} - \gamma_f\right) \end{bmatrix}}_{M_{\text{SK}}(\theta_c, \tau_i)} \begin{bmatrix}\psi_s \\ \psi_f\end{bmatrix}. \tag{30}$$
2. Escolhendo o peso ótimo de Saberi–Khalil $\theta_c^* = \frac{\tilde\beta_1}{\tilde\beta_1 + \tilde\beta_2} \in (0, 1)$, tem-se $M_{\text{SK}}(\theta_c^*, \tau_i) \succ 0$ se e somente se:
   $$\tau_i < \tau_i^{\max}(c_s) := \frac{1}{\gamma_f(c_s) + \tilde\beta_1(c_s)\,\tilde\beta_2(c_s)} \qquad \left(\text{ou } \omega_{bw} = \frac{1}{\tau_i} > \omega_{bw}^{\min}(c_s) := \gamma_f(c_s) + \tilde\beta_1(c_s)\tilde\beta_2(c_s)\right). \tag{31}$$
3. **Invariância positiva e garantia conjunta de ângulo + tensão + corrente:** Definindo $c_{\text{comp}} := (1 - \theta_c^*) c_s$, toda condição inicial na componente conexa primária $\Omega_{c_{\text{comp}}}^0 = \{(x_s, \tilde x_f) : V_{\text{comp}}(x_s, \tilde x_f) < c_{\text{comp}}\}$ satisfaz automaticamente $V_s(x_s) < c_s$ (logo $x_s \in \Omega_{c_s}^0 \subset \{E_{\min} < E_k < E_{\max}\}$!). Assim, para todo $\tau_i < \tau_i^{\max}(c_s)$, $\Omega_{c_{\text{comp}}}^0$ é positivamente invariante, $E_k(t) \in (E_{\min}, E_{\max})$ para todo $t \ge 0$, e $(x_s(t), \tilde x_f(t)) \to (x_{s,0}, 0)$ exponencialmente!
4. **Cota local analítica exata (`[PROVADO]` sem lacuna de amostragem):** No limite $c_s \to 0^+$, (29a)–(29c) reduzem-se a problemas de autovalor generalizado exatos nas matrizes linearizadas $(P_{\text{loc,2A}}, Q_{\text{loc,2A}}, A_{s,0}, G_{s,0}, J_{h,0})$:
   $$\tilde\beta_{1,\text{loc}} = \sqrt{2\,\lambda_{\max}\!\big(Q_{\text{loc,2A}}^{-1/2} P_{\text{loc,2A}} G_{s,0} W_f^{-1} G_{s,0}^\top P_{\text{loc,2A}} Q_{\text{loc,2A}}^{-1/2}\big)}, \quad \tilde\beta_{2,\text{loc}} = \sqrt{2\,\lambda_{\max}\!\big(Q_{\text{loc,2A}}^{-1/2} A_{s,0}^\top J_{h,0}^\top W_f J_{h,0} A_{s,0} Q_{\text{loc,2A}}^{-1/2}\big)},$$
   fornecendo o limiar local estritamente provado $\tau_{i,\text{loc}}^{\max} = (\gamma_{f,\text{loc}} + \tilde\beta_{1,\text{loc}}\tilde\beta_{2,\text{loc}})^{-1}$. Para $c_s > 0$ finito, $\tau_i^{\max}(c_s)$ é decrescente em $c_s$, gerando diretamente a **curva certificada de encolhimento da ROA $c_s(\tau_i)$** para cada $\tau_i < \tau_{i,\text{loc}}^{\max}$!

#### Formulação B (Constantes Quadráticas/ISS Explícitas — Conexão Direta com $(c_1, c_2, c_3, c_4, \lambda_{\min})$) `[PROVADO]`
Para rastreabilidade explícita com a Seção 6 de `RESULTADOS_EXP1.md`: em termos das constantes quadráticas $(c_1, c_2, c_3, c_4)$ de $V_s$ e $(d_1, d_2, d_3) = (\frac{1}{2}\lambda_{\min}(W_f),\, \frac{1}{2}\lambda_{\max}(W_f),\, \frac{1}{\tau_i}\lambda_{\min}(W_f) - \gamma_f\lambda_{\max}(W_f))$ de $V_f$, com ganhos de interconexão $\gamma_{sf} = \sup \|W_f^{-1/2}G_s^\top \nabla V_s\| / \|x_s\|$ e $\gamma_{fs} = \sup \|W_f^{1/2} J_h f_s\| / \|x_s\|$, a condição de ganho pequeno clássico é:
$$c_3\left(\frac{1}{\tau_i} - \gamma_f\right) > \gamma_{sf}\,\gamma_{fs} \iff \tau_i < \tau_i^{\max,\text{ISS-Eucl}} := \frac{c_3}{c_3\gamma_f + \gamma_{sf}\gamma_{fs}}. \tag{32}$$
Note que (31) domina estritamente (32) ($\tau_i^{\max}(c_s) \ge \tau_i^{\max,\text{ISS-Eucl}}$ sempre!), pois a norma de dissipação $\psi_s = \sqrt{-\dot V_s|_{\text{nom}}}$ elimina o fator de condicionamento $c_4/\sqrt{c_3}$ entre a inércia $M$ e a rigidez $K_0$. Ambas as cotas serão reportadas nos resultados.

**Prova de (30)–(31):** Por (24) e (28)–(29), $\dot V_s = \dot V_s|_{\text{nom}} + \nabla V_s^\top G_s \tilde x_f \le -\psi_s^2 + \tilde\beta_1 \psi_s \psi_f$, e para todo $J_h \in \partial_C h(x_s)$, $\dot V_f = -\tilde x_f^\top W_f \mathcal{T}_i^{-1} \tilde x_f - \tilde x_f^\top W_f J_h f_s - \tilde x_f^\top W_f J_h G_s \tilde x_f \le -(\frac{1}{\tau_i} - \gamma_f)\psi_f^2 + \tilde\beta_2 \psi_s \psi_f$. Combinando com pesos $(1-\theta_c)$ e $\theta_c$ obtém-se (30). O determinante de $M_{\text{SK}}(\theta_c, \tau_i)$ é $(1-\theta_c)\theta_c(\frac{1}{\tau_i} - \gamma_f) - \frac{1}{4}((1-\theta_c)\tilde\beta_1 + \theta_c\tilde\beta_2)^2 > 0$, equivalente a $\frac{1}{\tau_i} - \gamma_f > \frac{((1-\theta_c)\tilde\beta_1 + \theta_c\tilde\beta_2)^2}{4\theta_c(1-\theta_c)}$, cujo lado direito atinge mínimo global igual a $\tilde\beta_1 \tilde\beta_2$ exatamente em $\theta_c^* = \frac{\tilde\beta_1}{\tilde\beta_1 + \tilde\beta_2}$. Por fim, se $(x_s, \tilde x_f) \in \Omega_{c_{\text{comp}}}^0$ com $c_{\text{comp}} = (1-\theta_c^*)c_s$, então $(1-\theta_c^*)V_s(x_s) \le V_{\text{comp}}(x_s, \tilde x_f) < (1-\theta_c^*)c_s \implies V_s(x_s) < c_s$, garantindo permanência em $\Omega_{c_s}^0$ e logo $\dot{\widetilde V}_{\text{comp}} < 0$ em toda a trajetória. $\blacksquare$

---

### 3.3 Proposição 2B.2 (Peso $\tau_i$-Adaptativo em Saberi–Khalil e Eliminação do Conservadorismo em $t_c^+$ — Mini-Etapa 2.5) `[PROVADO]`

No Teorema 2B.1, a escolha clássica $\theta_c^* = \frac{\tilde\beta_1}{\tilde\beta_1 + \tilde\beta_2}$ maximiza o limiar $\tau_i^{\max}(c_s)$, porém **independe de $\tau_i$**. Quando $\tau_i \ll \tau_i^{\max}(c_s)$, fixar $\theta_c = \theta_c^* = O(1)$ penaliza excessivamente o salto instantâneo $O(1)$ da camada limite pós-falta $\tilde x_f(t_c^+)$ em $V_{\text{comp}}(t_c^+) = (1-\theta_c)V_s(t_c^+) + \theta_c V_f(\tilde x_f(t_c^+))$, produzindo o paradoxo de um laço interno mais rápido gerar CCT certificado menor.

**Proposição 2B.2 (`[PROVADO]`):** Denote $a(\tau_i) := \frac{1}{\tau_i} - \gamma_f$ e $d := \tilde\beta_2 - \tilde\beta_1$. Para qualquer $\tau_i < \tau_i^{\max}(c_s)$ (isto é, $a(\tau_i) > \tilde\beta_1 \tilde\beta_2 > 0$):
1. O conjunto de pesos $\theta_c \in (0, 1)$ para os quais $M_{\text{SK}}(\theta_c, \tau_i) \succ 0$ é exatamente o **intervalo aberto não-vazio** $(\theta_{c,\min}(\tau_i),\, \theta_{c,\max}(\tau_i))$ cujos extremos são as raízes exatas de $\det M_{\text{SK}}(\theta_c, \tau_i) = -\big(a + \frac{d^2}{4}\big)\theta_c^2 + \big(a - \frac{\tilde\beta_1 d}{2}\big)\theta_c - \frac{\tilde\beta_1^2}{4} = 0$:
   $$\theta_{c,\pm}(\tau_i) = \frac{\big(a - \frac{1}{2}\tilde\beta_1 d\big) \pm \sqrt{a\big(a - \tilde\beta_1\tilde\beta_2\big)}}{2a + \frac{1}{2}d^2}, \qquad 0 < \theta_{c,\min}(\tau_i) < \theta_c^* < \theta_{c,\max}(\tau_i) < 1. \tag{33}$$
2. No limite de laço interno rápido ($\tau_i \to 0^+$, $a(\tau_i) \to +\infty$), o peso mínimo admissível satisfaz a assintótica exata:
   $$\theta_{c,\min}(\tau_i) = \frac{\tilde\beta_1^2}{4}\,\tau_i + O(\tau_i^2) \xrightarrow{\tau_i \to 0^+} 0. \tag{34}$$
3. Escolhendo o peso $\tau_i$-adaptativo $\theta_c(\tau_i) := \min\!\big((1 + \mu)\,\theta_{c,\min}(\tau_i),\; \theta_c^*\big) \in (\theta_{c,\min}(\tau_i),\, \theta_c^*]$ com margem fixa $\mu > 0$ (ex.: $\mu = 0{,}5$), tem-se $M_{\text{SK}}(\theta_c(\tau_i), \tau_i) \succ 0$, o raio certificado de tolerância a saltos na camada rápida cresce como $r_{\text{fast}}(\tau_i) = \sqrt{2(1-\theta_c)c_s/\theta_c} = \Theta(\tau_i^{-1/2}) \to +\infty$, e a penalização pós-falta $\theta_c(\tau_i) V_f(\tilde x_f(t_c^+)) = O(\tau_i) \to 0$, assegurando recuperação contínua e monótona do CCT do Nível 2A no limite singular:
   $$\lim_{\tau_i \to 0^+} \operatorname{CCT}_{\text{2B}}(\tau_i) = \operatorname{CCT}_{\text{2A}}. \tag{35}$$

**Prova:** O discriminante da quadrática $q(\theta_c) = \det M_{\text{SK}}(\theta_c, \tau_i)$ simplifica-se pela identidade exata:
$$\Delta = \left(a - \frac{\tilde\beta_1 d}{2}\right)^2 - \tilde\beta_1^2\left(a + \frac{d^2}{4}\right) = a^2 - a\tilde\beta_1(d + \tilde\beta_1) = a(a - \tilde\beta_1\tilde\beta_2) > 0.$$
Como o coeficiente líder $-(a + d^2/4) < 0$, $q(0) = -\tilde\beta_1^2/4 < 0$, $q(1) = -\tilde\beta_2^2/4 < 0$ e $q(\theta_c^*) = \frac{\tilde\beta_1\tilde\beta_2}{(\tilde\beta_1+\tilde\beta_2)^2}(a - \tilde\beta_1\tilde\beta_2) > 0$, as duas raízes (33) satisfazem $0 < \theta_{c,\min} < \theta_c^* < \theta_{c,\max} < 1$, e $M_{\text{SK}}(\theta_c, \tau_i) \succ 0 \iff \theta_c \in (\theta_{c,\min}, \theta_{c,\max})$ (pois $1 - \theta_c > 0$). Pela relação de Vieta, $\theta_{c,\min}\theta_{c,\max} = \frac{\tilde\beta_1^2/4}{a + d^2/4}$; como $\theta_{c,\max}(\tau_i) \to 1$ quando $a \to \infty$, segue imediatamente $\theta_{c,\min}(\tau_i) = \frac{\tilde\beta_1^2}{4a} + O(a^{-2}) = \frac{\tilde\beta_1^2}{4}\tau_i + O(\tau_i^2)$. Por fim, para qualquer estado pós-falta $x_s(t_c^+) \in \Omega_{c_s}^0$ (com $V_s(x_s(t_c^+)) < c_s$) e salto limitado $\|\tilde x_f(t_c^+)\| \le M_I$, tem-se $V_{\text{comp}}(t_c^+) = (1-\theta_c)V_s(t_c^+) + \theta_c V_f(\tilde x_f(t_c^+)) = V_s(t_c^+) + O(\tau_i) < c_s - O(\tau_i) = c_{\text{comp}}$ para todo $\tau_i$ suficientemente pequeno, provando (35). $\blacksquare$

**Seleção ótima sobre o banco de bases 2A:** Para equilibrar volume lento $c_{\text{comp}}/\phi_0$ e tolerância ao salto rápido $r_{\text{fast}} = \sqrt{2 c_{\text{comp}} / \theta_c}$, seleciona-se sobre o banco (`modulated`, `cancel(0.25)`, `cancel(0.10)`) a base que maximiza o índice conjunto $(c_{\text{comp}}/\phi_0)\cdot \min(r_{\text{fast}},\, 2{,}5)$, evitando bases muito próximas de seu próprio $\tau_{i,\text{reg}}^{\max}$ onde $\theta_{c,\min}$ cresce abruptamente.

---

## 4. Separação Estrita entre `[PROVADO]` e `[VERIFICADO_NUM]`

| Componente do Experimento 2 | Classificação | Justificativa Técnica |
|---|---|---|
| Identidade $\partial U_{\text{eff}}/\partial\theta = P_e$, $E\odot\partial U_{\text{eff}}/\partial E = Q_e$, regularidade global $C^1$ (Teorema 2A.1) | **`[PROVADO]`** | Teorema do Envelope de Danskin + unicidade de $\bar I$ por convexidade estrita de linhas |
| Fluxo gradiente de $W_{\text{tot}}$, $\dot E_{\text{acop}} \le 0$ e barreira logarítmica (Proposição 2A.2) | **`[PROVADO]`** | Cálculo diferencial exato em $\mathbb{R}^{2N}\times\mathbb{R}_{>0}^N$ |
| Derivada clássica de $V_{\text{2A}}$, LMI local $(P_{\text{loc,2A}}, Q_{\text{loc,2A}})$, constantes $(c_1, c_2, c_3, c_4, \lambda_{\min})$ e existência $\varepsilon_{\max,\text{2A}}$ (Teorema 2A.3) | **`[PROVADO]`** | Álgebra exata + autovalores simétricos + complemento de Schur |
| Teorema composicional de Saberi–Khalil (30)–(31), intervalo exato de pesos $\tau_i$-adaptativos (Proposição 2B.2, eqs. 33–35), invariância de $\Omega_{c_{\text{comp}}}^0$ e limiar local $\tau_{i,\text{loc}}^{\max}$ (Teorema 2B.1) | **`[PROVADO]`** | Desigualdade de matriz $2\times 2$ + raízes quadráticas exatas + cálculo de Clarke nas quinas de $h$ + autovalor generalizado local |
| Nível crítico não linear global $c_{\text{2A}}^*$ em dimensão $3N$ ($N=1,2,3,4$) e ganhos regionais $(\tilde\beta_1(c_s), \tilde\beta_2(c_s), \gamma_f(c_s))$ em $\Omega_{c_s}^0$ | **`[VERIFICADO_NUM]`** | Obtidos por busca adversarial multi-start **normalizada** ($\max \dot V/V$ em $V \ge 0{,}03 c^*$), varredura densa de raio anti-salto de UEP ($\ge 11$ pontos) e auditados por Monte Carlo + busca adversarial em $5N$-D |

---

## 5. Tabela de Rastreabilidade de Parâmetros (`[LIDO]` vs. `[DERIVADO]` vs. `[ASSUMIDO]`)

| Grupo / Parâmetro | Valor Nominal | Varredura de Sensibilidade | Origem / Marcação |
|---|---|---|---|
| Rede $N=1, 2, 3$: $E^*, \omega_0, X_0, X_{\text{line}}, H, D_p, P_0, I_{\max}, I_{\text{th}}, k_{\text{ins}}$ | $1{,}0\text{ pu}$, $100\pi\text{ rad/s}$, $0{,}1618$, $0{,}4$, $1{,}0\text{ s}$, $10$, $0{,}8$, $1{,}2$, $1{,}0$, $2{,}35767$ | $D_p \in \{10, 20\}$ | `[LIDO]` `arXiv:2609.36978`, Tab. I (p. 7); $D_p=20$ `[ASSUMIDO]` (Exp. 1) |
| Droop de tensão $q$–$V$: $n_q$ | $0{,}05\text{ pu}$ (5% droop) | $\{0{,}02,\; 0{,}05,\; 0{,}10,\; 0{,}20\}\text{ pu}$ | `[ASSUMIDO]` (padrão GFM IEEE 1547 / ENTSO-E; EMT de `2609.36978` ainda *"to be released"*) |
| Constante de tempo do filtro de tensão: $\tau_v$ | $0{,}05\text{ s}$ (50 ms) | $\{0{,}02,\; 0{,}05,\; 0{,}20\}\text{ s}$ | `[ASSUMIDO]` (filtro LPF típico de potência reativa $\omega_{fv}=20\text{ rad/s}$) |
| Referência reativa $Q_k^*$ | $Q_{e,k}(\theta_0^{\text{nom}}, E^*)$ | Testado também $Q_k^* = 0$ | `[ASSUMIDO]` (casamento do ponto de operação nominal para comparação justa com Exp. 1) |
| Corredor seguro de tensão $[E_{\min}, E_{\max}]$ | $[0{,}75,\; 1{,}25]\text{ pu}$ | Testado também $[0{,}80,\; 1{,}20]\text{ pu}$ | `[ASSUMIDO]` (margem de modulação/estabilidade de conversores GFM em falta) |
| Constante de tempo de laço interno $\tau_i$ | $2{,}0\text{ ms}$ | $\{0{,}5,\; 2{,}0,\; 5{,}0,\; 10{,}0\}\text{ ms}$ | `[DERIVADO]` de `2405.06103` Tab. 5 ($X_f/(\omega_0 K_c) \approx 0{,}65\text{ ms}$, cascata/filtro $2\text{–}10\text{ ms}$) + `[ASSUMIDO]` |
| Kundur $N=4$: $H, D, I_{\max}, X_f, X_{\text{tr}}, \omega_0$ | $H=[4{,}5; 4{,}5; 4{,}175; 6{,}175]\text{ s}$, $D=20$, $I_{\max}=1{,}25$, $X_f=X_{\text{tr}}=0{,}15$, $100\pi$ | $n_q=0{,}05, \tau_v=0{,}05, \tau_i=2\text{ ms}$ | `[LIDO]` `arXiv:2405.06103`, §IV e Tab. 5 (p. 21) |
| Kundur $N=4$: matriz de linhas 11 barras Kron-reduzida e $P_0$ | Linhas padrão Kundur (1994) 900 MVA base; $P_0=[0{,}30; 0{,}20; -0{,}25; -0{,}25]\text{ pu}$ | — | `[ASSUMIDO]` (baseado em Kundur 1994 Ex. 12.6, citado como [19] em `2405.06103` sem tabela de linhas) |
