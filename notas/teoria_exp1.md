# Formulação Teórica — Experimento 1 (Certificados Estritos de Lyapunov com Dissipação sob Saturação de Corrente)

> **Escopo:** Etapa E1.1 do Experimento 1 (modelo reduzido de ângulo/frequência de $N$ conversores GFM em rede indutiva Kron-reduzida sob limitação de corrente).
> **Convenção de rigor:** `[PROVADO]` = demonstração matemática exata (analítica ou SDP/intervalar sem lacuna de amostragem); `[DERIVADO]` = dedução algébrica/estrutural direta; `[VERIFICADO_NUM]` = validação numérica empírica; `[ASSUMIDO]` = hipótese explícita do modelo.

---

## 1. Modelo Matemático e Propriedades Estruturais `[LIDO]` / `[DERIVADO]`

Considere uma rede indutiva conexa Kron-reduzida com $N \ge 1$ conversores GFM (e opcionalmente um barramento infinito $V_{\inf}\angle 0$ com susceptâncias $B_{\inf} \in \mathbb{R}_{\ge 0}^N$), conforme Zhou & Gu (`arXiv:2609.36978`, eqs. 1–14):
$$\dot\theta = \omega, \qquad M\dot\omega = P_0 - P_e(\theta) - D\omega = -g(\theta) - D\omega, \tag{1}$$
onde:
- $\theta, \omega \in \mathbb{R}^N$, $M = \operatorname{diag}(M_1, \dots, M_N) \succ 0$, $D = \operatorname{diag}(D_1, \dots, D_N) \succ 0$ (**sem assumir** razão uniforme $D_k/M_k = \gamma$);
- $P_e(\theta) = \nabla_\theta U_{\text{eff}}(\theta)$, com $U_{\text{eff}}(\theta) = \min_{V \in \mathbb{C}^N} U_{\text{net}}(\theta, V)$;
- $g(\theta) := P_e(\theta) - P_0 = \nabla_\theta U_{\text{tot}}(\theta)$, com $U_{\text{tot}}(\theta) := U_{\text{eff}}(\theta) - U_{\text{eff}}(\theta_0) - P_0^\top(\theta - \theta_0)$ e $g(\theta_0) = 0$;
- Quando não há barramento infinito ($B_{\inf} = 0$): a rede é sem perdas, logo $\mathbf{1}^\top P_e(\theta) \equiv 0$, $\mathbf{1}^\top P_0 = 0$, $\mathbf{1}^\top g(\theta) \equiv 0$ e $U_{\text{tot}}(\theta + \alpha\mathbf{1}) = U_{\text{tot}}(\theta)$ para todo $\alpha \in \mathbb{R}$. O equilíbrio estável (SEP) é a variedade unidimensional $\{(\theta_0 + \alpha\mathbf{1}, 0) : \alpha \in \mathbb{R}\}$.

### Lema 1 (Regularidade Global $C^1$ do Potencial Sob Saturação) `[PROVADO]`
Para qualquer combinação de limitadores monótonos contínuos $f_k(\Delta V_k)$ (em particular, limitador circular reativo $f_k(\Delta V) = \min(\Delta V/X_{0,k}, I_{\max,k})$ e inserção de impedância $X_{\text{eq},k}(I) = X_{0,k} + k_{\text{ins}}\max(I - I_{\text{th},k}, 0)$):
1. O potencial de porta $U_k(\Delta V) = \int_0^{\Delta V} f_k(s)\,ds$ é convexo e $C^1$, logo $U_{\text{net}}(\theta, V)$ é convexo em $V$ e continuamente diferenciável em $(\theta, V)$.
2. Pelo Teorema do Envelope (Danskin/Clarke para mínimo de função convexa) e pela unicidade de $P_e(\theta)$ (Zhou & Gu, §II-B), $g(\theta) = P_e(\theta) - P_0$ é contínuo ($C^0$), globalmente limitado ($\|P_e(\theta)\|_\infty \le \max_k E_k I_{\max,k}$ no limitador circular) e suave por partes ($C^1$ fora das hipersuperfícies de transição de saturação, onde apresenta quinas).
3. Consequentemente, sua primitiva $U_{\text{tot}}(\theta)$ é **$C^1(\mathbb{R}^N)$ em todo o espaço**, inclusive sobre todas as quinas das $2^N$ combinações de saturação.

### Observação sobre Degenerescência com Todos os $N$ GFMs Saturados `[DERIVADO]`
Quando $B_{\inf} = 0$ e todos os $N$ GFMs operam no ramo circular saturado ($f_k'(a_k) = 0$), a Hessiana de porta por nó é $H_k = \frac{I_{\max,k}}{a_k}(I_2 - u_k u_k^\top) \succeq 0$ (posto 1, com núcleo apenas na direção radial $u_k = (E_k e^{j\theta_k} - V_k)/a_k$).
- Em redes $N \ge 3$ com vetores $u_k$ não colineares, $\nabla^2_{VV} U_{\text{net}} = I_2 \otimes L + \operatorname{blkdiag}(H_k)$ permanece estritamente definida positiva ($\succ 0$), de modo que $V(\theta)$ é único mesmo com todos os $N$ GFMs saturados.
- Apenas quando todos os $u_k$ são colineares (ex.: $N=2$ com $I_{\max,1} = I_{\max,2}$ e ambos saturados) surge uma direção nula uniforme em $V$ (vale plano de $U_{\text{net}}$), apontada na p. 3 de `2609.36978`. Mesmo nesse caso degenerado, $U_{\text{eff}}(\theta)$ e $P_e(\theta)$ permanecem únicos e contínuos; numericamente, o solver Newton amortecido com regularização Levenberg-Marquardt $(H + \mu I)\Delta x = -g$ converge sobre o complemento ortogonal ao vale plano. Na prática EMT, um mecanismo auxiliar de regulação de tensão é necessário (p. 3 de `2609.36978`), fora do modelo reduzido de ângulo.

---

## 2. Por que a Energia Clássica é Conservadora e a Barreira do Termo Cruzado Linear `[DERIVADO]`

A função de energia de Zhou & Gu,
$$E(\theta, \omega) = \frac{1}{2}\omega^\top M\omega + U_{\text{tot}}(\theta), \qquad \dot E = -\omega^\top D\omega \le 0,$$
apresenta três fontes estruturais de conservadorismo:
1. **Não credita a dissipação $D\omega$:** $\Omega_{E_{cr}}$ é independente de $D$ e simétrico em $\omega \leftrightarrow -\omega$.
2. **Não é estrita:** $\dot E = 0$ em todo o subespaço $\omega = 0, \theta \ne \theta_0$, impedindo uso direto em argumentos de estabilidade entrada-estado (ISS) / ganho pequeno para o Experimento 2.
3. **Ignora a forte assimetria induzida por $P_0 \ne 0$:** em $N=2$ circular ($H=1, D_p=10$), o poço esquerdo $U_{\text{tot}}(u_L) \approx 5{,}2$ é $>30\times$ mais alto que a barreira direita $E_{cr} = U_{\text{tot}}(u_R) = 0{,}16094$, e **47,1% da área da ROA verdadeira** (na janela $|\omega_\delta| \le 60$) reside em $\delta \ge u_R$ com $\omega_\delta < 0$ (estados que cruzam de volta sobre $u_R$ para dentro do poço e são dissipados por $D\omega$).

Além disso, qualquer função quadrática pura (ou com Hessiana constante $P = \begin{bmatrix}p_{11}&p_{12}\\p_{12}&1\end{bmatrix}$ na origem) satisfazendo $A^\top P + PA \prec 0$ para $\dot e = \omega, \dot\omega = -\omega_n^2 e - \gamma\omega$ obedece necessariamente $(A^\top P + PA)_{22} = 2(p_{12} - \gamma) < 0 \implies p_{12} < \gamma = D/M$, limitando a inclinação local do conjunto subnível a $|\omega/e| < \gamma$ mesmo quando o autovetor estável do UEP tem inclinação $|\lambda_s| = \frac{\gamma + \sqrt{\gamma^2 + 4k}}{2} \gg \gamma$.

---

## 3. Via A — Lyapunov Estrito Estruturado e Modulado por Momento Amortecido (Escalável para $N$ Arbitrário)

### 3.1 Projeção Ponderada por $D$ e Base Quadrática-Potencial $V_0$ `[PROVADO]`

Defina o erro angular $e := \theta - \theta_0$ e a projeção ponderada pelo amortecimento:
$$\Pi_D := \begin{cases} I_N - \dfrac{\mathbf{1}\mathbf{1}^\top D}{\mathbf{1}^\top D \mathbf{1}}, & \text{se } B_{\inf} = 0, \\ I_N, & \text{se } B_{\inf} \ne 0, \end{cases} \qquad \psi(\theta) := \Pi_D (\theta - \theta_0). \tag{2}$$

**Propriedades algébricas exatas** (válidas para **qualquer** $D = \operatorname{diag}(D_k) \succ 0$ heterogêneo):
1. Invariância por translação uniforme: $\Pi_D \mathbf{1} = 0 \implies \psi(\theta + \alpha\mathbf{1}) = \psi(\theta)$.
2. Simetria de $\Pi_D^\top D$: $\Pi_D^\top D = D - \frac{D\mathbf{1}\mathbf{1}^\top D}{\mathbf{1}^\top D\mathbf{1}} = D\Pi_D = \Pi_D^\top D \Pi_D \succeq 0$.
3. Ortogonalidade ao balanço de potência: como $\mathbf{1}^\top g(\theta) = 0$ quando $B_{\inf}=0$, vale exatamente $\psi(\theta)^\top g(\theta) = e^\top \Pi_D^\top g(\theta) = e^\top g(\theta)$.

Considere a função base (escalável para $N$ arbitrário e $M, D$ heterogêneos):
$$V_0(\theta, \omega) := \frac{1}{2}\omega^\top M\omega + \varepsilon\,\psi(\theta)^\top M\omega + \frac{1}{2}\psi(\theta)^\top K \psi(\theta) + \beta\, U_{\text{tot}}(\theta), \tag{3}$$
com $\varepsilon > 0$, $K = K^\top \succ 0$ e $\beta \ge 0$.

Completando o quadrado em $\omega$:
$$V_0(\theta, \omega) = \frac{1}{2}\big(\omega + \varepsilon\psi(\theta)\big)^\top M \big(\omega + \varepsilon\psi(\theta)\big) + \frac{1}{2}\psi(\theta)^\top (K - \varepsilon^2 M)\psi(\theta) + \beta\, U_{\text{tot}}(\theta). \tag{4}$$

### Teorema A1 (Derivada Clássica Exata e Caso de Cancelamento Puro) `[PROVADO]`
Pelo Lema 1, $V_0 \in C^1(\mathbb{R}^{2N})$ globalmente (inclusive sobre todas as quinas de saturação, sem necessidade de derivada de Clarke). Sua derivada temporal clássica ao longo de (1) é exatamente:
$$\dot V_0(\theta, \omega) = -\omega^\top A(\varepsilon)\omega + r(\theta)^\top \omega - \varepsilon\, e^\top g(\theta), \tag{5}$$
onde:
$$A(\varepsilon) := D - \frac{\varepsilon}{2}\big(\Pi_D^\top M + M\Pi_D\big), \qquad r(\theta) := (\beta - 1) g(\theta) + \Pi_D^\top (K - \varepsilon D)\Pi_D e. \tag{6}$$

*Prova:* Diferenciando cada termo de (3) com $\dot\psi = \Pi_D \omega$ e $M\dot\omega = -g - D\omega$:
- $\frac{d}{dt}\big(\frac{1}{2}\omega^\top M\omega + \beta U_{\text{tot}}\big) = -\omega^\top D\omega + (\beta - 1)g^\top\omega$;
- $\frac{d}{dt}\big(\varepsilon\psi^\top M\omega\big) = \varepsilon \omega^\top \Pi_D^\top M\omega - \varepsilon\psi^\top g - \varepsilon\psi^\top D\omega$;
- $\frac{d}{dt}\big(\frac{1}{2}\psi^\top K\psi\big) = \psi^\top K\Pi_D \omega$.
Usando $\psi^\top g = e^\top g$ e $\psi^\top D\omega = e^\top \Pi_D^\top D\omega = e^\top \Pi_D^\top D\Pi_D \omega$, a soma resulta exatamente em (5)–(6). $\blacksquare$

**Corolário A1.1 (Cancelamento Puro — Sem Constante de Lipschitz nem Convexidade de $P_e$)** `[PROVADO]`:
Escolhendo $K = \varepsilon D$ e $\beta = 1$, tem-se $r(\theta) \equiv 0$, logo:
$$V_{\text{cancel}}(\theta, \omega) = \frac{1}{2}(\omega + \varepsilon\psi)^\top M(\omega + \varepsilon\psi) + \frac{\varepsilon}{2}\psi^\top(D - \varepsilon M)\psi + U_{\text{tot}}(\theta),$$
$$\dot V_{\text{cancel}}(\theta, \omega) = -\omega^\top A(\varepsilon)\omega - \varepsilon\, e^\top g(\theta). \tag{7}$$
Para qualquer $0 < \varepsilon < \varepsilon_{\max} := \big[\lambda_{\max}\big(D^{-1/2}\operatorname{sym}(\Pi_D^\top M)D^{-1/2}\big)\big]^{-1}$ (note que em $B_{\inf}=0$ o modo uniforme $\omega = c\mathbf{1}$ tem $\Pi_D\mathbf{1}=0$, logo $\omega^\top A(\varepsilon)\omega = c^2\mathbf{1}^\top D\mathbf{1} > 0$, garantindo $A(\varepsilon) \succ 0$ em todo $\mathbb{R}^N$ mesmo com $D_k/M_k$ heterogêneos!):
- $\dot V_{\text{cancel}}(\theta, \omega) < 0$ **estritamente** para todo $\omega \in \mathbb{R}^N$ e todo $\theta \in \mathcal{D}_+ := \{\theta : (\theta - \theta_0)^\top(P_e(\theta) - P_0) > 0\}$ (em 1-GdL, $\mathcal{D}_+ = (u_L, u_R)$, estritamente válido através de todas as quinas de saturação);
- O nível crítico certificado é $c^*_{\text{cancel}} = \inf_{\theta \in \partial\mathcal{D}_+} \big[U_{\text{tot}}(\theta) + \frac{\varepsilon}{2}\psi^\top(D - \varepsilon M)\psi\big]$, que em 1-GdL vale $c^*_{\text{cancel}}(\varepsilon) = E_{cr} + \frac{\varepsilon}{2}(D_\delta - \varepsilon M_\delta)(u_R - \delta_0)^2 > E_{cr}$ (máximo em $\varepsilon = \frac{D_\delta}{2M_\delta}$).

**Corolário A1.2 (Alinhamento Tangencial ao UEP — Entrada na Asa $\delta > u_R, \omega < 0$)** `[DERIVADO]`:
Quando $K \succ \varepsilon D$ (em 1-GdL, $K = \alpha > \varepsilon D$), a curva $\dot V_0 = 0$ no UEP $(u_R, 0)$ (onde $g(u_R) = 0, g'(u_R) = -k M < 0$) tem inclinação $\frac{d\omega}{d\delta}\big|_{\dot V_0 = 0} = \frac{\varepsilon g'(u_R)}{\alpha - \varepsilon D} < 0$, enquanto a curva de nível $V_0 = V_0(u_R, 0)$ tem inclinação $-\frac{\alpha}{\varepsilon M} < 0$. Igualando as duas inclinações obtém-se exatamente:
$$s := \frac{\alpha}{\varepsilon M} \implies s(s - \gamma) = k \implies s = \frac{\gamma + \sqrt{\gamma^2 + 4k}}{2} = -\lambda_s,$$
ou seja, **alinhamento exato ao autovetor estável da variedade estável do UEP**, permitindo que $\Omega_{c^*}^0$ penetre profundamente na região $\delta > u_R, \omega < 0$ mantendo $\dot V_0 < 0$! Simultaneamente, na origem $\theta_0$ (onde $g'(\theta_0) = K_0$), escolhendo $\beta \approx 1 - (\alpha - \varepsilon D)/K_0 \in (0, 1]$ anula-se o termo cruzado local $r'(\theta_0)$ em $\dot V_0$, preservando a condição LMI local na origem.

---

### 3.2 Modulação por Momento Amortecido com Sigmoide Limitada (Captura da Assimetria de $P_0$) `[PROVADO]`

Para capturar a forte assimetria da ROA induzida por $P_0 \ne 0$ (asa $\omega < 0$ com área $\sim 50\%$ da ROA total) mantendo escalabilidade para $N$ arbitrário e **sem destruir a ilimitação radial em $\omega$**, definimos o **invariante escalar de momento amortecido**:
$$z(\theta, \omega) := c^\top \big(D(\theta - \theta_0) + M\omega\big), \tag{8}$$
onde $c \in \mathbb{R}^N$ é um vetor unitário satisfazendo $c^\top D \mathbf{1} = 0$ quando $B_{\inf} = 0$ (escolha canônica alinhada ao fluxo de potência / direção do UEP mais próximo: $c = \Pi_D \hat p / \|\Pi_D \hat p\|$ com $\hat p = P_0 / \|P_0\|$, ou $c = \Pi_D(\theta_u - \theta_0)/\|\Pi_D(\theta_u - \theta_0)\|$).

#### Lema 2 (Cancelamento Exato de $\omega$ em $\dot z$ para $M, D$ Heterogêneos) `[PROVADO]`
1. Se $B_{\inf} = 0$, $z(\theta + \alpha\mathbf{1}, \omega) = z(\theta, \omega) + \alpha (c^\top D\mathbf{1}) = z(\theta, \omega)$ (invariante por translação uniforme).
2. Ao longo de (1), para **qualquer** $N \ge 1$ e **quaisquer** $M \succ 0, D \succ 0$ heterogêneos:
   $$\dot z(\theta, \omega) = c^\top (D\dot\theta + M\dot\omega) = c^\top\big(D\omega - g(\theta) - D\omega\big) = -c^\top g(\theta). \tag{9}$$
   A derivada $\dot z$ é **identicamente independente de $\omega$**!

Definimos agora a função de modulação estritamente positiva e globalmente limitada $\phi \in C^\infty(\mathbb{R})$:
$$\phi(z) := \phi_{\min} + (1 - \phi_{\min})\,\sigma\!\left(\frac{z - z_0}{\sigma_z}\right) \in (\phi_{\min}, 1), \qquad \sigma(u) := \frac{1}{1 + e^{-u}}, \tag{10}$$
com $\phi_{\min} \in (0, 1]$, $\sigma_z > 0$, $z_0 \in \mathbb{R}$ (note que $\phi_{\min} = 1$ recupera $V \equiv V_0$). Sua derivada logarítmica satisfaz a cota global exata:
$$\psi_\phi(z) := \frac{\phi'(z)}{\phi(z)} = \frac{(1 - \phi_{\min})\,\sigma(u)(1 - \sigma(u))}{\sigma_z\,\phi(z)} \in \big(0,\, \psi_{\max}\big], \qquad \psi_{\max} = \frac{1}{\sigma_z}\cdot\frac{1 - \sqrt{\phi_{\min}}}{1 + \sqrt{\phi_{\min}}}. \tag{11}$$

#### Teorema A2 (Certificado Estrito Modulado por Momento Amortecido — Via A) `[PROVADO]`
Defina:
$$V(\theta, \omega) := V_0(\theta, \omega)\,\phi\!\big(z(\theta, \omega)\big). \tag{12}$$
Então:
1. **Regularidade global:** $V \in C^1(\mathbb{R}^{2N})$ em todo o espaço (incluindo todas as $2^N$ fronteiras de saturação) e $V(\theta + \alpha\mathbf{1}, \omega) = V(\theta, \omega)$ se $B_{\inf} = 0$.
2. **Ilimitação radial em $\omega$:** Como $\phi(z) \ge \phi_{\min} > 0$, vale $V(\theta, \omega) \ge \phi_{\min} V_0(\theta, \omega) \to +\infty$ quando $\|\omega\| \to \infty$ (eliminando componentes espúrias no infinito).
3. **Derivada temporal exata:**
   $$\dot V(\theta, \omega) = \phi(z)\Big[\dot V_0(\theta, \omega) - \psi_\phi(z)\,\big(c^\top g(\theta)\big)\,V_0(\theta, \omega)\Big]. \tag{13}$$
   Notavelmente, na região crítica entre o SEP e o UEP onde $c^\top g(\theta) > 0$, o termo $-\psi_\phi(z)(c^\top g(\theta))V_0(\theta, \omega) < 0$ **reforça** o decréscimo estrito $\dot V < 0$; onde $c^\top g(\theta) < 0$, o termo extra é limitado superiormente por $+\psi_{\max} |c^\top g(\theta)| V_0$, onde $|c^\top g(\theta)|$ é globalmente limitado pela própria saturação de corrente!
4. **Condição LMI local e taxa exponencial $\lambda_{\min}$ (ponte para ISS no Experimento 2):**
   Como $-\psi_\phi(z)(c^\top g(\theta))V_0 = O(\|x\|^3)$ próximo ao SEP $x = (\tilde e, \omega) = 0$ (onde $\tilde e = Q^\top e \in \mathbb{R}^{N-1}$ é a projeção ortonormal em $\mathbf{1}^\perp$ quando $B_{\inf}=0$, ou $e \in \mathbb{R}^N$ quando $B_{\inf} \ne 0$), a forma quadrática local de $V$ e $\dot V$ na origem é idêntica à de $\phi(z_{\text{sep}}) V_0$:
   - Positividade local: $P_{\text{loc}} := \begin{bmatrix} Q^\top(\Pi_D^\top K\Pi_D + \beta J_0)Q & \varepsilon Q^\top \Pi_D^\top M \\ \varepsilon M \Pi_D Q & M \end{bmatrix} \succ 0$ (equivalente por complemento de Schur a $Q^\top(\Pi_D^\top(K - \varepsilon^2 M)\Pi_D + \beta J_0)Q \succ 0$).
   - Decréscimo estrito local (LMI $2N-1$ ou $2N$):
     $$Q_{\text{loc}} := \begin{bmatrix} 2\varepsilon Q^\top J_0 Q & -Q^\top\big((\beta-1)J_0 + \Pi_D^\top(K-\varepsilon D)\Pi_D\big) \\ -\big((\beta-1)J_0 + \Pi_D^\top(K-\varepsilon D)\Pi_D\big)^\top Q & 2 A(\varepsilon) \end{bmatrix} \succ 0. \tag{14}$$
   Sob (14), em qualquer conjunto subnível compacto certificado $\Omega_{c^*}^0 \subset \mathcal{D} := \{x : V_0(x) > 0,\; \dot V(x) < 0\} \cup \{0\}$, existem constantes explícitas $0 < c_1 \le c_2$, $c_3 > 0$, $c_4 > 0$ tais que:
   $$c_1 \|x\|^2 \le V(x) \le c_2 \|x\|^2, \qquad \dot V(x) \le -c_3 \|x\|^2 \le -\lambda_{\min} V(x), \qquad \|\nabla V(x)\| \le c_4 \|x\|, \tag{15}$$
   com taxa exponencial local $\lambda_{\min} = \lambda_{\min}(P_{\text{loc}}^{-1/2} Q_{\text{loc}} P_{\text{loc}}^{-1/2}) > 0$ (e cota uniforme $\lambda_{\text{unif}} = \inf_{\Omega_{c^*}^0 \setminus \{0\}} \frac{-\dot V(x)}{V(x)} > 0$).

---

### 3.3 Certificação Formal de $c^*$ sem Lacuna de Amostragem `[PROVADO]` (1-GdL) e Escalável ($N \ge 3$)

1. **Em 1-GdL ($N=1$ e $N=2$ homogêneo) — Prova Formal Intervalar + Bola Analítica (`[PROVADO]`):**
   - **Interior $B_r(\delta_0, 0)$:** Na vizinhança linear $[\delta_0 - r, \delta_0 + r] \subset (-\delta_{\text{sat}}, \delta_{\text{sat}})$, vale a cota analítica de resto de Taylor $|g(\delta_0+e) - K_0 e| \le \frac{1}{2}L_2 e^2$ ($L_2 = E_1 E_2 / X_\Sigma$) e $|g(\delta_0+e)| \le L_1 |e|$. Escolhe-se $r > 0$ analiticamente de modo que os restos cúbicos em $V_0$ e $\dot V$ sejam estritamente dominados por $\frac{1}{2}\lambda_{\min}(Q_{\text{loc}})\|x\|^2$, provando analiticamente $V > 0$ e $\dot V < 0$ em $B_r \setminus \{0\}$.
   - **Exterior $\Omega_c^0 \setminus B_r$:** Particiona-se um retângulo envolvente $[a, b] \times [-w_{\max}, w_{\max}]$ em caixas $B_{ij} = [\underline e_i, \overline e_i] \times [\underline w_j, \overline w_j]$ (com refinamento adaptativo branch-and-bound nas caixas de fronteira). Usando a constante de Lipschitz global exata $L_P$ de $P_e(\delta)$ ($L_P = \max(E_1 E_2 / X_\Sigma, \max_k I_{\max,k}/2)$ no circular; $E_1 E_2/X_\Sigma$ na inserção), obtêm-se envoltórias intervalares **exatas** $[\underline g, \overline g] \ni g(e)$, $[\underline U, \overline U] \ni U_{\text{tot}}(e)$, $[\underline V_0, \overline V_0] \ni V_0$, $[\underline V, \overline V] \ni V$ e $\overline{\dot V}_s \ge \sup_{B_{ij}} (\dot V / \phi)$. Um nível $c$ é **formalmente provado (`[PROVADO]`)** se e somente se a componente conexa de caixas com $\underline V \le c$ contendo o SEP (a) não toca a borda do retângulo e (b) satisfaz $\underline V_0 > 0$ e $\overline{\dot V}_s < 0$ em toda caixa fora de $B_r$.
2. **Em $N \ge 3$ e $N=2$ heterogêneo:**
   - **Nível 1 (`[PROVADO]`):** Regularidade $C^1$ global, LMI local (14), taxa exponencial $\lambda_{\min}$ e certificado de cancelamento puro $V_{\text{cancel}}$ (Corolário A1.1) sobre $\mathcal{D}_+$ (condicionado à enumeração de UEPs/fronteira de $\mathcal{D}_+$, exatamente como em `2609.36978`).
   - **Nível 2 (`[VERIFICADO_NUM]`):** Nível crítico $c^*$ da família completa inclinada/modulada $V = V_0 \phi(z)$ estimado via minimização adversarial multi-start de $V(\theta, \omega)$ sujeita a $\dot V(\theta, \omega) \ge 0$ (com fator de segurança conservador) e auditado contra $\ge 1000$ amostras Monte Carlo de `roa_true` e busca adversarial de $\max \dot V$ dentro de $\Omega_{c^*}^0$.

---

### 3.4 Comparação Analítica com Termo Cruzado Não-Suave $\psi(\theta) = g(\theta) = P_e(\theta) - P_0$ (Cálculo de Clarke) `[PROVADO]`

Como comparação exigida na Etapa E1.1, considere o candidato tipo Lure:
$$V_{\text{Lure}}(\theta, \omega) := \frac{1}{2}\omega^\top M\omega + \varepsilon\, g(\theta)^\top M\omega + \frac{\alpha}{2} g(\theta)^\top g(\theta) + \beta\, U_{\text{tot}}(\theta). \tag{16}$$
Como $g(\theta)$ é apenas $C^0$ (suave por partes, não $C^1$) nas quinas de saturação $\delta = \pm\delta_{\text{sat}}$, $V_{\text{Lure}}$ é localmente Lipschitz mas **não diferenciável** nas quinas. Pelo cálculo não-suave de Clarke (Clarke 1983; Bacciotti & Ceragioli 1999), o Jacobiano generalizado $\partial_C g(\theta) = \operatorname{co}\{J_\sigma(\theta)\}_{\sigma \in \mathcal{A}(\theta)}$ é a envoltória convexa dos Jacobianos unilaterais $J_\sigma = \nabla P_e^{(\sigma)}(\theta)$ dos modos ativos adjacentes. Logo a derivada temporal generalizada satisfaz:
$$\dot{\widetilde V}_{\text{Lure}}(\theta, \omega) \subseteq \operatorname{co}_{\sigma \in \mathcal{A}(\theta)} \Big\{ -\omega^\top\big(D - \varepsilon\operatorname{sym}(J_\sigma^\top M)\big)\omega + g^\top\big((\beta-1)I + \alpha J_\sigma - \varepsilon D\big)\omega - \varepsilon\|g\|^2 \Big\}. \tag{17}$$

**Análise exata na quina circular ($N=2$, $E_1=E_2=1$):**
- Lado linear ($\delta \to \delta_{\text{sat}}^-$): $P_e(\delta) = \frac{\sin\delta}{X_\Sigma} \implies J_{\text{lin}} = \frac{\cos\delta_{\text{sat}}}{X_\Sigma} > 0$.
- Lado saturado ($\delta \to \delta_{\text{sat}}^+$): $\Delta E(\delta) = 2\sin(\delta/2) \implies P_e(\delta) = I_{\max}\cos(\delta/2) \implies J_{\text{sat}} = -\frac{I_{\max}}{2}\sin(\delta_{\text{sat}}/2) < 0$!
- Como $J_{\text{sat}} < 0 < J_{\text{lin}}$, o coeficiente de $-\omega^2$ no lado saturado é $D + \varepsilon M |J_{\text{sat}}| > D > D - \varepsilon M J_{\text{lin}}$, sendo **estritamente mais dissipativo** após a saturação! Por convexidade de (17), se a forma quadrática em $(\omega, g)$ for estritamente negativa nos dois extremos $J_{\text{lin}}$ e $J_{\text{sat}}$, então **todo elemento do gradiente generalizado de Clarke** (e ambas as derivadas direcionais esquerda/direita) é estritamente negativo!

**Por que $\psi(\theta) = \Pi_D(\theta - \theta_0)$ (Via A) é estruturalmente superior a $\psi = g(\theta)$:**
1. Em $V_{\text{Lure}}$, no UEP $(u_R, 0)$ tem-se $g(u_R) = 0$, logo o termo cruzado $\varepsilon g^\top M\omega$ e o termo quadrático $\frac{\alpha}{2}\|g\|^2$ **colapsam identicamente a zero no UEP**! Consequentemente $V_{\text{Lure}}(u_R, 0) = \beta E_{cr}$ não eleva a barreira de potencial no UEP nem alinha o conjunto subnível ao autovetor estável $\lambda_s$ na asa $\delta > u_R, \omega < 0$.
2. Além disso, $V_{\text{Lure}}$ exige o cálculo explícito do Jacobiano $J_\sigma(\theta)$ em cada modo de saturação para checar (17), enquanto $V = V_0\phi(z)$ é $C^1$ globalmente com derivada clássica sem quinas.

---

## 4. Via B — Teto de Referência em $N=2$ via SOS Polinomial por Partes e S-Procedure (`[PROVADO]`)

Para medir o teto prático de certificação polinomial suave em 2D ($N=2$ homogêneo), reescrevemos a dinâmica em coordenadas normalizadas $x = \delta - \delta_0$, $y = \omega_\delta / w_s$ ($w_s > 0$ escala de velocidade):
$$\dot x = w_s y, \qquad \dot y = -\frac{1}{M_\delta w_s} g(x) - \gamma y, \qquad g(x) := P_e(\delta_0 + x) - P_0. \tag{18}$$

### 4.1 Aproximação Polinomial por Partes com Envoltórias Certificadas nas Quinas `[PROVADO]`
Particiona-se o domínio angular $[x_{\min}, x_{\max}]$ em subintervalos $I_k = [a_k, b_k]$ ($k=1,\dots,m$) colocando **explicitamente pontos de partição em todas as quinas de saturação** ($x = \pm\delta_{\text{sat}} - \delta_0$ para circular; $x = \pm\delta_{\text{th}} - \delta_0$ para inserção), de modo que $g(x)$ é $C^\infty$ no interior de cada $I_k$:
- **Intervalo contendo o SEP ($0 \in (a_k, b_k)$) — Cota proporcional (setor exato na origem):** ajusta-se $\hat g_k(x) = x \hat q_k(x)$ (grau $p=3$) com erro proporcional certificado $\kappa_k \ge \sup_{x \in I_k \setminus \{0\}} \left|\frac{g(x) - \hat g_k(x)}{x}\right|$, obtendo os dois polinômios extremos $\hat g_k^{\pm}(x) := \hat g_k(x) \pm \kappa_k x$ que **se anulam exatamente em $x=0$** e satisfazem $g(x) \in \operatorname{co}\{\hat g_k^-(x), \hat g_k^+(x)\}$ para todo $x \in I_k$.
- **Intervalos saturados ($0 \notin I_k$) — Cota uniforme:** ajusta-se $\hat g_k(x)$ via Chebyshev (grau $p=3$) com erro uniforme certificado $\epsilon_k \ge \sup_{x \in I_k}|g(x) - \hat g_k(x)|$, definindo $\hat g_k^{\pm}(x) := \hat g_k(x) \pm \epsilon_k$.

### 4.2 Teorema B1 (Certificado Formal SOS sem Lacuna de Aproximação) `[PROVADO]`
Seja $V(x, y)$ um polinômio de grau par $2d \in \{4, 6\}$ com $V(0, 0) = 0$. Se existem $\rho > 0$, $\epsilon_0, \epsilon_1 > 0$ e polinômios SOS $\sigma_L, \sigma_R, s_k^\pm, \tau_k^\pm \in \Sigma[x, y]$ tais que:
1. **Positividade global e compacidade:** $V(x, y) - \epsilon_0(x^2 + y^2) \in \Sigma[x, y]$;
2. **Inclusão no domínio aproximado $\{V \le \rho\} \subset [x_{\min}, x_{\max}] \times \mathbb{R}$:**
   $$V(x, y) - \rho - \sigma_L(x, y)(x_{\min} - x) \in \Sigma[x, y], \qquad V(x, y) - \rho - \sigma_R(x, y)(x - x_{\max}) \in \Sigma[x, y]; \tag{19}$$
3. **Decréscimo estrito robusto em todos os regimes e ambos os extremos da envoltória:** para cada $k \in \{1,\dots,m\}$ e cada $s \in \{+, -\}$:
   $$-\dot V(x, y)\big|_{g = \hat g_k^s} - \epsilon_1(x^2 + y^2) - s_k^s(x, y)(\rho - V(x, y)) - \tau_k^s(x, y)(x - a_k)(b_k - x) \in \Sigma[x, y]; \tag{20}$$
então $\Omega_\rho := \{(x, y) \in \mathbb{R}^2 : V(x, y) \le \rho\}$ é compacto, positivamente invariante, satisfaz $\dot V_{\text{exato}}(x, y) \le -\epsilon_1(x^2 + y^2) < 0$ em todo $\Omega_\rho \setminus \{(0, 0)\}$ (inclusive nas quinas de saturação!) e está **formalmente contido na ROA verdadeira** do sistema exato não-suave (18).

*Prova:* Por (1), $\Omega_\rho$ é compacto e $V(x,y) > 0$ fora da origem. Por (2), se $x \le x_{\min}$ (ou $x \ge x_{\max}$), então $V(x,y) \ge \rho$; logo $\Omega_\rho \subset [x_{\min}, x_{\max}] \times \mathbb{R}$. Para qualquer $(x, y) \in \Omega_\rho \setminus \{0\}$, existe $k$ tal que $x \in [a_k, b_k]$, portanto $(x - a_k)(b_k - x) \ge 0$ e $\rho - V(x, y) \ge 0$. Como $g(x) = \lambda \hat g_k^+(x) + (1-\lambda)\hat g_k^-(x)$ para algum $\lambda \in [0, 1]$ e $\dot V$ é **afim em $g(x)$**, a combinação convexa de (20) para $s = +$ e $s = -$ implica exatamente:
$$\dot V_{\text{exato}}(x, y) = \lambda \dot V\big|_{\hat g_k^+} + (1-\lambda)\dot V\big|_{\hat g_k^-} \le -\epsilon_1(x^2 + y^2) < 0.$$
Por compacidade de $\Omega_\rho$ e teorema de Lyapunov estrito, toda trajetória iniciada em $\Omega_\rho$ converge exponencialmente para $(0, 0)$. $\blacksquare$

### 4.3 Algoritmo de Maximização Monótona (Iteração V–s de Jarvis-Wloszek / Tan-Packard)
Para maximizar o volume de $\Omega_\rho$ via SDP convexo (`cvxpy` + `Clarabel`), fixa-se uma elipse inclinada $p(x, y)$ alinhada ao autovetor estável do UEP e alterna-se:
1. **Passo $s$:** com $V$ fixo, maximiza-se $\rho$ (bisseção) sob (19)–(20), normaliza-se $V \leftarrow V/\rho$ e extraem-se os multiplicadores $s_k^s$.
2. **Passo $\beta$:** com $V$ fixo, maximiza-se $\beta$ e extrai-se $s_p \in \Sigma[x, y]$ tal que $(1 - V) - s_p(\beta - p) \in \Sigma[x, y]$ (certificando $\{p \le \beta\} \subset \{V \le 1\}$).
3. **Passo $V$:** com $s_k^s$ e $s_p$ fixos, resolve-se um único SDP linear em $(V, \beta, \tau_k^s, \sigma_L, \sigma_R)$ maximizando $\beta$ sob (1), (19), (20) e $(1 - V) - s_p(\beta - p) \in \Sigma[x, y]$. Como o iterado anterior é sempre viável, $\beta$ é **monotonamente não decrescente**.
