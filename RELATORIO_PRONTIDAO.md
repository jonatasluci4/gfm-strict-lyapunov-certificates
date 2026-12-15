# Relatório de Prontidão — Problema A (Estabilidade Transitória de Redes GFM com Limitação de Corrente)

> **Escopo:** preparação completa (T1–T7). Nenhum certificado novo, Lyapunov neural ou projeto de limitador foi implementado nesta etapa.
> **Marcações de rigor:** `[LIDO]` = extraído de fonte aberta e lida; `[DERIVADO]` = dedução matemática/numérica a partir do que foi lido; `[ASSUMIDO]` = escolha/estimativa nossa explicitada.

---

## 1. Resumo dos Artigos Lidos (T1)

PDFs baixados e lidos integralmente em `fontes/`; notas completas em `notas/leitura_<id>.md` e levantamento de código em `notas/codigo_aberto.md`.

1. **arXiv:2609.36978 — Zhou & Gu (v1, 29 set 2026), *An Energy-Based Framework for Transient Stability of Grid-Forming Converter Networks With Current Limiting* (Referência central)** `[LIDO]`
   - Formula um potencial de rede $U_{\text{eff}}(\theta) = \min_{\bar V} U_{\text{net}}(\theta, \bar V)$ para $N$ GFMs com porta indutiva ($\phi_k=\pi/2$), característica monótona $f_k(\Delta V_k)$ (limitador circular reativo ou inserção de impedância) e tensão interna $|E_k|$ constante, obtendo $\nabla_\theta U_{\text{eff}} = P_e(\theta)$ e energia $E = \frac{1}{2}\omega^\top M\omega + U_{\text{tot}}(\theta)$ com $\dot E = -\omega^\top D\omega \le 0$ sem trocar de função de Lyapunov durante saturação.
   - **Limitações literais:** garantia válida apenas no modelo reduzido de ângulo (EMT serve só de suporte numérico, p. 7); forma fechada de $U_{\text{eff}}$ indisponível em geral (p. 3); se todos os GFMs saturam, é necessário mecanismo extra de regulação de tensão (p. 3, 5); validado numericamente apenas para $N=2$ em série; código EMT marcado como *"to be released"* (ref. [17]).

2. **arXiv:2403.05236 — Arjomandi-Nezhad, Guo, Pal & Yang (v3, 1 out 2024; IEEE TEC), *Modeling Fault Recovery and Transient Stability of GFM Converters Equipped With Current Reference Limitation*** `[LIDO]`
   - Analisa 1 GFM (ou fazenda agregada idêntica) contra rede Thévenin ($R+jX$) sob limitador de ângulo constante (CACRS, ângulo $\beta$) com PI de tensão saturado ($\pm u_{\max}$), derivando o conjunto de retorno $R(\beta)$ e condições de convergência ao equilíbrio saturado indesejado (`satSEP`).
   - **Limitações literais:** restrito a 1 unidade equivalente (*"more complicated"* se heterogênea, p. 9), testado apenas para afundamento de falta (p. 12), sem rede multi-GFM, sem função de Lyapunov e sem link de código (Simulink/MATLAB).

3. **arXiv:2405.06103 — Ávila-Martínez et al. (v1, 9 mai 2024; PSCC 2024 / EPSR), *Impact of current limiters and fast voltage boosters in GFM VSC-based generators on transient stability*** `[LIDO]`
   - Compara limitadores CSA, VI-CL e híbrido HCL, além de Fast Voltage Boosters (FVB-L e FVB-WACS), via critério das áreas iguais (EAC) para 1 GFM e simulação EMT média no sistema Kundur 2 áreas 100% GFM (4 VSCs de 900 MVA) em `VSC_Lib`.
   - **Limitações literais:** na análise EAC *"controllers are neglected"* (p. 14); multi-conversor ($N=4$) avaliado apenas por CCT em simulação, sem prova formal nem ROA. Código `VSC_Lib` encontrado no GitHub (`l2ep-epmlab/VSC_Lib`, licença MIT), porém sem os arquivos do caso Kundur.

4. **arXiv:2106.13555 — Kkuni & Yang (v1, 25 jun 2021), *Effects of current limit for grid forming converters on transient stability: analysis and solution*** `[LIDO]`
   - Deriva a curva $P$–$\delta$ sob limitador circular para 1 GFM em rede indutiva, propõe realimentação de potência virtual ($P_{\text{virt}}$) e valida via PHIL em barramento infinito e IEEE-9 modificado.
   - **Limitações literais:** *"voltage control and reactive power control dynamics are not accounted for"* (p. 3); análise qualitativa/EAC sem Lyapunov e sem multi-GFM analítico; sem código aberto.

5. **arXiv:2511.15286 — Kim, Kim, Cui & Jung (v1, 19 nov 2025; IEEE TPEL letter), *Transient Stability Analysis of Grid-Forming Converters with Current Limiting Considering Asymmetrical Grid Faults*** `[LIDO]`
   - Modela 1 GFM sob faltas assimétricas (SLG/DLG/LL) com limitador elíptico (ECL) e controle de sequências positiva/negativa, reduzindo laço interno+ECL a resistência equivalente $R_{\text{eq}}$ e mostrando que $P^-$ sempre degrada a estabilidade.
   - **Limitações:** apenas 1 GFM em Thévenin, 2ª ordem, sem dinâmica de tensão, sem Lyapunov/ROA e sem código aberto.

*(Nota sobre o contexto de verificação neural listado no prompt: `2511.06341`, `2605.07757`, `2310.09360` foram verificados anteriormente por abstract na triagem e não são requeridos para os baselines T4–T5; serão lidos na íntegra caso o Experimento 2 da fase de solução seja aprovado.)*

---

## 2. Matriz de Lacunas do Estado da Arte (T2)

Detalhamento em `notas/matriz_lacunas.md`. Legenda: `✔` coberto `[LIDO]`; `✘` não coberto; `~` parcial.

| Critério | 2609.36978 (Zhou&Gu) | 2403.05236 (Arjomandi) | 2405.06103 (Ávila) | 2106.13555 (Kkuni) | 2511.15286 (Kim) |
|---|---|---|---|---|---|
| Nº de GFMs | Formulação $N$; **teste $N=2$** | 1 (agregado) | 1 (EAC); **4** só sim. | 1 (teoria); 1 GFC PHIL | 1 |
| Dinâmica de tensão | ✘ ($E_k$ const.) | ✘ (PI só Simulink) | ~ (só sim.) | ✘ | ✘ |
| Laços internos na teoria | ✘ (EMT só valida) | ~ (PI saturado em $R(\beta)$) | ✘ na EAC; ✔ sim. | ✘ | ~ ($R_{\text{eq}}$) |
| Ordem completa | ✘ (2ª ordem/GFM) | ✘ (2ª ordem + modo) | ✔ só sim. | ✘ | ✘ |
| Rede | Indutiva sem perdas | $R+jX$ | Completa (sim.) | Indutiva | $R+jX$ |
| Limitador | Circular reativo / inserção ($\phi=\pi/2$) | CACRS (ângulo $\beta$) | CSA, VI-CL, HCL | Circular + $P_{\text{virt}}$ | Elíptico |
| Garantia formal | ✔ Energia (só reduzido) | ✘ | ✘ | ✘ | ✘ |
| ROA "verdadeira" | ✔ Variedade estável ($N=2$) | ✔ Numérica (1 GFM) | ✘ | ✘ | ✘ |
| Métrica de conservadorismo | Qualitativa (Fig. 4) | ✘ | ✘ | ✘ | ✘ |
| Código aberto | ✘ (*to be released*) | ✘ | ✔ `VSC_Lib` (MIT, s/ Kundur) | ✘ | ✘ |

**Fronteira do estado da arte `[DERIVADO]`:** o único certificado formal em nível de rede com saturação (`2609.36978`) exige modelo de ângulo reduzido ($|E_k|$ constante, rede puramente indutiva, porta reativa $\phi=\pi/2$), ignora dissipação na estimativa de ROA e só foi validado em $N=2$. Nenhum dos cinco artigos combina simultaneamente $N \ge 3$ + dinâmica de tensão/laços internos + saturação combinada + métrica quantitativa de conservadorismo.

---

## 3. Ambiente e Reprodução (T3)

Detalhes completos em `README_AMBIENTE.md` e versões congeladas em `requirements.txt`.
- **Ferramentas locais verificadas:** Python `3.11.9` (venv isolado em `env/venv`), Git `2.49.0.windows.1`.
- **Ausentes localmente:** Julia, MATLAB/Simulink, compiladores C/C++ (`gcc`, `clang`, `cl`).
- **Pacotes Python fixados:** `numpy==2.4.6`, `scipy==1.17.1`, `matplotlib==3.11.2`, `cvxpy==1.9.4`, `clarabel==0.11.1`, `scs==3.3.2`, `sympy==1.14.0`, `pandas==3.1.2`, `pytest==9.2.0`.
- **Sanidade e suíte automatizada (`pytest tests -v`):** **15/15 testes passando** (ODE, SDP via Clarabel, SOS de brinquedo $x^4-2x^2+1$, reprodução de todos os números de `2609.36978`, decréscimo de energia, inclusão do conjunto certificado na ROA verdadeira, redes $N=2\dots 5$ radial/anel e interface de métricas).

---

## 4. Resultados dos Baselines (T4 e T5)

### 4.1 Baseline 1 — 1 GFM contra barramento infinito (`src/run_baseline1.py`)
Parâmetros da Tabela I de `2609.36978` com $X_g = X_{12} = 0{,}4\text{ pu}$ `[ASSUMIDO]` e falta trifásica ideal $P_e \equiv 0$ `[ASSUMIDO]`. Dados em `resultados/baseline1.json` e figura em `resultados/baseline1_1gfm.png`.

| Limitador | $\delta_0$ (°) | UEP dir. (°) | $E_{cr}$ | CCT verdadeiro (ms) | CCT energia (ms) | Razão CCT (en./verd.) | Salto crítico (°) |
|---|---|---|---|---|---|---|---|
| Sem limite (`none`) | 26,71 | 153,29 | 1,4127 | 168,22 | 157,37 | 93,6% | 126,58 |
| Circular (`circular`) | 26,71 | 96,38 | 0,2217 | 85,62 | 68,71 | 80,3% | 69,67 |
| Inserção (`insertion`) | 26,71 | 102,58 | 0,1784 | 86,80 | 63,52 | 73,2% | 75,87 |

- **Fenômeno reproduzido:** em `circular`, para $t_c = 0{,}9\cdot\text{CCT}$ ($77{,}1\text{ ms}$) o GFM ressincroniza para $26{,}71^\circ$ ($\omega \to -4\times 10^{-7}$); para $t_c = 1{,}1\cdot\text{CCT}$ ($94{,}2\text{ ms}$) perde sincronismo ($\delta \to 7858^\circ$, $\omega \to 28{,}2\text{ rad/s}$). Observação `[DERIVADO]`: o `satSEP` de `2403.05236` não ocorre no limitador circular puramente reativo ($\phi=\pi/2$) de `2609.36978`.
- **Conservadorismo (circular, janela $|\omega| \le 60\text{ rad/s}$, $\delta \in [\delta_0-2\pi, \delta_0+2\pi]$):** área energia $= 18{,}15$, área ROA verdadeira $= 131{,}99$ $\Rightarrow$ **razão = 13,75%**, com **0 violações** (conjunto certificado estritamente contido na ROA verdadeira).
- **Bug detectado e corrigido durante T4:** a primeira versão de `in_true_roa` interpolava a variedade estável ordenada por $\delta$, o que falhava porque a variedade estável de $u_R$ forma um laço em torno do SEP (curva multivalorada em $\delta$). Corrigido em `src/gfm_core.py` (classificação direta por simulação + ramos paramétricos sem `argsort`).

### 4.2 Baseline 2 — 2 GFMs em série, caso de arXiv:2609.36978 (`src/run_baseline2.py`)
Dados em `resultados/baseline2.json` e figura em `resultados/baseline2_2gfm.png`.

**Comparação direta com valores publicados em `2609.36978` (modelo reduzido):**

| Grandeza | Artigo `[LIDO]` | Reproduzido | Erro relativo |
|---|---|---|---|
| $E_{cr}$ circular (p. 7) | 0,16094 | 0,1609404 | $2{,}4 \times 10^{-6}$ |
| $E_{cr}$ inserção (p. 7) | 0,07583 | 0,0758326 | $3{,}4 \times 10^{-5}$ |
| Salto crítico circular (Tab. II) | 60,98° | 61,008° | $4{,}5 \times 10^{-4}$ |
| Salto crítico inserção (Tab. II) | 52,53° | 52,557° | $5{,}1 \times 10^{-4}$ |
| $\delta$ após salto de 55° (p. 7) | 90,40° | 90,372° | $3{,}1 \times 10^{-4}$ |
| $E/E_{cr}$ em B2 circular (estado do artigo: $50{,}07^\circ$, $9{,}99\text{ rad/s}$) | 1,203 | 1,2021 | $7{,}3 \times 10^{-4}$ |

**Divergências documentadas nos estados pós-falta (modelo reduzido $P_e\equiv 0$ vs. EMT do artigo, p. 9):**

| Caso | $T_{cl}$ (ms) | $\delta_{cl}$ art. / meu (erro) | $\omega_{\delta,cl}$ art. / meu (erro) | $E/E_{cr}$ (meu) | Na energia / Na ROA verd. |
|---|---|---|---|---|---|
| Circular B1 | 26,5 | 40,23° / 40,21° (0,05%) | 5,71 / 6,24 rad/s (**9,2%**) | 0,409 | Sim / Sim |
| Circular B2 | 46,8 | 50,07° / 49,98° (0,18%) | 9,99 / 10,49 rad/s (**5,0%**) | 1,300 | Não / **Sim** (ilustra conservadorismo!) |
| Inserção B1 | 26,2 | 40,10° / 40,11° (0,01%) | 5,29 / 6,17 rad/s (**16,7%**) | 0,849 | Sim / Sim |
| Inserção B2 | 46,4 | 49,77° / 49,74° (0,06%) | 9,49 / 10,41 rad/s (**9,7%**) | 2,601 | Não / Não |

- **Causa da divergência de $\omega_{\delta,cl}$ (5%–17%) `[DERIVADO]`:** durante a falta trifásica, o modelo reduzido assume $P_e \equiv 0$, enquanto o EMT de `2609.36978` possui resistência de filtro/transformador e transientes eletromagnéticos que dissipam energia e reduzem a aceleração em frequência. Os parâmetros **não** foram ajustados para forçar casamento.
- **CCTs em $N=2$ (falta $P_e\equiv 0$):** circular `49,01 ms` (energia `41,24 ms`, 84,1%); inserção `37,14 ms` (energia `28,44 ms`, 76,6%); sem limite `91,67 ms` (energia `83,68 ms`, 91,3%).
- **Decréscimo da energia (salto 40°):** $\max \Delta E = 4{,}2\times 10^{-20}$ (monótona decrescente até precisão de máquina); resíduo do balanço de energia $(E_0 - E) - \int D_\delta \omega_\delta^2 dt$ relativo a $E_0$: $9{,}0\times 10^{-6}$ (circular) e $7{,}5\times 10^{-6}$ (inserção), compatível com o limite EMT do artigo ($\le 3{,}50\%$ e $2{,}04\%$).
- **Métrica de conservadorismo ($N=2$, $|\omega_\delta| \le 60\text{ rad/s}$):**
  - `circular (H=1, Dp=10)`: **20,66%** (`20,47 / 99,08`). Varia fortemente com o amortecimento: **37,07%** em $D_p=5$ vs. **10,00%** em $D_p=20$ (quanto maior $D_p$, mais a função de energia clássica desperdiça a margem de dissipação).
  - `insertion (H=1, Dp=10)`: **16,28%** (`11,06 / 67,94`).
  - `none (H=1, Dp=10)`: **31,76%** (`87,92 / 276,85`).
  - Ao longo de $\omega_\delta = 0$, a razão de margem angular é `1,0` (no modelo reduzido o conjunto de energia alcança exatamente o UEP em $\omega=0$; note que no EMT do artigo o salto crítico real $60{,}55^\circ < 60{,}98^\circ$ fica $0{,}7\%$ abaixo — evidência direta de que o certificado reduzido pode ser **ligeiramente não-conservador** frente à dinâmica de ordem completa).

---

## 5. Infraestrutura para a Fase Futura (T6)

- **`src/network.py`:** implementa `GFMNetwork` (rede arbitrária $N$ Kron-reduzida, $U_{\text{eff}}$ via minimização convexa L-BFGS-B, $P_e = \nabla_\theta U_{\text{eff}}$, busca de equilíbrio, autovalores projetados no complemento ortogonal do modo uniforme, busca heurística de UEPs tipo 1) e gerador `make_network(N, topology, ...)` para topologias `radial`, `star` e `ring` com $N = 2\dots 5$. Testado em `pytest` para $N=2$ (bate com `SeriesChain` em $<10^{-5}$) e $N=3, 4, 5$ (`radial` e `ring`).
- **`src/metrics.py`:** expõe `roa_true(model, N)`, `cct(model, fault)`, `conservatism(cert_contains, true_contains, points)` e `conservatism_reduced(model, wcap)`.
- **Esboço Kundur 2 áreas (`notas/esboco_kundur_vsclib.md`):** viável em Python no **Nível 1** (Kron $N=4$ imediato) e **Nível 2** (fasorial dinâmico em $dq$ com tensão + laços internos, ~60 EDOs via `Radau`/`BDF`, dispensando Simulink). Não recomendável replicar EMT chaveado de `VSC_Lib` sem licença MATLAB/Simulink.

---

## 6. Riscos e Perguntas Abertas

1. **Custo computacional da ROA "verdadeira" para $N \ge 3$ (medido):** uma única trajetória de $2\text{ s}$ em `GFMNetwork(N=3)` com `solve_ivp(rtol=1e-5)` levou **$3{,}42\text{ s}$** (`824` chamadas a `L-BFGS-B`), implicando ~57 min para 1.000 amostras Monte Carlo. *Mitigação:* trocar `L-BFGS-B` por Newton-Raphson analítico com warm-start no solver KCL (ou vetorizar por lote), reduzindo o custo em $\sim 10\text{–}50\times$ antes de rodar estudos em $N \ge 3$.
2. **Escalabilidade de SOS para ordem completa:** um GFM de ordem completa em $dq$ (ângulo, frequência, tensão + PI tensão/corrente) tem 6–8 estados por conversor; para $N=3$ são 18–24 estados, **intratável** para SOS polinomial direto em `cvxpy`/`Clarabel` (a matriz de Gram cresce combinatorialmente). SOS só é viável em submodelos reduzidos (2–6 estados, ex.: 1–2 GFMs com dinâmica de tensão) ou com decomposição composicional (passividade / dissipatividade por subsistema).
3. **Não-suavidade do limitador:** a saturação `min(dV/X0, Imax)` é contínua mas não diferenciável ($C^0$, piecewise smooth). Para SOS exige relaxação por setor (S-procedure) ou decomposição por modos ($2^N$ combinações de saturação); para Lyapunov neural exige ativação suave ou verificação híbrida por região.
4. **Parâmetros ausentes nas fontes:** o modelo EMT completo de `2609.36978` ainda não foi publicado (`to be released`), e os dados de linhas do caso Kundur de `2405.06103` remetem ao livro de Kundur (1994). Para validar ordem completa em Python, teremos de declarar explicitamente os ganhos internos (ex.: usando Tabela 5 de `2405.06103` + parâmetros padrão Kundur 1994).
5. **Unidade de $D_p=10$ em `2609.36978`:** o artigo não declara a unidade explícita, mas a reprodução exata de $E/E_{cr}=1{,}2021$ vs. $1{,}203$ confirma $M_i = 2H/\omega_0$, $D_i = D_p/\omega_0$ em rad/s.

---

## 7. Proposta de 3 Experimentos Iniciais para a Fase de Solução

*(Apenas propostos — nenhum executado antes da sua confirmação.)*

### Experimento 1 — Certificado com termo cruzado (Lure / SOS por setor) incorporando dissipação em $N=2$ e $N=3$ (modelo reduzido)
- **Hipótese:** a função de energia clássica de `2609.36978` desperdiça 63%–90% da área da ROA por ignorar o termo $D\omega$; um candidato de Lyapunov com termo cruzado $V = E + \varepsilon\,\psi(\theta)^\top \omega$ (ou SOS com S-procedure nos setores linear/saturado) certifica fração muito maior da ROA mantendo validade em todas as combinações de saturação.
- **Critério de sucesso:** aumentar a razão de conservadorismo em $N=2$ (circular, $D_p=10$) de **20,7% para $\ge 45\%$** (e em $D_p=20$ de 10% para $\ge 30\%$) com **0 violações** contra a ROA verdadeira, e estender para $N=3$ (radial e anel) com $2^3=8$ modos de saturação.
- **Critério de descarte:** se a relaxação por setor gerar SDP inviável ou ganho $< 5$ pontos percentuais sobre a energia clássica em $N=2$.

### Experimento 2 — Extensão para dinâmica de tensão e laço interno ($|E_k|$ variável + PI/filtro) com certificado composicional (dissipatividade / Lyapunov-ISS)
- **Hipótese:** modelar 1 GFM e depois $N=2, 3$ GFMs com dinâmica de tensão ($q$–$V$ droop + filtro de 1ª ordem + limitador circular/VI-CL) em Python (`Radau`) e construir uma função de Lyapunov composta $V = V_{\text{ângulo}} + \alpha V_{\text{tensão/interno}}$ via condição de ganho pequeno / passividade, capturando o efeito não-conservador visto no EMT de `2609.36978` ($60{,}55^\circ < 60{,}98^\circ$).
- **Critério de sucesso:** reproduzir a redução de estabilidade causada pela dinâmica de tensão/laços internos em $N=2$ (CCT/salto crítico menor que no reduzido) e obter certificado formal com **0 violações** no modelo estendido (com razão de conservadorismo $\ge 25\%$ em $N=2$ e escalável a $N=3$).
- **Critério de descarte:** se o acoplamento $P$–$V$ sob saturação violar monotonicidade/passividade local a ponto de exigir $\alpha$ degenerado (ROA certificada $< 5\%$ da verdadeira).

### Experimento 3 — Lyapunov neural com verificação formal (bound propagation / SMT) para $N=2$ com tensão e $N=3$ saturado
- **Hipótese:** quando SOS polinomial não escala (ordem completa ou $N \ge 3$ com $2^N$ modos), treinar uma função de Lyapunov neural estruturada ($V_\theta(x) = \|x-x^*\|_P^2 + \text{NN}(x)$) sobre trajetórias rápidas e certificá-la formalmente via linear bound propagation (inspirado em `2511.06341` / `2605.07757`) em caixas particionadas por região de saturação.
- **Critério de sucesso:** certificar volume $\ge 1{,}5\times$ o do certificado energético clássico em $N=2$ (com dinâmica de tensão) ou $N=3$ (reduzido), com tempo de verificação $< 5\text{ min}$ em CPU local e **0 contraexemplos** na verificação formal.
- **Critério de descarte:** se o bound propagation em CPU exigir partições exponenciais que ultrapassem 15 min sem certificar sequer $10\%$ da ROA em $N=2$.

---

## 8. Parada Obrigatória
Preparação (T1–T7) concluída. **Aguardando sua confirmação** para escolher por qual experimento (ou combinação) iniciar a fase de solução.
