# Resumo Executivo em Português — Consolidação Científica (Experimentos 1, 2 e Mini-Etapa 2.5)

## 1. Visão Geral da Contribuição
Este repositório consolida a solução teórica e computacional do **Problema A** (*estabilidade transitória de grandes sinais em redes com $N$ conversores grid-forming sob limitação de corrente*), fechando quatro lacunas explícitas da literatura de 2021–2026 (`arXiv:2609.36978`, `2403.05236`, `2405.06103`, `2106.13555`, `2511.15286`):

1. **Identidade de gradiente acoplado ângulo–tensão sob todas as $2^N$ saturações (Teorema 1 / 2A.1 `[PROVADO]`):** usando o Teorema do Envelope de Danskin, provamos que o potencial efetivo de rede $U_{\text{eff}}(\theta, E)$ é globalmente $C^1$ (sem quinas de primeira ordem, inclusive na degenerescência de saturação total) e satisfaz simultaneamente $\partial U_{\text{eff}}/\partial\theta_k = P_{e,k}$ e $E_k\,\partial U_{\text{eff}}/\partial E_k = Q_{e,k}$. Isso gera o potencial de Bregman/logarítmico $W_{\text{tot}}(\theta, E)$ (Proposição 1 / 2A.2), que cancela algebricamente a reciprocidade $P$–$V$ de Maxwell e regula a tensão interna $E_k \to 0^+$ mesmo com todos os conversores saturados.
2. **Lyapunov estrito $C^1$ modulado por momento amortecido (Teoremas 2 e 3):** via projeção ponderada pelo amortecimento $\Pi_D$ e invariante $z = c^\top(D(\theta-\theta_0)+M\omega)$ (cuja derivada $\dot z = -c^\top g_\theta$ independe de $\omega$ mesmo para $M, D$ heterogêneos e $E(t)$ dinâmico), construímos $V = V_0\phi(z)$.
   - No modelo reduzido ($N=2$ circular), a prova formal por aritmética intervalar eleva a área certificada de **20,66% para 45,12%** em $D_p=10$ (superando até SOS polinomial grau 6 = **38,51%** e certificando formalmente o caso pós-falta B2 de Zhou & Gu!) e de **10,00% para 56,47%** (**5,65×**) em $D_p=20$, com **0 violações**.
   - No Nível 2A (tensão dinâmica $q$–$V$ droop), demonstramos que modelos reduzidos sofrem **4,0%–20,7% de falsos positivos** e que o ISS desacoplado quebra estruturalmente em $n_q > 0{,}124$; já nosso $V_{\text{2A}}$ certifica sincronismo + corredor de tensão $[E_{\min}, E_{\max}]$ em todos os regimes (inclusive $n_q = 0{,}20$) com **0 violações** (37,0% no corte $(\delta,\omega)$ e 27,5% em $(\delta, E)$ em $D_p=10$).
3. **Perturbação singular com norma de dissipação intrínseca + peso $\tau_i$-adaptativo (Teorema 5 e Proposição 2 — Mini-Etapa 2.5 `[PROVADO]`):** no Nível 2B (laço interno de corrente em $dq$, $5N$ estados), a norma intrínseca $\psi_s = \sqrt{-\dot V_s|_{\text{nom}}}$ eleva o limiar local provado $\tau_{i,\text{loc}}^{\max}$ para **67%–82% do limite físico exato de Hopf** (15×–148× mais afiado que ISS euclidiano). Resolver exatamente o intervalo aberto $(\theta_{c,\min}(\tau_i), \theta_{c,\max}(\tau_i))$ com $\theta_{c,\min}(\tau_i) = \frac{\tilde\beta_1^2}{4}\tau_i + O(\tau_i^2)$ **eliminou completamente o paradoxo do CCT em $t_c^+$** de forma 100% analítica (sem rede neural):
   - $N=2$ ($D_p=10$): `0,87` $\to$ **`38,06 ms`** (**43,7×**) em $\tau_i=0{,}5\text{ ms}$; `3,50` $\to$ **`32,81 ms`** (**9,4×**) em $\tau_i=2{,}0\text{ ms}$; `5,25` $\to$ **`25,81 ms`** (**4,9×**) em $\tau_i=5{,}0\text{ ms}$.
   - $N=2$ ($D_p=20$): `19,25` $\to$ **`48,56 ms`** ($\tau_i=0{,}5\text{ ms}$); `20,56` $\to$ **`48,12 ms`** ($\tau_i=2{,}0\text{ ms}$); `6,12` $\to$ **`39,81 ms`** ($\tau_i=5{,}0\text{ ms}$); `11,81` $\to$ **`32,38 ms`** ($\tau_i=10{,}0\text{ ms}$).
   - $N=3$ radial/anel ($\tau_i=2{,}0\text{ ms}$): saltos de **2,6× a 12,2×** no CCT 2B (`3,94 -> 39,81 ms` rad. circ., `2,62 -> 31,94 ms` rad. ins., `18,37 -> 48,12 ms` anel circ., `12,25 -> 46,38 ms` anel ins.) com **0/25 violações *whitened*** em cada rede.
   - **Kundur $N=4$** (`2405.06103` Tab. 5, $\tau_i=2{,}0\text{ ms}$): CCT 2B saltou de `127,12` para **`216,84 ms`** (**95,2% do CCT 2A** = `227,81 ms`, $\tau_{i,\text{loc}}^{\max} = 22{,}96\text{ ms}$ = 78,3% do Hopf, $E_k(t) \in [0{,}947;\, 1{,}002]\text{ pu}$ pós-falta e **0/55 violações *whitened***).
4. **Solver KCL Newton semissuave (`src/network.py`):** aceleração medida de **20,4× ($N=3$)**, **37,6× ($N=4$)** e **44,3× ($N=5$)** frente ao L-BFGS-B com erro $\le 5{,}7\times 10^{-14}$.

---

## 2. Mapa de Arquivos para Submissão e Reprodução
- **Manuscrito IEEE (LaTeX, inglês):** [artigo/manuscript_ieee.tex](manuscript_ieee.tex)
- **Bibliografia 100% verificada (20 referências):** [artigo/referencias.bib](referencias.bib)
- **5 Figuras padrão IEEE (`.pdf` vetorial + `.png` 300 dpi):**
  - `artigo/figuras/fig1_reduced_angle_n2.pdf`
  - `artigo/figuras/fig2_false_positives.pdf`
  - `artigo/figuras/fig3_coupled_voltage_2a.pdf`
  - `artigo/figuras/fig4_level2b_adaptive_hopf.pdf`
  - `artigo/figuras/fig5_scaling_n3_kundur.pdf`
- **Reprodutibilidade e Auditoria:** `reproduzir_resultados.py` (`--quick` / `--full`), `src/make_paper_figures.py`, `src/audit_paper.py` e `README.md`.

---

## 3. Como Compilar o PDF do Artigo
Não há distribuição TeX (`pdflatex`/`tectonic`) instalada localmente nesta máquina Windows; toda a integridade sintática, `\label`/`\ref`, `\cite`/`referencias.bib`, caminhos de figuras e consistência numérica contra `resultados/*.json` foi auditada automaticamente por `src/audit_paper.py` (**0 erros**).

Para gerar `manuscript_ieee.pdf`:
1. **Via Overleaf (mais rápido):** crie um projeto em branco no Overleaf e faça upload da pasta `artigo/` (`manuscript_ieee.tex`, `referencias.bib` e `figuras/*.pdf`), compilando com `pdfLaTeX`.
2. **Localmente (MiKTeX / TeX Live):**
   ```bash
   cd artigo
   pdflatex manuscript_ieee.tex
   bibtex manuscript_ieee
   pdflatex manuscript_ieee.tex
   pdflatex manuscript_ieee.tex
   ```

