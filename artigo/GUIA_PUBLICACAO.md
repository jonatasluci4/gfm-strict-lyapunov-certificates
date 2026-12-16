# Guia Prático de Publicação — arXiv e Periódicos *IEEE Transactions*

**Manuscrito:** *Strict Coupled Angle--Voltage--Current-Loop Lyapunov Certificates for Grid-Forming Converter Networks Under Current Limiting*  
**Status atual do pacote:**
- PDF compilado e auditado visualmente página a página: `artigo/manuscript_ieee.pdf` (**10 páginas**, formato `\documentclass[journal]{IEEEtran}`, autoria/ORCID/nota de IA preenchidos, **0 fontes Type 3** em todo o PDF e nas 5 figuras, **0 erros de compilação**, **0 *overfull hbox***, **0 referências/citações indefinidas**, 24/24 números conferidos contra `resultados/*.json` via `src/audit_paper.py`).
- Bibliografia pré-compilada (exigida pelo arXiv): `artigo/manuscript_ieee.bbl` (20 referências verificadas, 0 erros BibTeX).
- Pacote autossuficiente para upload direto (arXiv / Overleaf): `artigo/pacote_arxiv.zip` (espelhado em `artigo/pacote_arxiv/`).

---

## 1. Checklist Obrigatório Pré-Submissão (Antes de Apertar "Submit")

### 1.1. Campos de Autoria e Metadados em `artigo/manuscript_ieee.tex`

Os dados principais do autor já foram preenchidos nas linhas 32--34 de `artigo/manuscript_ieee.tex` e a nota de transparência sobre IA (Política IEEE PSPB 8.2.1.B.10) já foi inserida na seção `\section*{Acknowledgment}` (p. 10), mantendo o manuscrito em **exatamente 10 páginas**:

- [x] **Nome completo do autor:** `Jônatas Felipe Queiroz Lopez` (sem grau de membro IEEE).
- [x] **Afiliação institucional e e-mail:** `Federal Institute of Education, Science and Technology of Bahia (IFBA), Salvador Campus, Salvador, BA, Brazil` (`jonatas.bazinga@gmail.com`).
- [x] **ORCID vinculado:** `0009-0007-9621-9881` (<https://orcid.org/0009-0007-9621-9881>).
- [x] **Financiamento:** declarado como sem financiamento externo (`This work received no external funding.`).
- [x] **Nota de transparência IEEE sobre IA:** incluída em `\section*{Acknowledgment}` (ver Seção 1.2).
- [x] **Link real do repositório público (GitHub + DOI do Zenodo):** já inseridos na linha 34 (`https://doi.org/10.5281/zenodo.25269984` e `https://github.com/jonatasluci4/gfm-strict-lyapunov-certificates`; Concept DOI: `10.5281/zenodo.25269983`).
- [ ] **Conferência humana integral:** confirmar pessoalmente todas as demonstrações matemáticas (Teoremas 1--5, Proposições 1--2, Lema 1), o código em `src/` e os resultados em `resultados/` antes da submissão.
- [ ] **Recompilação e re-auditoria caso edite o link do repositório:**
  ```powershell
  Push-Location artigo
  ..\env\tools\tectonic\tectonic.exe -X compile manuscript_ieee.tex --keep-intermediates --keep-logs
  Pop-Location
  .\env\venv\Scripts\python.exe src\audit_paper.py
  ```
  *(Atenção: verifique se o PDF permanece em **exatamente 10 páginas** caso o alvo inicial seja TPWRS ou TEC; ver Seção 3.)*

---

### 1.2. Ética, Autoria e Política Oficial da IEEE sobre Uso de IA

Segundo o **IEEE Publication Services and Products Board (PSPB) Operations Manual (Seção 8.2.1.B.10)** e as diretrizes oficiais do **IEEE Author Center** (<https://journals.ieeeauthorcenter.ieee.org/become-an-ieee-journal-author/publishing-ethics/guidelines-and-policies/submission-and-peer-review-policies/>):

1. **IA não pode ser coautora:** sistemas de inteligência artificial não atendem aos critérios éticos e legais de autoria e **jamais** podem ser listados como autores.
2. **Responsabilidade 100% humana:** os autores humanos assumem responsabilidade integral pela correção matemática, integridade dos dados, originalidade, citações e código submetido.
3. **Divulgação obrigatória na seção *Acknowledgments* (ou nota de rodapé inicial):** sempre que ferramentas de IA generativa (LLMs/agentes de código) forem utilizadas para auxiliar na redação de texto, geração de código ou produção de figuras, a IEEE exige transparência declarando:
   - o **nome e a versão** do sistema de IA utilizado;
   - as **seções ou artefatos específicos** em que houve assistência;
   - uma breve explicação da **extensão/nível de uso**.
   *(Uso estritamente limitado a correção ortográfica/gramatical é considerado prática padrão fora do escopo estrito de divulgação obrigatória, embora a IEEE ainda recomende transparência.)*

#### Texto Pronto para a Seção `Acknowledgment` (em Inglês — Adapte Nome/Versão da Ferramenta)

Insira antes de `\bibliographystyle{IEEEtran}` em `artigo/manuscript_ieee.tex` (ou na nota `\thanks{...}` caso queira economizar espaço vertical para preservar o limite de 10 páginas):

```latex
\section*{Acknowledgment}
The authors acknowledge the use of [Name and Version of AI Assistant, e.g., Google Gemini / Antigravity coding assistant] to assist with Python code implementation, automated testing, LaTeX formatting, and language editing across Sections~I--VII. All mathematical formulations, proofs, modeling assumptions, numerical verifications, and scientific conclusions were independently reviewed, verified, and validated by the human authors, who take full responsibility for the accuracy and integrity of the manuscript and companion code.
```

---

### 1.3. Validação Técnica do PDF Antes do Upload (IEEE PDF Checker / PDF eXpress)

- **Para periódicos IEEE (*Transactions*, como TPWRS, TCNS, TEC):** utilize o **IEEE PDF Checker** (<https://ieee-pdfchecker.org/>) ou as ferramentas integradas do **IEEE Author Center** (<https://journals.ieeeauthorcenter.ieee.org/>), que verificam incorporação de fontes (*font embedding*), conformidade com IEEE Xplore, ausência de links quebrados e margens oficiais.
- **Status de fontes (Type 3 já resolvido!):** `src/make_paper_figures.py` já foi atualizado com `pdf.fonttype = 42` e `ps.fonttype = 42`, todas as 5 figuras (`artigo/figuras/fig1..fig5.pdf`) foram regeneradas em TrueType (`CIDFontType2`/`Type0`), e a auditoria interna de `artigo/manuscript_ieee.pdf` confirmou **0 fontes Type 3** (somente `Type1`, `Type0` e `CIDFontType2` incorporadas), pronto para o **IEEE PDF Checker**.
- **Para conferências IEEE (ex.: CDC, PESGM):** utilize o **IEEE PDF eXpress** (<https://ieee-pdf-express.org/>) seguindo estes passos:
  1. Obtenha o **Conference ID** (código oficial divulgado na carta de aceite / site da conferência).
  2. Crie ou acesse sua conta em <https://ieee-pdf-express.org/> informando o Conference ID.
  3. Faça upload do `manuscript_ieee.pdf` (para checagem) ou do pacote-fonte (para conversão).
  4. Aguarde o e-mail de aprovação (*Passed*) e submeta o PDF aprovado no portal da conferência (PaperPlaza, EDAS, CMT, etc.). **O PDF eXpress apenas valida o arquivo — ele não realiza a submissão.**

---

## 2. Estratégia de Publicação em Duas Etapas (Código + Preprint + Periódico)

A prática recomendada em sistemas de potência e controle modernos é **publicar o código reproduzível + preprint no arXiv antes (ou simultaneamente) à submissão ao periódico IEEE**.

### 2.1. Etapa A — Publicação do Código Reproduzível (GitHub + Zenodo DOI)

Um DOI permanente do código aumenta fortemente a credibilidade frente a revisores da IEEE (especialmente porque o artigo de referência `zhou2026energy` não liberou código).

1. **Prepare um repositório limpo no GitHub:**
   - Inclua apenas os arquivos necessários à reprodução: `src/`, `tests/`, `resultados/`, `artigo/manuscript_ieee.tex`, `artigo/referencias.bib`, `artigo/figuras/`, um `requirements.txt` (gerado com `.\env\venv\Scripts\pip.exe freeze > requirements.txt`) e um `README.md` com comandos exatos para rodar `pytest`, os scripts dos Experimentos 1, 2 e 2.5, e `src/audit_paper.py`.
   - **NÃO faça commit** de `env/` (ambiente virtual e `tectonic.exe`), `fontes/` (PDFs protegidos por direitos autorais de terceiros!), caches `__pycache__/` ou arquivos temporários `.aux`/`.log`. Configure um `.gitignore` cobrindo `env/`, `fontes/`, `*.aux`, `*.log`, `*.out`, `__pycache__/`.
2. **Escolha uma licença de código aberto:**
   - **MIT** (máxima adoção acadêmica e industrial) ou **BSD-3-Clause** (padrão frequente em projetos universitários de controle/potência). Adicione o arquivo `LICENSE` na raiz do repositório.
3. **Conecte o GitHub ao Zenodo para gerar um DOI permanente:**
   - Crie uma conta em <https://zenodo.org/> vinculada à sua conta do GitHub.
   - Em **Zenodo → GitHub → Repositories**, ative o repositório do projeto.
   - No GitHub, crie uma **Release oficial** com tag `v1.0.0` (título ex.: `v1.0.0 — Reproducible Code & Datasets for Strict Coupled GFM Lyapunov Certificates`).
   - O Zenodo arquivará automaticamente o snapshot da release e gerará um **DOI citável** (ex.: `10.5281/zenodo.XXXXXXX`) e um *badge* para o `README.md`.
4. **Atualize o manuscrito:** insira a URL do GitHub e o DOI do Zenodo no `\thanks{...}` de `artigo/manuscript_ieee.tex` antes da submissão ao arXiv/IEEE.

---

### 2.2. Etapa B — Preprint no arXiv (`eess.SY`, cross-list `math.OC`)

A **política oficial da IEEE** (<https://journals.ieeeauthorcenter.ieee.org/become-an-ieee-journal-author/publishing-ethics/guidelines-and-policies/post-publication-policies/#preprint>) confirma que **postar um preprint no arXiv (ou TechRxiv) NÃO configura publicação prévia** e é totalmente permitido antes ou durante a revisão por pares.

#### Passo a Passo no arXiv
1. **Conta e Endosso (*Endorsement*):**
   - Crie sua conta em <https://arxiv.org/> usando preferencialmente seu **e-mail institucional acadêmico** (domínios universitários frequentemente concedem endosso automático).
   - Se for sua primeira submissão em `eess.SY`, o arXiv pode solicitar um **endorsement** (<https://info.arxiv.org/help/endorsement>): o portal gera um código único que deve ser enviado a um pesquisador já habilitado em `eess.SY` (orientador, coautor ou colega da área) para aprovação em 1 clique.
2. **Categorias recomendadas:**
   - **Primária:** `eess.SY` (*Systems and Control* — mesma categoria de `zhou2026energy`, `kkuni2021effects` e `kim2025asymmetrical`).
   - **Secundária (*cross-list*):** `math.OC` (*Optimization and Control*) — amplia visibilidade na comunidade de otimização/Lyapunov/SOS.
3. **Upload do pacote-fonte (`artigo/pacote_arxiv.zip`):**
   - **Regra crítica do arXiv (<https://info.arxiv.org/help/submit_tex>):** o arXiv rejeita PDFs gerados a partir de LaTeX e **não executa BibTeX automaticamente**. Por isso, `manuscript_ieee.tex` já inclui `\ifdefined\pdftexversion\pdfoutput=1\fi` na linha 2 (forçando `pdflatex` no arXiv sem quebrar o compilador local Tectonic) e nosso `artigo/pacote_arxiv.zip` já contém **exatamente** o conjunto exigido e testado:
     - `manuscript_ieee.tex`
     - `manuscript_ieee.bbl` (mesmo nome-base do `.tex`, pré-compilado com 0 erros!)
     - `referencias.bib`
     - `figuras/fig1_reduced_angle_n2.pdf` ... `figuras/fig5_scaling_n3_kundur.pdf`
     - Nenhum arquivo lixo (`.aux`, `.log`, `.out`, `.pdf` do manuscrito).
   - *(Lembrete: após preencher nomes/afiliações/DOI em `manuscript_ieee.tex`, recompile e gere novamente `pacote_arxiv.zip` com o `.bbl` atualizado.)*
   - Utilize o **preview do arXiv** para conferir todas as 10 páginas antes de clicar em *Submit Article* (garantindo ausência de `[?]` ou figuras deslocadas).
4. **Escolha da licença (<https://info.arxiv.org/help/license>):**
   - **Recomendada para submissão futura à IEEE:** *arXiv.org perpetual, non-exclusive license* (padrão do arXiv; compatível sem atrito com transferência de direitos autorais da assinatura tradicional IEEE).
   - Alternativa: **CC BY 4.0** (preferida caso planeje publicar em Open Access sob CC BY; verifique compatibilidade com o contrato de copyright do periódico escolhido).
5. **Aviso obrigatório da IEEE ao submeter o preprint para revisão:**
   - Assim que submeter o artigo a um periódico IEEE, atualize os metadados/nota de capa da versão no arXiv com a declaração oficial da IEEE (<https://journals.ieeeauthorcenter.ieee.org/become-an-ieee-journal-author/publishing-ethics/guidelines-and-policies/submission-and-peer-review-policies/>):
     > *"This work has been submitted to the IEEE for possible publication. Copyright may be transferred without notice, after which this version may no longer be accessible."*
   - Após o aceite final pela IEEE, atualize o arXiv com o aviso oficial de copyright da IEEE e o link DOI para a versão publicada no IEEE Xplore.

---

## 3. Escolha do Periódico ou Conferência Alvo (Tabela Comparativa Verificada)

Nosso PDF compilado (`artigo/manuscript_ieee.pdf`) tem **exatamente 10 páginas** no formato oficial `\documentclass[journal]{IEEEtran}`. A tabela abaixo compara os quatro alvos mais aderentes ao escopo do manuscrito, usando exclusivamente diretrizes verificadas nos portais oficiais:

| Veículo Alvo | Sociedade / Escopo | Limite de Páginas (Submissão Inicial) | Limite Final & *Overlength Page Charges* | Modelo de Taxas (Tradicional vs. Open Access) | Adequação do Nosso PDF (**10 pp.**) | Link Oficial Verificado |
| :--- | :--- | :--- | :--- | :--- | :--- | :--- |
| **1. *IEEE Transactions on Power Systems* (TPWRS)** *(Alvo #1 — Sistemas de Potência)* | IEEE PES. Principal periódico mundial em estabilidade transitória de redes de potência e conversores GFM (`rokrok2022transient`, `fan2022equivalent`, `li2025synchronization`). | **10 páginas (rígido)** — submissões iniciais >10 pp. são devolvidas sem revisão (*desk return*). Revisões (R&R) podem exceder 10 pp. | Orçamento final de **12 páginas** (submissões a partir de jan./2024); **USD 250/página** obrigatórios a partir da 13ª página. | **Híbrido:** assinatura tradicional tem **USD 0** de taxa dentro das 12 pp.; Open Access opcional mediante APC oficial vigente. | **Encaixe exato (10/10 pp.)!** Atenção ao adicionar nomes/afiliações para não virar 11 pp. | [IEEE PES Author Info](https://ieee-pes.org/publications/information-for-authors) |
| **2. *IEEE Transactions on Control of Network Systems* (TCNS)** *(Alvo #1 — Controle Teórico de Redes)* | IEEE CSS. Ideal para contribuições teóricas em controle de redes, Lyapunov estrito, análise não-suave (Clarke/Danskin) e perturbação singular em redes de energia. | **Até 12 páginas** (formato `IEEEtran` 10 pt, 2 colunas, revisão *single-anonymous*). | **10 páginas gratuitas**; **USD 125/página** obrigatórios para cada página adicional além da 10ª (confirmar no portal CSS/Author Portal no aceite). | **Híbrido:** assinatura tradicional **USD 0** até 10 pp.; Open Access opcional (APC oficial; isenções/descontos disponíveis para países elegíveis). | **Encaixe exato no limite gratuito (10/10 pp.) e margem até 12 pp.** na submissão inicial (atenção: pp. 11--12 pagam USD 125/página no aceite). | [IEEE CSS Authors](https://ieeecss.org/) |
| **3. *IEEE Transactions on Energy Conversion* (TEC)** *(Alvo #2 — Conversores & Dinâmica GFM)* | IEEE PES. Mesmo periódico onde publicaram `arjomandi2025modeling` (2025) e `baeckeland2025large` (2025) sobre estabilidade de grandes sinais de GFM sob limitação de corrente. | **10 páginas (rígido)** — devolução imediata sem revisão se >10 pp. Revisões podem exceder 10 pp. | Orçamento final de **12 páginas** (submissões $\ge$ jan./2024); **USD 250/página** obrigatórios além da 12ª página. | **Híbrido:** assinatura tradicional **USD 0** dentro das 12 pp.; Open Access opcional mediante APC oficial vigente. | **Encaixe exato (10/10 pp.)!** Excelente afinidade temática com editores e revisores de GFM. | [IEEE PES Author Info](https://ieee-pes.org/publications/information-for-authors) |
| **4. Conferências de Ponta: PSCC ou IEEE CDC** *(Opção rápida)* | **PSCC** (*Power Systems Computation Conference*, publicada em edição especial da *Electric Power Systems Research*, como `avila2024impact`) ou **IEEE CDC** (controle teórico, IEEE CSS). | **CDC:** máx. **8 páginas** na submissão inicial (rejeição automática se >8 pp.). **PSCC:** conforme limite de edição vigente da EPSR/PSCC. | **CDC:** 6 pp. padrão + até 2 pp. extras (**~USD 200/página** para pp. 7--8, sujeito à edição anual). **PSCC:** formato periódico EPSR sem taxa de página extra tradicional de conferência. | Taxa de inscrição na conferência (e APC opcional se Open Access). | **CDC exigiria condensação** de 10 para 6--8 pp. (ex.: mover provas longas para o arXiv). | [IEEE CSS](https://ieeecss.org/) / [IEEE Open APCs](https://open.ieee.org/for-authors/article-processing-charges/) |

> **Nota sobre APCs de Open Access:** Os valores de *Article Processing Charge* (APC) para periódicos híbridos e totalmente Open Access da IEEE são atualizados anualmente e podem variar conforme afiliação institucional ou acordos transformativos (CAPES/universidades). Consulte sempre a tabela oficial atualizada antes de optar por Open Access:
> - **Tabela oficial de APCs da IEEE:** <https://open.ieee.org/for-authors/article-processing-charges/>
> - **Lista de periódicos híbridos IEEE:** <https://open.ieee.org/publications/hybrid-journals/>
> - Na modalidade tradicional por assinatura (*traditional subscription*), **não há APC** (custo USD 0 se o artigo permanecer dentro do limite gratuito de páginas).

### Recomendação Estratégica de Alvo
- **Se quiser publicar o pacote atual (Experimentos 1, 2 e 2.5) imediatamente:**
  - **TPWRS** (maior impacto em sistemas de potência) ou **TEC** (público exatamente focado em GFM + limitação de corrente) são excelentes opções — ambos aceitam nossos **10 páginas exatas** na submissão inicial.
  - **TCNS** é a melhor alternativa caso queira priorizar o rigor teórico de Lyapunov/Clarke/Saberi–Khalil (aceita até 12 páginas na submissão inicial sem *desk return*, embora páginas além da 10ª incidam em USD 125/página no aceite, e tem revisores mais focados em controle teórico do que em simulações EMT de circuito chaveado).
- **Se for executar o Experimento 3 antes da submissão ao periódico** (ex.: validação EMT / redes com perdas $R+jX$ / `satSEP`), publique **agora** o preprint atual (`v1`) no arXiv para marcar prioridade científica e submeta ao periódico após consolidar o Experimento 3 (`v2`).

---

## 4. Passo a Passo no IEEE Author Portal / ScholarOne + Modelos Prontos

### 4.1. Fluxo Completo de Submissão no Portal IEEE

1. **Acesso:** entre no **IEEE Author Portal** (<https://journals.ieeeauthorcenter.ieee.org/>) ou diretamente no ScholarOne / PaperPlaza do periódico selecionado (TPWRS/TEC via portal PES; TCNS via `css.paperplaza.net` / Author Portal).
2. **Tipo de manuscrito:** selecione **Transactions Paper** (TPWRS/TEC) ou **Regular Paper** (TCNS).
3. **Metadados:**
   - **Title:** `Strict Coupled Angle–Voltage–Current-Loop Lyapunov Certificates for Grid-Forming Converter Networks Under Current Limiting`
   - **Abstract:** copie o resumo exato de `manuscript_ieee.tex` (sem comandos LaTeX quebrados; substitua símbolos como `$\tau_i$` por Unicode `τ_i` ou texto legível no formulário web).
   - **Keywords / IEEE Taxonomy:** `Current limiting`, `Grid-forming converters`, `Lyapunov direct method`, `Region of attraction`, `Singular perturbation`, `Transient stability`, `Voltage droop`.
4. **Autores e ORCID:** cadastre todos os autores na ordem exata do PDF, vinculando o **ORCID obrigatório** de cada um e indicando o *Corresponding Author*.
5. **Declarações obrigatórias no formulário:**
   - Originalidade e não submissão simultânea em outro periódico.
   - Informação de preprint no arXiv (forneça o número `arXiv:XXXX.XXXXX` quando já publicado).
   - Declaração de uso de IA (coerente com o texto incluído em *Acknowledgment*).
   - Conflitos de interesse e financiamento.
6. **Upload de arquivos:**
   - Envie `manuscript_ieee.pdf` como *Main Document* (após validar no IEEE PDF Checker).
   - Quando solicitado para produção/revisão, envie o pacote-fonte (`manuscript_ieee.tex`, `referencias.bib`, `manuscript_ieee.bbl` e `figuras/*.pdf`).
7. **Revisão da prova gerada pelo sistema:** baixe o PDF compilado/mesclado pelo ScholarOne, confira todas as 10 páginas, figuras, equações e referências, e só então clique em **Submit**.

---

### 4.2. Modelo Pronto de *Cover Letter* (em Inglês — Preenchido)

Pronto para submissão ao ***IEEE Transactions on Control of Network Systems* (TCNS)** — melhor equilíbrio atual entre rigor teórico (Lyapunov estrito, análise não-suave de Clarke/Danskin, perturbação singular Saberi–Khalil) e limite de submissão (10 pp. gratuitas / máx. 12 pp.). Caso prefira submeter diretamente a *IEEE Transactions on Power Systems* ou *IEEE Transactions on Energy Conversion*, basta trocar o nome do periódico na primeira linha. Antes de enviar, atualize apenas o link do GitHub/Zenodo (quando criado) e o ID do arXiv (se já tiver postado o preprint):

```text
Dear Editor-in-Chief and Associate Editors of IEEE Transactions on Control of Network Systems,

Please find enclosed my original manuscript titled "Strict Coupled Angle–Voltage–Current-Loop Lyapunov Certificates for Grid-Forming Converter Networks Under Current Limiting" for consideration as a Regular Paper.

Large-signal transient stability certification of multi-converter grid-forming (GFM) networks under current limiting is a key bottleneck for inverter-dominated power grids. While recent network-level energy constructions avoid switching energy functions across current-saturation boundaries, they remain structurally limited in three respects: (i) strong conservatism because damping dissipation is ignored in the sublevel set, (ii) non-strictness (zero derivative whenever frequency deviations vanish), which precludes input-to-state stability (ISS) or singular-perturbation coupling to faster converter dynamics, and (iii) reliance on fixed internal voltage magnitudes and algebraic current ports, which we show can yield 4.0%–20.7% false positives and non-conservative critical clearing times (CCTs) once reactive q–V droop and finite inner current-loop bandwidth are included.

This paper resolves these gaps through a unified, globally C^1 strict Lyapunov framework spanning all 2^N current-limiting regimes across reduced-angle (2N), coupled angle–voltage (3N), and inner dq current-loop (5N) dynamics:

1. Coupled Gradient Structure Across All 2^N Saturations (Theorem 1 & Proposition 1): Using Danskin's envelope theorem, we prove exact coupled active/reactive gradient identities across all saturation regimes (including degenerate all-saturated flat valleys), inducing a Bregman–logarithmic potential that cancels Maxwell P–V reciprocity algebraically and regulates internal voltages against collapse.
2. Strict Damped-Momentum Lyapunov Certificates (Theorems 2–4): Introducing a damping-weighted projection and a scalar damped-momentum invariant whose time derivative is identically independent of frequency even for heterogeneous inertia/damping and dynamic voltages, our C^1 certificate expands formally interval-proved ROA area to 45.12% (D_p=10) and 56.47% (D_p=20) in two-GFM benchmarks—more than doubling energy-based bounds (20.66% and 10.00%), surpassing piecewise degree-6 sum-of-squares (38.51%), and formally certifying the post-fault B2 benchmark case with zero violations.
3. Intrinsic-Dissipation Singular Perturbation & tau_i-Adaptive Weighting (Theorem 5 & Proposition 2): Replacing Euclidean ISS bounds with an intrinsic slow dissipation norm and deriving the exact admissible weight interval theta_c(tau_i) = Theta(tau_i), we certify local inner-loop bandwidths reaching 67%–82% of the exact physical Hopf bifurcation limit (15x–148x sharper than Euclidean ISS) and lift certified post-fault CCTs by up to 43.7x (0.87 -> 38.06 ms at tau_i = 0.5 ms in N=2; 127.12 -> 216.84 ms in a Kundur-style N=4 two-area network) with zero violations across 275 interior Cholesky-whitened trajectories.
4. Fast Semismooth Newton KCL Solver & Reproducibility: A damped semismooth Newton KCL solver accelerates multi-GFM simulations by 20.4x–44.3x at <= 5.7e-14 accuracy. All simulation, certification, and verification scripts (43 automated tests) are openly archived at https://doi.org/10.5281/zenodo.25269984 and https://github.com/jonatasluci4/gfm-strict-lyapunov-certificates.

Formally proved guarantees are explicitly separated from high-dimensional numerical certifications in Table V. I confirm that this manuscript is original, has not been published elsewhere, and is not under consideration by any other journal [optional: A preprint version has been posted on arXiv under identifier arXiv:XXXX.XXXXX in accordance with IEEE preprint policy]. Use of AI coding/editorial assistance is transparently disclosed in the Acknowledgment section in accordance with IEEE PSPB policy, and I take full responsibility for all mathematical proofs, code, and scientific conclusions. I declare no conflicts of interest and no external funding.

Thank you for your time and consideration.

Sincerely,

Jônatas Felipe Queiroz Lopez
Federal Institute of Education, Science and Technology of Bahia (IFBA), Salvador Campus
Salvador, BA, Brazil
Email: jonatas.bazinga@gmail.com | ORCID: 0009-0007-9621-9881
```

---

### 4.3. Sugestão de Possíveis Revisores / Editores (Baseada na Bibliografia Verificada)

Muitos portais IEEE permitem sugerir 3 a 5 especialistas qualificados. Os pesquisadores abaixo são autores diretamente verificados na nossa bibliografia (`artigo/referencias.bib`) com aderência técnica imediata ao tema:

| Grupo / Pesquisador(es) | Referência no Manuscrito | Afinidade Técnica Direta |
| :--- | :--- | :--- |
| **Wei Zhou** e **Yunjie Gu** | `[12]` (`zhou2026energy`) | Autores da formulação de energia de rede com limitação de corrente que nosso artigo estende diretamente (melhores avaliadores para a continuidade teórica). |
| **Ali Arjomandi-Nezhad**, **Bikash C. Pal** e **Guangya Yang** | `[4]` (`kkuni2021effects`), `[7]` (`arjomandi2025modeling`) | Modelagem de recuperação pós-falta e estabilidade transitória de GFMs com saturação de corrente (publicaram em TEC). |
| **Régulo E. Ávila-Martínez**, **Xavier Guillaud** e **Taoufik Qoria** | `[2]` (`rokrok2022transient`), `[6]` (`avila2024impact`) | Estabilidade transitória multi-GFM no sistema de duas áreas tipo Kundur (fonte dos parâmetros do nosso benchmark $N=4$). |
| **Nathan Baeckeland** e **Sairaj Dhople** | `[3]` (`baeckeland2025large`) | Análise de estabilidade de grandes sinais de inversores GFM por modelos de circuito equivalente (publicaram em TEC). |
| **Florian Dörfler** | `[19]` (`dorfler2013kron`) | Referência mundial em redução de Kron, teoria de controle de redes de energia e conversores GFM (excelente aderência para TCNS/TPWRS). |
| **Bo Fan** e **Xiongfei Wang** | `[5]` (`fan2022equivalent`) | Modelos equivalentes de GFM com limitador circular de corrente (publicaram em TPWRS). |

> **Regra anti-conflito de interesse (COI):** **nunca** indique um revisor que seja seu coautor nos últimos 3--5 anos, pertença à mesma instituição/departamento, tenha vínculo de orientação acadêmica ou participação em projeto financiado em comum. Verifique previamente a afiliação atual e o e-mail institucional oficial de cada nome sugerido.

---

## 5. Preparação para a Revisão por Pares (*Rebuttal* Antecipado)

Abaixo estão as **4 objeções mais prováveis** de revisores rigorosos da IEEE para este manuscrito — acompanhadas da estratégia de resposta honesta e fundamentada exatamente nos dados verificados do artigo:

### Objeção 1: *"Onde está a validação em simulador EMT chaveado (PSCAD/Simulink/PLECS) com malhas PLL/PWM/filtros LCL?"*
- **Por que o revisor perguntará isso:** Em periódicos PES (TPWRS/TEC), revisores valorizam a ponte entre modelos analíticos reduzidos e simulações eletromagnéticas detalhadas.
- **Como responder com rigor:**
  1. Reconheça com transparência que o artigo foca na **teoria de certificação Lyapunov estrita** sobre a hierarquia física de três níveis (2$N$ ângulo $\to$ 3$N$ ângulo--tensão $\to$ 5$N$ malha interna de corrente $dq$), já eliminando os falsos positivos de 4,0%--20,7% que ocorrem quando se omite o *droop* $q$--$V$ e a constante de tempo $\tau_i$ (Seção V-C, Fig. 2).
  2. Destaque que o benchmark $N=4$ usa os parâmetros realistas de conversores GFM publicados em `avila2024impact` (Tabela 5) sobre a topologia de duas áreas de Kundur (`kundur1994power`), e que a margem certificada de largura de banda $\tau_{i,\mathrm{loc}}^{\max}$ atinge 67%--82% do limite físico exato de Hopf $\tau_i^{\mathrm{Hopf}}$, cobrindo com folga constantes de tempo reais de malha interna ($\tau_i \in [0{,}5,\, 5]\,$ms).
  3. **Ação concreta na revisão (ou no Experimento 3):** se solicitado em *Major Revision*, incluir um estudo de validação cruzada em modelo EMT detalhado (ou modelo dinâmico de rede com indutâncias $L$ dinâmicas + filtro LCL) mostrando que as CCTs certificadas pelo Nível 2B permanecem conservadoras sob chaveamento/filtros.

### Objeção 2: *"O nível global $c^*$ em $N\ge 3$ e $N=4$ é verificado numericamente (CEGIS), não provado formalmente por aritmética intervalar."*
- **Por que o revisor perguntará isso:** Em TCNS e TPWRS teórico, revisores distinguem rigorosamente *prova matemática global* de *verificação numérica*.
- **Como responder com rigor:**
  1. Aponte imediatamente para a **Tabela V (*Transparent Accounting*)** e a nota explícita ao final da Seção I: o manuscrito **jamais** afirma ter prova intervalar global em 8D--19D; ele separa cirurgicamente o que é `[Proved]` (Teoremas 1--5, Proposições 1--2, Lema 1, LMIs locais, $\tau_{i,\mathrm{loc}}^{\max}$, e as provas intervalares/SOS sem lacunas de amostragem em 1-DoF) do que é `[Num. Verified]` ($c^*$ não linear global e $\tau_i^{\max}(c_s)$ regional em 3D--19D).
  2. Enfatize o rigor da auditoria numérica em alta dimensão: no Nível 2B, a maximização sobre a camada rápida $\tilde x_f$ é feita **analiticamente em forma fechada** ($\tilde x_f^*(x_s)$) combinada com derivadas unilaterais de Clarke nos cantos de saturação e otimização adversarial Powell em $x_s$, além das **275 trajetórias interiores com branqueamento de Cholesky** (0/275 violações) e **43 testes automatizados** (`pytest`).
  3. Ressalte que a limitação de enumeração de UEPs/certificação global em alta dimensão é compartilhada por toda a literatura clássica de funções de energia (`chiang1988stability`, `zhou2026energy`), enquanto nosso trabalho avança o estado da arte oferecendo garantias locais rigorosas e certificação estrita/composicional.

### Objeção 3: *"Por que a rede é sem perdas ($R=0$), restrita a limitadores puramente reativos ($\phi=\pi/2$) e sem equilíbrios saturados (`satSEP`) ou faltas assimétricas?"*
- **Por que o revisor perguntará isso:** Redes de distribuição/média tensão têm razão $R/X$ não desprezível, limitadores CACRS com ângulo de prioridade ativo induzem `satSEP` (`arjomandi2025modeling`), e faltas fase-terra excitam sequência negativa (`kim2025asymmetrical`).
- **Como responder com rigor:**
  1. Mostre que essa limitação já está declarada frontalmente na **Seção VI (Limitação 1)**, explicando a razão matemática exata: com $R>0$ ou limitadores não-reativos ($\phi\ne\pi/2$), o campo de potências $P_e(\theta,E)$ perde a estrutura de gradiente exato ($\nabla_\theta U_{\mathrm{eff}}$) e a reciprocidade de Maxwell ($H_{\theta E}=H_{E\theta}^\top$).
  2. Justifique o valor do regime indutivo ($R=0$): redes de transmissão de alta tensão (como o sistema de duas áreas de Kundur) têm $X/R \gg 1$, e o regime sem perdas é exatamente o domínio estrutural do artigo-referência `zhou2026energy` que precisava ser resolvido com certificados estritos, tensão dinâmica e malha interna antes de quebrar a estrutura de gradiente.
  3. **Ponte direta com o Experimento 3:** indique que a extensão para redes com perdas ($R+jX$), limitadores com ângulo arbitrário (`satSEP`) e certificados neurais/híbridos formalmente verificados constitui a próxima etapa natural da pesquisa (nosso planejado **Experimento 3**).

### Objeção 4: *"Como foram escolhidos os parâmetros do sistema Kundur $N=4$ e os ganhos de controle $q$--$V$ ($n_q, \tau_v$) e $\tau_i$? Os resultados são sensíveis a essa escolha?"*
- **Por que o revisor perguntará isso:** Revisores desconfiam de parâmetros "ajustados sob medida" (*cherry-picking*) para favorecer o método proposto.
- **Como responder com rigor:**
  1. **Rastreabilidade bibliográfica exata:**
     - Os parâmetros de $N=2$ reproduzem literalmente a Tabela I de `zhou2026energy` (com erro relativo de $2{,}4\times 10^{-6}$ em $E_{\mathrm{cr}}$ e $1{,}2021$ vs. $1{,}203$ no caso B2).
     - Os parâmetros dos 4 conversores no sistema Kundur $N=4$ ($H=[4{,}5, 4{,}5, 4{,}175, 6{,}175]\,$s, $D=20$, $I_{\max}=1{,}25\,$pu, $X_f=X_{\mathrm{tr}}=0{,}15\,$pu) foram extraídos diretamente da Tabela 5 de `avila2024impact`, aplicados à matriz de susceptâncias reduzida de duas áreas baseada em `kundur1994power`.
  2. **Análise de sensibilidade já executada e reportada:**
     - Em Exp. 1: varredura completa em $D_p \in \{5, 10, 20\}$, $H \in \{0{,}5, 1{,}0, 2{,}0\}\,$s e 3 tipos de limitador (circular, inserção de impedância, sem limitador) (Tabela II, Fig. 1c).
     - Em Exp. 2A: varredura de **9 pontos** cobrindo $n_q \in \{0{,}02, 0{,}05, 0{,}10, 0{,}20\}$ (incluindo $n_q=0{,}20$ onde ISS desacoplado falha), $\tau_v \in \{20, 50, 200\}\,$ms, corredor mais estreito $[0{,}80, 1{,}20]\,$pu e $Q^*=0$ — com **0 violações** em todos os 9 regimes (Seção V-D, Fig. 3c).
     - Em Exp. 2B / 2.5: varredura de 4 ordens de grandeza prática em $\tau_i \in \{0{,}5, 2{,}0, 5{,}0, 10{,}0\}\,$ms para $D_p\in\{10,20\}$ (Tabela III, Fig. 4a), confirmando recuperação monotônica até o limite singular $\tau_i \to 0^+$.
  3. Destaque ainda que o único compromisso identificado — em amortecimento muito baixo ($D_p=5$, $\zeta\approx 0{,}066$, trade-off de $0{,}36\,$ms de CCT ao maximizar área total da ROA) — já é explicitamente reportado na Tabela II e na Seção VI (Limitação 3).
