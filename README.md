# Strict Coupled Angle–Voltage–Current-Loop Lyapunov Certificates for Grid-Forming Converter Networks Under Current Limiting

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25269984.svg)](https://doi.org/10.5281/zenodo.25269984)

Repositório completo de pesquisa, código, provas formais, verificação adversarial e manuscrito IEEE (`IEEEtran`) referente ao **Problema A**: estabilidade transitória de grandes sinais em redes com $N$ conversores *grid-forming* (GFM) sob limitação de corrente.

## Estrutura do Repositório

```
├── artigo/
│   ├── manuscript_ieee.pdf       # PDF final compilado (10 páginas, IEEEtran, 0 fontes Type 3)
│   ├── manuscript_ieee.tex       # Manuscrito completo padrão IEEE Transactions (inglês)
│   ├── manuscript_ieee.bbl       # Bibliografia pré-compilada (arXiv)
│   ├── referencias.bib           # Bibliografia 100% verificada (zero campos inventados)
│   ├── RESUMO_EXECUTIVO_PT.md    # Resumo técnico executivo em português
│   ├── GUIA_PUBLICACAO.md        # Guia completo de submissão (arXiv, IEEE, Cover Letter)
│   └── figuras/                  # 5 figuras vetoriais (.pdf, TrueType) e 300 dpi (.png) padrão IEEE
├── src/
│   ├── gfm_core.py               # Modelo reduzido 1-GdL (Zhou & Gu, arXiv:2609.36978)
│   ├── network.py                # Rede N-GFM + solver KCL Newton semissuave (20-44x speedup)
│   ├── metrics.py                # Interface roa_true, cct e conservatism
│   ├── lyapunov_exp1.py          # Exp. 1: Via A (Lyapunov estrito C^1 + prova intervalar) e Via B (SOS)
│   ├── gfm_extended.py           # Exp. 2: Simulador acoplado Nível 2A (q-V droop) e Nível 2B (laço dq)
│   ├── lyapunov_exp2.py          # Exp. 2 + 2.5: Bregman V_2A, Saberi-Khalil V_2B e peso adaptativo theta_c(tau_i)
│   ├── run_baseline1.py / run_baseline2.py / run_exp1.py / run_exp2.py
│   ├── make_paper_figures.py     # Gera as 5 figuras IEEE em artigo/figuras/
│   └── audit_paper.py            # Auditoria automatizada de números (JSON vs .tex) e lint LaTeX
├── tests/
│   ├── test_baselines.py         # 15 testes: sanidade (ODE/SDP/SOS) e reprodução de arXiv:2609.36978
│   ├── test_exp1.py              # 12 testes adversariais do Experimento 1
│   └── test_exp2.py              # 16 testes adversariais e de regressão do Experimento 2 + Mini-Etapa 2.5
├── notas/                        # Leituras integrais, matriz de lacunas e derivações teóricas completas
├── resultados/                   # JSONs finais e figuras de diagnóstico dos baselines, Exp. 1 e Exp. 2
├── reproduzir_resultados.py      # Driver mestre de reprodutibilidade (--quick / --full)
├── requirements.txt              # Dependências Python fixadas (Python 3.11.9)
├── LICENSE                       # Licença MIT
└── README_AMBIENTE.md            # Instruções detalhadas de criação do ambiente virtual
```

## Ambiente e Reprodução (Windows PowerShell)

```powershell
# 1. Criar ambiente virtual isolado e instalar dependências fixadas
python -m venv env\venv
.\env\venv\Scripts\python.exe -m pip install --upgrade pip
.\env\venv\Scripts\python.exe -m pip install -r requirements.txt

# 2. Reprodução rápida (~1 min): testes de sanidade + 5 figuras IEEE + auditoria LaTeX/JSON
.\env\venv\Scripts\python.exe reproduzir_resultados.py --quick

# 3. Suíte completa de testes automatizados e adversariais (43 testes)
.\env\venv\Scripts\python.exe -m pytest tests -v

# 4. Reprodução integral do zero (gera todos os JSONs e figuras; ~1h30 em CPU)
.\env\venv\Scripts\python.exe reproduzir_resultados.py --full
```

## Compilação do Manuscrito LaTeX

Os arquivos `artigo/manuscript_ieee.tex`, `artigo/referencias.bib` e `artigo/figuras/*.pdf` são autossuficientes para compilação direta no **Overleaf** ou localmente (TeX Live / MiKTeX com `IEEEtran.cls`):

```bash
cd artigo
pdflatex manuscript_ieee.tex
bibtex manuscript_ieee
pdflatex manuscript_ieee.tex
pdflatex manuscript_ieee.tex
```

## Autor e Licença
- **Autor:** Jônatas Felipe Queiroz Lopez (IFBA — Campus Salvador; ORCID: [0009-0007-9621-9881](https://orcid.org/0009-0007-9621-9881))
- **Repositório:** https://github.com/jonatasluci4/gfm-strict-lyapunov-certificates
- **DOI Zenodo (`v1.0.0`):** [10.5281/zenodo.25269984](https://doi.org/10.5281/zenodo.25269984) *(Concept DOI para todas as versões: [10.5281/zenodo.25269983](https://doi.org/10.5281/zenodo.25269983))*
- **Licença:** MIT ([LICENSE](LICENSE))

## Principais Documentos de Síntese
- [artigo/manuscript_ieee.pdf](artigo/manuscript_ieee.pdf) — PDF final pronto (10 páginas, IEEE Transactions).
- [artigo/manuscript_ieee.tex](artigo/manuscript_ieee.tex) — fonte LaTeX completo em inglês.
- [artigo/RESUMO_EXECUTIVO_PT.md](artigo/RESUMO_EXECUTIVO_PT.md) — resumo executivo em português.
- [RELATORIO_PRONTIDAO.md](RELATORIO_PRONTIDAO.md), [RESULTADOS_EXP1.md](RESULTADOS_EXP1.md) e [RESULTADOS_EXP2.md](RESULTADOS_EXP2.md) — relatórios técnicos detalhados por fase.
