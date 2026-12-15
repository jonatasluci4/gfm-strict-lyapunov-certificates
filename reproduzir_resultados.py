"""Script mestre de reprodutibilidade dos resultados e figuras do artigo.

Modos:
  --quick : roda testes de sanidade + consistencia rapida e regenera as 5 figuras IEEE
            em artigo/figuras/ a partir dos JSONs finais em resultados/ (~30-60 s).
  --full  : executa do zero todos os baselines, Exp. 1, Exp. 2 (com Prop. 2B.2),
            suíte pytest completa e todas as 5 figuras IEEE (várias dezenas de minutos).
"""
from __future__ import annotations

import argparse
import os
import subprocess
import sys
import time

ROOT = os.path.abspath(os.path.dirname(__file__))
PY = sys.executable


def _run(cmd: list[str], desc: str):
    print(f"\n>>> [{desc}] {' '.join(cmd)}", flush=True)
    t0 = time.perf_counter()
    res = subprocess.run(cmd, cwd=ROOT)
    if res.returncode != 0:
        raise SystemExit(f"Falha em '{desc}' (exit code {res.returncode})")
    print(f"<<< [{desc}] OK em {time.perf_counter() - t0:.1f} s", flush=True)


def main():
    parser = argparse.ArgumentParser(description="Reproducao de resultados — Estabilidade Transitoria GFM")
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--quick", action="store_true", help="Sanidade + regeneracao das 5 figuras IEEE a partir dos JSONs")
    group.add_argument("--full", action="store_true", help="Execucao integral do zero (baselines + Exp.1 + Exp.2 + testes + figuras)")
    args = parser.parse_args()
    if not args.full:
        args.quick = True

    t_start = time.perf_counter()
    if args.quick:
        _run([PY, "-m", "pytest", "tests/test_baselines.py", "-q"], "Testes de sanidade e baselines (15/15)")
        _run([PY, "src/make_paper_figures.py"], "Geracao das 5 figuras IEEE (PDF + PNG 300 dpi)")
        if os.path.exists(os.path.join(ROOT, "src", "audit_paper.py")):
            _run([PY, "src/audit_paper.py"], "Auditoria automatizada de numeros e integridade LaTeX")
    else:
        _run([PY, "src/run_baseline1.py"], "Baseline 1 (1 GFM vs barra infinita)")
        _run([PY, "src/run_baseline2.py"], "Baseline 2 (2 GFMs Zhou & Gu)")
        _run([PY, "src/run_exp1.py"], "Experimento 1 (Lyapunov estrito + SOS + N=3,4)")
        _run([PY, "src/run_exp2.py"], "Experimento 2 (Nivel 2A tensao + Nivel 2B adaptativo + Kundur N=4)")
        _run([PY, "src/make_paper_figures.py"], "Geracao das 5 figuras IEEE (PDF + PNG 300 dpi)")
        _run([PY, "-m", "pytest", "tests", "-v"], "Suite completa pytest (baselines + Exp.1 + Exp.2)")
        if os.path.exists(os.path.join(ROOT, "src", "audit_paper.py")):
            _run([PY, "src/audit_paper.py"], "Auditoria automatizada de numeros e integridade LaTeX")

    print(f"\n=== Reproducao ({'quick' if args.quick else 'full'}) concluida em {time.perf_counter() - t_start:.1f} s ===", flush=True)


if __name__ == "__main__":
    main()
