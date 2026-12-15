"""Auditoria automatizada do manuscrito IEEE (Etapa C5):
1. Integridade sintatica LaTeX (chaves, ambientes begin/end, labels/refs, cites vs referencias.bib,
   arquivos de figuras em artigo/figuras/).
2. Consistencia numerica: confere os numeros-chave citados em artigo/manuscript_ieee.tex
   diretamente contra os JSONs finais em resultados/.
"""
from __future__ import annotations

import json
import os
import re
import sys

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
ART_DIR = os.path.join(ROOT, "artigo")
RES_DIR = os.path.join(ROOT, "resultados")
TEX_PATH = os.path.join(ART_DIR, "manuscript_ieee.tex")
BIB_PATH = os.path.join(ART_DIR, "referencias.bib")


def strip_comments(tex: str) -> str:
    out = []
    for line in tex.splitlines():
        # Remove % comments not preceded by backslash
        m = re.search(r"(?<!\\)%", line)
        out.append(line[: m.start()] if m else line)
    return "\n".join(out)


def check_latex_integrity() -> list[str]:
    errs = []
    tex_raw = open(TEX_PATH, encoding="utf-8").read()
    bib_raw = open(BIB_PATH, encoding="utf-8").read()
    tex = strip_comments(tex_raw)

    # 1. Brace balance
    depth = 0
    for i, ch in enumerate(tex):
        if ch == "{" and (i == 0 or tex[i - 1] != "\\"):
            depth += 1
        elif ch == "}" and (i == 0 or tex[i - 1] != "\\"):
            depth -= 1
            if depth < 0:
                errs.append("Chave '}' sem '{' correspondente.")
                break
    if depth != 0:
        errs.append(f"Desbalanceamento de chaves no .tex: depth={depth}")

    # 2. Environment begin/end stack
    stack = []
    for m in re.finditer(r"\\(begin|end)\{([^}]+)\}", tex):
        kind, env = m.group(1), m.group(2)
        if kind == "begin":
            stack.append(env)
        else:
            if not stack or stack[-1] != env:
                errs.append(f"Ambiente desalinhado: \\end{{{env}}} (esperado {stack[-1] if stack else 'vazio'})")
            else:
                stack.pop()
    if stack:
        errs.append(f"Ambientes abertos nao fechados: {stack}")

    # 3. Labels vs refs/eqrefs
    labels = set(re.findall(r"\\label\{([^}]+)\}", tex))
    refs = set(re.findall(r"\\(?:eq)?ref\{([^}]+)\}", tex))
    missing_refs = sorted(refs - labels)
    if missing_refs:
        errs.append(f"Referencias indefinidas (\\ref/\\eqref): {missing_refs}")

    # 4. Citations vs referencias.bib
    bib_keys = set(re.findall(r"@\w+\{([^,\s]+)\s*,", bib_raw))
    cited_keys = set()
    for grp in re.findall(r"\\cite(?:\[[^\]]*\])?\{([^}]+)\}", tex):
        for k in grp.split(","):
            k = k.strip()
            if k:
                cited_keys.add(k)
    missing_cites = sorted(cited_keys - bib_keys)
    if missing_cites:
        errs.append(f"Citacoes ausentes em referencias.bib: {missing_cites}")
    unused_bib = sorted(bib_keys - cited_keys)

    # 5. Includegraphics files
    figs = re.findall(r"\\includegraphics(?:\[[^\]]*\])?\{([^}]+)\}", tex)
    for fg in figs:
        full_pdf = os.path.join(ART_DIR, fg if fg.endswith(".pdf") or fg.endswith(".png") else fg + ".pdf")
        full_png = os.path.join(ART_DIR, fg if fg.endswith(".png") else fg + ".png")
        if not (os.path.exists(full_pdf) or os.path.exists(full_png)):
            errs.append(f"Figura ausente: {fg}")

    print(f"[LaTeX] labels={len(labels)}, refs={len(refs)}, cited={len(cited_keys)}/{len(bib_keys)}, figs={len(figs)}, unused_bib={unused_bib}")
    return errs


def check_numbers_against_json() -> list[str]:
    errs = []
    tex = open(TEX_PATH, encoding="utf-8").read()

    kcl = json.load(open(os.path.join(RES_DIR, "exp1_kcl_speedup.json"), encoding="utf-8"))
    e12 = json.load(open(os.path.join(RES_DIR, "exp1_n1_n2.json"), encoding="utf-8"))
    e34 = json.load(open(os.path.join(RES_DIR, "exp1_n3_n4.json"), encoding="utf-8"))
    fp = json.load(open(os.path.join(RES_DIR, "exp2_false_positives.json"), encoding="utf-8"))
    n12 = json.load(open(os.path.join(RES_DIR, "exp2_n1_n2.json"), encoding="utf-8"))
    sens = json.load(open(os.path.join(RES_DIR, "exp2_sensitivity.json"), encoding="utf-8"))
    n34 = json.load(open(os.path.join(RES_DIR, "exp2_n3_n4.json"), encoding="utf-8"))

    # Expected exact formatted tokens from JSONs that MUST appear in manuscript_ieee.tex
    sw10 = {r["tau_i_ms"]: r for r in n12["tau_i_sweep"]["Dp10"]}
    sw20 = {r["tau_i_ms"]: r for r in n12["tau_i_sweep"]["Dp20"]}
    k_n4 = n34["networks"]["Kundur_N4_circular"]
    n3_rc = n34["networks"]["N3_radial_circular"]
    n3_rg = n34["networks"]["N3_ring_circular"]

    checks = [
        ("Exp1 N2 circ Dp10 Energy %", f"{e12['cases_1d']['N2_circular_H1_Dp10']['energy']['ratio_wcap60']*100:.2f}"),
        ("Exp1 N2 circ Dp10 Via A %", f"{e12['cases_1d']['N2_circular_H1_Dp10']['via_a']['ratio_wcap60']*100:.2f}"),
        ("Exp1 N2 circ Dp20 Via A %", f"{e12['cases_1d']['N2_circular_H1_Dp20']['via_a']['ratio_wcap60']*100:.2f}"),
        ("Exp1 N2 circ Dp10 CCT Via A", f"{e12['cases_1d']['N2_circular_H1_Dp10']['via_a']['cct_ms']:.2f}"),
        ("Exp1 KCL speedup N=3", f"{kcl['speedups'][0]['speedup']:.1f}"),
        ("Exp1 KCL speedup N=5", f"{kcl['speedups'][2]['speedup']:.1f}"),
        ("Exp1 N3 rad circ Via A %", f"{e34['N3']['N3_radial_circular']['via_a_cert_ratio']*100:.1f}"),
        ("Exp2 FP Via A 2B nq=0.20 %", f"{fp['cases'][2]['reduced_via_a_on_2b']['rate_joint_fail']*100:.1f}"),
        ("Exp2 N2 Dp10 2A dw slice %", f"{n12['cases']['N2_circular_Dp10']['slice_2d_dw']['area_ratio_2a']*100:.1f}"),
        ("Exp2 N2 Dp10 2A CCT", f"{n12['cases']['N2_circular_Dp10']['cct_2a_ms']['V_2A']:.2f}"),
        ("Exp2 N2 Dp10 tau_i_loc_max", f"{n12['cases']['N2_circular_Dp10']['V_2B_2ms']['bank_max_tau_loc_ms']:.2f}"),
        ("Exp2 N2 Dp20 tau_i_loc_max", f"{n12['cases']['N2_circular_Dp20']['V_2B_2ms']['bank_max_tau_loc_ms']:.2f}"),
        ("Exp2.5 N2 Dp10 ti=0.5ms CCT", f"{sw10[0.5]['cct_cert_2b_ms']:.2f}"),
        ("Exp2.5 N2 Dp10 ti=2.0ms CCT", f"{sw10[2.0]['cct_cert_2b_ms']:.2f}"),
        ("Exp2.5 N2 Dp10 ti=5.0ms CCT", f"{sw10[5.0]['cct_cert_2b_ms']:.2f}"),
        ("Exp2.5 N2 Dp20 ti=0.5ms CCT", f"{sw20[0.5]['cct_cert_2b_ms']:.2f}"),
        ("Exp2.5 N2 Dp20 ti=2.0ms CCT", f"{sw20[2.0]['cct_cert_2b_ms']:.2f}"),
        ("Exp2 Sens nq_max ISS", f"{sens['rows'][0]['nq_max_decoupled_iss']:.3f}"),
        ("Exp2 N3 rad circ CCT 2A", f"{n3_rc['cct_bus3_ms']['V_2A']:.2f}"),
        ("Exp2.5 N3 rad circ CCT 2B", f"{n3_rc['cct_bus3_ms']['V_2B']:.2f}"),
        ("Exp2.5 N3 ring circ CCT 2B", f"{n3_rg['cct_bus3_ms']['V_2B']:.2f}"),
        ("Exp2 Kundur N=4 CCT 2A", f"{k_n4['cct_bus1_ms']['V_2A']:.2f}"),
        ("Exp2.5 Kundur N=4 CCT 2B", f"{k_n4['cct_bus1_ms']['V_2B']:.2f}"),
        ("Exp2 Kundur tau_i_loc_max", f"{k_n4['V_2B_2ms']['bank_max_tau_loc_ms']:.2f}"),
    ]

    ok = 0
    for name, tok in checks:
        if tok in tex:
            ok += 1
        else:
            errs.append(f"Numero ausente/divergente no .tex: {name} (esperado '{tok}')")
    print(f"[JSON vs .tex] {ok}/{len(checks)} numeros-chave conferidos exatamente.")
    return errs


def main():
    errs = check_latex_integrity() + check_numbers_against_json()
    if errs:
        print("ERROS DE AUDITORIA:")
        for e in errs:
            print("  -", e)
        sys.exit(1)
    print("AUDITORIA PASSOU: 0 erros de LaTeX e 0 discrepancias numericas!")


if __name__ == "__main__":
    main()
