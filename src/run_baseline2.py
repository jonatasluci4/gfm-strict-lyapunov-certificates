"""T5 - Baseline 2: 2 GFM do artigo central (arXiv:2609.36978), comparacao com numeros do artigo.

Tudo no modelo reduzido (eq. 11/28). O artigo valida contra EMT (nao disponivel aqui): so comparo
com numeros do modelo reduzido/energia (Ecr, razoes E/Ecr, saltos criticos) e registro divergencias.
"""
import json, os, sys
import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(__file__))
from gfm_core import paper_two_gfm

OUT = os.path.join(os.path.dirname(__file__), "..", "resultados")
os.makedirs(OUT, exist_ok=True)
rel = lambda a, b: abs(a - b) / abs(b)
R = {}
mc, mi, mn = paper_two_gfm("circular"), paper_two_gfm("insertion"), paper_two_gfm("none")

# 1. Numeros do artigo vs reproduzidos --------------------------------------------------------
tab = []
def add(name, paper, mine, note=""):
    tab.append(dict(item=name, paper=paper, reproduzido=float(mine), erro_rel=float(rel(mine, paper)), nota=note))

add("Ecr circular (p.7)", 0.16094, mc.Ecr())
add("Ecr insercao (p.7)", 0.07583, mi.Ecr())
add("salto critico circular, deg (Tab.II)", 60.98, np.degrees(mc.critical_jump("true")), "UEP - SEP; limiar de energia (ROA exata em w=0)")
add("salto critico insercao, deg (Tab.II)", 52.53, np.degrees(mi.critical_jump("true")))
d_a2 = mc.delta0() + np.radians(55)
add("delta apos salto 55 deg (p.7: 90.40)", 90.40, np.degrees(d_a2), "SEP reproduzido = %.3f deg" % np.degrees(mc.delta0()))
add("E/Ecr, B2 circular (estado do artigo 50.07deg, 9.99 rad/s) (p.7: 1.203)", 1.203, float(mc.energy(np.radians(50.07), 9.99)[0] / mc.Ecr()))
# razao 0.927 (1.4/1.4) - estado nao tabelado: apenas Ecr
m14 = paper_two_gfm("circular", Imax=1.4)
R["Ecr_1.4_1.4"] = float(m14.Ecr()); R["Ecr_1.2_1.4_equals_1.2_1.2"] = bool(np.isclose(paper_two_gfm("circular", Imax=1.2, Imax2=1.4).Ecr(), mc.Ecr(), rtol=1e-12))
R["table_vs_paper"] = tab

# 2. Estados de limpeza (falta) - divergencia ------------------------------------------------
clr = []
for lim, mm, cases in (("circular", mc, [(26.5e-3, 40.23, 5.71), (46.8e-3, 50.07, 9.99)]), ("insertion", mi, [(26.2e-3, 40.10, 5.29), (46.4e-3, 49.77, 9.49)])):
    for tcl, dp, wp in cases:
        d, w = mm.post_fault_state(mm.delta0(), tcl)
        clr.append(dict(limiter=lim, Tcl_ms=tcl * 1e3, delta_paper=dp, delta_mine=float(np.degrees(d)), w_paper=wp, w_mine=float(w),
                        err_delta=float(rel(np.degrees(d), dp)), err_w=float(rel(w, wp)),
                        E_over_Ecr_mine=float(mm.energy(d, w)[0] / mm.Ecr()), in_energy_set=bool(mm.in_energy_set(d, w)[0]), in_true_roa=bool(mm.in_true_roa(d, w)[0])))
R["fault_clearing_states"] = clr
R["cct_ms"] = {k: dict(true=1e3 * m.cct(criterion="true", tmax=1.0), energy=1e3 * m.cct(criterion="energy", tmax=1.0)) for k, m in (("circular", mc), ("insertion", mi), ("none", mn))}

# 3. Dissipacao ao longo de trajetorias (salto 40 deg) -----------------------------------------
diss = {}
for k, mm in (("circular", mc), ("insertion", mi)):
    d_init = mm.delta0() + np.radians(40)
    s = mm.simulate([d_init, 0.0], 8.0, dense=True, max_step=1e-3)
    t = np.linspace(0, 8, 8001)
    d_, w_ = s.sol(t)
    E = mm.energy(d_, w_)
    diss_int = np.concatenate([[0], np.cumsum(0.5 * (mm.Dd * w_[1:] ** 2 + mm.Dd * w_[:-1] ** 2) * np.diff(t))])
    resid = (E[0] - E) - diss_int
    diss[k] = dict(E0=float(E[0]), max_dE_positive=float(np.max(np.diff(E))), max_residual_over_E0=float(np.max(np.abs(resid)) / E[0]),
                   final_delta_deg=float(np.degrees(d_[-1])))
R["dissipation_40deg_jump"] = diss

# 4. Conservadorismo (area energia / area ROA exata) -----------------------------------------
cons = {}
for lab, mm in (("circular H=1 Dp=10", mc), ("insertion H=1 Dp=10", mi), ("none H=1 Dp=10", mn),
                ("circular Dp=5", paper_two_gfm("circular", Dp=5)), ("circular Dp=20", paper_two_gfm("circular", Dp=20)),
                ("circular H=0.5", paper_two_gfm("circular", H=0.5)), ("circular H=2", paper_two_gfm("circular", H=2))):
    row = {}
    for W in (40.0, 60.0, 100.0):
        a_en = mm.energy_area(W)
        a_roa = mm.roa_area(W)
        row[f"wcap{int(W)}"] = dict(area_energy=a_en, area_roa=a_roa, ratio=a_en / a_roa)
    # margem ao longo de w=0 (angulo)
    a, b, _ = mm.energy_set_interval(); uL, uR = mm.ueps()
    row["angle_margin_ratio_w0"] = float((b - mm.delta0()) / (uR - mm.delta0()))
    cons[lab] = row
R["conservatism"] = cons

# 5. Figuras --------------------------------------------------------------------------------
fig, ax = plt.subplots(1, 3, figsize=(17, 4.8))
for kk, (lab, mm, col) in enumerate((("circular", mc, "b"), ("insertion", mi, "r"))):
    (du, wu), (dl, wl) = mm.roa_boundary()
    a, b, Ec = mm.energy_set_interval()
    gr = np.linspace(a, b, 600); half = np.sqrt(np.maximum(2 * (Ec - mm.Utot(gr)) / mm.Md, 0))
    ax[0].fill_between(np.degrees(gr), -half, half, color=col, alpha=0.25, label=f"energia {lab}")
    ax[0].plot(np.degrees(du), wu, col + "-", lw=1); ax[0].plot(np.degrees(dl), wl, col + "-", lw=1)
ax[0].set_xlim(-120, 150); ax[0].set_ylim(-60, 60); ax[0].legend(); ax[0].set_xlabel("delta (deg)"); ax[0].set_ylabel("w_delta (rad/s)"); ax[0].set_title("ROA exata (linhas) x estimativa de energia (sombra)")
d = np.linspace(0, np.pi, 600)
for lab, mm in (("none", mn), ("circular", mc), ("insertion", mi)):
    ax[1].plot(np.degrees(d), mm.Pe(d), label=lab)
ax[1].axhline(mc.P0, color="k", ls=":"); ax[1].legend(); ax[1].set_title("Pe(delta), eq. (24)"); ax[1].set_xlabel("delta (deg)")
for k, mm in (("circular", mc), ("insertion", mi)):
    d_init = mm.delta0() + np.radians(40); s = mm.simulate([d_init, 0], 4.0, dense=True); t = np.linspace(0, 4, 800); d_, w_ = s.sol(t)
    ax[2].plot(t, mm.energy(d_, w_) / mm.Ecr(), label=f"E/Ecr {k}")
ax[2].set_title("Energia normalizada (salto 40 deg)"); ax[2].legend(); ax[2].set_xlabel("t (s)")
plt.tight_layout(); plt.savefig(os.path.join(OUT, "baseline2_2gfm.png"), dpi=130)
json.dump(R, open(os.path.join(OUT, "baseline2.json"), "w"), indent=2)
print(json.dumps(R, indent=2))
