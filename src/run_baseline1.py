"""T4 - Baseline 1: 1 GFM contra barramento infinito, com e sem limitacao de corrente.

Gera figuras em resultados/ e resultados/baseline1.json.
Parametros: Tabela I do artigo central com X_g = X12 (ASSUMIDO); falta = Pe=0 (ASSUMIDO, ver gfm_core).
"""
import json, os, sys
import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(__file__))
from gfm_core import single_gfm_infinite_bus

OUT = os.path.join(os.path.dirname(__file__), "..", "resultados")
os.makedirs(OUT, exist_ok=True)

models = {k: single_gfm_infinite_bus(k) for k in ("none", "circular", "insertion")}
res = {}
fig, ax = plt.subplots(1, 3, figsize=(16, 4.5))
d = np.linspace(-0.1, np.pi, 800)
for k, m in models.items():
    ax[0].plot(np.degrees(d), m.Pe(d), label=k)
ax[0].axhline(models["circular"].P0, color="k", ls=":")
ax[0].set_xlabel("delta (deg)"); ax[0].set_ylabel("Pe (pu)"); ax[0].set_title("Curva P-delta"); ax[0].legend()

for k, m in models.items():
    d0 = m.delta0()
    try:
        uL, uR = m.ueps()
        Ec = m.Ecr()
    except RuntimeError:
        uL = uR = Ec = None
    res[k] = dict(delta0_deg=float(np.degrees(d0)), uep_right_deg=float(np.degrees(uR)), uep_left_deg=float(np.degrees(uL)), Ecr=float(Ec),
                  cct_true_ms=1e3 * m.cct(criterion="true", tmax=1.0), cct_energy_ms=1e3 * m.cct(criterion="energy", tmax=1.0),
                  critical_jump_exact_deg=float(np.degrees(m.critical_jump("true"))))
    # trajetorias: eliminacao em ms
    for tc, ls in ((0.8, "-"),):
        pass
# trajetorias para limitado: abaixo / acima do CCT
mc = models["circular"]
cct_c = res["circular"]["cct_true_ms"] / 1e3
phase = {}
for lab, tc in (("tc=0.9*CCT", 0.9 * cct_c), ("tc=1.1*CCT", 1.1 * cct_c)):
    d_, w_ = mc.post_fault_state(mc.delta0(), tc)
    s = mc.simulate([d_, w_], 6.0, dense=True)
    t = np.linspace(0, 6, 1200)
    y = s.sol(t)
    ax[1].plot(t, np.degrees(y[0]), label=f"{lab} ({tc*1e3:.1f} ms)")
    phase[lab] = dict(final_delta_deg=float(np.degrees(y[0, -1])), final_w=float(y[1, -1]))
ax[1].set_xlabel("t apos eliminacao (s)"); ax[1].set_ylabel("delta (deg)"); ax[1].set_title("Circular: sincroniza x perde sincronismo"); ax[1].legend()
res["circular"]["post_clearing_trajectories"] = phase

# ROA: energia x forca bruta + variedade estavel parametrica (circular)
dg = np.linspace(np.radians(-180), np.radians(180), 241)
wg = np.linspace(-60, 60, 121)
stable = mc.roa_grid_bruteforce(dg, wg, T=8.0, dt=5e-3)
D, W = np.meshgrid(dg, wg, indexing="ij")
inen = mc.in_energy_set(D.ravel(), W.ravel()).reshape(D.shape)
res["circular"]["energy_subset_of_true_violations"] = int(np.sum(inen & ~stable))
area_roa = mc.roa_area(60.0)
area_en = mc.energy_area(60.0)
res["circular"]["roa_area_wcap60"] = area_roa
res["circular"]["energy_area_wcap60"] = area_en
res["circular"]["conservatism_area_ratio_wcap60"] = area_en / area_roa
ax[2].contourf(np.degrees(D), W, stable.astype(float), levels=[0.5, 1.5], colors=["#cfe8ff"], alpha=0.9)
ax[2].contour(np.degrees(D), W, inen.astype(float), levels=[0.5], colors=["r"], linewidths=1.5)
(du, wu), (dl, wl) = mc.roa_boundary(wcap=80.0)
ax[2].plot(np.degrees(du), wu, "b--", lw=1.1, label="variedade estavel uR")
ax[2].plot(np.degrees(dl), wl, "b--", lw=1.1)
ax[2].plot(np.degrees(mc.delta0()), 0.0, "ko", ms=4, label="SEP")
ax[2].set_xlim(-180, 180); ax[2].set_ylim(-60, 60)
ax[2].set_title("ROA: forca bruta (azul claro), variedade uR (tracej.), energia (verm.)")
ax[2].set_xlabel("delta (deg)"); ax[2].set_ylabel("w (rad/s)"); ax[2].legend(loc="upper right", fontsize=8)
plt.tight_layout(); plt.savefig(os.path.join(OUT, "baseline1_1gfm.png"), dpi=130)
json.dump(res, open(os.path.join(OUT, "baseline1.json"), "w"), indent=2)
print(json.dumps(res, indent=2))
