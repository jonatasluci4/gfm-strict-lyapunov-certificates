"""Gera as 5 figuras padrao IEEE Transactions (PDF vetorial + PNG 300 dpi) em artigo/figuras/.

Le exclusivamente os JSONs finais em resultados/ e executa simulacoes leves de cortes/trajetorias
somente onde necessario para ilustrar fronteiras e respostas no dominio do tempo.
"""
from __future__ import annotations

import json
import os
import sys
import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
RES_DIR = os.path.join(ROOT, "resultados")
FIG_DIR = os.path.join(ROOT, "artigo", "figuras")
os.makedirs(FIG_DIR, exist_ok=True)
sys.path.insert(0, os.path.dirname(__file__))

from gfm_core import paper_two_gfm
from lyapunov_exp1 import ViaACertificate1D, synthesize_via_b_sos
from gfm_extended import make_extended_network, make_kundur_network
from lyapunov_exp2 import (
    synthesize_coupled_energy_2a,
    synthesize_strict_2a,
    synthesize_best_compositional_2b,
)


def _setup_ieee_style():
    plt.rcParams.update({
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "font.family": "serif",
        "font.size": 8.8,
        "axes.titlesize": 9.3,
        "axes.labelsize": 8.8,
        "xtick.labelsize": 8.0,
        "ytick.labelsize": 8.0,
        "legend.fontsize": 7.4,
        "axes.grid": True,
        "grid.alpha": 0.25,
        "grid.linestyle": "--",
        "lines.linewidth": 1.6,
        "savefig.bbox": "tight",
    })


def _save(fig, stem: str):
    for ext in ("pdf", "png"):
        out = os.path.join(FIG_DIR, f"{stem}.{ext}")
        fig.savefig(out, dpi=300)
    plt.close(fig)
    print(f"  [FIG] {stem}.pdf / .png", flush=True)


def make_fig1_reduced_angle():
    """Fig. 1: N=2 Reduced-Angle Comparison (Dp=10, Dp=20, and conservatism sweep)."""
    d12 = json.load(open(os.path.join(RES_DIR, "exp1_n1_n2.json"), encoding="utf-8"))["cases_1d"]
    fig, axes = plt.subplots(1, 3, figsize=(11.4, 3.55))

    for idx, (key, title_s, Dp) in enumerate([
        ("N2_circular_H1_Dp10", r"(a) $N=2$ Circular ($H=1\,$s, $D_p=10$)", 10.0),
        ("N2_circular_H1_Dp20", r"(b) $N=2$ Circular ($H=1\,$s, $D_p=20$)", 20.0),
    ]):
        ax = axes[idx]
        rec = d12[key]
        m = paper_two_gfm("circular", H=1.0, Dp=Dp)
        p = rec["via_a"]["params"]
        ps = rec["via_a"].get("proof_stats") or {}
        cert_a = ViaACertificate1D(
            model=m, eps=p["eps"], alpha=p["alpha"], beta=p["beta"],
            phi_min=p["phi_min"], z0=p["z0"], sig_z=p["sig_z"],
            c_star=p["c_star"],
            d_min=ps.get("d_min", float(m.delta0() - 1.5)),
            d_max=ps.get("d_max", float(m.delta0() + 2.6)),
            w_min=ps.get("w_min", -65.0),
            w_max=ps.get("w_max", 30.0),
            lambda_min=rec["via_a"]["local_bounds"]["lambda_min"],
            r_loc=ps.get("r_loc", 0.05),
        )
        # Stable manifold (true ROA boundary)
        (du, wu), (dl, wl) = m.roa_boundary(wcap=65.0)
        ax.plot(np.degrees(du), wu, "k-", lw=1.4, label="True ROA boundary")
        ax.plot(np.degrees(dl), wl, "k-", lw=1.4)

        # Energy set [2609.36978]
        a_e, b_e, Ec = m.energy_set_interval()
        gr = np.linspace(a_e, b_e, 400)
        half = np.sqrt(np.maximum(2.0 * (Ec - m.Utot(gr)) / m.Md, 0.0))
        ax.fill_between(np.degrees(gr), -half, half, color="#bdbdbd", alpha=0.55,
                        label=f"Energy [Zhou26] ({rec['energy']['ratio_wcap60']*100:.1f}%)")
        ax.plot(np.degrees(gr), half, color="#525252", ls="--", lw=1.0)
        ax.plot(np.degrees(gr), -half, color="#525252", ls="--", lw=1.0)

        # Via A contour
        dg = np.linspace(np.radians(-55), np.radians(200), 220)
        wg = np.linspace(-55, 30, 180)
        D, W = np.meshgrid(dg, wg, indexing="ij")
        in_a = cert_a.in_certified_set(D.ravel(), W.ravel()).reshape(D.shape)
        ax.contourf(np.degrees(D), W, in_a.astype(float), levels=[0.5, 1.5], colors=["#1f77b4"], alpha=0.25)
        ax.contour(np.degrees(D), W, in_a.astype(float), levels=[0.5], colors=["#1f77b4"], linewidths=1.7)
        ax.plot([], [], color="#1f77b4", lw=1.7, label=f"Proposed $V$ ({rec['via_a']['ratio_wcap60']*100:.1f}%)")

        # Via B SOS overlay (deg-4 fast synthesis to draw exact verified contour in ~3s)
        sos_dict = rec.get("via_b_sos") or {}
        if "deg4" in sos_dict:
            cert_b = synthesize_via_b_sos(m, deg_V=4, n_iter=4)
            in_b = cert_b.in_certified_set(D.ravel(), W.ravel()).reshape(D.shape)
            ax.contour(np.degrees(D), W, in_b.astype(float), levels=[0.5], colors=["#d62728"], linestyles="-.", linewidths=1.3)
            ax.plot([], [], color="#d62728", ls="-.", lw=1.3, label=f"SOS deg-4 ({sos_dict['deg4']['ratio_wcap60']*100:.1f}%)")

        # Fault trajectory + B2 marker in Dp=10
        ts = np.linspace(0.0, 0.055 if Dp == 10 else 0.068, 60)
        df = [np.degrees(m.post_fault_state(m.delta0(), t)[0]) for t in ts]
        wf = [m.post_fault_state(m.delta0(), t)[1] for t in ts]
        ax.plot(df, wf, color="#2ca02c", lw=1.5, label="Fault trajectory")
        if Dp == 10.0:
            ax.plot(50.07, 9.99, "o", mfc="#ffdd00", mec="k", ms=5.5, zorder=6, label="Case B2 (46.8 ms)")
        ax.plot(np.degrees(m.delta0()), 0.0, "ko", ms=4.0, zorder=6)
        ax.set_xlim(-50, 200)
        ax.set_ylim(-52, 28)
        ax.set_xlabel(r"Angle $\delta = \theta_1 - \theta_2$ (deg)")
        if idx == 0:
            ax.set_ylabel(r"Rel. freq. $\omega_\delta$ (rad/s)")
        ax.set_title(title_s)
        ax.legend(loc="lower left", framealpha=0.9)

    # Panel (c): sweep bar chart
    ax = axes[2]
    keys = [
        ("N2_circular_H1_Dp5", "Dp=5\nH=1"),
        ("N2_circular_H1_Dp10", "Dp=10\nH=1"),
        ("N2_circular_H1_Dp20", "Dp=20\nH=1"),
        ("N2_circular_H0.5_Dp10", "Dp=10\nH=0.5"),
        ("N2_circular_H2_Dp10", "Dp=10\nH=2"),
        ("N2_insertion_H1_Dp10", "Ins.\nDp=10"),
    ]
    x = np.arange(len(keys))
    en_v = [d12[k]["energy"]["ratio_wcap60"] * 100 for k, _ in keys]
    va_v = [d12[k]["via_a"]["ratio_wcap60"] * 100 for k, _ in keys]
    ax.bar(x - 0.19, en_v, 0.36, color="#8c8c8c", label="Energy [Zhou26]")
    ax.bar(x + 0.19, va_v, 0.36, color="#1f77b4", label="Proposed $V$ (proved)")
    for i in range(len(keys)):
        ax.text(x[i] + 0.19, va_v[i] + 1.2, f"{va_v[i]:.0f}%", ha="center", fontsize=7.2, fontweight="bold")
    ax.set_xticks(x)
    ax.set_xticklabels([lbl for _, lbl in keys])
    ax.set_ylabel(r"Certified ROA area ($|\omega_\delta|\leq 60$, %)")
    ax.set_ylim(0, 78)
    ax.set_title("(c) Conservatism Sweep ($N=2$)")
    ax.legend(loc="upper left", framealpha=0.92)

    fig.tight_layout()
    _save(fig, "fig1_reduced_angle_n2")


def make_fig2_false_positives():
    """Fig. 2: False positives of reduced-angle certificates under voltage droop & inner loops."""
    fp = json.load(open(os.path.join(RES_DIR, "exp2_false_positives.json"), encoding="utf-8"))["cases"]
    fig, axes = plt.subplots(1, 2, figsize=(8.2, 3.35))

    # (a) False positive rates bar chart
    ax = axes[0]
    labels = [f"$n_q={c['params']['nq']:.2f}$\n$\\tau_i={c['params']['tau_i']*1e3:.0f}$ ms" for c in fp]
    x = np.arange(len(labels))
    w = 0.25
    fp_en = [c["reduced_energy_on_2a_with_sag"]["rate_joint_fail"] * 100 for c in fp]
    fp_va2a = [c["reduced_via_a_on_2a_with_sag"]["rate_joint_fail"] * 100 for c in fp]
    fp_va2b = [c["reduced_via_a_on_2b"]["rate_joint_fail"] * 100 for c in fp]
    b1 = ax.bar(x - w, fp_en, w, color="#d62728", label="Energy [Zhou26] (2A w/ sag)")
    b2 = ax.bar(x, fp_va2a, w, color="#ff7f0e", label="Reduced $V$ (2A w/ sag)")
    b3 = ax.bar(x + w, fp_va2b, w, color="#9467bd", label=r"Reduced $V$ (2B, $E_0=1$)")
    for bars in (b1, b2, b3):
        for bar in bars:
            h = bar.get_height()
            ax.text(bar.get_x() + bar.get_width() / 2, h + 0.5, f"{h:.1f}%", ha="center", fontsize=6.8)
    ax.set_xticks(x)
    ax.set_xticklabels(labels)
    ax.set_ylabel("False-positive rate (%)")
    ax.set_ylim(0, 25.5)
    ax.set_title("(a) Reduced-Model Violations on Extended System")
    ax.legend(loc="upper left", framealpha=0.9)

    # (b) Illustrative counterexample trajectory: certified by reduced Energy (and Via A) at tc=40ms in nq=0.20, fails in 2A/2B
    ax = axes[1]
    ext20 = make_extended_network(2, kind="circular", P0=[0.8, -0.8], Dp=10.0, nq=0.20, tau_v=0.05, tau_i=0.010)
    m_red = paper_two_gfm("circular", H=1.0, Dp=10.0)
    tc_test = 0.0405  # < reduced Energy CCT (41.12 ms), > true 2A CCT (38.50 ms)
    d_r, w_r = m_red.post_fault_state(m_red.delta0(), tc_test)
    s_red = m_red.simulate([d_r, w_r], 2.0, dense=True)
    t_ev = np.linspace(0.0, 2.0, 400)
    d_red_t = np.degrees(s_red.sol(t_ev)[0])

    th_p, w_p, E_p = ext20.post_fault_state_2a(tc_test, fault_bus=0, fault_kind="bus_short")
    s_2a = ext20.simulate_2a(th_p, w_p, E_p, T=2.0, t_eval=t_ev, rtol=1e-6, atol=1e-8)
    d_2a_t = np.degrees(s_2a.y[0] - s_2a.y[1])
    E1_2a_t = s_2a.y[4]

    ax.plot(t_ev, d_red_t, "k--", lw=1.5, label=r"Reduced model (stable, $E<E_{\mathrm{cr}}$)")
    ax.plot(t_ev, np.clip(d_2a_t, -20, 380), color="#d62728", lw=1.7, label=r"Extended 2A ($n_q=0.20$, loses sync.)")
    ax.set_ylim(0, 360)
    ax.set_xlabel("Post-fault time (s)")
    ax.set_ylabel(r"Relative angle $\delta(t)$ (deg)")
    ax2 = ax.twinx()
    ax2.plot(t_ev, E1_2a_t, color="#1f77b4", ls=":", lw=1.6, label=r"$E_1(t)$ (2A, right axis)")
    ax2.axhline(0.75, color="#1f77b4", ls="-.", lw=0.9, alpha=0.6)
    ax2.set_ylabel(r"Internal voltage $E_1(t)$ (pu)", color="#1f77b4")
    ax2.tick_params(axis="y", labelcolor="#1f77b4")
    ax2.set_ylim(0.50, 1.15)
    ax.set_title(r"(b) False Positive at $t_c=40.5\,$ms ($<\mathrm{CCT}_{\mathrm{En}}^{\mathrm{red}}$)")
    lines1, lab1 = ax.get_legend_handles_labels()
    lines2, lab2 = ax2.get_legend_handles_labels()
    ax.legend(lines1 + lines2, lab1 + lab2, loc="upper left", fontsize=6.8, framealpha=0.92)

    fig.tight_layout()
    _save(fig, "fig2_false_positives")


def make_fig3_coupled_2a():
    """Fig. 3: Coupled Angle-Voltage Certificate V_2A — (delta,w) slice, (delta,E) slice, and nq sensitivity."""
    n12 = json.load(open(os.path.join(RES_DIR, "exp2_n1_n2.json"), encoding="utf-8"))["cases"]["N2_circular_Dp10"]
    sens = json.load(open(os.path.join(RES_DIR, "exp2_sensitivity.json"), encoding="utf-8"))["rows"]

    ext = make_extended_network(2, kind="circular", P0=[0.8, -0.8], Dp=10.0, nq=0.05, tau_v=0.05, tau_i=0.002)
    c_en = synthesize_coupled_energy_2a(ext)
    c_2a = synthesize_strict_2a(ext, ueps=c_en.ueps, mode="full", n_adv_starts=45)
    d0 = float(ext.theta0[0] - ext.theta0[1])

    fig, axes = plt.subplots(1, 3, figsize=(11.4, 3.55))

    # (a) (delta, w) slice at E=E0
    ax = axes[0]
    dg = np.linspace(d0 - 1.5, d0 + 2.5, 31)
    wg = np.linspace(-40.0, 40.0, 27)
    tr = np.zeros((len(dg), len(wg)), dtype=bool)
    en = np.zeros_like(tr)
    va = np.zeros_like(tr)
    for i, dv in enumerate(dg):
        for j, wv in enumerate(wg):
            th_i, w_i = np.array([dv, 0.0]), np.array([0.5 * wv, -0.5 * wv])
            en[i, j] = c_en.in_certified_set(th_i, w_i, ext.E0)
            va[i, j] = c_2a.in_certified_set(th_i, w_i, ext.E0)
            tr[i, j] = ext.classify_trajectory_2a(th_i, w_i, ext.E0, T=3.2, rtol=1e-4, atol=1e-6, E_safe_stop=c_en.c_star)["joint_ok"]
    Dg, Wg = np.meshgrid(np.degrees(dg), wg, indexing="ij")
    ax.contourf(Dg, Wg, tr.astype(float), levels=[0.5, 1.5], colors=["#c7e9c0"], alpha=0.85)
    ax.contour(Dg, Wg, tr.astype(float), levels=[0.5], colors=["#238b45"], linewidths=1.3)
    ax.contour(Dg, Wg, en.astype(float), levels=[0.5], colors=["#1f77b4"], linestyles="--", linewidths=1.5)
    ax.contour(Dg, Wg, va.astype(float), levels=[0.5], colors=["#d62728"], linewidths=1.8)
    ax.plot(np.degrees(d0), 0.0, "ko", ms=4.0)
    ax.plot([], [], color="#238b45", lw=1.4, label="True joint ROA (2A)")
    ax.plot([], [], color="#1f77b4", ls="--", lw=1.5, label=f"$E_{{\\mathrm{{acop}}}}$ ({n12['slice_2d_dw']['area_ratio_en']*100:.1f}%, 0 viol.)")
    ax.plot([], [], color="#d62728", lw=1.8, label=f"Proposed $V_{{2A}}$ ({n12['slice_2d_dw']['area_ratio_2a']*100:.1f}%, 0 viol.)")
    ax.set_xlabel(r"$\delta = \theta_1 - \theta_2$ (deg)")
    ax.set_ylabel(r"$\omega_\delta$ (rad/s)")
    ax.set_title(r"(a) $(\delta, \omega_\delta)$ Slice ($E=1$ pu)")
    ax.legend(loc="upper right", framealpha=0.92)

    # (b) (delta, E) slice at w=0
    ax = axes[1]
    dg2 = np.linspace(d0 - 1.3, d0 + 1.7, 29)
    Eg = np.linspace(0.70, 1.30, 27)
    tr_j = np.zeros((len(dg2), len(Eg)), dtype=bool)
    tr_s = np.zeros_like(tr_j)
    en_e = np.zeros_like(tr_j)
    va_e = np.zeros_like(tr_j)
    for i, dv in enumerate(dg2):
        for j, ev_s in enumerate(Eg):
            th_i, E_i = np.array([dv, 0.0]), np.array([ev_s, ev_s])
            en_e[i, j] = c_en.in_certified_set(th_i, np.zeros(2), E_i)
            va_e[i, j] = c_2a.in_certified_set(th_i, np.zeros(2), E_i)
            r = ext.classify_trajectory_2a(th_i, np.zeros(2), E_i, T=3.2, rtol=1e-4, atol=1e-6, E_safe_stop=c_en.c_star)
            tr_j[i, j] = r["joint_ok"]
            tr_s[i, j] = r["sync_ok"]
    Dg2, Eg2 = np.meshgrid(np.degrees(dg2), Eg, indexing="ij")
    ax.contourf(Dg2, Eg2, (tr_s & ~tr_j).astype(float), levels=[0.5, 1.5], colors=["#fee0b6"], alpha=0.85)
    ax.contourf(Dg2, Eg2, tr_j.astype(float), levels=[0.5, 1.5], colors=["#c7e9c0"], alpha=0.85)
    ax.contour(Dg2, Eg2, en_e.astype(float), levels=[0.5], colors=["#1f77b4"], linestyles="--", linewidths=1.5)
    ax.contour(Dg2, Eg2, va_e.astype(float), levels=[0.5], colors=["#d62728"], linewidths=1.8)
    ax.axhline(0.75, color="k", ls=":", lw=1.2)
    ax.axhline(1.25, color="k", ls=":", lw=1.2)
    ax.plot(np.degrees(d0), float(ext.E0[0]), "ko", ms=4.0)
    ax.fill_between([], [], [], color="#fee0b6", label="Sync., violates $E$ bounds")
    ax.fill_between([], [], [], color="#c7e9c0", label="True joint ROA")
    ax.plot([], [], color="#1f77b4", ls="--", lw=1.5, label=f"$E_{{\\mathrm{{acop}}}}$ ({n12['slice_2d_dE']['area_ratio_en']*100:.1f}%)")
    ax.plot([], [], color="#d62728", lw=1.8, label=f"$V_{{2A}}$ ({n12['slice_2d_dE']['area_ratio_2a']*100:.1f}%)")
    ax.set_xlabel(r"$\delta = \theta_1 - \theta_2$ (deg)")
    ax.set_ylabel(r"Internal voltage $E_1=E_2$ (pu)")
    ax.set_ylim(0.70, 1.30)
    ax.set_title(r"(b) $(\delta, E)$ Slice ($\omega=0$, Corridor)")
    ax.legend(loc="lower right", fontsize=6.7, framealpha=0.92)

    # (c) Sensitivity vs nq: V_2A vs Decoupled ISS breakdown
    ax = axes[2]
    nq_rows = [r for r in sens if r["label"] in ("nq=0.02", "nq=0.05 (nom)", "nq=0.10", "nq=0.20")]
    nqs = [r["params"]["nq"] for r in nq_rows]
    f_en = [r["mc_frac_en"] * 100 for r in nq_rows]
    f_2a = [r["mc_frac_2a"] * 100 for r in nq_rows]
    nq_lim = nq_rows[0]["nq_max_decoupled_iss"]
    ax.plot(nqs, f_en, "o--", color="#1f77b4", label=r"$E_{\mathrm{acop}}$ (MC 5D)")
    ax.plot(nqs, f_2a, "s-", color="#d62728", lw=1.8, label=r"Proposed $V_{2A}$ (0 viol.)")
    ax.axvline(nq_lim, color="#7f7f7f", ls=":", lw=1.5)
    ax.axvspan(nq_lim, 0.22, color="#f4cccc", alpha=0.35, label=f"Decoupled ISS fails ($n_q>{nq_lim:.3f}$)")
    ax.set_xlim(0.01, 0.215)
    ax.set_ylim(0, 7.5)
    ax.set_xlabel(r"Reactive droop gain $n_q$ (pu)")
    ax.set_ylabel("Certified 5D MC fraction (%)")
    ax.set_title(r"(c) $n_q$ Sweep vs. Decoupled ISS")
    ax.legend(loc="upper left", fontsize=6.9, framealpha=0.92)

    fig.tight_layout()
    _save(fig, "fig3_coupled_voltage_2a")


def make_fig4_level2b_adaptive():
    """Fig. 4: Level 2B Adaptive CCT Recovery (Prop. 2B.2) and tau_i_max vs Hopf across N=1..4."""
    d12 = json.load(open(os.path.join(RES_DIR, "exp2_n1_n2.json"), encoding="utf-8"))
    d34 = json.load(open(os.path.join(RES_DIR, "exp2_n3_n4.json"), encoding="utf-8"))["networks"]
    sw10 = d12["tau_i_sweep"]["Dp10"]
    sw20 = d12["tau_i_sweep"]["Dp20"]

    fig, axes = plt.subplots(1, 2, figsize=(9.4, 3.6))

    # (a) CCT vs tau_i: Fixed theta* vs Adaptive theta(tau_i) vs True 2B
    ax = axes[0]
    tis = [r["tau_i_ms"] for r in sw10]
    ax.plot(tis, [r["cct_true_2b_ms"] for r in sw10], "o--", color="#1f77b4", alpha=0.55, label=r"True 2B ($D_p=10$)")
    ax.plot(tis, [r["cct_cert_2b_optimal_ms"] for r in sw10], "^:", color="#1f77b4", alpha=0.75, label=r"Fixed $\theta_c^*$ ($D_p=10$)")
    ax.plot(tis, [r["cct_cert_2b_ms"] for r in sw10], "o-", color="#1f77b4", lw=2.0, label=r"Adaptive $\theta_c(\tau_i)$ ($D_p=10$)")
    ax.plot(tis, [r["cct_true_2b_ms"] for r in sw20], "s--", color="#d62728", alpha=0.55, label=r"True 2B ($D_p=20$)")
    ax.plot(tis, [r["cct_cert_2b_optimal_ms"] for r in sw20], "v:", color="#d62728", alpha=0.75, label=r"Fixed $\theta_c^*$ ($D_p=20$)")
    ax.plot(tis, [r["cct_cert_2b_ms"] for r in sw20], "s-", color="#d62728", lw=2.0, label=r"Adaptive $\theta_c(\tau_i)$ ($D_p=20$)")
    ax.axvline(sw10[0]["bank_max_tau_loc_ms"], color="#1f77b4", ls="-.", lw=1.0, alpha=0.7)
    ax.set_xlabel(r"Inner current-loop time constant $\tau_i$ (ms)")
    ax.set_ylabel("Certified / True CCT (ms)")
    ax.set_ylim(0, 79)
    ax.set_title(r"(a) Post-Fault CCT Recovery via Adaptive $\theta_c(\tau_i)$")
    ax.legend(loc="upper center", fontsize=6.4, ncol=2, framealpha=0.94)

    # (b) tau_i_loc_max vs Euclidean ISS vs Exact Hopf across N=1..4
    ax = axes[1]
    items = [
        ("N=1\nCirc.", d12["cases"]["N1_inf_circular"]["V_2B_2ms"]),
        ("N=2\nDp=10", d12["cases"]["N2_circular_Dp10"]["V_2B_2ms"]),
        ("N=2\nDp=20", d12["cases"]["N2_circular_Dp20"]["V_2B_2ms"]),
        ("N=3\nRad.", d34["N3_radial_circular"]["V_2B_2ms"]),
        ("N=3\nRing", d34["N3_ring_circular"]["V_2B_2ms"]),
        ("Kundur\nN=4", d34["Kundur_N4_circular"]["V_2B_2ms"]),
    ]
    x = np.arange(len(items))
    w = 0.26
    iss_v = [it[1]["tau_i_loc_iss_eucl_ms"] for it in items]
    sk_v = [it[1]["bank_max_tau_loc_ms"] for it in items]
    hp_v = [it[1]["tau_i_hopf_ms"] for it in items]
    ax.bar(x - w, iss_v, w, color="#9e9e9e", label="Euclidean ISS")
    ax.bar(x, sk_v, w, color="#2ca02c", label=r"Proposed $\tau_{i,\mathrm{loc}}^{\max}$ (proved)")
    ax.bar(x + w, hp_v, w, color="#1f77b4", alpha=0.65, label=r"Exact Hopf $\tau_i^{\mathrm{Hopf}}$")
    for i in range(len(items)):
        pct = 100.0 * sk_v[i] / hp_v[i]
        ax.text(x[i], sk_v[i] + 0.9, f"{pct:.0f}%", ha="center", fontsize=6.9, fontweight="bold", color="#1b5e20")
    ax.set_xticks(x)
    ax.set_xticklabels([it[0] for it in items])
    ax.set_ylabel(r"Max certified / Hopf $\tau_i$ (ms)")
    ax.set_ylim(0, max(hp_v) * 1.15)
    ax.set_title(r"(b) Certified Bandwidth Limit vs. Exact Hopf ($N=1\dots 4$)")
    ax.legend(loc="upper right", framealpha=0.92)

    fig.tight_layout()
    _save(fig, "fig4_level2b_adaptive_hopf")


def make_fig5_scaling_kundur():
    """Fig. 5: Multi-GFM Scaling (N=3 radial/ring CCT + Kundur N=4 post-fault 2B response)."""
    d34 = json.load(open(os.path.join(RES_DIR, "exp2_n3_n4.json"), encoding="utf-8"))["networks"]
    fig, axes = plt.subplots(1, 2, figsize=(9.4, 3.6))

    # (a) CCT comparison across N=3 and Kundur N=4 (showing both optimal and adaptive 2B!)
    ax = axes[0]
    keys = ["N3_radial_circular", "N3_radial_insertion", "N3_ring_circular", "N3_ring_insertion", "Kundur_N4_circular"]
    lbls = ["N=3\nRad. C", "N=3\nRad. I", "N=3\nRing C", "N=3\nRing I", "Kundur\nN=4"]
    x = np.arange(len(keys))
    wb = 0.19
    c_en = [d34[k]["cct_bus3_ms"]["E_acop"] if k != "Kundur_N4_circular" else d34[k]["cct_bus1_ms"]["E_acop"] for k in keys]
    c_2a = [d34[k]["cct_bus3_ms"]["V_2A"] if k != "Kundur_N4_circular" else d34[k]["cct_bus1_ms"]["V_2A"] for k in keys]
    c_2b = [d34[k]["cct_bus3_ms"]["V_2B"] if k != "Kundur_N4_circular" else d34[k]["cct_bus1_ms"]["V_2B"] for k in keys]
    c_tr = [d34[k]["cct_bus3_ms"]["true_2a"] if k != "Kundur_N4_circular" else d34[k]["cct_bus1_ms"]["true_2a"] for k in keys]
    ax.bar(x - 1.5 * wb, c_en, wb, color="#1f77b4", label=r"$E_{\mathrm{acop}}$ (2A)")
    ax.bar(x - 0.5 * wb, c_2a, wb, color="#d62728", label=r"Proposed $V_{2A}$ (2A)")
    ax.bar(x + 0.5 * wb, c_2b, wb, color="#2ca02c", label=r"Adaptive $V_{2B}$ ($\tau_i=2$ ms)")
    ax.bar(x + 1.5 * wb, c_tr, wb, color="#8c8c8c", alpha=0.75, label="True CCT")
    ax.set_xticks(x)
    ax.set_xticklabels(lbls)
    ax.set_ylabel("CCT (ms)")
    ax.set_title(r"(a) Multi-GFM Certified CCT ($N=3$ and Kundur $N=4$)")
    ax.legend(loc="upper left", fontsize=7.0, framealpha=0.92)

    # (b) Kundur N=4 post-fault trajectory at 0.98 * certified adaptive 2B CCT (fast rebuild from JSON)
    ax = axes[1]
    from lyapunov_exp2 import CompositionalCertificate2B
    kun = make_kundur_network(kind="circular", nq=0.05, tau_v=0.05, tau_i=0.002, E_min=0.75, E_max=1.25)
    c_en_k = synthesize_coupled_energy_2a(kun)
    c_2a_k = synthesize_strict_2a(kun, ueps=c_en_k.ueps, mode="full", n_adv_starts=15)
    kv = d34["Kundur_N4_circular"]["V_2B_2ms"]
    c_2b_k = CompositionalCertificate2B(
        ext=kun, cert_2a=c_2a_k, tau_i_cert=0.002, theta_c=kv["theta_c"], w_q=1.0,
        c_s=kv["c_comp"] / (1.0 - kv["theta_c"]), c_comp=kv["c_comp"],
        tau_i_loc_max=kv["bank_max_tau_loc_ms"] * 1e-3,
        tau_i_loc_iss_eucl=kv["tau_i_loc_iss_eucl_ms"] * 1e-3,
        tau_i_hopf=kv["tau_i_hopf_ms"] * 1e-3,
        tau_i_reg_max=kv["tau_i_reg_max_ms"] * 1e-3,
    )
    cct_2b_s = d34["Kundur_N4_circular"]["cct_bus1_ms"]["V_2B"] * 1e-3
    tc_demo = 0.98 * cct_2b_s
    th_d, w_d, E_d, Id_d, Iq_d = kun.post_fault_state_2b(tc_demo, fault_bus=0, fault_kind="bus_short")
    t_eval = np.linspace(0.0, 3.0, 260)
    sol = kun.simulate_2b(th_d, w_d, E_d, Id_d, Iq_d, T=3.0, t_eval=t_eval, rtol=1e-6, atol=1e-8)
    V_tr = np.array([c_2b_k.V_and_Vdot(sol.y[:4, j], sol.y[4:8, j], sol.y[8:12, j], sol.y[12:16, j], sol.y[16:20, j])[0] for j in range(len(t_eval))])

    for k in range(4):
        ax.plot(t_eval, sol.y[8 + k], lw=1.4, label=f"$E_{k+1}(t)$")
    ax.axhline(0.75, color="k", ls=":", lw=1.1, label=r"$[E_{\min}, E_{\max}]$")
    ax.axhline(1.25, color="k", ls=":", lw=1.1)
    ax.set_ylim(0.72, 1.28)
    ax.set_xlabel("Post-fault time (s)")
    ax.set_ylabel(r"Internal voltages $E_k(t)$ (pu)")
    ax2 = ax.twinx()
    ax2.plot(t_eval, V_tr, "k--", lw=1.6, label=r"$V_{\mathrm{comp}}(t)$")
    ax2.set_ylabel(r"$V_{\mathrm{comp}}(t)$ (strict decay)")
    ax.set_title(rf"(b) Kundur $N=4$ Post-Fault ($t_c={tc_demo*1e3:.1f}\,$ms, 2B)")
    l1, lb1 = ax.get_legend_handles_labels()
    l2, lb2 = ax2.get_legend_handles_labels()
    ax.legend(l1 + l2, lb1 + lb2, loc="upper right", bbox_to_anchor=(0.98, 0.90), ncol=2, fontsize=6.6, framealpha=0.94)

    fig.tight_layout()
    _save(fig, "fig5_scaling_n3_kundur")


def main():
    _setup_ieee_style()
    print("=== Gerando 5 figuras IEEE em artigo/figuras/ ===", flush=True)
    make_fig1_reduced_angle()
    make_fig2_false_positives()
    make_fig3_coupled_2a()
    make_fig4_level2b_adaptive()
    make_fig5_scaling_kundur()
    print("=== 5 figuras IEEE concluidas ===", flush=True)


if __name__ == "__main__":
    main()
