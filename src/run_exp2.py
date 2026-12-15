"""Experimento 2 — Runner Completo de Benchmarks, Sensibilidade, Escalonamento (N=1..4 Kundur)
e Geracao de Figuras e JSONs Finais em resultados/.

Artefatos gerados:
  - resultados/exp2_false_positives.json
  - resultados/exp2_n1_n2.json
  - resultados/exp2_sensitivity.json
  - resultados/exp2_n3_n4.json
  - resultados/exp2_n2_tensao_lacos.png
  - resultados/exp2_n3_n4_escalonamento.png
"""
from __future__ import annotations

import json
import os
import sys
import time
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from gfm_core import paper_two_gfm, single_gfm_infinite_bus
from lyapunov_exp1 import synthesize_via_a_1dof, find_ueps_principal
from gfm_extended import (
    GFMExtendedNetwork,
    make_extended_network,
    make_kundur_network,
    diagnose_reduced_false_positives_n2,
)
from lyapunov_exp2 import (
    synthesize_coupled_energy_2a,
    synthesize_strict_2a,
    synthesize_compositional_2b,
    synthesize_best_compositional_2b,
    check_decoupled_iss_2a,
    adversarial_audit_2a,
    adversarial_audit_2b,
    compute_hopf_tau_i_limit,
    _sample_whitened_2a,
)

OUT_DIR = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "resultados")
os.makedirs(OUT_DIR, exist_ok=True)


def _save_json(fname: str, data: dict):
    path = os.path.join(OUT_DIR, fname)
    with open(path, "w", encoding="utf-8") as f:
        json.dump(data, f, indent=2, ensure_ascii=False)
    print(f"[SALVO] {path}", flush=True)


# ============================================================================
# 1. Diagnostico de Falsos Positivos dos Modelos Reduzidos (2609.36978 e Exp. 1)
# ============================================================================
def run_false_positives() -> dict:
    print("\n=== [1/4] Diagnostico de Falsos Positivos dos Modelos Reduzidos ===", flush=True)
    t0 = time.perf_counter()
    cases = []
    # (a) N=2 circular Dp=10 variando (nq, tau_v, tau_i) com E(0)=1.0 pu
    for nq, tau_v, tau_i in [
        (0.05, 0.05, 0.002),
        (0.10, 0.05, 0.005),
        (0.20, 0.05, 0.010),
    ]:
        r = diagnose_reduced_false_positives_n2(
            kind="circular", Dp=10.0, H=1.0, nq=nq, tau_v=tau_v, tau_i=tau_i,
            E_min=0.75, E_max=1.25, n_samples=150, seed=42,
        )
        # Adiciona tambem teste com afundamento inicial realista E(0) em [0.78, 1.02] (pos-falta!)
        rel_model = paper_two_gfm("circular", H=1.0, Dp=10.0)
        a_en, b_en, _ = rel_model.energy_set_interval()
        via_a_red = synthesize_via_a_1dof(rel_model, prove_interval=False)
        ext = make_extended_network(
            2, topology="radial", kind="circular", H=1.0, Dp=10.0, P0=[0.8, -0.8],
            nq=nq, tau_v=tau_v, tau_i=tau_i, E_min=0.75, E_max=1.25,
        )
        rng = np.random.default_rng(100 + int(nq * 100))

        def _sag_test(cert_fn, d_lo, d_hi, w_lo, w_hi, n_pts=150):
            n_sf, n_vf, n_jf = 0, 0, 0
            min_e = 10.0
            tested = 0
            for _ in range(n_pts * 30):
                dv = float(rng.uniform(d_lo, d_hi))
                wv = float(rng.uniform(w_lo, w_hi))
                if not bool(cert_fn(dv, wv)):
                    continue
                E_init = rng.uniform(0.77, 1.00, 2)
                res = ext.classify_trajectory_2a(np.array([dv, 0.0]), np.array([0.5 * wv, -0.5 * wv]), E_init, T=5.0)
                tested += 1
                min_e = min(min_e, res["min_E"])
                if not res["sync_ok"]:
                    n_sf += 1
                if not res["volt_ok"]:
                    n_vf += 1
                if not res["joint_ok"]:
                    n_jf += 1
                if tested >= n_pts:
                    break
            return dict(
                n_tested=tested, n_sync_fail=n_sf, n_volt_fail=n_vf, n_joint_fail=n_jf,
                rate_sync_fail=float(n_sf / max(tested, 1)),
                rate_volt_fail=float(n_vf / max(tested, 1)),
                rate_joint_fail=float(n_jf / max(tested, 1)),
                worst_min_E=float(min_e),
            )

        r["reduced_energy_on_2a_with_sag"] = _sag_test(lambda d, w: rel_model.in_energy_set(d, w)[0], a_en, b_en, -30.0, 30.0)
        r["reduced_via_a_on_2a_with_sag"] = _sag_test(lambda d, w: via_a_red.in_certified_set(d, w)[0], via_a_red.d_min, via_a_red.d_max, -40.0, 40.0)

        # CCT pos-falta bus_short: reduzido (sem ver E) vs verdadeiro 2A e 2B
        cct_true_2a = ext.cct_2a(lambda th, w, E: ext.classify_trajectory_2a(th, w, E, T=5.0)["joint_ok"], fault_bus=0, fault_kind="bus_short")
        cct_red_en = ext.cct_2a(lambda th, w, E: bool(rel_model.in_energy_set(th[0] - th[1], w[0] - w[1])[0]), fault_bus=0, fault_kind="bus_short")
        cct_red_va = ext.cct_2a(lambda th, w, E: bool(via_a_red.in_certified_set(th[0] - th[1], w[0] - w[1])[0]), fault_bus=0, fault_kind="bus_short")
        r["cct_bus_short_ms"] = dict(
            true_2a_joint=round(cct_true_2a * 1e3, 2),
            reduced_energy=round(cct_red_en * 1e3, 2),
            reduced_via_a=round(cct_red_va * 1e3, 2),
            reduced_via_a_is_nonconservative=bool(cct_red_va > cct_true_2a + 1e-4),
            reduced_energy_is_nonconservative=bool(cct_red_en > cct_true_2a + 1e-4),
        )
        cases.append(r)
        print(
            f"  nq={nq:.2f}, tau_i={tau_i*1e3:.0f}ms: jump {r['critical_jump_deg']['reduced_energy']:.2f} -> "
            f"2A={r['critical_jump_deg']['ext_2a_sync']:.2f} / 2B={r['critical_jump_deg']['ext_2b_sync']:.2f} deg | "
            f"FP_2B(ViaA)={r['reduced_via_a_on_2b']['n_joint_fail']}/{r['reduced_via_a_on_2b']['n_tested']} | "
            f"FP_sag(En)={r['reduced_energy_on_2a_with_sag']['n_joint_fail']}/{r['reduced_energy_on_2a_with_sag']['n_tested']} "
            f"(volt={r['reduced_energy_on_2a_with_sag']['n_volt_fail']})",
            flush=True,
        )

    out = dict(elapsed_s=float(time.perf_counter() - t0), cases=cases)
    _save_json("exp2_false_positives.json", out)
    return out


# ============================================================================
# 2. Benchmark N=1 e N=2 Completo (Nivel 2A + Nivel 2B + Cortes 2D)
# ============================================================================
def _eval_mc_2a(ext: GFMExtendedNetwork, c_en, c_2a, n_samples: int, box_ang: float, box_w: float,
                box_E: float, seed: int = 0, red_rel_model=None) -> dict:
    """Monte Carlo 3D/4D/ND para Nivel 2A: classifica roa_true estendida (sincronismo + corredor tensao)
    e mede fracao certificada e violacoes de E_acop, V_2A e (opcional) energia reduzida."""
    rng = np.random.default_rng(seed)
    n = ext.N
    th0, E0 = ext.theta0, ext.E0
    TH = th0 + rng.uniform(-box_ang, box_ang, (n_samples, n))
    if not ext.has_inf:
        TH -= TH[:, :1]
    W = rng.uniform(-box_w, box_w, (n_samples, n))
    if not ext.has_inf:
        # 50% com modo CoI pequeno (relevante para dinamica relativa), 50% geral
        half = n_samples // 2
        W[:half] -= (W[:half] @ ext.M)[:, None] / float(np.sum(ext.M))
    E_arr = np.clip(E0 + rng.uniform(-box_E, box_E, (n_samples, n)), ext.E_min + 0.005, ext.E_max - 0.005)

    true_sync = np.zeros(n_samples, dtype=bool)
    true_joint = np.zeros(n_samples, dtype=bool)
    in_en = np.zeros(n_samples, dtype=bool)
    in_2a = np.zeros(n_samples, dtype=bool)
    in_red = np.zeros(n_samples, dtype=bool)
    sat_counts = np.zeros(n + 1, dtype=int)
    sat_cert_2a = np.zeros(n + 1, dtype=int)
    worst_min_E_cert = 10.0
    worst_max_E_cert = 0.0

    t0 = time.perf_counter()
    for i in range(n_samples):
        th_i, w_i, E_i = TH[i], W[i], E_arr[i]
        ev = ext.eval_electrical(th_i, E_i, need_U=False)
        ns = int(np.sum(ev["sat_mask"]))
        sat_counts[ns] += 1

        in_en[i] = c_en.in_certified_set(th_i, w_i, E_i)
        in_2a[i] = c_2a.in_certified_set(th_i, w_i, E_i)
        if in_2a[i]:
            sat_cert_2a[ns] += 1
        if red_rel_model is not None:
            if n == 1:
                in_red[i] = bool(red_rel_model.in_energy_set(th_i[0], w_i[0])[0])
            elif n == 2:
                in_red[i] = bool(red_rel_model.in_energy_set(th_i[0] - th_i[1], w_i[0] - w_i[1])[0])

        res = ext.classify_trajectory_2a(th_i, w_i, E_i, T=5.0, rtol=1e-5, atol=1e-7, E_safe_stop=c_en.c_star)
        true_sync[i] = res["sync_ok"]
        true_joint[i] = res["joint_ok"]
        if in_2a[i]:
            worst_min_E_cert = min(worst_min_E_cert, res["min_E"])
            worst_max_E_cert = max(worst_max_E_cert, res["max_E"])

    nt = int(true_joint.sum())
    n_en_ok = int((in_en & true_joint).sum())
    n_2a_ok = int((in_2a & true_joint).sum())
    viol_en = int((in_en & ~true_joint).sum())
    viol_2a = int((in_2a & ~true_joint).sum())
    viol_red = int((in_red & ~true_joint).sum()) if red_rel_model is not None else None
    n_red_tot = int(in_red.sum()) if red_rel_model is not None else None
    return dict(
        n_samples=n_samples,
        elapsed_s=float(time.perf_counter() - t0),
        n_true_sync=int(true_sync.sum()),
        n_true_joint=nt,
        n_cert_en=int(in_en.sum()),
        n_cert_2a=int(in_2a.sum()),
        frac_en=float(n_en_ok / max(nt, 1)),
        frac_2a=float(n_2a_ok / max(nt, 1)),
        gain_2a_vs_en=float(n_2a_ok / max(n_en_ok, 1)) if n_en_ok > 0 else float(n_2a_ok),
        viol_en=viol_en,
        viol_2a=viol_2a,
        n_cert_red=n_red_tot,
        viol_red=viol_red,
        sat_counts_mc=sat_counts.tolist(),
        sat_counts_cert_2a=sat_cert_2a.tolist(),
        cert_2a_min_E_traj=float(worst_min_E_cert) if worst_min_E_cert < 9.0 else None,
        cert_2a_max_E_traj=float(worst_max_E_cert) if worst_max_E_cert > 0.0 else None,
    )


def run_n1_n2_benchmark() -> tuple[dict, dict]:
    print("\n=== [2/4] Benchmark Completo N=1 e N=2 (2A + 2B + Cortes 2D) ===", flush=True)
    t0 = time.perf_counter()
    results = {}
    plot_cache = {}

    specs = [
        ("N1_inf_circular", dict(N=1, kind="circular", infinite_bus=True, P0=[0.8], Dp=10.0), single_gfm_infinite_bus("circular", Dp=10.0)),
        ("N1_inf_insertion", dict(N=1, kind="insertion", infinite_bus=True, P0=[0.8], Dp=10.0), single_gfm_infinite_bus("insertion", Dp=10.0)),
        ("N2_circular_Dp10", dict(N=2, kind="circular", infinite_bus=False, P0=[0.8, -0.8], Dp=10.0), paper_two_gfm("circular", Dp=10.0)),
        ("N2_circular_Dp20", dict(N=2, kind="circular", infinite_bus=False, P0=[0.8, -0.8], Dp=20.0), paper_two_gfm("circular", Dp=20.0)),
        ("N2_insertion_Dp10", dict(N=2, kind="insertion", infinite_bus=False, P0=[0.8, -0.8], Dp=10.0), paper_two_gfm("insertion", Dp=10.0)),
    ]

    for label, kw, red_model in specs:
        t_c = time.perf_counter()
        ext = make_extended_network(nq=0.05, tau_v=0.05, tau_i=0.002, E_min=0.75, E_max=1.25, **kw)
        c_en = synthesize_coupled_energy_2a(ext)
        c_2a = synthesize_strict_2a(ext, ueps=c_en.ueps, mode="full", n_adv_starts=60)
        aud_2a = adversarial_audit_2a(c_2a, n_starts=25)
        bnds_2a = c_2a.local_quadratic_bounds()
        diss = check_decoupled_iss_2a(ext)

        # MC 1000 amostras 3D/4D
        mc = _eval_mc_2a(ext, c_en, c_2a, n_samples=1000, box_ang=1.6, box_w=32.0, box_E=0.22, seed=11, red_rel_model=red_model)

        # CCT falta trifasica bus_short na barra 0
        cct_true = ext.cct_2a(lambda th, w, E: ext.classify_trajectory_2a(th, w, E, T=5.0, E_safe_stop=c_en.c_star)["joint_ok"], fault_bus=0, fault_kind="bus_short")
        cct_en = ext.cct_2a(lambda th, w, E: c_en.in_certified_set(th, w, E), fault_bus=0, fault_kind="bus_short")
        cct_2a = ext.cct_2a(lambda th, w, E: c_2a.in_certified_set(th, w, E), fault_bus=0, fault_kind="bus_short")

        # Nivel 2B para tau_i = 2 ms
        c_2b = synthesize_best_compositional_2b(ext, ueps=c_en.ueps, cert_2a_full=c_2a, tau_i_eval=0.002, n_samples_reg=250)
        aud_2b = adversarial_audit_2b(c_2b, n_starts=18)
        cct_true_2b = ext.cct_2b(lambda th, w, E, Id, Iq: ext.classify_trajectory_2b(th, w, E, Id, Iq, T=4.5)["joint_ok"], fault_bus=0, fault_kind="bus_short")
        cct_cert_2b = ext.cct_2b(lambda th, w, E, Id, Iq: c_2b.in_certified_set(th, w, E, Id, Iq), fault_bus=0, fault_kind="bus_short")

        entry = dict(
            label=label,
            elapsed_s=float(time.perf_counter() - t_c),
            E_acop=dict(Ecr=c_en.Ecr_uep, c_volt=c_en.c_volt, c_star=c_en.c_star, limiting=c_en.stats["limiting_constraint"]),
            V_2A=dict(
                variant=c_2a.stats.get("selected_variant"),
                c_star=c_2a.c_star,
                c_volt=c_2a.c_volt,
                lmi_proved=c_2a.lmi_proved,
                bounds=bnds_2a,
                audit=aud_2a,
            ),
            decoupled_iss_2a=diss,
            mc_2a=mc,
            cct_2a_ms=dict(true=round(cct_true * 1e3, 2), E_acop=round(cct_en * 1e3, 2), V_2A=round(cct_2a * 1e3, 2)),
            V_2B_2ms=dict(
                selected_2a_variant=c_2b.sk_constants.get("selected_2a_variant"),
                tau_i_hopf_ms=round(c_2b.tau_i_hopf * 1e3, 3),
                tau_i_loc_sk_ms=round(c_2b.tau_i_loc_max * 1e3, 3),
                bank_max_tau_loc_ms=round(c_2b.sk_constants["bank_max_tau_i_loc_max"] * 1e3, 3),
                tau_i_loc_iss_eucl_ms=round(c_2b.tau_i_loc_iss_eucl * 1e3, 3),
                tau_i_reg_max_ms=round(c_2b.tau_i_reg_max * 1e3, 3),
                c_s=c_2b.c_s,
                c_comp=c_2b.c_comp,
                theta_c=c_2b.theta_c,
                audit=aud_2b,
                cct_true_2b_ms=round(cct_true_2b * 1e3, 2),
                cct_cert_2b_ms=round(cct_cert_2b * 1e3, 2),
            ),
        )
        results[label] = entry
        print(
            f"  {label:18s}: MC 2A E_acop={mc['frac_en']*100:5.1f}% -> V_2A={mc['frac_2a']*100:5.1f}% "
            f"({mc['gain_2a_vs_en']:.2f}x, viol={mc['viol_2a']}, red_viol={mc['viol_red']}) | "
            f"CCT 2A {cct_en*1e3:.1f}->{cct_2a*1e3:.1f}/{cct_true*1e3:.1f}ms | "
            f"2B tau_loc={c_2b.sk_constants['bank_max_tau_i_loc_max']*1e3:.2f}/{c_2b.tau_i_hopf*1e3:.2f}ms",
            flush=True,
        )

        # Cortes 2D de alta resolucao para N2_circular_Dp10 e N2_circular_Dp20
        if label in ("N2_circular_Dp10", "N2_circular_Dp20"):
            d0 = float(ext.theta0[0] - ext.theta0[1])
            # Corte (delta, w_delta) com E = E0
            dg = np.linspace(d0 - 1.8, d0 + 2.6, 57)
            wg = np.linspace(-45.0, 45.0, 45)
            true_dw = np.zeros((len(dg), len(wg)), dtype=bool)
            en_dw = np.zeros_like(true_dw)
            v2a_dw = np.zeros_like(true_dw)
            red_en_dw = np.zeros_like(true_dw)
            red_va_dw = np.zeros_like(true_dw)
            via_a_red = synthesize_via_a_1dof(red_model, prove_interval=False)
            for i, dv in enumerate(dg):
                for j, wv in enumerate(wg):
                    th_i = np.array([dv, 0.0])
                    w_i = np.array([0.5 * wv, -0.5 * wv])
                    true_dw[i, j] = ext.classify_trajectory_2a(th_i, w_i, ext.E0, T=4.5, rtol=1e-5, atol=1e-7, E_safe_stop=c_en.c_star)["joint_ok"]
                    en_dw[i, j] = c_en.in_certified_set(th_i, w_i, ext.E0)
                    v2a_dw[i, j] = c_2a.in_certified_set(th_i, w_i, ext.E0)
                    red_en_dw[i, j] = bool(red_model.in_energy_set(dv, wv)[0])
                    red_va_dw[i, j] = bool(via_a_red.in_certified_set(dv, wv)[0])

            # Corte (delta, E1=E2=E) com w = 0
            dg2 = np.linspace(d0 - 1.5, d0 + 1.8, 55)
            Eg = np.linspace(0.70, 1.30, 43)
            true_dE = np.zeros((len(dg2), len(Eg)), dtype=bool)
            sync_dE = np.zeros_like(true_dE)
            en_dE = np.zeros_like(true_dE)
            v2a_dE = np.zeros_like(true_dE)
            for i, dv in enumerate(dg2):
                for j, Ev in enumerate(Eg):
                    th_i = np.array([dv, 0.0])
                    E_i = np.array([Ev, Ev])
                    r_t = ext.classify_trajectory_2a(th_i, np.zeros(2), E_i, T=4.5, rtol=1e-5, atol=1e-7, E_safe_stop=c_en.c_star)
                    true_dE[i, j] = r_t["joint_ok"]
                    sync_dE[i, j] = r_t["sync_ok"]
                    en_dE[i, j] = c_en.in_certified_set(th_i, np.zeros(2), E_i)
                    v2a_dE[i, j] = c_2a.in_certified_set(th_i, np.zeros(2), E_i)

            nt_dw = int(true_dw.sum())
            nt_dE = int(true_dE.sum())
            entry["slice_2d_dw"] = dict(
                area_ratio_en=float((en_dw & true_dw).sum() / max(nt_dw, 1)),
                area_ratio_2a=float((v2a_dw & true_dw).sum() / max(nt_dw, 1)),
                gain_2a_vs_en=float((v2a_dw & true_dw).sum() / max((en_dw & true_dw).sum(), 1)),
                viol_en=int((en_dw & ~true_dw).sum()),
                viol_2a=int((v2a_dw & ~true_dw).sum()),
                viol_red_en=int((red_en_dw & ~true_dw).sum()),
                viol_red_va=int((red_va_dw & ~true_dw).sum()),
            )
            entry["slice_2d_dE"] = dict(
                area_ratio_en=float((en_dE & true_dE).sum() / max(nt_dE, 1)),
                area_ratio_2a=float((v2a_dE & true_dE).sum() / max(nt_dE, 1)),
                viol_en=int((en_dE & ~true_dE).sum()),
                viol_2a=int((v2a_dE & ~true_dE).sum()),
            )
            print(
                f"    Slice (d,w) {label}: E_acop={entry['slice_2d_dw']['area_ratio_en']*100:.1f}% -> "
                f"V_2A={entry['slice_2d_dw']['area_ratio_2a']*100:.1f}% ({entry['slice_2d_dw']['gain_2a_vs_en']:.2f}x, "
                f"viol_2a={entry['slice_2d_dw']['viol_2a']}, viol_red_en={entry['slice_2d_dw']['viol_red_en']}, "
                f"viol_red_va={entry['slice_2d_dw']['viol_red_va']})",
                flush=True,
            )
            if label == "N2_circular_Dp10":
                plot_cache["N2_Dp10_slices"] = dict(
                    dg=dg, wg=wg, true_dw=true_dw, en_dw=en_dw, v2a_dw=v2a_dw, red_en_dw=red_en_dw, red_va_dw=red_va_dw,
                    dg2=dg2, Eg=Eg, true_dE=true_dE, sync_dE=sync_dE, en_dE=en_dE, v2a_dE=v2a_dE, d0=d0,
                )

    # Varredura completa Nivel 2B em tau_i in {0.5, 2.0, 5.0, 10.0} ms para N2_circular_Dp10 e Dp20
    tau_i_sweep = {}
    for Dp_v in (10.0, 20.0):
        rows = []
        ext_base = make_extended_network(2, kind="circular", P0=[0.8, -0.8], Dp=Dp_v, nq=0.05, tau_v=0.05, tau_i=0.002)
        c_en_b = synthesize_coupled_energy_2a(ext_base)
        c_2a_b = synthesize_strict_2a(ext_base, ueps=c_en_b.ueps, mode="full", n_adv_starts=50)
        for ti_ms in (0.5, 2.0, 5.0, 10.0):
            ti = ti_ms * 1e-3
            ext_t = make_extended_network(2, kind="circular", P0=[0.8, -0.8], Dp=Dp_v, nq=0.05, tau_v=0.05, tau_i=ti)
            c_2b = synthesize_best_compositional_2b(ext_t, ueps=c_en_b.ueps, cert_2a_full=c_2a_b, tau_i_eval=ti, n_samples_reg=240)
            aud_2b = adversarial_audit_2b(c_2b, n_starts=16)

            # Verifica 0 violacoes em 120 amostras MC na ROA verdadeira 2B (mistura de caixa + Cholesky em Omega_{c_comp})
            rng_2b = np.random.default_rng(300 + int(Dp_v) + int(ti_ms * 10))
            n_mc_2b = 120
            n_cert_mc = 0
            n_viol_mc = 0
            n_true_mc = 0
            for k in range(n_mc_2b):
                dv = float(ext_t.theta0[0] + rng_2b.uniform(-1.3, 1.5))
                wv = float(rng_2b.uniform(-24.0, 24.0))
                th_i = np.array([dv, 0.0])
                w_i = np.array([0.5 * wv, -0.5 * wv])
                E_i = np.clip(ext_t.E0 + rng_2b.uniform(-0.18, 0.18, 2), ext_t.E_min + 0.01, ext_t.E_max - 0.01)
                ev_i = ext_t.eval_electrical(th_i, E_i, need_U=False)
                # Pequena perturbacao inicial de corrente (camada limite nao nula!)
                dId = rng_2b.uniform(-0.10, 0.10, 2)
                dIq = rng_2b.uniform(-0.10, 0.10, 2)
                Id_i, Iq_i = ev_i["Id_ref"] + dId, ev_i["Iq_ref"] + dIq
                in_c = c_2b.in_certified_set(th_i, w_i, E_i, Id_i, Iq_i)
                res_t = ext_t.classify_trajectory_2b(th_i, w_i, E_i, Id_i, Iq_i, T=4.5)
                if res_t["joint_ok"]:
                    n_true_mc += 1
                if in_c:
                    n_cert_mc += 1
                    if not res_t["joint_ok"]:
                        n_viol_mc += 1

            cct_true_2b = ext_t.cct_2b(lambda th, w, E, Id, Iq: ext_t.classify_trajectory_2b(th, w, E, Id, Iq, T=4.5)["joint_ok"], fault_bus=0, fault_kind="bus_short")
            cct_cert_2b = ext_t.cct_2b(lambda th, w, E, Id, Iq: c_2b.in_certified_set(th, w, E, Id, Iq), fault_bus=0, fault_kind="bus_short")

            c_2b_opt = synthesize_best_compositional_2b(ext_t, ueps=c_en_b.ueps, cert_2a_full=c_2a_b, tau_i_eval=ti, n_samples_reg=240, theta_mode="optimal")
            cct_opt_2b = ext_t.cct_2b(lambda th, w, E, Id, Iq: c_2b_opt.in_certified_set(th, w, E, Id, Iq), fault_bus=0, fault_kind="bus_short")
            rows.append(dict(
                tau_i_ms=ti_ms,
                selected_2a_variant=c_2b.sk_constants.get("selected_2a_variant"),
                theta_mode=c_2b.sk_constants.get("theta_mode", "adaptive"),
                theta_star=c_2b.sk_constants.get("theta_star"),
                theta_min=c_2b.sk_constants.get("theta_min"),
                theta_max=c_2b.sk_constants.get("theta_max"),
                lambda_min_sk=c_2b.sk_constants.get("lambda_min_sk"),
                rad_xf=c_2b.sk_constants.get("rad_xf"),
                tau_i_hopf_ms=round(c_2b.tau_i_hopf * 1e3, 3),
                bank_max_tau_loc_ms=round(c_2b.sk_constants["bank_max_tau_i_loc_max"] * 1e3, 3),
                tau_i_loc_iss_eucl_ms=round(c_2b.tau_i_loc_iss_eucl * 1e3, 3),
                tau_i_reg_max_ms=round(c_2b.tau_i_reg_max * 1e3, 3),
                c_s=c_2b.c_s,
                c_comp=c_2b.c_comp,
                theta_c=c_2b.theta_c,
                mc_2b_true=n_true_mc,
                mc_2b_cert=n_cert_mc,
                mc_2b_frac=float(n_cert_mc / max(n_true_mc, 1)),
                mc_2b_viol=n_viol_mc,
                cct_true_2b_ms=round(cct_true_2b * 1e3, 2),
                cct_cert_2b_optimal_ms=round(cct_opt_2b * 1e3, 2),
                cct_cert_2b_ms=round(cct_cert_2b * 1e3, 2),
                max_vdot_over_v_2b=aud_2b["max_vdot_over_v_adv"],
            ))
            print(
                f"  2B Dp={Dp_v:.0f} tau_i={ti_ms:4.1f}ms ({c_2b.sk_constants.get('selected_2a_variant'):12s}): "
                f"c_comp={c_2b.c_comp:.4f}, MC={n_cert_mc}/{n_true_mc} (viol={n_viol_mc}), "
                f"CCT={cct_cert_2b*1e3:.1f}/{cct_true_2b*1e3:.1f}ms, tau_loc={c_2b.sk_constants['bank_max_tau_i_loc_max']*1e3:.2f}ms",
                flush=True,
            )
        tau_i_sweep[f"Dp{int(Dp_v)}"] = rows
    plot_cache["tau_i_sweep"] = tau_i_sweep

    out = dict(elapsed_s=float(time.perf_counter() - t0), cases=results, tau_i_sweep=tau_i_sweep)
    _save_json("exp2_n1_n2.json", out)
    return out, plot_cache


# ============================================================================
# 3. Varredura de Sensibilidade em (nq, tau_v, Dp, corredor tensao, Q*=0)
# ============================================================================
def run_sensitivity() -> dict:
    print("\n=== [3/4] Varredura de Sensibilidade (nq, tau_v, Dp, E_min/E_max, Q*=0) ===", flush=True)
    t0 = time.perf_counter()
    rows = []

    configs = [
        ("nq=0.02", dict(nq=0.02, tau_v=0.05, Dp=10.0, E_min=0.75, E_max=1.25, Q_star=None)),
        ("nq=0.05 (nom)", dict(nq=0.05, tau_v=0.05, Dp=10.0, E_min=0.75, E_max=1.25, Q_star=None)),
        ("nq=0.10", dict(nq=0.10, tau_v=0.05, Dp=10.0, E_min=0.75, E_max=1.25, Q_star=None)),
        ("nq=0.20", dict(nq=0.20, tau_v=0.05, Dp=10.0, E_min=0.75, E_max=1.25, Q_star=None)),
        ("tau_v=0.02s", dict(nq=0.05, tau_v=0.02, Dp=10.0, E_min=0.75, E_max=1.25, Q_star=None)),
        ("tau_v=0.20s", dict(nq=0.05, tau_v=0.20, Dp=10.0, E_min=0.75, E_max=1.25, Q_star=None)),
        ("Dp=20", dict(nq=0.05, tau_v=0.05, Dp=20.0, E_min=0.75, E_max=1.25, Q_star=None)),
        ("corridor [0.80,1.20]", dict(nq=0.05, tau_v=0.05, Dp=10.0, E_min=0.80, E_max=1.20, Q_star=None)),
        ("Q*=0 (shifted SEP)", dict(nq=0.05, tau_v=0.05, Dp=10.0, E_min=0.75, E_max=1.25, Q_star=0.0)),
    ]

    for lbl, cfg in configs:
        ext = make_extended_network(2, kind="circular", P0=[0.8, -0.8], tau_i=0.002, **cfg)
        c_en = synthesize_coupled_energy_2a(ext)
        c_2a = synthesize_strict_2a(ext, ueps=c_en.ueps, mode="full", n_adv_starts=45)
        aud = adversarial_audit_2a(c_2a, n_starts=16)
        diss = check_decoupled_iss_2a(ext)
        mc = _eval_mc_2a(ext, c_en, c_2a, n_samples=400, box_ang=1.5, box_w=30.0, box_E=0.20, seed=77)
        c_2b = synthesize_best_compositional_2b(ext, ueps=c_en.ueps, cert_2a_full=c_2a, tau_i_eval=0.002, n_samples_reg=180)
        rows.append(dict(
            label=lbl,
            params={k: v for k, v in cfg.items() if k != "Q_star"} | dict(Q_star_mode="zero" if cfg["Q_star"] == 0.0 else "matched"),
            E0_sep=ext.E0.tolist(),
            Ecr_2a=c_en.Ecr_uep,
            c_volt_2a=c_2a.c_volt,
            c_star_2a=c_2a.c_star,
            lambda_min=c_2a.lambda_min,
            decoupled_iss_passes=diss["decoupled_iss_passes"],
            nq_max_decoupled_iss=diss["nq_max_decoupled_iss"],
            mc_frac_en=mc["frac_en"],
            mc_frac_2a=mc["frac_2a"],
            mc_gain=mc["gain_2a_vs_en"],
            viol_en=mc["viol_en"],
            viol_2a=mc["viol_2a"],
            max_vdot_over_v_adv=aud["max_vdot_over_v_adv"],
            tau_i_hopf_ms=round(c_2b.tau_i_hopf * 1e3, 2),
            tau_i_loc_sk_ms=round(c_2b.sk_constants["bank_max_tau_i_loc_max"] * 1e3, 2),
        ))
        print(
            f"  {lbl:22s}: E_acop={mc['frac_en']*100:4.1f}% -> V_2A={mc['frac_2a']*100:4.1f}% ({mc['gain_2a_vs_en']:.2f}x, viol={mc['viol_2a']}) | "
            f"ISS_dec={diss['decoupled_iss_passes']} (nq_max={diss['nq_max_decoupled_iss']:.3f}) | "
            f"tau_SK={c_2b.sk_constants['bank_max_tau_i_loc_max']*1e3:.2f}ms",
            flush=True,
        )

    out = dict(elapsed_s=float(time.perf_counter() - t0), rows=rows)
    _save_json("exp2_sensitivity.json", out)
    return out


def _verify_whitened_trajectories(ext: GFMExtendedNetwork, c_en, c_2a, c_2b, n_2a: int = 30, n_2b: int = 25, T: float = 5.0, seed: int = 0) -> tuple[dict, dict]:
    """Verificacao direta no dominio do tempo em amostras Cholesky-whitened DENTRO de
    Omega_{c*}^0 (2A) e Omega_{c_comp}^0 (2B, com tilde_x_f(0) != 0), eliminando o problema
    de 0 acertos da amostragem uniforme em caixas 8D-11D."""
    Q = ext.orthonormal_basis_theta()
    n_r = Q.shape[1]
    n = ext.N
    rng = np.random.default_rng(seed + 4242)

    # 2A
    tested_2a, viol_2a = 0, 0
    min_E_2a, max_E_2a = 10.0, 0.0
    for k in range(n_2a * 40):
        th, w, E, _ = _sample_whitened_2a(c_2a, c_2a.c_star, rng, n_r, Q, k)
        if np.any(E <= ext.E_min) or np.any(E >= ext.E_max):
            continue
        if not c_2a.in_certified_set(th, w, E):
            continue
        res = ext.classify_trajectory_2a(th, w, E, T=T, rtol=1e-5, atol=1e-7, E_safe_stop=c_en.c_star)
        tested_2a += 1
        min_E_2a = min(min_E_2a, res["min_E"])
        max_E_2a = max(max_E_2a, res["max_E"])
        if not res["joint_ok"]:
            viol_2a += 1
        if tested_2a >= n_2a:
            break

    # 2B (com erro de camada limite inicial nao-nulo tilde_x_f(0) != 0!)
    tested_2b, viol_2b = 0, 0
    min_E_2b, max_E_2b = 10.0, 0.0
    if c_2b.c_comp > 0.0:
        wf_ih = 1.0 / np.sqrt(c_2b._wf_vec())
        xf_sc = float(np.sqrt(2.0 * c_2b.c_comp / max(c_2b.theta_c, 1e-6)))
        for k in range(n_2b * 50):
            th, w, E, _ = _sample_whitened_2a(c_2b.cert_2a, c_2b.c_s, rng, n_r, Q, k)
            if np.any(E <= ext.E_min) or np.any(E >= ext.E_max):
                continue
            ev = ext.eval_electrical(th, E, need_U=False)
            xf = rng.normal(0.0, 0.30 * xf_sc, 2 * n) * wf_ih
            Id, Iq = ev["Id_ref"] + xf[:n], ev["Iq_ref"] + xf[n:]
            if not c_2b.in_certified_set(th, w, E, Id, Iq):
                continue
            res = ext.classify_trajectory_2b(th, w, E, Id, Iq, T=T, rtol=1e-5, atol=1e-7)
            tested_2b += 1
            min_E_2b = min(min_E_2b, res["min_E"])
            max_E_2b = max(max_E_2b, res["max_E"])
            if not res["joint_ok"]:
                viol_2b += 1
            if tested_2b >= n_2b:
                break

    w2a = dict(n_tested=tested_2a, n_viol=viol_2a, min_E=float(min_E_2a) if tested_2a > 0 else None, max_E=float(max_E_2a) if tested_2a > 0 else None)
    w2b = dict(n_tested=tested_2b, n_viol=viol_2b, min_E=float(min_E_2b) if tested_2b > 0 else None, max_E=float(max_E_2b) if tested_2b > 0 else None)
    return w2a, w2b


# ============================================================================
# 4. Escalonamento N=3 (Radial e Anel) e Kundur N=4
# ============================================================================
def run_n3_n4_scaling() -> tuple[dict, dict]:
    print("\n=== [4/4] Escalonamento N=3 (Radial e Anel) e Estudo N=4 Kundur ===", flush=True)
    t0 = time.perf_counter()
    results = {}
    plot_cache = {}

    n3_specs = [
        ("N3_radial_circular", "radial", "circular"),
        ("N3_radial_insertion", "radial", "insertion"),
        ("N3_ring_circular", "ring", "circular"),
        ("N3_ring_insertion", "ring", "insertion"),
    ]

    for label, topo, kind in n3_specs:
        t_c = time.perf_counter()
        ext = make_extended_network(3, topology=topo, kind=kind, nq=0.05, tau_v=0.05, tau_i=0.002, E_min=0.75, E_max=1.25)
        c_en = synthesize_coupled_energy_2a(ext)
        c_2a = synthesize_strict_2a(ext, ueps=c_en.ueps, mode="full", n_adv_starts=50)
        aud_2a = adversarial_audit_2a(c_2a, n_starts=20)
        bnds = c_2a.local_quadratic_bounds()

        # Tambem avalia certificado reduzido de energia (base_net) na mesma amostra MC para expor falsos positivos em N=3!
        ueps_red = find_ueps_principal(ext.base_net, ext.theta0, n_starts=35, seed=0)
        Ecr_red = float(ext.base_net.Utot(ueps_red[0], ext.theta0))

        # 600 amostras MC cobrindo todos os modos de saturacao [0,1,2,3]
        rng = np.random.default_rng(50 + len(results))
        n_mc = 600
        th0, E0 = ext.theta0, ext.E0
        # Mistura 70% caixa moderada + 30% caixa ampla para garantir cobertura de 3 saturados
        n_mod = int(0.7 * n_mc)
        n_wide = n_mc - n_mod
        TH = np.vstack([
            th0 + rng.uniform(-1.1, 1.1, (n_mod, 3)),
            th0 + rng.uniform(-2.1, 2.1, (n_wide, 3)),
        ])
        TH -= TH[:, :1]
        W = np.vstack([
            rng.uniform(-18.0, 18.0, (n_mod, 3)),
            rng.uniform(-25.0, 25.0, (n_wide, 3)),
        ])
        W[: n_mod // 2] -= (W[: n_mod // 2] @ ext.M)[:, None] / float(np.sum(ext.M))
        E_arr = np.clip(
            np.vstack([E0 + rng.uniform(-0.18, 0.18, (n_mod, 3)), E0 + rng.uniform(-0.22, 0.22, (n_wide, 3))]),
            ext.E_min + 0.01, ext.E_max - 0.01,
        )

        true_joint = np.zeros(n_mc, dtype=bool)
        in_en = np.zeros(n_mc, dtype=bool)
        in_2a = np.zeros(n_mc, dtype=bool)
        in_red = np.zeros(n_mc, dtype=bool)
        sat_mc = np.zeros(4, dtype=int)
        sat_2a = np.zeros(4, dtype=int)
        for i in range(n_mc):
            th_i, w_i, E_i = TH[i], W[i], E_arr[i]
            ev = ext.eval_electrical(th_i, E_i, need_U=False)
            ns = int(np.sum(ev["sat_mask"]))
            sat_mc[ns] += 1
            in_en[i] = c_en.in_certified_set(th_i, w_i, E_i)
            in_2a[i] = c_2a.in_certified_set(th_i, w_i, E_i)
            if in_2a[i]:
                sat_2a[ns] += 1
            # Energia reduzida (ignora E dinamico!)
            e_red = ext.base_net.energy(th_i, w_i, th0)
            in_red[i] = (e_red < Ecr_red) and (float(np.max(np.abs(th_i - th0 - np.mean(th_i - th0)))) < 1.5)
            true_joint[i] = ext.classify_trajectory_2a(th_i, w_i, E_i, T=4.5, rtol=1e-5, atol=1e-7, E_safe_stop=c_en.c_star)["joint_ok"]

        nt = int(true_joint.sum())
        n_en_ok = int((in_en & true_joint).sum())
        n_2a_ok = int((in_2a & true_joint).sum())
        viol_en = int((in_en & ~true_joint).sum())
        viol_2a = int((in_2a & ~true_joint).sum())
        viol_red = int((in_red & ~true_joint).sum())

        # CCT falta na barra 3 (indice 2)
        cct_true = ext.cct_2a(lambda th, w, E: ext.classify_trajectory_2a(th, w, E, T=4.5, E_safe_stop=c_en.c_star)["joint_ok"], fault_bus=2, fault_kind="bus_short")
        cct_en = ext.cct_2a(lambda th, w, E: c_en.in_certified_set(th, w, E), fault_bus=2, fault_kind="bus_short")
        cct_2a = ext.cct_2a(lambda th, w, E: c_2a.in_certified_set(th, w, E), fault_bus=2, fault_kind="bus_short")

        # Nivel 2B composicional (tau_i = 2 ms) + verificacao direta em trajetorias Cholesky-whitened (2A e 2B)
        c_2b = synthesize_best_compositional_2b(ext, ueps=c_en.ueps, cert_2a_full=c_2a, tau_i_eval=0.002, n_samples_reg=200)
        aud_2b = adversarial_audit_2b(c_2b, n_starts=14)
        cct_true_2b = ext.cct_2b(lambda th, w, E, Id, Iq: ext.classify_trajectory_2b(th, w, E, Id, Iq, T=4.0)["joint_ok"], fault_bus=2, fault_kind="bus_short")
        cct_cert_2b = ext.cct_2b(lambda th, w, E, Id, Iq: c_2b.in_certified_set(th, w, E, Id, Iq), fault_bus=2, fault_kind="bus_short")
        wh_2a, wh_2b = _verify_whitened_trajectories(ext, c_en, c_2a, c_2b, n_2a=30, n_2b=25, T=4.5, seed=100 + len(results))

        results[label] = dict(
            elapsed_s=float(time.perf_counter() - t_c),
            E_acop=dict(Ecr=c_en.Ecr_uep, c_volt=c_en.c_volt, c_star=c_en.c_star),
            V_2A=dict(variant=c_2a.stats.get("selected_variant"), c_star=c_2a.c_star, c_volt=c_2a.c_volt, bounds=bnds, audit=aud_2a),
            mc_2a=dict(
                n_samples=n_mc, n_true_joint=nt,
                n_cert_en=int(in_en.sum()), n_cert_2a=int(in_2a.sum()),
                frac_en=float(n_en_ok / max(nt, 1)), frac_2a=float(n_2a_ok / max(nt, 1)),
                gain_2a_vs_en=float(n_2a_ok / max(n_en_ok, 1)) if n_en_ok > 0 else float(n_2a_ok),
                viol_en=viol_en, viol_2a=viol_2a,
                n_cert_red=int(in_red.sum()), viol_red=viol_red,
                sat_counts_mc=sat_mc.tolist(), sat_counts_cert_2a=sat_2a.tolist(),
            ),
            whitened_2a=wh_2a,
            cct_bus3_ms=dict(
                true_2a=round(cct_true * 1e3, 2), E_acop=round(cct_en * 1e3, 2), V_2A=round(cct_2a * 1e3, 2),
                true_2b=round(cct_true_2b * 1e3, 2), V_2B=round(cct_cert_2b * 1e3, 2),
            ),
            V_2B_2ms=dict(
                selected_2a_variant=c_2b.sk_constants.get("selected_2a_variant"),
                theta_mode=c_2b.sk_constants.get("theta_mode", "adaptive"),
                theta_c=c_2b.theta_c,
                theta_star=c_2b.sk_constants.get("theta_star"),
                theta_min=c_2b.sk_constants.get("theta_min"),
                theta_max=c_2b.sk_constants.get("theta_max"),
                lambda_min_sk=c_2b.sk_constants.get("lambda_min_sk"),
                rad_xf=c_2b.sk_constants.get("rad_xf"),
                tau_i_hopf_ms=round(c_2b.tau_i_hopf * 1e3, 2),
                bank_max_tau_loc_ms=round(c_2b.sk_constants["bank_max_tau_i_loc_max"] * 1e3, 2),
                tau_i_loc_iss_eucl_ms=round(c_2b.tau_i_loc_iss_eucl * 1e3, 3),
                tau_i_reg_max_ms=round(c_2b.tau_i_reg_max * 1e3, 2),
                c_comp=c_2b.c_comp,
                audit=aud_2b,
                whitened_2b=wh_2b,
            ),
        )
        print(
            f"  {label:20s}: MC E_acop={n_en_ok}/{nt} ({n_en_ok/max(nt,1)*100:.1f}%) -> "
            f"V_2A={n_2a_ok}/{nt} ({n_2a_ok/max(nt,1)*100:.1f}%, {n_2a_ok/max(n_en_ok,1):.2f}x, viol={viol_2a}, red_viol={viol_red}) | "
            f"wh_2a={wh_2a['n_viol']}/{wh_2a['n_tested']}, wh_2b={wh_2b['n_viol']}/{wh_2b['n_tested']} | "
            f"CCT={cct_en*1e3:.1f}->{cct_2a*1e3:.1f}/{cct_true*1e3:.1f}ms | "
            f"2B tau_loc={c_2b.sk_constants['bank_max_tau_i_loc_max']*1e3:.2f}/{c_2b.tau_i_hopf*1e3:.2f}ms",
            flush=True,
        )

    # ---- Estudo N=4 Estilo Kundur (Duas Areas 100% GFM) ----
    t_k = time.perf_counter()
    kun = make_kundur_network(kind="circular", nq=0.05, tau_v=0.05, tau_i=0.002, E_min=0.75, E_max=1.25)
    t_syn0 = time.perf_counter()
    c_en_k = synthesize_coupled_energy_2a(kun)
    c_2a_k = synthesize_strict_2a(kun, ueps=c_en_k.ueps, mode="full", n_adv_starts=45)
    t_syn_2a = float(time.perf_counter() - t_syn0)
    aud_2a_k = adversarial_audit_2a(c_2a_k, n_starts=20)
    bnds_k = c_2a_k.local_quadratic_bounds()

    t_syn2b0 = time.perf_counter()
    c_2b_k = synthesize_best_compositional_2b(kun, ueps=c_en_k.ueps, cert_2a_full=c_2a_k, tau_i_eval=0.002, n_samples_reg=200)
    t_syn_2b = float(time.perf_counter() - t_syn2b0)
    aud_2b_k = adversarial_audit_2b(c_2b_k, n_starts=14)

    # 300 amostras MC adaptadas a inercia H~4.5-6.2s de Kundur
    rng_k = np.random.default_rng(999)
    n_mc_k = 300
    th0_k, E0_k = kun.theta0, kun.E0
    TH_k = th0_k + rng_k.uniform(-0.85, 0.85, (n_mc_k, 4))
    TH_k -= TH_k[:, :1]
    W_k = rng_k.uniform(-4.0, 4.0, (n_mc_k, 4))
    W_k[: n_mc_k // 2] -= (W_k[: n_mc_k // 2] @ kun.M)[:, None] / float(np.sum(kun.M))
    E_k = np.clip(E0_k + rng_k.uniform(-0.14, 0.14, (n_mc_k, 4)), kun.E_min + 0.01, kun.E_max - 0.01)

    true_k = np.zeros(n_mc_k, dtype=bool)
    en_k = np.zeros(n_mc_k, dtype=bool)
    v2a_k = np.zeros(n_mc_k, dtype=bool)
    for i in range(n_mc_k):
        en_k[i] = c_en_k.in_certified_set(TH_k[i], W_k[i], E_k[i])
        v2a_k[i] = c_2a_k.in_certified_set(TH_k[i], W_k[i], E_k[i])
        true_k[i] = kun.classify_trajectory_2a(TH_k[i], W_k[i], E_k[i], T=6.0, rtol=1e-5, atol=1e-7, E_safe_stop=c_en_k.c_star)["joint_ok"]

    nt_k = int(true_k.sum())
    n_en_k = int((en_k & true_k).sum())
    n_2a_k = int((v2a_k & true_k).sum())
    viol_en_k = int((en_k & ~true_k).sum())
    viol_2a_k = int((v2a_k & ~true_k).sum())

    # CCT em falta na barra 1 (Area 1, idx 0) e barra 3 (Area 2, idx 2)
    cct_k_b0_true = kun.cct_2a(lambda th, w, E: kun.classify_trajectory_2a(th, w, E, T=6.0, E_safe_stop=c_en_k.c_star)["joint_ok"], fault_bus=0, fault_kind="bus_short", tmax=0.45)
    cct_k_b0_en = kun.cct_2a(lambda th, w, E: c_en_k.in_certified_set(th, w, E), fault_bus=0, fault_kind="bus_short", tmax=0.45)
    cct_k_b0_2a = kun.cct_2a(lambda th, w, E: c_2a_k.in_certified_set(th, w, E), fault_bus=0, fault_kind="bus_short", tmax=0.45)
    cct_k_b0_true_2b = kun.cct_2b(lambda th, w, E, Id, Iq: kun.classify_trajectory_2b(th, w, E, Id, Iq, T=5.5)["joint_ok"], fault_bus=0, fault_kind="bus_short", tmax=0.45)
    cct_k_b0_2b = kun.cct_2b(lambda th, w, E, Id, Iq: c_2b_k.in_certified_set(th, w, E, Id, Iq), fault_bus=0, fault_kind="bus_short", tmax=0.45)

    # Simula trajetoria pos-falta no CCT certificado de V_2A (para grafico no dominio do tempo!)
    th_pf, w_pf, E_pf, Id_pf, Iq_pf = kun.post_fault_state_2b(cct_k_b0_2b * 0.98, fault_bus=0, fault_kind="bus_short")
    sol_k_traj = kun.simulate_2b(th_pf, w_pf, E_pf, Id_pf, Iq_pf, T=3.0, method="BDF", rtol=1e-5, atol=1e-7)
    t_tr = sol_k_traj.t
    th_tr = sol_k_traj.y[:4] - sol_k_traj.y[0:1]
    E_tr = sol_k_traj.y[8:12]
    V_tr = np.array([c_2b_k.V_and_Vdot(sol_k_traj.y[:4, j], sol_k_traj.y[4:8, j], sol_k_traj.y[8:12, j], sol_k_traj.y[12:16, j], sol_k_traj.y[16:20, j])[0] for j in range(len(t_tr))])
    plot_cache["kundur_traj"] = dict(
        t=t_tr, th_deg=np.degrees(th_tr), E=E_tr, V_comp=V_tr, c_comp=c_2b_k.c_comp,
        tc_ms=cct_k_b0_2b * 0.98 * 1e3, E_min=kun.E_min, E_max=kun.E_max,
    )

    # Verificacao direta de trajetorias Cholesky-whitened dentro de Omega_{c*} (2A) e Omega_{c_comp} (2B)
    wh_2a_k, wh_2b_k = _verify_whitened_trajectories(kun, c_en_k, c_2a_k, c_2b_k, n_2a=30, n_2b=25, T=5.5, seed=909)

    results["Kundur_N4_circular"] = dict(
        elapsed_s=float(time.perf_counter() - t_k),
        synth_2a_s=t_syn_2a,
        synth_2b_s=t_syn_2b,
        theta0_deg=np.round(np.degrees(kun.theta0), 2).tolist(),
        E_acop=dict(Ecr=c_en_k.Ecr_uep, c_volt=c_en_k.c_volt, c_star=c_en_k.c_star),
        V_2A=dict(variant=c_2a_k.stats.get("selected_variant"), c_star=c_2a_k.c_star, c_volt=c_2a_k.c_volt, bounds=bnds_k, audit=aud_2a_k),
        mc_2a=dict(
            n_samples=n_mc_k, n_true_joint=nt_k,
            n_cert_en=int(en_k.sum()), n_cert_2a=int(v2a_k.sum()),
            frac_en=float(n_en_k / max(nt_k, 1)), frac_2a=float(n_2a_k / max(nt_k, 1)),
            gain_2a_vs_en=float(n_2a_k / max(n_en_k, 1)) if n_en_k > 0 else float(n_2a_k),
            viol_en=viol_en_k, viol_2a=viol_2a_k,
        ),
        whitened_2a=wh_2a_k,
        cct_bus1_ms=dict(
            true_2a=round(cct_k_b0_true * 1e3, 2), E_acop=round(cct_k_b0_en * 1e3, 2), V_2A=round(cct_k_b0_2a * 1e3, 2),
            true_2b=round(cct_k_b0_true_2b * 1e3, 2), V_2B=round(cct_k_b0_2b * 1e3, 2),
        ),
        V_2B_2ms=dict(
            selected_2a_variant=c_2b_k.sk_constants.get("selected_2a_variant"),
            theta_mode=c_2b_k.sk_constants.get("theta_mode", "adaptive"),
            theta_c=c_2b_k.theta_c,
            theta_star=c_2b_k.sk_constants.get("theta_star"),
            theta_min=c_2b_k.sk_constants.get("theta_min"),
            theta_max=c_2b_k.sk_constants.get("theta_max"),
            lambda_min_sk=c_2b_k.sk_constants.get("lambda_min_sk"),
            rad_xf=c_2b_k.sk_constants.get("rad_xf"),
            tau_i_hopf_ms=round(c_2b_k.tau_i_hopf * 1e3, 2),
            bank_max_tau_loc_ms=round(c_2b_k.sk_constants["bank_max_tau_i_loc_max"] * 1e3, 2),
            tau_i_loc_iss_eucl_ms=round(c_2b_k.tau_i_loc_iss_eucl * 1e3, 3),
            tau_i_reg_max_ms=round(c_2b_k.tau_i_reg_max * 1e3, 2),
            c_comp=c_2b_k.c_comp,
            audit=aud_2b_k,
            whitened_2b=wh_2b_k,
            traj_min_E=float(np.min(E_tr)),
            traj_max_E=float(np.max(E_tr)),
            traj_V_monotone_max_inc=float(np.max(np.diff(V_tr))),
        ),
    )
    print(
        f"  Kundur N=4: synth 2A={t_syn_2a:.1f}s, 2B={t_syn_2b:.1f}s | "
        f"MC E_acop={n_en_k}/{nt_k} -> V_2A={n_2a_k}/{nt_k} (viol={viol_2a_k}) | "
        f"wh_2a={wh_2a_k['n_viol']}/{wh_2a_k['n_tested']}, wh_2b={wh_2b_k['n_viol']}/{wh_2b_k['n_tested']} | "
        f"CCT 2A {cct_k_b0_en*1e3:.1f}->{cct_k_b0_2a*1e3:.1f}/{cct_k_b0_true*1e3:.1f}ms | "
        f"CCT 2B {cct_k_b0_2b*1e3:.1f}/{cct_k_b0_true_2b*1e3:.1f}ms | "
        f"tau_loc={c_2b_k.sk_constants['bank_max_tau_i_loc_max']*1e3:.2f}/{c_2b_k.tau_i_hopf*1e3:.2f}ms",
        flush=True,
    )

    out = dict(elapsed_s=float(time.perf_counter() - t0), networks=results)
    _save_json("exp2_n3_n4.json", out)
    return out, plot_cache


# ============================================================================
# 5. Geracao de Figuras de Qualidade de Publicacao
# ============================================================================
def make_figures(fp_data: dict, n12_data: dict, plot_n2: dict, n34_data: dict, plot_n34: dict):
    print("\n=== Gerando Figuras em resultados/ ===", flush=True)
    plt.rcParams.update({"font.size": 9.5, "axes.grid": True, "grid.alpha": 0.25})

    # ---- Figura 1: resultados/exp2_n2_tensao_lacos.png (2x2) ----
    fig, axes = plt.subplots(2, 2, figsize=(12.2, 9.2), dpi=160)
    sl = plot_n2["N2_Dp10_slices"]
    dg_deg = np.degrees(sl["dg"])
    wg = sl["wg"]
    D_g, W_g = np.meshgrid(dg_deg, wg, indexing="ij")

    # (a) Falsos positivos dos modelos reduzidos no plano (delta, w_delta) e barras por (nq, tau_i)
    ax = axes[0, 0]
    labels_fp = [f"nq={c['params']['nq']:.2f}\nti={c['params']['tau_i']*1e3:.0f}ms" for c in fp_data["cases"]]
    x_pos = np.arange(len(labels_fp))
    w_bar = 0.25
    fp_en_sag = [c["reduced_energy_on_2a_with_sag"]["rate_joint_fail"] * 100 for c in fp_data["cases"]]
    fp_va_sag = [c["reduced_via_a_on_2a_with_sag"]["rate_joint_fail"] * 100 for c in fp_data["cases"]]
    fp_va_2b = [c["reduced_via_a_on_2b"]["rate_joint_fail"] * 100 for c in fp_data["cases"]]
    ax.bar(x_pos - w_bar, fp_en_sag, w_bar, label="Energia 2609.36978 (2A c/ sag)", color="#d62728", alpha=0.85)
    ax.bar(x_pos, fp_va_sag, w_bar, label="Via A Exp. 1 (2A c/ sag)", color="#ff7f0e", alpha=0.85)
    ax.bar(x_pos + w_bar, fp_va_2b, w_bar, label="Via A Exp. 1 (2B, E0=1)", color="#9467bd", alpha=0.85)
    for i in range(len(x_pos)):
        ax.text(x_pos[i] - w_bar, fp_en_sag[i] + 0.6, f"{fp_en_sag[i]:.1f}%", ha="center", fontsize=8)
        ax.text(x_pos[i], fp_va_sag[i] + 0.6, f"{fp_va_sag[i]:.1f}%", ha="center", fontsize=8)
        ax.text(x_pos[i] + w_bar, fp_va_2b[i] + 0.6, f"{fp_va_2b[i]:.1f}%", ha="center", fontsize=8)
    ax.set_xticks(x_pos)
    ax.set_xticklabels(labels_fp)
    ax.set_ylabel("Taxa de Falsos Positivos / Violações (%)")
    ax.set_title("(a) Falsos Positivos dos Certificados Reduzidos (N=2)")
    ax.legend(fontsize=8, loc="upper left")
    ax.set_ylim(0, max(max(fp_en_sag + fp_va_sag + fp_va_2b) * 1.25, 10.0))

    # (b) Corte 2D (delta, w_delta) em E = E0 (Dp=10, nq=0.05)
    ax = axes[0, 1]
    ax.contourf(D_g, W_g, sl["true_dw"].astype(float), levels=[0.5, 1.5], colors=["#d9f0d3"], alpha=0.85)
    ax.contour(D_g, W_g, sl["true_dw"].astype(float), levels=[0.5], colors=["#1b7837"], linewidths=1.5)
    ax.contour(D_g, W_g, sl["en_dw"].astype(float), levels=[0.5], colors=["#1f77b4"], linestyles="--", linewidths=1.8)
    ax.contour(D_g, W_g, sl["v2a_dw"].astype(float), levels=[0.5], colors=["#e31a1c"], linewidths=2.0)
    # Marca eventuais falsos positivos da Via A reduzida neste corte
    fp_mask = sl["red_va_dw"] & (~sl["true_dw"])
    if np.any(fp_mask):
        ax.scatter(D_g[fp_mask], W_g[fp_mask], s=10, c="black", marker="x", label="Falso Positivo Via A red.")
    ax.plot(np.degrees(sl["d0"]), 0.0, "ko", ms=5)
    # Proxy legend
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch
    handles = [
        Patch(facecolor="#d9f0d3", edgecolor="#1b7837", label="ROA Verdadeira 2A (conjunta)"),
        Line2D([0], [0], color="#1f77b4", ls="--", lw=1.8, label=f"Energia $E_{{acop}}$ ({n12_data['cases']['N2_circular_Dp10']['slice_2d_dw']['area_ratio_en']*100:.1f}%, 0 viol.)"),
        Line2D([0], [0], color="#e31a1c", lw=2.0, label=f"Novo $V_{{2A}}$ ({n12_data['cases']['N2_circular_Dp10']['slice_2d_dw']['area_ratio_2a']*100:.1f}%, 0 viol.)"),
    ]
    if np.any(fp_mask):
        handles.append(Line2D([0], [0], color="black", marker="x", ls="None", ms=5, label=f"Violação Via A red. ({int(fp_mask.sum())} pts)"))
    ax.legend(handles=handles, fontsize=7.8, loc="upper right")
    ax.set_xlabel(r"$\delta = \theta_1 - \theta_2$ (graus)")
    ax.set_ylabel(r"$\omega_\delta$ (rad/s)")
    ax.set_title(r"(b) Corte $(\delta, \omega_\delta)$ em $E=1$ pu ($N=2, D_p=10, n_q=0{,}05$)")

    # (c) Corte 2D (delta, E) em w = 0
    ax = axes[1, 0]
    D_e, E_g = np.meshgrid(np.degrees(sl["dg2"]), sl["Eg"], indexing="ij")
    ax.contourf(D_e, E_g, sl["sync_dE"].astype(float), levels=[0.5, 1.5], colors=["#fee8c8"], alpha=0.7)
    ax.contourf(D_e, E_g, sl["true_dE"].astype(float), levels=[0.5, 1.5], colors=["#d9f0d3"], alpha=0.9)
    ax.contour(D_e, E_g, sl["en_dE"].astype(float), levels=[0.5], colors=["#1f77b4"], linestyles="--", linewidths=1.8)
    ax.contour(D_e, E_g, sl["v2a_dE"].astype(float), levels=[0.5], colors=["#e31a1c"], linewidths=2.0)
    ax.axhline(0.75, color="k", ls=":", lw=1.3, label=r"Corredor seguro $[E_{\min}, E_{\max}]$")
    ax.axhline(1.25, color="k", ls=":", lw=1.3)
    ax.plot(np.degrees(sl["d0"]), 1.0, "ko", ms=5)
    handles_c = [
        Patch(facecolor="#fee8c8", edgecolor="none", label="Sincroniza, mas viola tensão"),
        Patch(facecolor="#d9f0d3", edgecolor="#1b7837", label="ROA Conjunta (ângulo + tensão)"),
        Line2D([0], [0], color="#1f77b4", ls="--", lw=1.8, label=r"$E_{acop}$ (0 viol.)"),
        Line2D([0], [0], color="#e31a1c", lw=2.0, label=r"Novo $V_{2A}$ (0 viol.)"),
        Line2D([0], [0], color="k", ls=":", lw=1.3, label=r"$[E_{\min}, E_{\max}] = [0{,}75; 1{,}25]$ pu"),
    ]
    ax.legend(handles=handles_c, fontsize=7.6, loc="lower right")
    ax.set_xlabel(r"$\delta = \theta_1 - \theta_2$ (graus)")
    ax.set_ylabel(r"Tensão interna $E_1 = E_2 = E$ (pu)")
    ax.set_title(r"(c) Corte Acoplado $(\delta, E)$ em $\omega=0$ — Garantia de Corredor de Tensão")

    # (d) Nivel 2B: CCT certificado e encolhimento de ROA vs. tau_i (Dp=10 e Dp=20)
    ax = axes[1, 1]
    sw10 = plot_n2["tau_i_sweep"]["Dp10"]
    sw20 = plot_n2["tau_i_sweep"]["Dp20"]
    tis = [r["tau_i_ms"] for r in sw10]
    ax.plot(tis, [r["cct_true_2b_ms"] for r in sw10], "o--", color="#1f77b4", label=r"CCT Verdadeiro 2B ($D_p=10$)")
    ax.plot(tis, [r["cct_cert_2b_ms"] for r in sw10], "o-", color="#1f77b4", lw=2.0, label=r"CCT Certificado $V_{2B}$ ($D_p=10$, 0 viol.)")
    ax.plot(tis, [r["cct_true_2b_ms"] for r in sw20], "s--", color="#d62728", label=r"CCT Verdadeiro 2B ($D_p=20$)")
    ax.plot(tis, [r["cct_cert_2b_ms"] for r in sw20], "s-", color="#d62728", lw=2.0, label=r"CCT Certificado $V_{2B}$ ($D_p=20$, 0 viol.)")
    ax.axvline(sw10[0]["bank_max_tau_loc_ms"], color="#1f77b4", ls=":", lw=1.4, label=rf"$\tau_{{i,\mathrm{{loc}}}}^{{\max}}={sw10[0]['bank_max_tau_loc_ms']:.1f}$ ms ($D_p=10$)")
    ax.set_xlabel(r"Constante de tempo do laço interno $\tau_i$ (ms)")
    ax.set_ylabel("CCT (ms)")
    ax.set_title(r"(d) Nível 2B: CCT Certificado vs. Verdadeiro e Limiar $\tau_i^{\max}$")
    ax.legend(fontsize=7.6, loc="lower left")

    fig.tight_layout()
    p1 = os.path.join(OUT_DIR, "exp2_n2_tensao_lacos.png")
    fig.savefig(p1)
    plt.close(fig)
    print(f"[FIGURA] {p1}", flush=True)

    # ---- Figura 2: resultados/exp2_n3_n4_escalonamento.png (1x3) ----
    fig, axes = plt.subplots(1, 3, figsize=(14.5, 4.6), dpi=160)
    nets = n34_data["networks"]
    n3_keys = ["N3_radial_circular", "N3_radial_insertion", "N3_ring_circular", "N3_ring_insertion"]
    n3_short = ["N=3 Rad.\nCirc.", "N=3 Rad.\nIns.", "N=3 Anel\nCirc.", "N=3 Anel\nIns."]

    # (a) N=3 MC fraction E_acop vs V_2A
    ax = axes[0]
    x = np.arange(len(n3_keys))
    f_en = [nets[k]["mc_2a"]["frac_en"] * 100 for k in n3_keys]
    f_2a = [nets[k]["mc_2a"]["frac_2a"] * 100 for k in n3_keys]
    ax.bar(x - 0.18, f_en, 0.34, label=r"$E_{acop}$ (0 viol.)", color="#1f77b4", alpha=0.85)
    ax.bar(x + 0.18, f_2a, 0.34, label=r"Novo $V_{2A}$ (0 viol.)", color="#e31a1c", alpha=0.88)
    for i, k in enumerate(n3_keys):
        g = nets[k]["mc_2a"]["gain_2a_vs_en"]
        ax.text(x[i] + 0.18, f_2a[i] + 0.6, f"{f_2a[i]:.1f}%\n({g:.2f}x)", ha="center", fontsize=7.8, fontweight="bold")
    ax.set_xticks(x)
    ax.set_xticklabels(n3_short)
    ax.set_ylabel("Fração da ROA Conjunta Certificada (%)")
    ax.set_title("(a) Escalonamento N=3 (600 MC, 0 Violações)")
    ax.legend(fontsize=8)
    ax.set_ylim(0, max(f_2a) * 1.32 + 2.0)

    # (b) CCT comparativo N=3 e Kundur N=4
    ax = axes[1]
    all_keys = n3_keys + ["Kundur_N4_circular"]
    all_short = ["Rad.\nCirc.", "Rad.\nIns.", "Anel\nCirc.", "Anel\nIns.", "Kundur\nN=4"]
    x2 = np.arange(len(all_keys))
    cct_en_v = [nets[k]["cct_bus3_ms"]["E_acop"] if k != "Kundur_N4_circular" else nets[k]["cct_bus1_ms"]["E_acop"] for k in all_keys]
    cct_2a_v = [nets[k]["cct_bus3_ms"]["V_2A"] if k != "Kundur_N4_circular" else nets[k]["cct_bus1_ms"]["V_2A"] for k in all_keys]
    cct_2b_v = [nets[k]["cct_bus3_ms"]["V_2B"] if k != "Kundur_N4_circular" else nets[k]["cct_bus1_ms"]["V_2B"] for k in all_keys]
    cct_tr_v = [nets[k]["cct_bus3_ms"]["true_2a"] if k != "Kundur_N4_circular" else nets[k]["cct_bus1_ms"]["true_2a"] for k in all_keys]
    wb = 0.20
    ax.bar(x2 - 1.5 * wb, cct_en_v, wb, label=r"$E_{acop}$ (2A)", color="#1f77b4")
    ax.bar(x2 - 0.5 * wb, cct_2a_v, wb, label=r"Novo $V_{2A}$ (2A)", color="#e31a1c")
    ax.bar(x2 + 0.5 * wb, cct_2b_v, wb, label=r"$V_{2B}$ ($\tau_i=2$ms)", color="#2ca02c")
    ax.bar(x2 + 1.5 * wb, cct_tr_v, wb, label="Verdadeiro 2A", color="#7f7f7f", alpha=0.7)
    ax.set_xticks(x2)
    ax.set_xticklabels(all_short)
    ax.set_ylabel("CCT (ms)")
    ax.set_title("(b) CCT Certificado vs. Verdadeiro (N=3 e Kundur N=4)")
    ax.legend(fontsize=7.5, loc="upper left")

    # (c) Dominio do tempo Kundur N=4 pos-falta no CCT certificado 2B
    ax = axes[2]
    kt = plot_n34["kundur_traj"]
    for k in range(4):
        ax.plot(kt["t"], kt["E"][k], lw=1.6, label=f"$E_{k+1}(t)$")
    ax.axhline(kt["E_min"], color="k", ls=":", lw=1.3, label=r"$[E_{\min}, E_{\max}]$")
    ax.axhline(kt["E_max"], color="k", ls=":", lw=1.3)
    ax2 = ax.twinx()
    ax2.plot(kt["t"], kt["V_comp"], "k--", lw=1.8, label=r"$V_{\mathrm{comp}}(t)$")
    ax2.set_ylabel(r"$V_{\mathrm{comp}}(t)$ (decrescimento estrito)")
    ax.set_xlabel("Tempo pós-falta (s)")
    ax.set_ylabel("Tensões internas $E_k(t)$ (pu)")
    ax.set_ylim(0.70, 1.30)
    ax.set_title(f"(c) Kundur N=4 Pós-Falta ($t_c={kt['tc_ms']:.1f}$ ms, 2B)")
    ax.legend(fontsize=7.3, loc="lower right", ncol=2)

    fig.tight_layout()
    p2 = os.path.join(OUT_DIR, "exp2_n3_n4_escalonamento.png")
    fig.savefig(p2)
    plt.close(fig)
    print(f"[FIGURA] {p2}", flush=True)


def refresh_2b_adaptive():
    """Mini-Etapa 2.5: atualiza apenas os resultados do Nivel 2B (theta_c tau_i-adaptativo,
    Prop. 2B.2) nos JSONs existentes exp2_n1_n2.json e exp2_n3_n4.json, mantendo intactos
    os resultados 2A ja validados."""
    print("\n=== Mini-Etapa 2.5: Atualizacao Cirurgica do Nivel 2B (Prop. 2B.2) ===", flush=True)
    t0 = time.perf_counter()
    p12 = os.path.join(OUT_DIR, "exp2_n1_n2.json")
    p34 = os.path.join(OUT_DIR, "exp2_n3_n4.json")
    d12 = json.load(open(p12, encoding="utf-8"))
    d34 = json.load(open(p34, encoding="utf-8"))

    # 1. Casos N=1, N=2 (tau_i = 2 ms)
    n12_specs = [
        ("N1_inf_circular", dict(N=1, topology="radial", kind="circular", infinite_bus=True, P0=[0.8], Dp=10.0)),
        ("N1_inf_insertion", dict(N=1, topology="radial", kind="insertion", infinite_bus=True, P0=[0.8], Dp=10.0)),
        ("N2_circular_Dp10", dict(N=2, topology="radial", kind="circular", P0=[0.8, -0.8], Dp=10.0)),
        ("N2_circular_Dp20", dict(N=2, topology="radial", kind="circular", P0=[0.8, -0.8], Dp=20.0)),
        ("N2_insertion_Dp10", dict(N=2, topology="radial", kind="insertion", P0=[0.8, -0.8], Dp=10.0)),
    ]
    for label, kw in n12_specs:
        ext = make_extended_network(nq=0.05, tau_v=0.05, tau_i=0.002, **kw)
        c_en = synthesize_coupled_energy_2a(ext)
        c_2a = synthesize_strict_2a(ext, ueps=c_en.ueps, mode="full", n_adv_starts=50)
        c_2b = synthesize_best_compositional_2b(ext, ueps=c_en.ueps, cert_2a_full=c_2a, tau_i_eval=0.002, n_samples_reg=250)
        aud_2b = adversarial_audit_2b(c_2b, n_starts=18)
        cct_cert_2b = ext.cct_2b(lambda th, w, E, Id, Iq: c_2b.in_certified_set(th, w, E, Id, Iq), fault_bus=0, fault_kind="bus_short")
        old_v2b = d12["cases"][label]["V_2B_2ms"]
        d12["cases"][label]["V_2B_2ms"] = dict(
            selected_2a_variant=c_2b.sk_constants.get("selected_2a_variant"),
            theta_mode=c_2b.sk_constants.get("theta_mode", "adaptive"),
            theta_c=c_2b.theta_c,
            theta_star=c_2b.sk_constants.get("theta_star"),
            theta_min=c_2b.sk_constants.get("theta_min"),
            theta_max=c_2b.sk_constants.get("theta_max"),
            lambda_min_sk=c_2b.sk_constants.get("lambda_min_sk"),
            rad_xf=c_2b.sk_constants.get("rad_xf"),
            tau_i_hopf_ms=round(c_2b.tau_i_hopf * 1e3, 3),
            tau_i_loc_sk_ms=round(c_2b.tau_i_loc_max * 1e3, 3),
            bank_max_tau_loc_ms=round(c_2b.sk_constants["bank_max_tau_i_loc_max"] * 1e3, 3),
            tau_i_loc_iss_eucl_ms=round(c_2b.tau_i_loc_iss_eucl * 1e3, 3),
            tau_i_reg_max_ms=round(c_2b.tau_i_reg_max * 1e3, 3),
            c_s=c_2b.c_s,
            c_comp=c_2b.c_comp,
            audit=aud_2b,
            cct_true_2b_ms=old_v2b["cct_true_2b_ms"],
            cct_cert_2b_optimal_ms=old_v2b.get("cct_cert_2b_optimal_ms", old_v2b["cct_cert_2b_ms"]),
            cct_cert_2b_ms=round(cct_cert_2b * 1e3, 2),
        )
        print(f"  [2B-2ms] {label:18s}: CCT_2B={cct_cert_2b*1e3:5.2f}ms ({c_2b.sk_constants.get('selected_2a_variant')}, th={c_2b.theta_c:.4f}, aud={aud_2b['max_vdot_over_v_adv']:.3f})", flush=True)

    # 2. Varredura tau_i in {0.5, 2.0, 5.0, 10.0} ms em N=2 Dp=10 e Dp=20
    tau_i_sweep = {}
    for Dp_v in (10.0, 20.0):
        rows = []
        ext_base = make_extended_network(2, kind="circular", P0=[0.8, -0.8], Dp=Dp_v, nq=0.05, tau_v=0.05, tau_i=0.002)
        c_en_b = synthesize_coupled_energy_2a(ext_base)
        c_2a_b = synthesize_strict_2a(ext_base, ueps=c_en_b.ueps, mode="full", n_adv_starts=50)
        old_rows = {r["tau_i_ms"]: r for r in d12["tau_i_sweep"][f"Dp{int(Dp_v)}"]}
        for ti_ms in (0.5, 2.0, 5.0, 10.0):
            ti = ti_ms * 1e-3
            ext_t = make_extended_network(2, kind="circular", P0=[0.8, -0.8], Dp=Dp_v, nq=0.05, tau_v=0.05, tau_i=ti)
            c_2b = synthesize_best_compositional_2b(ext_t, ueps=c_en_b.ueps, cert_2a_full=c_2a_b, tau_i_eval=ti, n_samples_reg=240)
            aud_2b = adversarial_audit_2b(c_2b, n_starts=16)
            rng_2b = np.random.default_rng(300 + int(Dp_v) + int(ti_ms * 10))
            n_cert_mc = n_viol_mc = n_true_mc = 0
            for _ in range(120):
                dv = float(ext_t.theta0[0] + rng_2b.uniform(-1.3, 1.5))
                wv = float(rng_2b.uniform(-24.0, 24.0))
                th_i = np.array([dv, 0.0])
                w_i = np.array([0.5 * wv, -0.5 * wv])
                E_i = np.clip(ext_t.E0 + rng_2b.uniform(-0.18, 0.18, 2), ext_t.E_min + 0.01, ext_t.E_max - 0.01)
                ev_i = ext_t.eval_electrical(th_i, E_i, need_U=False)
                Id_i, Iq_i = ev_i["Id_ref"] + rng_2b.uniform(-0.10, 0.10, 2), ev_i["Iq_ref"] + rng_2b.uniform(-0.10, 0.10, 2)
                in_c = c_2b.in_certified_set(th_i, w_i, E_i, Id_i, Iq_i)
                res_t = ext_t.classify_trajectory_2b(th_i, w_i, E_i, Id_i, Iq_i, T=4.5)
                if res_t["joint_ok"]:
                    n_true_mc += 1
                if in_c:
                    n_cert_mc += 1
                    if not res_t["joint_ok"]:
                        n_viol_mc += 1
            cct_cert_2b = ext_t.cct_2b(lambda th, w, E, Id, Iq: c_2b.in_certified_set(th, w, E, Id, Iq), fault_bus=0, fault_kind="bus_short")
            old_r = old_rows[ti_ms]
            cct_opt_old = old_r.get("cct_cert_2b_optimal_ms", old_r["cct_cert_2b_ms"])
            cct_true_2b_ms = old_r["cct_true_2b_ms"]
            rows.append(dict(
                tau_i_ms=ti_ms,
                selected_2a_variant=c_2b.sk_constants.get("selected_2a_variant"),
                theta_mode=c_2b.sk_constants.get("theta_mode", "adaptive"),
                theta_star=c_2b.sk_constants.get("theta_star"),
                theta_min=c_2b.sk_constants.get("theta_min"),
                theta_max=c_2b.sk_constants.get("theta_max"),
                lambda_min_sk=c_2b.sk_constants.get("lambda_min_sk"),
                rad_xf=c_2b.sk_constants.get("rad_xf"),
                tau_i_hopf_ms=round(c_2b.tau_i_hopf * 1e3, 3),
                bank_max_tau_loc_ms=round(c_2b.sk_constants["bank_max_tau_i_loc_max"] * 1e3, 3),
                tau_i_loc_iss_eucl_ms=round(c_2b.tau_i_loc_iss_eucl * 1e3, 3),
                tau_i_reg_max_ms=round(c_2b.tau_i_reg_max * 1e3, 3),
                c_s=c_2b.c_s,
                c_comp=c_2b.c_comp,
                theta_c=c_2b.theta_c,
                mc_2b_true=n_true_mc,
                mc_2b_cert=n_cert_mc,
                mc_2b_frac=float(n_cert_mc / max(n_true_mc, 1)),
                mc_2b_viol=n_viol_mc,
                cct_true_2b_ms=cct_true_2b_ms,
                cct_cert_2b_optimal_ms=cct_opt_old,
                cct_cert_2b_ms=round(cct_cert_2b * 1e3, 2),
                max_vdot_over_v_2b=aud_2b["max_vdot_over_v_adv"],
            ))
            print(f"  [sweep] Dp={Dp_v:.0f} ti={ti_ms:4.1f}ms ({c_2b.sk_constants.get('selected_2a_variant'):12s}): "
                  f"th={c_2b.theta_c:.4f}, CCT {cct_opt_old:5.2f} -> {cct_cert_2b*1e3:5.2f} / {cct_true_2b_ms:5.2f}ms, "
                  f"MC={n_cert_mc}/{n_true_mc} (viol={n_viol_mc}), aud={aud_2b['max_vdot_over_v_adv']:.3f}", flush=True)
        tau_i_sweep[f"Dp{int(Dp_v)}"] = rows
    d12["tau_i_sweep"] = tau_i_sweep
    _save_json("exp2_n1_n2.json", d12)

    # 3. N=3 (radial/anel, circular/insercao) e Kundur N=4
    n3_specs = [
        ("N3_radial_circular", "radial", "circular"),
        ("N3_radial_insertion", "radial", "insertion"),
        ("N3_ring_circular", "ring", "circular"),
        ("N3_ring_insertion", "ring", "insertion"),
    ]
    for idx, (label, topo, kind) in enumerate(n3_specs):
        ext = make_extended_network(3, topology=topo, kind=kind, nq=0.05, tau_v=0.05, tau_i=0.002)
        c_en = synthesize_coupled_energy_2a(ext)
        c_2a = synthesize_strict_2a(ext, ueps=c_en.ueps, mode="full", n_adv_starts=45)
        c_2b = synthesize_best_compositional_2b(ext, ueps=c_en.ueps, cert_2a_full=c_2a, tau_i_eval=0.002, n_samples_reg=200)
        aud_2b = adversarial_audit_2b(c_2b, n_starts=14)
        cct_cert_2b = ext.cct_2b(lambda th, w, E, Id, Iq: c_2b.in_certified_set(th, w, E, Id, Iq), fault_bus=2, fault_kind="bus_short")
        _, wh_2b = _verify_whitened_trajectories(ext, c_en, c_2a, c_2b, n_2a=0, n_2b=25, T=4.5, seed=100 + idx)
        net_d = d34["networks"][label]
        old_cct = net_d["cct_bus3_ms"].get("V_2B_optimal", net_d["cct_bus3_ms"]["V_2B"])
        net_d["cct_bus3_ms"]["V_2B_optimal"] = old_cct
        net_d["cct_bus3_ms"]["V_2B"] = round(cct_cert_2b * 1e3, 2)
        net_d["V_2B_2ms"] = dict(
            selected_2a_variant=c_2b.sk_constants.get("selected_2a_variant"),
            theta_mode=c_2b.sk_constants.get("theta_mode", "adaptive"),
            theta_c=c_2b.theta_c,
            theta_star=c_2b.sk_constants.get("theta_star"),
            theta_min=c_2b.sk_constants.get("theta_min"),
            theta_max=c_2b.sk_constants.get("theta_max"),
            lambda_min_sk=c_2b.sk_constants.get("lambda_min_sk"),
            rad_xf=c_2b.sk_constants.get("rad_xf"),
            tau_i_hopf_ms=round(c_2b.tau_i_hopf * 1e3, 2),
            bank_max_tau_loc_ms=round(c_2b.sk_constants["bank_max_tau_i_loc_max"] * 1e3, 2),
            tau_i_loc_iss_eucl_ms=round(c_2b.tau_i_loc_iss_eucl * 1e3, 3),
            tau_i_reg_max_ms=round(c_2b.tau_i_reg_max * 1e3, 2),
            c_comp=c_2b.c_comp,
            audit=aud_2b,
            whitened_2b=wh_2b,
        )
        print(f"  [N3] {label:20s}: CCT_2B {old_cct:5.2f} -> {cct_cert_2b*1e3:5.2f} / {net_d['cct_bus3_ms']['true_2b']:.2f}ms, "
              f"wh2b={wh_2b['n_viol']}/{wh_2b['n_tested']}, aud={aud_2b['max_vdot_over_v_adv']:.3f}", flush=True)

    # Kundur N=4
    kun = make_kundur_network(kind="circular", nq=0.05, tau_v=0.05, tau_i=0.002, E_min=0.75, E_max=1.25)
    c_en_k = synthesize_coupled_energy_2a(kun)
    c_2a_k = synthesize_strict_2a(kun, ueps=c_en_k.ueps, mode="full", n_adv_starts=45)
    t_s2b = time.perf_counter()
    c_2b_k = synthesize_best_compositional_2b(kun, ueps=c_en_k.ueps, cert_2a_full=c_2a_k, tau_i_eval=0.002, n_samples_reg=200)
    t_syn_2b = float(time.perf_counter() - t_s2b)
    aud_2b_k = adversarial_audit_2b(c_2b_k, n_starts=14)
    cct_k_b0_2b = kun.cct_2b(lambda th, w, E, Id, Iq: c_2b_k.in_certified_set(th, w, E, Id, Iq), fault_bus=0, fault_kind="bus_short", tmax=0.45)
    _, wh_2b_k = _verify_whitened_trajectories(kun, c_en_k, c_2a_k, c_2b_k, n_2a=0, n_2b=25, T=5.5, seed=999)
    tc_demo = 0.98 * cct_k_b0_2b
    th_d, w_d, E_d, Id_d, Iq_d = kun.post_fault_state_2b(tc_demo, fault_bus=0, fault_kind="bus_short")
    sol_d = kun.simulate_2b(th_d, w_d, E_d, Id_d, Iq_d, T=3.0, rtol=1e-6, atol=1e-8)
    t_eval = np.linspace(0.0, 3.0, 300)
    sol_d2 = kun.simulate_2b(th_d, w_d, E_d, Id_d, Iq_d, T=3.0, t_eval=t_eval, rtol=1e-6, atol=1e-8)
    E_tr = sol_d2.y[8:12]
    V_tr = np.array([c_2b_k.V_and_Vdot(sol_d2.y[:4, j], sol_d2.y[4:8, j], sol_d2.y[8:12, j], sol_d2.y[12:16, j], sol_d2.y[16:20, j])[0] for j in range(len(t_eval))])
    kd = d34["networks"]["Kundur_N4_circular"]
    old_kcct = kd["cct_bus1_ms"].get("V_2B_optimal", kd["cct_bus1_ms"]["V_2B"])
    kd["synth_2b_s"] = t_syn_2b
    kd["cct_bus1_ms"]["V_2B_optimal"] = old_kcct
    kd["cct_bus1_ms"]["V_2B"] = round(cct_k_b0_2b * 1e3, 2)
    kd["V_2B_2ms"] = dict(
        selected_2a_variant=c_2b_k.sk_constants.get("selected_2a_variant"),
        theta_mode=c_2b_k.sk_constants.get("theta_mode", "adaptive"),
        theta_c=c_2b_k.theta_c,
        theta_star=c_2b_k.sk_constants.get("theta_star"),
        theta_min=c_2b_k.sk_constants.get("theta_min"),
        theta_max=c_2b_k.sk_constants.get("theta_max"),
        lambda_min_sk=c_2b_k.sk_constants.get("lambda_min_sk"),
        rad_xf=c_2b_k.sk_constants.get("rad_xf"),
        tau_i_hopf_ms=round(c_2b_k.tau_i_hopf * 1e3, 2),
        bank_max_tau_loc_ms=round(c_2b_k.sk_constants["bank_max_tau_i_loc_max"] * 1e3, 2),
        tau_i_loc_iss_eucl_ms=round(c_2b_k.tau_i_loc_iss_eucl * 1e3, 3),
        tau_i_reg_max_ms=round(c_2b_k.tau_i_reg_max * 1e3, 2),
        c_comp=c_2b_k.c_comp,
        audit=aud_2b_k,
        whitened_2b=wh_2b_k,
        traj_min_E=float(np.min(E_tr)),
        traj_max_E=float(np.max(E_tr)),
        traj_V_monotone_max_inc=float(np.max(np.diff(V_tr))),
    )
    print(f"  [Kundur N=4] CCT_2B {old_kcct:5.2f} -> {cct_k_b0_2b*1e3:5.2f} / {kd['cct_bus1_ms']['true_2b']:.2f}ms "
          f"(synth={t_syn_2b:.1f}s, wh2b={wh_2b_k['n_viol']}/{wh_2b_k['n_tested']}, aud={aud_2b_k['max_vdot_over_v_adv']:.3f}, "
          f"E in [{np.min(E_tr):.3f},{np.max(E_tr):.3f}])", flush=True)
    _save_json("exp2_n3_n4.json", d34)
    print(f"=== Refresh 2B concluido em {time.perf_counter() - t0:.1f} s ===", flush=True)


if __name__ == "__main__":
    if "--refresh-2b" in sys.argv:
        refresh_2b_adaptive()
    else:
        t_all = time.perf_counter()
        fp_data = run_false_positives()
        n12_data, plot_n2 = run_n1_n2_benchmark()
        sens_data = run_sensitivity()
        n34_data, plot_n34 = run_n3_n4_scaling()
        make_figures(fp_data, n12_data, plot_n2, n34_data, plot_n34)
        print(f"\n=== Experimento 2 CONCLUIDO em {time.perf_counter() - t_all:.1f} s ===", flush=True)

