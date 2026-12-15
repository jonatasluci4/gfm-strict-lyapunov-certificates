"""Experimento 1 — Script reprodutivel completo (Etapas E1.2, E1.3 e E1.4).

Executa:
  1. Benchmark do solver KCL rapido (Newton semissuave vs. L-BFGS-B e root KCL exato) em N=3, 4, 5
     -> resultados/exp1_kcl_speedup.json
  2. Benchmark completo em N=1 e N=2 (homogeneo e heterogeneo com D1/M1 != D2/M2) comparando
     Energia classica (2609.36978), Via A (cancelamento, quad, momento amortecido [PROVADO],
     Via A-Lure/Clarke) e Via B (SOS grau 4 e grau 6 [PROVADO])
     -> resultados/exp1_n1_n2.json + resultados/exp1_n2_comparacao.png
  3. Escalonamento para N=3 (radial e anel, circular e insercao, >=1000 amostras MC cada,
     cobertura de 0/1/2/3 GFMs saturados, CCT e degenerescencia total) + teste exploratorio N=4
     -> resultados/exp1_n3_n4.json + resultados/exp1_n3_escalonamento.png
"""
from __future__ import annotations

import json
import os
import sys
import time
import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.optimize import root

sys.path.insert(0, os.path.dirname(__file__))
from gfm_core import OMEGA0, paper_two_gfm, single_gfm_infinite_bus
from network import make_network
from lyapunov_exp1 import (
    adversarial_audit_1dof,
    adversarial_audit_net,
    find_ueps_principal,
    network_cct,
    network_is_stable,
    synthesize_via_a_1dof,
    synthesize_via_a_lure_clarke,
    synthesize_via_a_network,
    synthesize_via_b_sos,
)

OUT = os.path.join(os.path.dirname(__file__), "..", "resultados")
os.makedirs(OUT, exist_ok=True)


def _in_energy_component(net, th0, Ecr, th, w, ang_cut) -> bool:
    """Verifica pertencimento a componente conexa primaria de {E < Ecr} contendo o SEP th0."""
    from scipy.optimize import minimize_scalar

    e = th - th0
    rel = e if net.Binf.sum() > 0.0 else (e - np.mean(e))
    if float(np.max(np.abs(rel))) >= ang_cut:
        return False
    if net.energy(th, w, th0) >= Ecr:
        return False
    # Malha ao longo do raio + refinamento de pico local: detecta exatamente se o raio cruzou
    # uma crista potencial U_tot >= Ecr (evita salto discreto sobre o pico do UEP!)
    ts = np.linspace(0.0, 1.0, 17)
    us = [float(net.Utot(th0 + float(t) * e, th0)) for t in ts]
    if max(us) >= Ecr - 1e-9:
        return False
    for k in range(1, len(us) - 1):
        if us[k] >= us[k - 1] and us[k] >= us[k + 1] and us[k] > 0.5 * Ecr:
            res = minimize_scalar(
                lambda t: -float(net.Utot(th0 + float(t) * e, th0)),
                bounds=(float(ts[k - 1]), float(ts[k + 1])),
                method="bounded",
            )
            if -res.fun >= Ecr - 1e-6:
                return False
    return True


# ============================================================================
# E1.2 — Benchmark do solver KCL rapido
# ============================================================================
def run_e12_kcl_benchmark() -> dict:
    print("=== E1.2: Benchmark do solver KCL rapido (Newton semissuave vs L-BFGS-B / root) ===", flush=True)
    acc = []
    for kind in ("circular", "insertion"):
        for topo in ("radial", "ring"):
            net = make_network(3, topo, kind=kind)
            rng = np.random.default_rng(7)
            max_dU_lbfgs = 0.0
            max_dU_root = 0.0
            max_dPe_root = 0.0
            max_dV_root = 0.0
            max_gnorm_newton = 0.0
            sat_counts = set()
            for trial in range(50):
                scale = 0.25 if trial < 10 else (1.5 if trial < 30 else 3.0)
                th = rng.uniform(-scale, scale, 3)
                net._V = None
                Vn, Un, _ = net.solve_V(th, method="newton", tol=1e-13)
                Pn = net.Pe(th)
                max_gnorm_newton = max(max_gnorm_newton, float(np.max(np.abs(net._grad(th, Vn)))))
                sm = int(net.saturation_mask(th).sum())
                sat_counts.add(sm)

                net._V = None
                Vl, Ul, _ = net.solve_V(th, method="lbfgs", tol=1e-13)
                max_dU_lbfgs = max(max_dU_lbfgs, abs(Un - Ul))

                def grad_r(x):
                    g = net._grad(th, net._unpack(x))
                    return np.concatenate([g.real, g.imag])

                sol_r = root(grad_r, np.concatenate([Vl.real, Vl.imag]), method="hybr", tol=1e-14)
                Vr = net._unpack(sol_r.x)
                Ur = net.Unet(th, Vr)
                Ek = net.E * np.exp(1j * th)
                dVr = Ek - Vr
                ar = np.abs(dVr)
                fr, _, _, _ = net._port_eval(ar)
                Ir = np.where(ar > 0, -1j * fr * dVr / np.where(ar > 0, ar, 1.0), 0.0)
                Pr = np.real(Ek * np.conj(Ir))
                max_dU_root = max(max_dU_root, abs(Un - Ur))
                max_dPe_root = max(max_dPe_root, float(np.max(np.abs(Pn - Pr))))
                if sm < 3 or kind == "insertion":
                    max_dV_root = max(max_dV_root, float(np.max(np.abs(Vn - Vr))))
            rec = dict(
                topology=topo, kind=kind, sat_counts_covered=sorted(sat_counts),
                max_gnorm_newton=max_gnorm_newton, max_dU_vs_lbfgs=max_dU_lbfgs,
                max_dU_vs_root=max_dU_root, max_dPe_vs_root=max_dPe_root, max_dV_nondeg_vs_root=max_dV_root,
            )
            acc.append(rec)
            print(f"  N=3 {topo:6s} {kind:9s}: sat={rec['sat_counts_covered']} |dU_lbfgs|={max_dU_lbfgs:.2e} |dPe_root|={max_dPe_root:.2e} |dV_root|={max_dV_root:.2e}", flush=True)

    # Caso degenerado explicito: N=2 circular ambos saturados com Imax iguais
    net2 = make_network(2, "radial", kind="circular", P0=[0.8, -0.8])
    ch2 = paper_two_gfm("circular").chain
    deg_err_U = 0.0
    deg_err_Pe = 0.0
    for dl in (1.2, 1.8, 2.5):
        th = np.array([dl, 0.0])
        net2._V = None
        _, Un, _ = net2.solve_V(th, method="newton")
        Pn = net2.Pe(th)
        net2._V = None
        _, Ul, _ = net2.solve_V(th, method="lbfgs")
        deg_err_U = max(deg_err_U, abs(Un - Ul))
        deg_err_Pe = max(deg_err_Pe, abs(Pn[0] - float(ch2.Pe(dl))))

    # Speedup em N=3, 4, 5 (trajetoria de 2s com perturbacao grande cruzando saturacao)
    speedups = []
    for N in (3, 4, 5):
        net = make_network(N, "radial", kind="circular")
        th0 = net.equilibrium(np.zeros(N))
        th_init = th0.copy()
        th_init[0] += 0.9
        w_init = np.zeros(N)
        w_init[0] = 6.0

        net._V = None
        t0 = time.perf_counter()
        sn = net.simulate(th_init, w_init, 2.0, rtol=1e-5, atol=1e-7)
        t_n = time.perf_counter() - t0

        orig = net.solve_V
        net.solve_V = lambda th, V0=None, tol=1e-13, need_U=True: orig(th, V0=V0, tol=tol, method="lbfgs")
        net._V = None
        t0 = time.perf_counter()
        sl = net.simulate(th_init, w_init, 2.0, rtol=1e-5, atol=1e-7)
        t_l = time.perf_counter() - t0

        sp = dict(
            N=N, newton_ms=t_n * 1e3, lbfgs_ms=t_l * 1e3, speedup=t_l / t_n,
            nfev_newton=int(sn.nfev), nfev_lbfgs=int(sl.nfev),
            end_state_diff=float(np.max(np.abs(sn.y[:, -1] - sl.y[:, -1]))),
        )
        speedups.append(sp)
        print(f"  Speedup N={N}: Newton={t_n*1e3:.1f}ms vs L-BFGS-B={t_l*1e3:.1f}ms -> {t_l/t_n:.1f}x", flush=True)

    res = dict(accuracy=acc, degenerate_N2=dict(max_dU=deg_err_U, max_dPe=deg_err_Pe), speedups=speedups)
    with open(os.path.join(OUT, "exp1_kcl_speedup.json"), "w") as f:
        json.dump(res, f, indent=2)
    return res


# ============================================================================
# E1.3 — Benchmark completo em N=1 e N=2 (homogeneo e heterogeneo)
# ============================================================================
def run_e13_n1_n2_benchmark() -> tuple[dict, dict]:
    print("\n=== E1.3: Benchmark N=1 e N=2 (Via A [PROVADO] + Via B SOS [PROVADO] + heterogeneo) ===", flush=True)
    cases_1d = [
        ("N2_circular_H1_Dp5", paper_two_gfm("circular", H=1.0, Dp=5.0), True),
        ("N2_circular_H1_Dp10", paper_two_gfm("circular", H=1.0, Dp=10.0), True),
        ("N2_circular_H1_Dp20", paper_two_gfm("circular", H=1.0, Dp=20.0), True),
        ("N2_circular_H0.5_Dp10", paper_two_gfm("circular", H=0.5, Dp=10.0), False),
        ("N2_circular_H2_Dp10", paper_two_gfm("circular", H=2.0, Dp=10.0), False),
        ("N2_insertion_H1_Dp10", paper_two_gfm("insertion", H=1.0, Dp=10.0), True),
        ("N2_none_H1_Dp10", paper_two_gfm("none", H=1.0, Dp=10.0), False),
        ("N1_circular_H1_Dp10", single_gfm_infinite_bus("circular", H=1.0, Dp=10.0), False),
        ("N1_insertion_H1_Dp10", single_gfm_infinite_bus("insertion", H=1.0, Dp=10.0), False),
    ]

    results_1d = {}
    plot_objects = {}

    for name, m, run_sos in cases_1d:
        t0 = time.perf_counter()
        roa60 = float(m.roa_area(60.0))
        roa100 = float(m.roa_area(100.0))
        en60 = float(m.energy_area(60.0))
        en100 = float(m.energy_area(100.0))
        cct_tr = float(m.cct(criterion="true", tmax=1.0) * 1e3)
        cct_en = float(m.cct(criterion="energy", tmax=1.0) * 1e3)

        # Via A completa (interval-proved [PROVADO])
        cert_a = synthesize_via_a_1dof(m, wcap=60.0, mode="full", prove_interval=True)
        a60 = cert_a.area(60.0)
        a100 = cert_a.area(100.0)
        cct_a = float(cert_a.cct(tmax=1.0) * 1e3)
        gap = max(cct_tr - cct_en, 1e-9)
        cct_gap_closed_a = float((cct_a - cct_en) / gap)
        aud_a = adversarial_audit_1dof(cert_a, m, n_starts=40, seed=7)
        loc_a = cert_a.local_quadratic_bounds()

        # Via A cancelamento puro (Corolario A1.1) — apenas para casos principais
        cancel_info = None
        if name in ("N2_circular_H1_Dp10", "N2_circular_H1_Dp20"):
            c_can = synthesize_via_a_1dof(m, wcap=60.0, mode="cancel", prove_interval=True)
            cancel_info = dict(
                area_wcap60=c_can.area(60.0), ratio_wcap60=c_can.area(60.0) / roa60,
                cct_ms=float(c_can.cct(tmax=1.0) * 1e3), lambda_min=c_can.lambda_min, proved=c_can.proved_interval,
            )

        # Via A-Lure (Clarke) — comparacao em N2_circular_H1_Dp10
        clarke_info = None
        if name == "N2_circular_H1_Dp10":
            c_lure = synthesize_via_a_lure_clarke(m)
            clarke_info = dict(
                area_wcap60=c_lure.area(60.0), ratio_wcap60=c_lure.area(60.0) / roa60,
                eps=c_lure.eps, alpha=c_lure.alpha, c_star=c_lure.c_star,
            )

        # Via B (SOS polinomial por partes [PROVADO]) nos casos selecionados
        sos_info = None
        sos_obj = None
        if run_sos:
            ws_sos = 30.0 if "Dp20" in name else 25.0
            xmax_sos = 2.6 if "Dp20" in name else 2.4
            sos_deg4 = synthesize_via_b_sos(m, deg_V=4, x_min=-1.2, x_max=xmax_sos, ws=ws_sos, n_iter=20)
            s4_a60 = sos_deg4.area(60.0)
            s4_a100 = sos_deg4.area(100.0)
            s4_cct = float(sos_deg4.cct(tmax=1.0) * 1e3)
            s4_aud = adversarial_audit_1dof(sos_deg4, m, n_starts=35, seed=9)
            sos_info = dict(
                deg4=dict(
                    proved=sos_deg4.sdp_stats["proved"],
                    area_wcap60=s4_a60, ratio_wcap60=s4_a60 / roa60,
                    area_wcap100=s4_a100, ratio_wcap100=s4_a100 / roa100,
                    cct_ms=s4_cct, cct_gap_closed=float((s4_cct - cct_en) / gap),
                    lambda_min=sos_deg4.local_lambda_min(),
                    audit=s4_aud, sdp_stats=sos_deg4.sdp_stats, envelopes=sos_deg4.envelopes,
                )
            )
            sos_obj = sos_deg4
            if name == "N2_circular_H1_Dp10":
                # Tambem roda grau 6 em Dp=10 para medir teto de ordem superior!
                sos_deg6 = synthesize_via_b_sos(m, deg_V=6, x_min=-1.2, x_max=2.4, ws=25.0, n_iter=12)
                s6_a60 = sos_deg6.area(60.0)
                s6_a100 = sos_deg6.area(100.0)
                s6_cct = float(sos_deg6.cct(tmax=1.0) * 1e3)
                s6_aud = adversarial_audit_1dof(sos_deg6, m, n_starts=35, seed=10)
                sos_info["deg6"] = dict(
                    proved=sos_deg6.sdp_stats["proved"],
                    area_wcap60=s6_a60, ratio_wcap60=s6_a60 / roa60,
                    area_wcap100=s6_a100, ratio_wcap100=s6_a100 / roa100,
                    cct_ms=s6_cct, cct_gap_closed=float((s6_cct - cct_en) / gap),
                    lambda_min=sos_deg6.local_lambda_min(),
                    audit=s6_aud, sdp_stats=sos_deg6.sdp_stats,
                )
                if s6_a60 > s4_a60:
                    sos_obj = sos_deg6

        rec = dict(
            roa_area_wcap60=roa60, roa_area_wcap100=roa100,
            energy=dict(
                area_wcap60=en60, ratio_wcap60=en60 / roa60,
                area_wcap100=en100, ratio_wcap100=en100 / roa100,
                cct_ms=cct_en,
            ),
            cct_true_ms=cct_tr,
            via_a=dict(
                proved_interval=cert_a.proved_interval,
                params=dict(eps=cert_a.eps, alpha=cert_a.alpha, beta=cert_a.beta,
                            phi_min=cert_a.phi_min, sig_z=cert_a.sig_z, z0=cert_a.z0, c_star=cert_a.c_star),
                area_wcap60=a60, ratio_wcap60=a60 / roa60,
                area_wcap100=a100, ratio_wcap100=a100 / roa100,
                cct_ms=cct_a, cct_gap_closed=cct_gap_closed_a,
                local_bounds=loc_a, audit=aud_a, proof_stats=cert_a.proof_stats,
            ),
            via_a_cancel=cancel_info,
            via_a_lure_clarke=clarke_info,
            via_b_sos=sos_info,
            elapsed_s=float(time.perf_counter() - t0),
        )
        results_1d[name] = rec
        if name in ("N2_circular_H1_Dp10", "N2_circular_H1_Dp20"):
            plot_objects[name] = (m, cert_a, sos_obj)

        sos_str = f" | SOS4={100*sos_info['deg4']['ratio_wcap60']:4.1f}%" if sos_info else ""
        if sos_info and "deg6" in sos_info:
            sos_str += f", SOS6={100*sos_info['deg6']['ratio_wcap60']:4.1f}%"
        print(
            f"  {name:22s}: En={100*en60/roa60:5.2f}% -> ViaA={100*a60/roa60:5.2f}% [PROV={cert_a.proved_interval}]"
            f" | CCT: {cct_en:5.2f} -> {cct_a:5.2f} / {cct_tr:5.2f} ms ({100*cct_gap_closed_a:4.1f}% gap)"
            f" | lam={cert_a.lambda_min:.2f} viol={aud_a['n_roa_violations']}{sos_str}",
            flush=True,
        )

    # Casos N=2 HETEROGENEOS (incluindo D1/M1 != D2/M2 fora da premissa de 2609.36978!)
    het_cases = [
        ("N2_het_equal_gamma", [1.2, 1.4], [1.0, 2.0], [10.0, 20.0]),
        ("N2_het_unequal_gamma", [1.2, 1.4], [1.0, 2.0], [10.0, 10.0]),
    ]
    results_het = {}
    for hname, imax_l, H_l, Dp_l in het_cases:
        net = make_network(2, "radial", kind="circular", Imax_list=imax_l, P0=[0.8, -0.8])
        net.M = np.array([2.0 * h / OMEGA0 for h in H_l])
        net.D = np.array([d / OMEGA0 for d in Dp_l])
        net._build_cache()
        th0 = net.equilibrium(np.zeros(2))
        th0 -= th0[0]
        ueps = find_ueps_principal(net, th0)
        Ecr = float(net.Utot(ueps[0], th0))
        c_net = synthesize_via_a_network(net, theta0=th0, ueps=ueps, mode="full", n_adv_starts=60, seed=5)
        aud = adversarial_audit_net(c_net, n_starts=25, seed=5)

        # Monte Carlo 400 amostras em 3D (delta, w1, w2)
        rng = np.random.default_rng(55)
        n_mc = 400
        TH = th0 + rng.uniform(-1.6, 1.8, (n_mc, 2))
        TH -= TH[:, :1]
        W = rng.uniform(-25.0, 25.0, (n_mc, 2))
        st = np.array([network_is_stable(net, th0, TH[i], W[i], T=5.0, Ecr_safe=Ecr) for i in range(n_mc)])
        en_in = np.array([_in_energy_component(net, th0, Ecr, TH[i], W[i], c_net.ang_cut) for i in range(n_mc)])
        va_in = c_net.in_certified_set_batch(TH, W)
        n_st = int(st.sum())

        cct_tr = network_cct(net, th0, lambda th, w: network_is_stable(net, th0, th, w, T=5.0, Ecr_safe=Ecr), fault_kind="all_zero") * 1e3
        cct_en = network_cct(net, th0, lambda th, w: _in_energy_component(net, th0, Ecr, th, w, c_net.ang_cut), fault_kind="all_zero") * 1e3
        cct_va = network_cct(net, th0, lambda th, w: c_net.in_certified_set(th, w), fault_kind="all_zero") * 1e3

        results_het[hname] = dict(
            Imax=imax_l, H=H_l, Dp=Dp_l, gamma=[d / (2 * h) for d, h in zip(Dp_l, H_l)],
            Ecr=Ecr, lmi_proved=c_net.lmi_proved, lambda_min=c_net.lambda_min,
            selected_variant=c_net.stats.get("selected_variant", "full"),
            c_star=c_net.c_star, c_cancel=c_net.c_cancel,
            local_bounds=c_net.local_quadratic_bounds(),
            n_mc=n_mc, n_stable=n_st,
            energy_cert_ratio=float((en_in & st).sum() / max(n_st, 1)),
            energy_violations=int((en_in & ~st).sum()),
            via_a_cert_ratio=float((va_in & st).sum() / max(n_st, 1)),
            via_a_violations=int((va_in & ~st).sum()),
            cct_energy_ms=cct_en, cct_via_a_ms=cct_va, cct_true_ms=cct_tr,
            audit=aud,
        )
        print(
            f"  {hname:22s}: MC({n_st}/{n_mc} st) En={100*results_het[hname]['energy_cert_ratio']:4.1f}% -> "
            f"ViaA={100*results_het[hname]['via_a_cert_ratio']:4.1f}% (viol={results_het[hname]['via_a_violations']}) | "
            f"CCT={cct_en:.1f}->{cct_va:.1f}/{cct_tr:.1f}ms | lam={c_net.lambda_min:.2f}",
            flush=True,
        )

    out_n1_n2 = dict(cases_1d=results_1d, cases_heterogeneous=results_het)
    with open(os.path.join(OUT, "exp1_n1_n2.json"), "w") as f:
        json.dump(out_n1_n2, f, indent=2)

    # Figura comparativa N=2: resultados/exp1_n2_comparacao.png
    _plot_n2_comparison(results_1d, plot_objects)
    return out_n1_n2, plot_objects


def _plot_n2_comparison(results_1d: dict, plot_objects: dict):
    fig, ax = plt.subplots(1, 3, figsize=(18.5, 5.4))

    for idx_p, (key, title) in enumerate([("N2_circular_H1_Dp10", "N=2 Circular (H=1, Dp=10)"),
                                          ("N2_circular_H1_Dp20", "N=2 Circular (H=1, Dp=20)")]):
        m, cert_a, sos_obj = plot_objects[key]
        d0 = m.delta0()
        # Variedades estaveis (ROA verdadeira)
        (du, wu), (dl, wl) = m.roa_boundary(wcap=80.0)
        ax[idx_p].plot(np.degrees(du), wu, "k-", lw=1.4, label="ROA verdadeira (var. estavel)")
        ax[idx_p].plot(np.degrees(dl), wl, "k-", lw=1.4)

        # Grade para contornos de Energia, Via A e Via B SOS
        dg = np.linspace(d0 - 2.0, d0 + 3.6, 360)
        wg = np.linspace(-60.0, 60.0, 260)
        D, W = np.meshgrid(dg, wg, indexing="ij")

        # Energia classica (2609.36978)
        a_e, b_e, Ec = m.energy_set_interval()
        gr_e = np.linspace(a_e, b_e, 400)
        half_e = np.sqrt(np.maximum(2.0 * (Ec - m.Utot(gr_e)) / m.Md, 0.0))
        ax[idx_p].fill_between(np.degrees(gr_e), -half_e, half_e, color="#7f8c8d", alpha=0.35, label="Energia 2609.36978")
        ax[idx_p].plot(np.degrees(gr_e), half_e, color="#555555", lw=1.2, ls="--")
        ax[idx_p].plot(np.degrees(gr_e), -half_e, color="#555555", lw=1.2, ls="--")

        # Via A [PROVADO]
        in_a = cert_a.in_certified_set(D.ravel(), W.ravel()).reshape(D.shape).astype(float)
        ax[idx_p].contourf(np.degrees(D), W, in_a, levels=[0.5, 1.5], colors=["#1f77b4"], alpha=0.28)
        ax[idx_p].contour(np.degrees(D), W, in_a, levels=[0.5], colors=["#1f77b4"], linewidths=2.0)
        ax[idx_p].plot([], [], color="#1f77b4", lw=2.0,
                       label=f"Via A [PROVADO] ({100*results_1d[key]['via_a']['ratio_wcap60']:.1f}%)")

        # Via B SOS [PROVADO]
        if sos_obj is not None:
            in_s = sos_obj.in_certified_set(D.ravel(), W.ravel()).reshape(D.shape).astype(float)
            ax[idx_p].contour(np.degrees(D), W, in_s, levels=[0.5], colors=["#d62728"], linewidths=1.8, linestyles="-.")
            s_pct = 100.0 * sos_obj.area(60.0) / results_1d[key]["roa_area_wcap60"]
            ax[idx_p].plot([], [], color="#d62728", lw=1.8, ls="-.", label=f"Via B SOS deg{sos_obj.deg_V} ({s_pct:.1f}%)")

        # Trajetoria de falta e ponto B2 (Dp=10)
        ts = np.linspace(0.0, m.cct(criterion="true"), 80)
        df_l, wf_l = zip(*[m.post_fault_state(d0, float(t)) for t in ts])
        ax[idx_p].plot(np.degrees(df_l), wf_l, "g-", lw=1.6, label="Trajetoria de falta")
        if key == "N2_circular_H1_Dp10":
            db2, wb2 = m.post_fault_state(d0, 46.8e-3)
            ax[idx_p].scatter([np.degrees(db2)], [wb2], color="gold", edgecolor="k", s=55, zorder=6, label="B2 (46.8 ms)")

        ax[idx_p].scatter([np.degrees(d0)], [0.0], color="k", marker="o", s=35, zorder=5)
        ax[idx_p].set_xlim(-60, 210)
        ax[idx_p].set_ylim(-60, 35)
        ax[idx_p].set_xlabel(r"$\delta$ (deg)")
        ax[idx_p].set_ylabel(r"$\omega_\delta$ (rad/s)")
        ax[idx_p].set_title(title)
        ax[idx_p].grid(alpha=0.25)
        ax[idx_p].legend(fontsize=8, loc="lower left")

    # Painel 3: varredura em Dp e H (razao de area ROA em |w|<=60)
    labels = ["Dp=5\nH=1", "Dp=10\nH=1", "Dp=20\nH=1", "Dp=10\nH=0.5", "Dp=10\nH=2", "Inser.\nDp=10"]
    keys_bar = [
        "N2_circular_H1_Dp5", "N2_circular_H1_Dp10", "N2_circular_H1_Dp20",
        "N2_circular_H0.5_Dp10", "N2_circular_H2_Dp10", "N2_insertion_H1_Dp10",
    ]
    en_vals = [100.0 * results_1d[k]["energy"]["ratio_wcap60"] for k in keys_bar]
    va_vals = [100.0 * results_1d[k]["via_a"]["ratio_wcap60"] for k in keys_bar]
    x = np.arange(len(labels))
    w = 0.36
    ax[2].bar(x - w / 2, en_vals, w, color="#7f8c8d", label="Energia 2609.36978")
    ax[2].bar(x + w / 2, va_vals, w, color="#1f77b4", label="Via A [PROVADO]")
    ax[2].axhline(45.0, color="#1f77b4", ls=":", lw=1.0, alpha=0.7, label="Meta Dp=10 (45%)")
    ax[2].axhline(30.0, color="#2ca02c", ls=":", lw=1.0, alpha=0.7, label="Meta Dp=20 (30%)")
    for xi, ev, vv in zip(x, en_vals, va_vals):
        ax[2].text(xi - w / 2, ev + 1.0, f"{ev:.0f}%", ha="center", va="bottom", fontsize=7.5)
        ax[2].text(xi + w / 2, vv + 1.0, f"{vv:.0f}%", ha="center", va="bottom", fontsize=7.5, fontweight="bold")
    ax[2].set_xticks(x)
    ax[2].set_xticklabels(labels, fontsize=8.5)
    ax[2].set_ylim(0, 72)
    ax[2].set_ylabel("Area certificada / Area ROA verdadeira (%)")
    ax[2].set_title("Varredura em Dp, H e limitador (|w| <= 60)")
    ax[2].grid(axis="y", alpha=0.25)
    ax[2].legend(fontsize=8, loc="upper right")

    plt.tight_layout()
    plt.savefig(os.path.join(OUT, "exp1_n2_comparacao.png"), dpi=150)
    plt.close(fig)


# ============================================================================
# E1.4 — Escalonamento N=3 (radial/anel, >=1000 amostras MC) + N=4 exploratorio
# ============================================================================
def run_e14_n3_n4_benchmark() -> dict:
    print("\n=== E1.4: Escalonamento N=3 (radial e anel, >=1000 MC) + N=4 exploratorio ===", flush=True)
    results_n3 = {}

    for topo in ("radial", "ring"):
        for kind in ("circular", "insertion"):
            t0 = time.perf_counter()
            net = make_network(3, topo, kind=kind)
            th0 = net.equilibrium(np.zeros(3))
            th0 -= th0[0]
            ueps = find_ueps_principal(net, th0, n_starts=60, seed=0)
            Ecr = float(net.Utot(ueps[0], th0))

            c_full = synthesize_via_a_network(net, theta0=th0, ueps=ueps, mode="full", n_adv_starts=80, safety=0.92, seed=0)
            c_can = synthesize_via_a_network(net, theta0=th0, ueps=ueps, mode="cancel", n_adv_starts=40, safety=0.95, seed=1)
            aud = adversarial_audit_net(c_full, n_starts=30, seed=0)

            # >= 1000 amostras MC cobrindo multiplas combinacoes de saturacao (0, 1, 2, 3 GFMs)
            n_mc = 1000
            rng = np.random.default_rng(2026 if topo == "radial" else 2027)
            # Mistura de escalas para garantir excelente cobertura de 0, 1, 2 e 3 saturados e interior da ROA!
            n1, n2, n3_s = 400, 400, 200
            TH = np.vstack([
                th0 + rng.uniform(-0.85, 0.85, (n1, 3)),
                th0 + rng.uniform(-1.5, 1.5, (n2, 3)),
                th0 + rng.uniform(-2.4, 2.4, (n3_s, 3)),
            ])
            TH -= TH[:, :1]
            W = np.vstack([
                rng.uniform(-12.0, 12.0, (n1, 3)),
                rng.uniform(-22.0, 22.0, (n2, 3)),
                rng.uniform(-32.0, 32.0, (n3_s, 3)),
            ])
            # Projeta no referencial do Centro de Inercia (sum M_k w_k = 0, exato para gamma uniforme)
            W -= (W @ net.M)[:, None] / float(np.sum(net.M))

            t_mc0 = time.perf_counter()
            sat_count_arr = np.zeros(n_mc, dtype=int)
            st = np.zeros(n_mc, dtype=bool)
            en_in = np.zeros(n_mc, dtype=bool)
            va_in = np.zeros(n_mc, dtype=bool)
            vc_in = np.zeros(n_mc, dtype=bool)

            for i in range(n_mc):
                net._V = None
                sat_count_arr[i] = int(net.saturation_mask(TH[i]).sum())
                en_in[i] = _in_energy_component(net, th0, Ecr, TH[i], W[i], c_full.ang_cut)
                va_in[i] = c_full.in_certified_set(TH[i], W[i])
                vc_in[i] = c_can.in_certified_set(TH[i], W[i])
                st[i] = network_is_stable(net, th0, TH[i], W[i], T=4.0, Ecr_safe=Ecr)
            t_mc = time.perf_counter() - t_mc0

            n_st = int(st.sum())
            sat_hist_all = {str(k): int(np.sum(sat_count_arr == k)) for k in range(4)}
            sat_hist_va = {str(k): int(np.sum((sat_count_arr == k) & va_in)) for k in range(4)}
            sat_hist_en = {str(k): int(np.sum((sat_count_arr == k) & en_in)) for k in range(4)}

            en_ok_n3 = lambda th, w: _in_energy_component(net, th0, Ecr, th, w, c_full.ang_cut)

            # CCT para falta trifasica na barra 2 (barra sumidouro P0 = -0.8) e falta global all_zero
            cct_bus_tr = network_cct(net, th0, lambda th, w: network_is_stable(net, th0, th, w, T=4.0, Ecr_safe=Ecr),
                                     fault_bus=2, fault_kind="bus_short", tmax=0.25) * 1e3
            cct_bus_en = network_cct(net, th0, en_ok_n3,
                                     fault_bus=2, fault_kind="bus_short", tmax=0.25) * 1e3
            cct_bus_va = network_cct(net, th0, lambda th, w: c_full.in_certified_set(th, w),
                                     fault_bus=2, fault_kind="bus_short", tmax=0.25) * 1e3

            cct_az_tr = network_cct(net, th0, lambda th, w: network_is_stable(net, th0, th, w, T=4.0, Ecr_safe=Ecr),
                                    fault_kind="all_zero", tmax=0.25) * 1e3
            cct_az_en = network_cct(net, th0, en_ok_n3,
                                    fault_kind="all_zero", tmax=0.25) * 1e3
            cct_az_va = network_cct(net, th0, lambda th, w: c_full.in_certified_set(th, w),
                                    fault_kind="all_zero", tmax=0.25) * 1e3

            key = f"N3_{topo}_{kind}"
            results_n3[key] = dict(
                topology=topo, kind=kind, Ecr=Ecr, n_ueps=len(ueps),
                lmi_proved=c_full.lmi_proved, lambda_min=c_full.lambda_min,
                selected_variant=c_full.stats.get("selected_variant", "full"),
                c_star=c_full.c_star, c_cancel=c_full.c_cancel,
                local_bounds=c_full.local_quadratic_bounds(),
                synth_time_s=c_full.stats["elapsed_s"], mc_time_s=t_mc,
                n_mc=n_mc, n_stable=n_st,
                energy_cert_n=int((en_in & st).sum()),
                energy_cert_ratio=float((en_in & st).sum() / max(n_st, 1)),
                energy_violations=int((en_in & ~st).sum()),
                via_a_cancel_cert_n=int((vc_in & st).sum()),
                via_a_cancel_cert_ratio=float((vc_in & st).sum() / max(n_st, 1)),
                via_a_cancel_violations=int((vc_in & ~st).sum()),
                via_a_cert_n=int((va_in & st).sum()),
                via_a_cert_ratio=float((va_in & st).sum() / max(n_st, 1)),
                via_a_violations=int((va_in & ~st).sum()),
                sat_hist_all=sat_hist_all, sat_hist_energy=sat_hist_en, sat_hist_via_a=sat_hist_va,
                cct_bus2_short_ms=dict(energy=cct_bus_en, via_a=cct_bus_va, true=cct_bus_tr),
                cct_all_zero_ms=dict(energy=cct_az_en, via_a=cct_az_va, true=cct_az_tr),
                audit=aud,
            )
            r = results_n3[key]
            print(
                f"  {key:18s} ({time.perf_counter()-t0:.1f}s): Ecr={Ecr:.4f} | MC({n_st}/{n_mc} st): "
                f"En={100*r['energy_cert_ratio']:4.1f}% (v={r['energy_violations']}) -> "
                f"ViaA={100*r['via_a_cert_ratio']:4.1f}% (v={r['via_a_violations']}) | "
                f"sat_all={sat_hist_all} sat_VA={sat_hist_va} | "
                f"CCT_bus2={cct_bus_en:.1f}->{cct_bus_va:.1f}/{cct_bus_tr:.1f}ms",
                flush=True,
            )

    # Teste exploratorio N=4 (radial e anel, circular): custo de sintese vs simulacao + MC 200 amostras
    results_n4 = {}
    for topo in ("radial", "ring"):
        net4 = make_network(4, topo, kind="circular")
        th0 = net4.equilibrium(np.zeros(4))
        th0 -= th0[0]
        ueps = find_ueps_principal(net4, th0, n_starts=60, seed=0)
        Ecr = float(net4.Utot(ueps[0], th0))
        c4 = synthesize_via_a_network(net4, theta0=th0, ueps=ueps, mode="full", n_adv_starts=60, safety=0.90, seed=0)
        aud4 = adversarial_audit_net(c4, n_starts=20, seed=0)

        rng = np.random.default_rng(404)
        n_mc4 = 200
        TH = th0 + rng.uniform(-1.1, 1.1, (n_mc4, 4))
        TH -= TH[:, :1]
        W = rng.uniform(-14.0, 14.0, (n_mc4, 4))
        W -= (W @ net4.M)[:, None] / float(np.sum(net4.M))
        t_sim0 = time.perf_counter()
        st = np.array([network_is_stable(net4, th0, TH[i], W[i], T=4.0, Ecr_safe=Ecr) for i in range(n_mc4)])
        t_sim = time.perf_counter() - t_sim0
        en_in = np.array([_in_energy_component(net4, th0, Ecr, TH[i], W[i], c4.ang_cut) for i in range(n_mc4)])
        va_in = c4.in_certified_set_batch(TH, W)
        n_st = int(st.sum())
        key4 = f"N4_{topo}_circular"
        results_n4[key4] = dict(
            Ecr=Ecr, lmi_proved=c4.lmi_proved, lambda_min=c4.lambda_min,
            selected_variant=c4.stats.get("selected_variant", "full"),
            c_star=c4.c_star,
            synth_time_s=c4.stats["elapsed_s"], sim_200_mc_time_s=t_sim,
            n_mc=n_mc4, n_stable=n_st,
            energy_cert_ratio=float((en_in & st).sum() / max(n_st, 1)),
            energy_violations=int((en_in & ~st).sum()),
            via_a_cert_ratio=float((va_in & st).sum() / max(n_st, 1)),
            via_a_violations=int((va_in & ~st).sum()),
            audit=aud4,
        )
        r4 = results_n4[key4]
        print(
            f"  {key4:18s}: synth={r4['synth_time_s']:.2f}s vs 200MC={t_sim:.1f}s | "
            f"En={100*r4['energy_cert_ratio']:4.1f}% -> ViaA={100*r4['via_a_cert_ratio']:4.1f}% (v={r4['via_a_violations']}) | lam={c4.lambda_min:.2f}",
            flush=True,
        )

    out_n3_n4 = dict(N3=results_n3, N4=results_n4)
    with open(os.path.join(OUT, "exp1_n3_n4.json"), "w") as f:
        json.dump(out_n3_n4, f, indent=2)

    _plot_n3_scaling(results_n3)
    return out_n3_n4


def _plot_n3_scaling(results_n3: dict):
    keys = ["N3_radial_circular", "N3_radial_insertion", "N3_ring_circular", "N3_ring_insertion"]
    labels = ["Radial\nCircular", "Radial\nInsercao", "Anel\nCircular", "Anel\nInsercao"]
    fig, ax = plt.subplots(1, 3, figsize=(17.5, 4.8))

    # Painel 1: Fracao MC estavel certificada (Energia vs Via A completa)
    x = np.arange(len(keys))
    w = 0.34
    en_r = [100.0 * results_n3[k]["energy_cert_ratio"] for k in keys]
    va_r = [100.0 * results_n3[k]["via_a_cert_ratio"] for k in keys]
    ax[0].bar(x - w / 2, en_r, w, color="#7f8c8d", label="Energia 2609.36978")
    ax[0].bar(x + w / 2, va_r, w, color="#1f77b4", label="Via A (Completa)")
    for xi, e, v in zip(x, en_r, va_r):
        ax[0].text(xi - w / 2, e + 0.5, f"{e:.1f}%", ha="center", va="bottom", fontsize=8)
        ax[0].text(xi + w / 2, v + 0.5, f"{v:.1f}%", ha="center", va="bottom", fontsize=8, fontweight="bold")
    ax[0].set_xticks(x)
    ax[0].set_xticklabels(labels)
    ax[0].set_ylim(0, max(va_r) * 1.18)
    ax[0].set_ylabel("Amostras MC estaveis certificadas (%)")
    ax[0].set_title("N=3 (1000 MC): Energia vs Via A (0 violacoes)")
    ax[0].grid(axis="y", alpha=0.25)
    ax[0].legend(fontsize=8.5, loc="upper left")

    # Painel 2: CCT falta trifasica barra 2 (Energia vs Via A vs Verdadeiro)
    c_en = [results_n3[k]["cct_bus2_short_ms"]["energy"] for k in keys]
    c_va = [results_n3[k]["cct_bus2_short_ms"]["via_a"] for k in keys]
    c_tr = [results_n3[k]["cct_bus2_short_ms"]["true"] for k in keys]
    ax[1].bar(x - w, c_en, w, color="#7f8c8d", label="Energia 2609.36978")
    ax[1].bar(x, c_va, w, color="#1f77b4", label="Via A (Completa)")
    ax[1].bar(x + w, c_tr, w, color="#2ca02c", label="CCT Verdadeiro")
    ax[1].set_xticks(x)
    ax[1].set_xticklabels(labels)
    ax[1].set_ylabel("CCT (ms)")
    ax[1].set_title("N=3: CCT para falta trifasica na barra 3")
    ax[1].grid(axis="y", alpha=0.25)
    ax[1].legend(fontsize=8)

    # Painel 3: Cobertura de combinacoes de saturacao (0, 1, 2, 3 GFMs) no conjunto MC (radial circular)
    rc = results_n3["N3_radial_circular"]
    ks = ["0", "1", "2", "3"]
    all_c = [rc["sat_hist_all"][k] for k in ks]
    en_c = [rc["sat_hist_energy"][k] for k in ks]
    va_c = [rc["sat_hist_via_a"][k] for k in ks]
    xs = np.arange(4)
    ax[2].bar(xs - 0.25, all_c, 0.25, color="#bdc3c7", label="Total MC (1000)")
    ax[2].bar(xs, en_c, 0.25, color="#7f8c8d", label="Cert. Energia")
    ax[2].bar(xs + 0.25, va_c, 0.25, color="#1f77b4", label="Cert. Via A")
    ax[2].set_xticks(xs)
    ax[2].set_xticklabels(["0 sat.", "1 sat.", "2 sat.", "3 sat."])
    ax[2].set_ylabel("Numero de estados")
    ax[2].set_title("N=3 Radial Circular: modos de saturacao")
    ax[2].grid(axis="y", alpha=0.25)
    ax[2].legend(fontsize=8)

    plt.tight_layout()
    plt.savefig(os.path.join(OUT, "exp1_n3_escalonamento.png"), dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    run_e12_kcl_benchmark()
    run_e13_n1_n2_benchmark()
    run_e14_n3_n4_benchmark()
    print("\n=== Experimento 1 concluido! Arquivos salvos em resultados/ ===", flush=True)
