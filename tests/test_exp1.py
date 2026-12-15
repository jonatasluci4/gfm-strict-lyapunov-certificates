"""Suite de verificacao adversarial do Experimento 1 (Etapa E1.5).

Verifica rigorosamente:
  1. Solver KCL rapido (Newton semissuave) vs. L-BFGS-B e root KCL exato (< 1e-10) em todos
     os regimes (0, 1, 2, 3 GFMs saturados, incluindo degenerescencia total) e speedup >= 10x;
  2. Regularidade e comportamento exato nas quinas de saturacao (derivadas laterais esquerda
     e direita <= 0 em Via A C^1, Via A-Lure/Clarke e Via B SOS);
  3. Prova formal intervalar (Via A, [PROVADO]) e prova formal SDP (Via B SOS, [PROVADO]);
  4. Busca adversarial multi-start de max(Vdot) dentro de Omega_c* (deve ser < 0 fora do SEP);
  5. 0 violacoes contra a ROA verdadeira para N=1, N=2 (homogeneo e heterogeneo D1/M1 != D2/M2) e N=3;
  6. Superacao dos criterios de sucesso em N=2 circular (Dp=10 >= 45%, Dp=20 >= 30%, melhoria de CCT).
"""
import os
import sys
import time
import numpy as np
import pytest
from scipy.optimize import root

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from gfm_core import OMEGA0, paper_two_gfm, single_gfm_infinite_bus
from network import make_network
from lyapunov_exp1 import (
    _kinks_1dof,
    adversarial_audit_1dof,
    adversarial_audit_net,
    find_ueps_principal,
    network_is_stable,
    synthesize_via_a_1dof,
    synthesize_via_a_lure_clarke,
    synthesize_via_a_network,
    synthesize_via_b_sos,
)


# ----------------------------------------------------------------------------
# 1. Solver KCL rapido (E1.2): precisao < 1e-10 e speedup >= 10x
# ----------------------------------------------------------------------------
def test_fast_kcl_accuracy_all_saturation_regimes():
    """Verifica concordancia < 1e-10 em Ueff, Pe e V (nao-degenerado) contra KCL exato e L-BFGS-B
    cobrindo 0, 1, 2 e 3 GFMs saturados (circular e insercao, radial e anel)."""
    for kind in ("circular", "insertion"):
        for topo in ("radial", "ring"):
            net = make_network(3, topo, kind=kind)
            rng = np.random.default_rng(7)
            sat_seen = set()
            for trial in range(40):
                scale = 0.25 if trial < 8 else (1.5 if trial < 25 else 3.0)
                th = rng.uniform(-scale, scale, 3)

                net._V = None
                Vn, Un, _ = net.solve_V(th, method="newton", tol=1e-13)
                Pn = net.Pe(th)
                gnorm_n = float(np.max(np.abs(net._grad(th, Vn))))
                assert gnorm_n < 1e-12, f"Residuo KCL Newton alto: {gnorm_n}"

                sm = int(net.saturation_mask(th).sum())
                sat_seen.add(sm)

                # Comparacao com L-BFGS-B em Ueff (L-BFGS-B atinge precisao de maquina em f)
                net._V = None
                Vl, Ul, _ = net.solve_V(th, method="lbfgs", tol=1e-13)
                assert abs(Un - Ul) < 1e-12, f"|dU| Newton vs L-BFGS-B = {abs(Un - Ul)}"

                # Comparacao com solver de raiz KCL (g(V)=0) iniciado em Vl (precisao ~1e-14 em V e Pe)
                def grad_real(x):
                    g = net._grad(th, net._unpack(x))
                    return np.concatenate([g.real, g.imag])

                sol_r = root(grad_real, np.concatenate([Vl.real, Vl.imag]), method="hybr", tol=1e-14)
                Vr = net._unpack(sol_r.x)
                Ur = net.Unet(th, Vr)
                Ek = net.E * np.exp(1j * th)
                dVr = Ek - Vr
                ar = np.abs(dVr)
                fr, _, _, _ = net._port_eval(ar)
                Ir = np.where(ar > 0, -1j * fr * dVr / np.where(ar > 0, ar, 1.0), 0.0)
                Pr = np.real(Ek * np.conj(Ir))

                assert abs(Un - Ur) < 1e-12
                assert np.max(np.abs(Pn - Pr)) < 1e-10
                if sm < 3 or kind == "insertion":
                    assert np.max(np.abs(Vn - Vr)) < 1e-10
            assert 0 in sat_seen and 3 in sat_seen, f"Regimes de saturacao nao cobertos: {sat_seen}"


def test_fast_kcl_degenerate_all_saturated_N2():
    """Caso degenerado exato (N=2 circular, ambos saturados com Imax iguais -> vale plano em V):
    Ueff e Pe devem concordar com SeriesChain analitico em < 1e-10."""
    net = make_network(2, "radial", kind="circular", P0=[0.8, -0.8])
    ch = paper_two_gfm("circular").chain
    for dl in (1.2, 1.8, 2.5):  # acima da quina circular (~0.898 rad) -> ambos saturados!
        th = np.array([dl, 0.0])
        net._V = None
        Vn, Un, _ = net.solve_V(th, method="newton")
        Pn = net.Pe(th)
        net._V = None
        _, Ul, _ = net.solve_V(th, method="lbfgs")
        assert abs(Un - Ul) < 1e-12
        assert abs(Pn[0] - float(ch.Pe(dl))) < 1e-10
        assert abs(Pn[0] + Pn[1]) < 1e-12


def test_fast_kcl_speedup_N3():
    """Meta E1.2: speedup >= 10x em trajetoria de 2s em N=3 (Newton vs L-BFGS-B)."""
    net = make_network(3, "radial", kind="circular")
    th0 = net.equilibrium(np.zeros(3))
    th_init = th0.copy()
    th_init[0] += 0.9
    w_init = np.array([6.0, 0.0, 0.0])

    net._V = None
    t0 = time.perf_counter()
    net.simulate(th_init, w_init, 2.0, rtol=1e-5, atol=1e-7)
    t_n = time.perf_counter() - t0

    orig = net.solve_V
    net.solve_V = lambda th, V0=None, tol=1e-13, need_U=True: orig(th, V0=V0, tol=tol, method="lbfgs")
    net._V = None
    t0 = time.perf_counter()
    net.simulate(th_init, w_init, 2.0, rtol=1e-5, atol=1e-7)
    t_l = time.perf_counter() - t0

    assert t_l / t_n >= 10.0, f"Speedup {t_l/t_n:.1f}x abaixo da meta de 10x"


# ----------------------------------------------------------------------------
# 2. Via A em N=1 e N=2: prova intervalar [PROVADO], quinas, adversarial, 0 violacoes
# ----------------------------------------------------------------------------
@pytest.mark.parametrize("Dp,min_ratio", [(10.0, 0.45), (20.0, 0.30)])
def test_via_a_N2_circular_success_and_adversarial(Dp, min_ratio):
    """Criterios de sucesso em N=2 circular (Dp=10 >= 45%, Dp=20 >= 30%), prova intervalar,
    melhoria de CCT, busca adversarial de max(Vdot) < 0, quinas e 0 violacoes."""
    m = paper_two_gfm("circular", Dp=Dp)
    cert = synthesize_via_a_1dof(m, wcap=60.0, mode="full", prove_interval=True)
    assert cert.proved_interval is True
    assert cert.lambda_min > 0.0

    ratio = cert.area(60.0) / m.roa_area(60.0)
    assert ratio >= min_ratio, f"Dp={Dp}: razao {ratio:.3f} < meta {min_ratio}"
    assert cert.cct() > m.cct(criterion="energy"), "CCT Via A deve superar CCT energia"
    assert cert.cct() <= m.cct(criterion="true") + 1e-4

    # Verifica decrescimo estrito em w = 0 fora do SEP (exigencia para Exp. 2!)
    d_test = np.linspace(cert.d0 + 0.05, min(cert.d_max - 0.05, m.ueps()[1] - 0.05), 20)
    in_w0 = cert.in_certified_set(d_test, np.zeros_like(d_test))
    assert np.any(in_w0)
    assert np.all(cert.Vdot(d_test[in_w0], np.zeros(int(np.sum(in_w0)))) < 0.0)

    # Auditoria adversarial completa (multi-start max Vdot e max Vdot/V + quinas + ROA verdadeira)
    aud = adversarial_audit_1dof(cert, m, n_starts=40, seed=11)
    assert aud["max_vdot_grid"] < 0.0
    assert aud["max_vdot_adv"] < 0.0
    assert aud["max_vdot_over_v_adv"] < 0.0
    assert aud["kink_pts_tested"] > 0
    assert aud["kink_max_vdot"] < 0.0
    assert aud["n_roa_violations"] == 0
    lb = cert.local_quadratic_bounds()
    assert lb["c1"] > 0.0 and lb["c2"] >= lb["c1"] and lb["c3"] > 0.0 and lb["c4"] > 0.0


def test_via_a_N1_and_insertion_proved_zero_violations():
    """Via A formalmente provada em N=1 barra infinita e N=2 insercao com 0 violacoes."""
    for m in (single_gfm_infinite_bus("circular"), paper_two_gfm("insertion")):
        cert = synthesize_via_a_1dof(m, wcap=60.0, mode="full", prove_interval=True)
        assert cert.proved_interval is True
        assert cert.area(60.0) > m.energy_area(60.0) * 1.4
        assert cert.cct() > m.cct(criterion="energy")
        aud = adversarial_audit_1dof(cert, m, n_starts=30, seed=5)
        assert aud["max_vdot_adv"] < 0.0
        assert aud["kink_max_vdot"] < 0.0
        assert aud["n_roa_violations"] == 0


def test_via_a_lure_clarke_kink_sides():
    """Verifica que a derivada generalizada de Clarke (ambos os lados da quina circular)
    e estritamente negativa dentro de Omega_c* de V_Lure."""
    m = paper_two_gfm("circular", Dp=10.0)
    cl = synthesize_via_a_lure_clarke(m)
    kinks = _kinks_1dof(m)
    assert len(kinks) >= 2
    tested = 0
    for dk in kinks:
        ws = np.linspace(-25.0, 25.0, 201)
        ds = np.full_like(ws, dk)
        ins = cl.in_certified_set(ds, ws)
        if np.any(ins):
            tested += int(np.sum(ins))
            assert np.all(cl.Vdot_onesided(ds[ins], ws[ins], "left") < 0.0)
            assert np.all(cl.Vdot_onesided(ds[ins], ws[ins], "right") < 0.0)
    assert tested > 0


# ----------------------------------------------------------------------------
# 3. Via B (SOS polinomial por partes em cvxpy/Clarabel): [PROVADO] e 0 violacoes
# ----------------------------------------------------------------------------
def test_via_b_sos_N2_circular_proved_zero_violations():
    """Via B SOS grau 4 em N=2 circular (Dp=10): certificacao SDP valida, supera energia
    e tem 0 violacoes + Vdot_exato < 0 nas quinas e busca adversarial."""
    m = paper_two_gfm("circular", Dp=10.0)
    sos = synthesize_via_b_sos(m, deg_V=4, x_min=-1.2, x_max=2.4, ws=25.0, n_iter=14)
    assert sos.sdp_stats["proved"] is True
    assert sos.sdp_stats["max_poly_res"] <= 1e-6
    assert sos.area(60.0) > m.energy_area(60.0) * 1.2
    aud = adversarial_audit_1dof(sos, m, n_starts=35, seed=3)
    assert aud["max_vdot_grid"] < 0.0
    assert aud["max_vdot_adv"] < 0.0
    assert aud["max_vdot_over_v_adv"] < 0.0
    assert aud["kink_max_vdot"] < 0.0
    assert aud["n_roa_violations"] == 0


# ----------------------------------------------------------------------------
# 4. Heterogeneo (D1/M1 != D2/M2) e N=3 (radial e anel): LMI, adversarial, 0 violacoes
# ----------------------------------------------------------------------------
def test_via_a_N2_heterogeneous_unequal_gamma():
    """Caso heterogeneo fora da premissa gamma1=gamma2 de 2609.36978 (H1=1, H2=2, Dp1=10, Dp2=10,
    Imax1=1.2, Imax2=1.4): LMI valida, max Vdot adversarial < 0 e 0 violacoes em MC."""
    net = make_network(2, "radial", kind="circular", Imax_list=[1.2, 1.4], P0=[0.8, -0.8])
    net.M = np.array([2.0 * 1.0 / OMEGA0, 2.0 * 2.0 / OMEGA0])
    net.D = np.array([10.0 / OMEGA0, 10.0 / OMEGA0])
    net._build_cache()

    th0 = net.equilibrium(np.zeros(2))
    th0 -= th0[0]
    ueps = find_ueps_principal(net, th0)
    cert = synthesize_via_a_network(net, theta0=th0, ueps=ueps, mode="full", n_adv_starts=50, seed=2)
    assert cert.lmi_proved is True and cert.lambda_min > 0.0
    lb = cert.local_quadratic_bounds()
    assert lb["c1"] > 0.0 and lb["c3"] > 0.0 and lb["c4"] > 0.0
    aud = adversarial_audit_net(cert, n_starts=25, seed=2)
    assert aud["max_vdot_adv"] < 0.0
    assert aud["max_vdot_over_v_adv"] < 0.0

    # Verifica >= energia e 0 violacoes em 200 amostras MC (incluindo modo CoI nao-nulo!)
    Ecr = float(net.Utot(ueps[0], th0))
    rng = np.random.default_rng(22)
    TH = th0 + rng.uniform(-1.5, 1.5, (200, 2))
    TH -= TH[:, :1]
    W = rng.uniform(-14.0, 14.0, (200, 2))
    in_c = cert.in_certified_set_batch(TH, W)
    in_en = np.array([
        (abs((TH[i][0] - TH[i][1]) - (th0[0] - th0[1])) < cert.ang_cut)
        and (net.energy(TH[i], W[i], th0) < Ecr)
        and all(net.Utot(th0 + t * (TH[i] - th0), th0) < Ecr - 1e-6 for t in np.linspace(0.1, 0.9, 9))
        for i in range(200)
    ])
    assert int(np.sum(in_c)) >= 5 and int(np.sum(in_c)) >= int(np.sum(in_en))
    for idx in np.where(in_c)[0]:
        assert network_is_stable(net, th0, TH[idx], W[idx], T=5.0, Ecr_safe=Ecr), f"Violacao em N=2 het amostra {idx}"


@pytest.mark.parametrize("topo", ["radial", "ring"])
def test_via_a_N3_radial_and_ring_zero_violations(topo):
    """Via A em N=3 radial e anel: LMI valida, max Vdot/V adversarial < 0, supera energia em MC e 0 violacoes."""
    net = make_network(3, topo, kind="circular")
    th0 = net.equilibrium(np.zeros(3))
    th0 -= th0[0]
    ueps = find_ueps_principal(net, th0)
    Ecr = float(net.Utot(ueps[0], th0))
    cert = synthesize_via_a_network(net, theta0=th0, ueps=ueps, mode="full", n_adv_starts=60, seed=4)
    assert cert.lmi_proved is True and cert.lambda_min > 0.0
    lb = cert.local_quadratic_bounds()
    assert lb["c1"] > 0.0 and lb["c3"] > 0.0 and lb["c4"] > 0.0
    aud = adversarial_audit_net(cert, n_starts=25, seed=4)
    assert aud["max_vdot_adv"] < 0.0
    assert aud["max_vdot_over_v_adv"] < 0.0

    rng = np.random.default_rng(44)
    TH = th0 + rng.uniform(-1.2, 1.2, (150, 3))
    TH -= TH[:, :1]
    W = rng.uniform(-16.0, 16.0, (150, 3))
    W -= (W @ net.M)[:, None] / float(np.sum(net.M))
    in_va = cert.in_certified_set_batch(TH, W)
    in_en = np.array([
        (np.max(np.abs((TH[i] - th0) - np.mean(TH[i] - th0))) < cert.ang_cut)
        and (net.energy(TH[i], W[i], th0) < Ecr)
        and all(net.Utot(th0 + t * (TH[i] - th0), th0) < Ecr - 1e-6 for t in np.linspace(0.1, 0.9, 9))
        for i in range(150)
    ])
    assert int(np.sum(in_va)) > int(np.sum(in_en)), f"N=3 {topo}: Via A ({in_va.sum()}) nao superou energia ({in_en.sum()})"
    for idx in np.where(in_va)[0]:
        assert network_is_stable(net, th0, TH[idx], W[idx], T=5.0, Ecr_safe=Ecr), f"Violacao em N=3 {topo} amostra {idx}"


def test_via_a_edge_cases_low_damping_star_and_infinite_bus():
    """Regressao adversarial em casos extremos: Dp=1.5 (baixo amortecimento), N=3 star e barra infinita."""
    m_low = paper_two_gfm("circular", Dp=1.5)
    c_low = synthesize_via_a_1dof(m_low, wcap=60.0, mode="full", prove_interval=True)
    assert c_low.proved_interval is True
    aud_low = adversarial_audit_1dof(c_low, m_low, n_starts=25, seed=7)
    assert aud_low["max_vdot_adv"] < 0.0 and aud_low["max_vdot_over_v_adv"] < 0.0
    assert aud_low["n_roa_violations"] == 0

    for topo, infb in (("star", False), ("radial", True)):
        net = make_network(3, topo, kind="circular", infinite_bus=infb)
        th0 = net.equilibrium(np.zeros(3))
        if not infb:
            th0 -= th0[0]
        ueps = find_ueps_principal(net, th0, n_starts=40, seed=0)
        Ecr = float(net.Utot(ueps[0], th0))
        cert = synthesize_via_a_network(net, theta0=th0, ueps=ueps, mode="full", n_adv_starts=40, seed=3)
        assert cert.lmi_proved is True and cert.lambda_min > 0.0
        aud = adversarial_audit_net(cert, n_starts=20, seed=3)
        assert aud["max_vdot_adv"] < 0.0 and aud["max_vdot_over_v_adv"] < 0.0
        rng = np.random.default_rng(77)
        TH = th0 + rng.uniform(-1.0, 1.0, (60, 3))
        if not infb:
            TH -= TH[:, :1]
        W = rng.uniform(-12.0, 12.0, (60, 3))
        in_va = cert.in_certified_set_batch(TH, W)
        for idx in np.where(in_va)[0]:
            assert network_is_stable(net, th0, TH[idx], W[idx], T=5.0, Ecr_safe=Ecr)
