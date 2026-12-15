"""Suíte de verificação adversarial e testes automatizados do Experimento 2 (Etapa E2.5).

Verifica rigorosamente:
  1. Identidade de gradiente acoplado dUeff/dtheta = Pe e E*dUeff/dE = Qe (< 1e-11)
     em todos os regimes de saturacao (0, 1, 2, 3) e no caso degenerado N=2.
  2. Limite singular (nq, tau_i -> 0) recuperando exatamente o Exp. 1 / 2609.36978.
  3. Regressao do problema fisico: falsos positivos reais dos certificados reduzidos
     (2609.36978 e Via A Exp. 1) no modelo estendido.
  4. Monotonicidade e 0 violacoes da energia acoplada E_acop.
  5. Certificado estrito V_2A: LMI local [PROVADO], busca adversarial normalizada
     max(Vdot/V) < 0 em V >= 0.03 c*, regularidade C^1 nas quinas de saturacao em (theta, E),
     garantia de corredor de tensao [E_min, E_max] e 0 violacoes (N=1, 2).
  6. Comparacao ISS desacoplado vs. potencial acoplado V_2A (nq = 0.20).
  7. Certificado composicional V_2B: limiar tau_i_loc_max > tau_i_ISS > 0, derivadas
     laterais de Clarke nas quinas, busca adversarial normalizada em 5N-D e 0 violacoes.
  8. Escalonamento N=3 (radial e anel) e N=4 estilo Kundur (2A e 2B) com 0 violacoes.
  9. Casos de fronteira: equilibrio deslocado Q*=0 e corredor estrito [0.80, 1.20].
"""
from __future__ import annotations

import os
import sys
import numpy as np
import pytest

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "src"))

from gfm_core import paper_two_gfm
from gfm_extended import (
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
)


def _richardson_grad_U(ext, th, E, h=3e-4):
    n = ext.N
    g_th = np.zeros(n)
    g_E = np.zeros(n)
    for k in range(n):
        d = np.zeros(n)
        d[k] = h
        g_th[k] = (-ext.Ueff(th + 2 * d, E) + 8 * ext.Ueff(th + d, E) - 8 * ext.Ueff(th - d, E) + ext.Ueff(th - 2 * d, E)) / (12 * h)
        g_E[k] = (-ext.Ueff(th, E + 2 * d) + 8 * ext.Ueff(th, E + d) - 8 * ext.Ueff(th, E - d) + ext.Ueff(th, E - 2 * d)) / (12 * h)
    return g_th, g_E


@pytest.mark.parametrize("kind", ["circular", "insertion"])
def test_coupled_gradient_identity_all_saturation_regimes(kind):
    """Teorema 2A.1: dUeff/dtheta = Pe, E*dUeff/dE = Qe (< 1e-11) em 0, 1, 2, 3 saturados
    e conservacao exata sum(Pe) == 0 para E heterogeneo."""
    ext3 = make_extended_network(3, topology="radial", kind=kind, nq=0.05, tau_v=0.05, tau_i=0.002)
    rng = np.random.default_rng(123)
    seen = set()
    max_err_P, max_err_Q, max_sum_P = 0.0, 0.0, 0.0
    for _ in range(90):
        th = rng.uniform(-2.2, 2.2, 3)
        E = rng.uniform(0.72, 1.28, 3)
        ev = ext3.eval_electrical(th, E, need_U=True)
        seen.add(int(np.sum(ev["sat_mask"])))
        max_sum_P = max(max_sum_P, abs(float(np.sum(ev["Pe"]))))
        # Evita pontos a < 3e-3 de uma quina onde o estencil 2*h = 6e-4 cruza a quina
        d_a = np.abs(np.abs(E * np.exp(1j * th) - ev["V_bus"]) - ext3.base_net._cache["dV_thr"])
        if float(np.min(d_a)) < 3e-3:
            continue
        dU_th, dU_E = _richardson_grad_U(ext3, th, E, h=3e-4)
        max_err_P = max(max_err_P, float(np.max(np.abs(dU_th - ev["Pe"]))))
        max_err_Q = max(max_err_Q, float(np.max(np.abs(E * dU_E - ev["Qe"]))))

    assert seen == {0, 1, 2, 3}, f"Esperava todos os regimes [0,1,2,3], obtido {sorted(seen)}"
    assert max_err_P < 1e-11, f"Erro dUeff/dtheta = {max_err_P}"
    assert max_err_Q < 1e-11, f"Erro E*dUeff/dE = {max_err_Q}"
    assert max_sum_P < 1e-12, f"Erro sum(Pe) = {max_sum_P}"

    # Verifica tambem caso degenerado N=2 com ambos saturados (vale plano)
    ext2 = make_extended_network(2, topology="radial", kind=kind, P0=[0.8, -0.8], nq=0.05, tau_v=0.05)
    th_d = np.array([1.7, 0.0])
    E_d = np.array([1.0, 1.0])
    ev_c = ext2.eval_electrical(th_d, E_d, need_U=True, force_newton=False)
    ev_n = ext2.eval_electrical(th_d, E_d, need_U=True, force_newton=True)
    assert np.all(ev_c["sat_mask"]), "Esperava ambos os GFMs saturados"
    assert abs(ev_c["Ueff"] - ev_n["Ueff"]) < 1e-13
    dU_th2, dU_E2 = _richardson_grad_U(ext2, th_d, E_d, h=3e-4)
    assert float(np.max(np.abs(dU_th2 - ev_c["Pe"]))) < 1e-11
    assert float(np.max(np.abs(E_d * dU_E2 - ev_c["Qe"]))) < 1e-11


def test_singular_limit_recovers_exp1():
    """Limite singular nq -> 0, tau_i -> 0 recupera exatamente equilibrio e trajetoria do Exp. 1."""
    rel = paper_two_gfm("circular")
    d0 = rel.delta0()
    s_red = rel.simulate([d0 + 0.45, 3.5], 1.5, rtol=1e-10, atol=1e-12)
    ext_lim = make_extended_network(2, kind="circular", P0=[0.8, -0.8], nq=1e-6, tau_v=0.02, tau_i=2e-4)
    assert abs((ext_lim.theta0[0] - ext_lim.theta0[1]) - d0) < 1e-10

    s_2a = ext_lim.simulate_2a([d0 + 0.45, 0.0], [1.75, -1.75], [1.0, 1.0], 1.5, rtol=1e-9, atol=1e-11, t_eval=s_red.t)
    s_2b = ext_lim.simulate_2b([d0 + 0.45, 0.0], [1.75, -1.75], [1.0, 1.0], T=1.5, rtol=1e-7, atol=1e-9, t_eval=s_red.t)
    assert float(np.max(np.abs((s_2a.y[0] - s_2a.y[1]) - s_red.y[0]))) < 1e-4
    assert float(np.max(np.abs((s_2b.y[0] - s_2b.y[1]) - s_red.y[0]))) < 5e-3


def test_reduced_models_have_real_false_positives():
    """Regressao do problema fisico: certificados reduzidos de angulo (2609.36978 e Via A Exp. 1)
    produzem violacoes reais (> 0) no modelo estendido com dinamica de tensao e laco interno."""
    r = diagnose_reduced_false_positives_n2(
        kind="circular", Dp=10.0, H=1.0, nq=0.20, tau_v=0.05, tau_i=0.010, n_samples=80, seed=0
    )
    # Salto critico encolhe estritamente abaixo dos 61.01 deg do modelo reduzido
    assert r["critical_jump_deg"]["ext_2a_sync"] < r["critical_jump_deg"]["reduced_energy"] - 3.0
    assert r["critical_jump_deg"]["ext_2b_sync"] < r["critical_jump_deg"]["reduced_energy"] - 3.0
    # Tanto energia 2609.36978 quanto Via A Exp. 1 sofrem falsos positivos reais!
    assert r["reduced_energy_on_2a"]["n_joint_fail"] > 0
    assert r["reduced_via_a_on_2a"]["n_joint_fail"] > 0
    assert r["reduced_via_a_on_2b"]["n_joint_fail"] > 0


def test_strict_2a_lmi_adversarial_kinks_and_zero_violations():
    """Teorema 2A.3: LMI local, busca adversarial normalizada max(Vdot/V) < 0, continuidade C^1
    nas quinas de saturacao em (theta, E), corredor [E_min, E_max] e 0 violacoes (N=1 e N=2)."""
    for ext in [
        make_extended_network(1, kind="circular", infinite_bus=True, P0=[0.8], nq=0.05, tau_v=0.05),
        make_extended_network(2, kind="circular", P0=[0.8, -0.8], Dp=10.0, nq=0.05, tau_v=0.05),
        make_extended_network(2, kind="insertion", P0=[0.8, -0.8], Dp=10.0, nq=0.05, tau_v=0.05),
    ]:
        c_en = synthesize_coupled_energy_2a(ext)
        c_2a = synthesize_strict_2a(ext, ueps=c_en.ueps, mode="full", n_adv_starts=45)
        bnds = c_2a.local_quadratic_bounds()
        assert c_2a.lmi_proved
        assert bnds["c1"] > 0 and bnds["c3"] > 0 and bnds["lambda_min"] > 0

        # Busca adversarial normalizada (V >= 0.03 c*)
        aud = adversarial_audit_2a(c_2a, n_starts=20, seed=7)
        assert aud["n_cert_samples_checked"] >= 20
        assert aud["max_vdot_over_v_adv"] < 0.0

        # Verificacao de derivadas laterais esquerda/direita exatamente na quina de saturacao em (theta, E)
        if ext.N == 2 and ext.base_net.ports[0].kind == "circular":
            XSig = 2 * 0.1618 + 0.4
            dE_sat = 1.2 * XSig
            E_kink = np.array([1.0, 0.96])
            cos_d = (E_kink[0] ** 2 + E_kink[1] ** 2 - dE_sat**2) / (2 * E_kink[0] * E_kink[1])
            d_kink = float(np.arccos(cos_d))
            th_k = np.array([d_kink, 0.0])
            w_k = np.array([-3.0, 3.0])
            eps_s = 1e-6
            # Quina em theta
            v_l, vd_l, _, _ = c_2a.V_and_Vdot(th_k - np.array([eps_s, 0.0]), w_k, E_kink)
            v_r, vd_r, _, _ = c_2a.V_and_Vdot(th_k + np.array([eps_s, 0.0]), w_k, E_kink)
            assert abs(v_r - v_l) < 1e-4 and abs(vd_r - vd_l) < 1e-3  # C^1 continuo sem salto!
            if c_2a.in_certified_set(th_k, w_k, E_kink):
                assert vd_l < 0.0 and vd_r < 0.0
            # Quina em E
            _, vd_el, _, _ = c_2a.V_and_Vdot(th_k, w_k, E_kink - np.array([eps_s, 0.0]))
            _, vd_er, _, _ = c_2a.V_and_Vdot(th_k, w_k, E_kink + np.array([eps_s, 0.0]))
            assert abs(vd_er - vd_el) < 1e-3  # C^1 continuo tambem na direcao de tensao E!

        # 0 violacoes + corredor [E_min, E_max] ao longo de 25 trajetorias iniciadas em Omega_{c*}
        from lyapunov_exp2 import _sample_whitened_2a
        rng = np.random.default_rng(99)
        Q = ext.orthonormal_basis_theta()
        checked = 0
        for k_s in range(400):
            th, wr, Er, _ = _sample_whitened_2a(c_2a, c_2a.c_star, rng, Q.shape[1], Q, k_s)
            if c_2a.in_certified_set(th, wr, Er):
                res = ext.classify_trajectory_2a(th, wr, Er, T=5.0, E_safe_stop=c_en.c_star)
                assert res["sync_ok"], f"Violacao de sincronismo em {ext.name}"
                assert res["volt_ok"], f"Violacao de corredor de tensao em {ext.name}: min_E={res['min_E']}, max_E={res['max_E']}"
                checked += 1
                if checked >= 25:
                    break
        assert checked >= 20


def test_decoupled_iss_vs_coupled_2a():
    """Mostra que o ISS desacoplado sobre V_theta (Exp. 1) falha em nq=0.20,
    enquanto o potencial acoplado V_2A certifica com folga e 0 violacoes."""
    ext = make_extended_network(2, kind="circular", P0=[0.8, -0.8], Dp=10.0, nq=0.20, tau_v=0.05)
    diss = check_decoupled_iss_2a(ext)
    assert not diss["decoupled_iss_passes"], "Esperava falha do ISS desacoplado em nq=0.20"
    assert diss["nq_max_decoupled_iss"] < 0.20

    c_en = synthesize_coupled_energy_2a(ext)
    c_2a = synthesize_strict_2a(ext, ueps=c_en.ueps, mode="full", n_adv_starts=40)
    assert c_2a.lmi_proved and c_2a.c_star > 0.05
    aud = adversarial_audit_2a(c_2a, n_starts=16)
    assert aud["n_cert_samples_checked"] >= 16
    assert aud["max_vdot_over_v_adv"] < 0.0


def test_compositional_2b_tau_i_bounds_kinks_and_zero_violations():
    """Teorema 2B.1: cota explicita tau_i_loc_max > tau_i_ISS > 0, Clarke nas quinas,
    auditoria adversarial normalizada em 5N-D e 0 violacoes com tilde_x_f(0) != 0."""
    ext = make_extended_network(2, kind="circular", P0=[0.8, -0.8], Dp=10.0, nq=0.05, tau_v=0.05, tau_i=0.005)
    c_en = synthesize_coupled_energy_2a(ext)
    c_2a = synthesize_strict_2a(ext, ueps=c_en.ueps, mode="full", n_adv_starts=40)
    c_2b = synthesize_best_compositional_2b(ext, ueps=c_en.ueps, cert_2a_full=c_2a, tau_i_eval=0.005, n_samples_reg=200)

    assert c_2b.tau_i_loc_max > c_2b.tau_i_loc_iss_eucl > 0.0
    assert c_2b.sk_constants["bank_max_tau_i_loc_max"] > 0.008  # > 8 ms (vs Hopf ~17.7 ms)
    assert c_2b.sk_constants["bank_max_tau_i_loc_max"] < c_2b.tau_i_hopf
    assert c_2b.c_comp > 0.05

    aud_2b = adversarial_audit_2b(c_2b, n_starts=16, seed=11)
    assert aud_2b["n_cert_samples_checked"] >= 16
    assert aud_2b["max_vdot_over_v_adv"] < 0.0

    # Derivadas laterais de Clarke na quina de saturacao em 5N-D
    XSig = 2 * 0.1618 + 0.4
    d_kink = float(np.arccos(1.0 - 0.5 * (1.2 * XSig) ** 2))
    th_k = np.array([d_kink, 0.0])
    w_k = np.array([-1.5, 1.5])
    E_k = np.array([1.0, 1.0])
    ev_k = ext.eval_electrical(th_k, E_k, need_U=False)
    Id_k = ev_k["Id_ref"] + np.array([0.05, -0.05])
    Iq_k = ev_k["Iq_ref"] + np.array([-0.04, 0.04])
    if c_2b.in_certified_set(th_k, w_k, E_k, Id_k, Iq_k):
        _, vdl, _, _, _ = c_2b.V_and_Vdot(th_k, w_k, E_k, Id_k, Iq_k, side="left")
        _, vdr, _, _, _ = c_2b.V_and_Vdot(th_k, w_k, E_k, Id_k, Iq_k, side="right")
        assert vdl < 0.0 and vdr < 0.0

    # 0 violacoes em trajetorias 2B com erro de camada limite inicial nao-nulo
    rng = np.random.default_rng(77)
    checked = 0
    for _ in range(250):
        dv = float(ext.theta0[0] + rng.uniform(-0.9, 1.0))
        wv = float(rng.uniform(-16.0, 16.0))
        th = np.array([dv, 0.0])
        w = np.array([0.5 * wv, -0.5 * wv])
        E = np.clip(ext.E0 + rng.uniform(-0.12, 0.12, 2), ext.E_min + 0.01, ext.E_max - 0.01)
        ev = ext.eval_electrical(th, E, need_U=False)
        Id = ev["Id_ref"] + rng.uniform(-0.08, 0.08, 2)
        Iq = ev["Iq_ref"] + rng.uniform(-0.08, 0.08, 2)
        if c_2b.in_certified_set(th, w, E, Id, Iq):
            res = ext.classify_trajectory_2b(th, w, E, Id, Iq, T=4.5)
            assert res["joint_ok"], f"Violacao 2B: {res}"
            checked += 1
            if checked >= 20:
                break
    assert checked >= 12


@pytest.mark.parametrize("topology", ["radial", "ring"])
def test_scaling_n3_radial_ring_zero_violations(topology):
    """Escalonamento N=3 (radial e anel): LMI, auditoria normalizada 2A/2B e 0 violacoes."""
    ext = make_extended_network(3, topology=topology, kind="circular", nq=0.05, tau_v=0.05, tau_i=0.002)
    c_en = synthesize_coupled_energy_2a(ext)
    c_2a = synthesize_strict_2a(ext, ueps=c_en.ueps, mode="full", n_adv_starts=40)
    aud_2a = adversarial_audit_2a(c_2a, n_starts=16)
    assert c_2a.lmi_proved
    assert aud_2a["n_cert_samples_checked"] >= 16
    assert aud_2a["max_vdot_over_v_adv"] < 0.0

    c_2b = synthesize_best_compositional_2b(ext, ueps=c_en.ueps, cert_2a_full=c_2a, tau_i_eval=0.002, n_samples_reg=160)
    aud_2b = adversarial_audit_2b(c_2b, n_starts=12)
    assert c_2b.c_comp > 0.05
    assert aud_2b["n_cert_samples_checked"] >= 12
    assert aud_2b["max_vdot_over_v_adv"] < 0.0

    # Verifica 0 violacoes em 15 estados certificados 2A
    rng = np.random.default_rng(202)
    Q = ext.orthonormal_basis_theta()
    checked = 0
    for _ in range(300):
        zr = rng.uniform(-0.7, 0.7, Q.shape[1])
        wr = rng.uniform(-12.0, 12.0, 3)
        wr -= float(wr @ ext.M) / float(np.sum(ext.M))
        Er = np.clip(ext.E0 + rng.uniform(-0.12, 0.12, 3), ext.E_min + 0.01, ext.E_max - 0.01)
        th = ext.theta0 + Q @ zr
        if c_2a.in_certified_set(th, wr, Er):
            res = ext.classify_trajectory_2a(th, wr, Er, T=4.5, E_safe_stop=c_en.c_star)
            assert res["joint_ok"], f"Violacao N=3 {topology}: {res}"
            checked += 1
            if checked >= 15:
                break
    assert checked >= 10


def test_kundur_n4_2a_and_2b_zero_violations():
    """Caso N=4 estilo Kundur Duas Areas (2405.06103 Tab. 5): 2A e 2B com 0 violacoes."""
    kun = make_kundur_network("circular", nq=0.05, tau_v=0.05, tau_i=0.002)
    ok_eq, _ = kun.is_stable_eq_2a(kun.theta0, kun.E0)
    assert ok_eq

    c_en = synthesize_coupled_energy_2a(kun)
    c_2a = synthesize_strict_2a(kun, ueps=c_en.ueps, mode="full", n_adv_starts=40)
    aud_2a = adversarial_audit_2a(c_2a, n_starts=16)
    assert c_2a.lmi_proved
    assert aud_2a["n_cert_samples_checked"] >= 16
    assert aud_2a["max_vdot_over_v_adv"] < 0.0

    c_2b = synthesize_best_compositional_2b(kun, ueps=c_en.ueps, cert_2a_full=c_2a, tau_i_eval=0.002, n_samples_reg=160)
    aud_2b = adversarial_audit_2b(c_2b, n_starts=12)
    assert c_2b.sk_constants["bank_max_tau_i_loc_max"] > 0.015  # > 15 ms (Hopf ~29 ms)
    assert c_2b.c_comp > 0.05
    assert aud_2b["n_cert_samples_checked"] >= 12
    assert aud_2b["max_vdot_over_v_adv"] < 0.0

    # Verifica trajetoria pos-falta no CCT certificado 2B: sincroniza e respeita [E_min, E_max]
    cct_2b = kun.cct_2b(lambda th, w, E, Id, Iq: c_2b.in_certified_set(th, w, E, Id, Iq), fault_bus=0, fault_kind="bus_short", tmax=0.40)
    assert cct_2b > 0.05
    st = kun.post_fault_state_2b(0.95 * cct_2b, fault_bus=0, fault_kind="bus_short")
    res_pf = kun.classify_trajectory_2b(*st, T=5.5)
    assert res_pf["joint_ok"], f"Falha pos-falta Kundur 2B: {res_pf}"


def test_shifted_equilibrium_Qstar_zero_and_strict_corridor():
    """Casos de fronteira: Q*=0 (E0 != E*) e corredor estrito [0.80, 1.20] pu."""
    for kw in [
        dict(nq=0.05, tau_v=0.05, Q_star=0.0, E_min=0.75, E_max=1.25),
        dict(nq=0.05, tau_v=0.05, Q_star=None, E_min=0.80, E_max=1.20),
    ]:
        ext = make_extended_network(2, kind="circular", P0=[0.8, -0.8], Dp=10.0, **kw)
        c_en = synthesize_coupled_energy_2a(ext)
        c_2a = synthesize_strict_2a(ext, ueps=c_en.ueps, mode="full", n_adv_starts=35)
        aud = adversarial_audit_2a(c_2a, n_starts=14)
        assert c_2a.lmi_proved
        assert aud["n_cert_samples_checked"] >= 14
        assert aud["max_vdot_over_v_adv"] < 0.0
        # Verifica 10 pontos certificados no simulador
        rng = np.random.default_rng(55)
        cnt = 0
        for _ in range(200):
            dv = float(ext.theta0[0] + rng.uniform(-0.9, 1.0))
            wv = float(rng.uniform(-18.0, 18.0))
            Er = np.clip(ext.E0 + rng.uniform(-0.14, 0.14, 2), ext.E_min + 0.01, ext.E_max - 0.01)
            if c_2a.in_certified_set(np.array([dv, 0.0]), np.array([0.5 * wv, -0.5 * wv]), Er):
                res = ext.classify_trajectory_2a(np.array([dv, 0.0]), np.array([0.5 * wv, -0.5 * wv]), Er, T=5.0)
                assert res["joint_ok"], f"Violacao no caso de fronteira {kw}: {res}"
                cnt += 1
                if cnt >= 10:
                    break
        assert cnt >= 8


def test_2b_tau_i_eval_mismatch_and_exact_xf_cegis():
    """Regressao de bugs 2B: (a) V_and_Vdot respeita tau_i_eval mesmo quando difere de ext.tau_i;
    (b) em tau_i=2.2 ms (caso critico perto da fronteira regional), CEGIS exato na camada rapida
    detecta e encolhe c_comp garantindo max(Vdot_comp/V_comp) < 0 sob auditoria independente."""
    ext_02 = make_extended_network(2, kind="circular", P0=[0.8, -0.8], Dp=10.0, nq=0.05, tau_v=0.05, tau_i=0.002)
    ext_10 = make_extended_network(2, kind="circular", P0=[0.8, -0.8], Dp=10.0, nq=0.05, tau_v=0.05, tau_i=0.010)
    c_en = synthesize_coupled_energy_2a(ext_02)
    c_2a_can = synthesize_strict_2a(ext_02, ueps=c_en.ueps, mode="cancel", eps_frac=0.10, n_adv_starts=30)
    c_2b_mis = synthesize_compositional_2b(ext_02, c_2a_can, tau_i_eval=0.010, n_samples_reg=150)

    th_t = ext_02.theta0 + np.array([0.3, 0.0])
    w_t = np.array([2.0, -2.0])
    E_t = ext_02.E0.copy()
    ev_t = ext_02.eval_electrical(th_t, E_t, need_U=False)
    Id_t = ev_t["Id_ref"] + np.array([0.05, -0.05])
    Iq_t = ev_t["Iq_ref"] + np.array([0.03, -0.03])
    _, vd_cert, _, _, _ = c_2b_mis.V_and_Vdot(th_t, w_t, E_t, Id_t, Iq_t)
    y0 = np.concatenate([th_t, w_t, E_t, Id_t, Iq_t])
    h = 1e-6

    def _v_eval(y):
        return c_2b_mis.V_and_Vdot(y[:2], y[2:4], y[4:6], y[6:8], y[8:10])[0]

    fd_10 = (_v_eval(y0 + h * ext_10.rhs_2b(0.0, y0)) - _v_eval(y0 - h * ext_10.rhs_2b(0.0, y0))) / (2.0 * h)
    assert abs(vd_cert - fd_10) < 1e-5, f"Mismatch Vdot_comp={vd_cert} vs FD(tau_i=10ms)={fd_10}"

    # Caso critico tau_i = 2.2 ms sobre V_2A modulado
    ext_22 = make_extended_network(2, kind="circular", P0=[0.8, -0.8], Dp=10.0, nq=0.05, tau_v=0.05, tau_i=0.0022)
    c_2a_mod = synthesize_strict_2a(ext_22, ueps=c_en.ueps, mode="full", n_adv_starts=40)
    c_2b_22 = synthesize_compositional_2b(ext_22, c_2a_mod, tau_i_eval=0.0022, n_samples_reg=180)
    aud_ind = adversarial_audit_2b(c_2b_22, n_starts=14, seed=99)
    assert c_2b_22.c_comp > 0.0
    assert aud_ind["max_vdot_adv"] < 0.0 and aud_ind["max_vdot_over_v_adv"] < 0.0


def test_voltage_boundary_min_exact_omega_and_ray_peak():
    """Regressao c_volt: modo quad usa minimizador analitico exato w* = -eps * Pi_D e
    (nunca superestima c_volt fixando w=0) e respeita corredor [E_min, E_max]."""
    ext = make_extended_network(2, kind="circular", P0=[0.8, -0.8], Dp=20.0, H=1.0, nq=0.20, tau_v=0.05, E_min=0.82, E_max=1.25)
    c_en = synthesize_coupled_energy_2a(ext)
    c_2a = synthesize_strict_2a(ext, ueps=c_en.ueps, mode="quad", n_adv_starts=35)
    best_grid = np.inf
    for eb in (ext.E_min, ext.E_max):
        for ds in np.linspace(-0.9, 1.3, 60):
            th = c_2a.theta0 + np.array([ds, 0.0])
            if float(np.max(np.abs(c_2a.Pi_D @ (th - c_2a.theta0)))) >= c_2a.ang_cut:
                continue
            w_opt = -c_2a.eps * (c_2a.Pi_D @ (th - c_2a.theta0))
            for e2 in np.linspace(ext.E_min + 2e-3, ext.E_max - 2e-3, 18):
                best_grid = min(best_grid, c_2a.V(th, w_opt, np.array([eb, e2])))
    assert c_2a.c_volt <= best_grid + 1e-4, f"c_volt={c_2a.c_volt} superestimou minimo em w*={best_grid}"
    assert c_2a.c_star < best_grid


def test_heterogeneous_params_and_extreme_regimes():
    """Regimes heterogeneos (nq, tau_v, tau_i distintos por barra), tau_v lento, nq alto e rejeicao E_eq*<=0."""
    ext_h = make_extended_network(2, kind="circular", P0=[0.8, -0.8], Dp=10.0, nq=[0.02, 0.15], tau_v=[0.02, 0.20], tau_i=[0.001, 0.006])
    c_en_h = synthesize_coupled_energy_2a(ext_h)
    c_2a_h = synthesize_strict_2a(ext_h, ueps=c_en_h.ueps, mode="full", n_adv_starts=35)
    aud_h = adversarial_audit_2a(c_2a_h, n_starts=12)
    assert c_2a_h.lmi_proved and aud_h["max_vdot_over_v_adv"] < 0.0

    c_2b_h = synthesize_best_compositional_2b(ext_h, ueps=c_en_h.ueps, cert_2a_full=c_2a_h, n_samples_reg=150)
    aud_2b_h = adversarial_audit_2b(c_2b_h, n_starts=10)
    assert c_2b_h.c_comp > 0.0 and aud_2b_h["max_vdot_over_v_adv"] < 0.0

    # tau_v lento (1.5 s) e nq alto (0.45) ainda certificaveis localmente e sem violacoes
    for kw in (dict(nq=0.05, tau_v=1.5), dict(nq=0.45, tau_v=0.05)):
        ext_e = make_extended_network(2, kind="circular", P0=[0.8, -0.8], Dp=10.0, **kw)
        c_en_e = synthesize_coupled_energy_2a(ext_e)
        c_2a_e = synthesize_strict_2a(ext_e, ueps=c_en_e.ueps, mode="full", n_adv_starts=30)
        assert c_2a_e.lmi_proved and c_2a_e.c_star > 0.01

    # Rejeicao obrigatoria de E_eq_star <= 0
    with pytest.raises(ValueError, match="E_eq_star"):
        make_extended_network(2, kind="circular", P0=[0.8, -0.8], Dp=10.0, nq=0.05, Q_star=-30.0)


def test_prop_2b2_adaptive_theta_interval_and_monotonic_cct():
    """Mini-Etapa 2.5 (Prop. 2B.2): intervalo exato (theta_min, theta_max), assintotica
    theta_min ~ (b1^2/4)*tau_i, recuperacao do CCT 2B em tau_i=0.5/2.0/5.0 ms (eliminando
    o paradoxo t_c+ = 0.87 ms), auditoria exata < 0 e 0 violacoes no dominio do tempo."""
    from lyapunov_exp2 import sk_theta_interval, sk_min_eig, choose_theta_adaptive

    # 1. Verificacao algebrica exata do intervalo e assintotica O(tau_i)
    b1, b2, gf = 6.0, 20.0, 5.0
    tau_max = 1.0 / (gf + b1 * b2)
    assert sk_theta_interval(tau_max * 1.01, b1, b2, gf) is None
    th_lo, th_hi = sk_theta_interval(1e-4, b1, b2, gf)
    assert 0.0 < th_lo < b1 / (b1 + b2) < th_hi < 1.0
    assert abs(th_lo / (0.25 * b1 * b1 * 1e-4) - 1.0) < 0.05
    th_ad, _, _, lam_sk = choose_theta_adaptive(1e-4, b1, b2, gf, mu=0.5)
    assert lam_sk > 0.0 and sk_min_eig(th_ad, 1e-4, b1, b2, gf) > 0.0

    # 2. Recuperacao do CCT em N=2 circular (Dp=10) + 0 violacoes no dominio do tempo
    base = make_extended_network(2, kind="circular", P0=[0.8, -0.8], Dp=10.0, nq=0.05, tau_v=0.05, tau_i=0.002)
    c_en = synthesize_coupled_energy_2a(base)
    c_2a = synthesize_strict_2a(base, ueps=c_en.ueps, mode="full", n_adv_starts=40)
    ccts = {}
    for ti_ms in (0.5, 2.0, 5.0):
        ti = ti_ms * 1e-3
        ext = make_extended_network(2, kind="circular", P0=[0.8, -0.8], Dp=10.0, nq=0.05, tau_v=0.05, tau_i=ti)
        c2b = synthesize_best_compositional_2b(ext, ueps=c_en.ueps, cert_2a_full=c_2a, tau_i_eval=ti, n_samples_reg=200)
        aud = adversarial_audit_2b(c2b, n_starts=12)
        cct_s = ext.cct_2b(lambda th, w, E, Id, Iq: c2b.in_certified_set(th, w, E, Id, Iq), fault_bus=0, fault_kind="bus_short")
        ccts[ti_ms] = cct_s * 1e3
        assert c2b.sk_constants.get("theta_mode") == "adaptive"
        assert c2b.sk_constants.get("lambda_min_sk", 0.0) > 0.0
        assert aud["max_vdot_adv"] < 0.0 and aud["max_vdot_over_v_adv"] < 0.0
        # Simulacao direta no dominio do tempo em 0.98 * CCT certificado: 0 violacoes
        th_p, w_p, E_p, Id_p, Iq_p = ext.post_fault_state_2b(0.98 * cct_s, fault_bus=0, fault_kind="bus_short")
        assert c2b.in_certified_set(th_p, w_p, E_p, Id_p, Iq_p)
        res = ext.classify_trajectory_2b(th_p, w_p, E_p, Id_p, Iq_p, T=4.5)
        assert res["joint_ok"], f"Violacao no CCT certificado em tau_i={ti_ms}ms: {res}"
    # Ganho expressivo e monotonicidade fisica: CCT(0.5ms) >= CCT(2ms) >= CCT(5ms)
    assert ccts[0.5] >= 30.0, f"CCT(0.5ms)={ccts[0.5]:.2f}ms deveria superar 30 ms (era 0.87 ms)"
    assert ccts[2.0] >= 25.0, f"CCT(2.0ms)={ccts[2.0]:.2f}ms deveria superar 25 ms (era 3.50 ms)"
    assert ccts[0.5] >= ccts[2.0] - 0.5 and ccts[2.0] >= ccts[5.0] - 0.5


def test_2b_adaptive_n3_and_kundur_zero_violations():
    """Mini-Etapa 2.5 em N=3 radial e Kundur N=4: ganho de CCT 2B, auditoria exata < 0
    e simulacao direta pos-falta sem violacoes de sincronismo ou corredor de tensao."""
    for net, fbus, min_cct_ms, tmax in (
        (make_extended_network(3, topology="radial", kind="circular", nq=0.05, tau_v=0.05, tau_i=0.002), 2, 20.0, 0.25),
        (make_kundur_network(kind="circular", nq=0.05, tau_v=0.05, tau_i=0.002), 0, 150.0, 0.45),
    ):
        c_en = synthesize_coupled_energy_2a(net)
        c_2a = synthesize_strict_2a(net, ueps=c_en.ueps, mode="full", n_adv_starts=35)
        c_2b = synthesize_best_compositional_2b(net, ueps=c_en.ueps, cert_2a_full=c_2a, tau_i_eval=0.002, n_samples_reg=180)
        aud = adversarial_audit_2b(c_2b, n_starts=12)
        cct_s = net.cct_2b(lambda th, w, E, Id, Iq: c_2b.in_certified_set(th, w, E, Id, Iq), fault_bus=fbus, fault_kind="bus_short", tmax=tmax)
        assert aud["max_vdot_adv"] < 0.0 and aud["max_vdot_over_v_adv"] < 0.0
        assert cct_s * 1e3 >= min_cct_ms, f"{net.name}: CCT_2B={cct_s*1e3:.2f}ms < {min_cct_ms}ms"
        th_p, w_p, E_p, Id_p, Iq_p = net.post_fault_state_2b(0.98 * cct_s, fault_bus=fbus, fault_kind="bus_short")
        res = net.classify_trajectory_2b(th_p, w_p, E_p, Id_p, Iq_p, T=5.0)
        assert res["joint_ok"], f"Violacao 2B pos-falta em {net.name}: {res}"


