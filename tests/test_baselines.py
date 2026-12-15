"""Testes T3-T6: sanidade do ambiente e reproducao dos numeros de arXiv:2609.36978 (modelo reduzido)."""
import os, sys
import numpy as np
import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))
from gfm_core import paper_two_gfm, single_gfm_infinite_bus
from network import make_network


# ---- sanidade do ambiente ---------------------------------------------------------------
def test_ode_sanity():
    from scipy.integrate import solve_ivp
    s = solve_ivp(lambda t, y: -y, [0, 5], [1.0], rtol=1e-10, atol=1e-12)
    assert abs(s.y[0, -1] - np.exp(-5)) < 1e-8


def test_sdp_sanity():
    import cvxpy as cp
    X = cp.Variable((2, 2), PSD=True)
    pr = cp.Problem(cp.Minimize(cp.trace(X)), [X[0, 1] == 1])
    pr.solve(solver=cp.CLARABEL)
    assert abs(pr.value - 2.0) < 1e-5  # min tr X s.t. X12=1, X psd -> 2


def test_sos_toy():
    """p(x)=x^4-2x^2+1=(x^2-1)^2 e SOS: acha Gram Q psd com z=[1,x,x^2]."""
    import cvxpy as cp
    Q = cp.Variable((3, 3), PSD=True)
    cons = [Q[0, 0] == 1, 2 * Q[0, 1] == 0, 2 * Q[0, 2] + Q[1, 1] == -2, 2 * Q[1, 2] == 0, Q[2, 2] == 1]
    cp.Problem(cp.Minimize(0), cons).solve(solver=cp.CLARABEL)
    assert Q.value is not None and np.linalg.eigvalsh(Q.value).min() > -1e-6


# ---- reproducao dos numeros do artigo (modelo reduzido, Tabela I) ---------------------------
def test_ecr_matches_paper():
    assert paper_two_gfm("circular").Ecr() == pytest.approx(0.16094, rel=1e-4)
    assert paper_two_gfm("insertion").Ecr() == pytest.approx(0.07583, rel=1e-3)


def test_critical_jump_matches_paper():
    assert np.degrees(paper_two_gfm("circular").critical_jump("true")) == pytest.approx(60.98, rel=2e-3)
    assert np.degrees(paper_two_gfm("insertion").critical_jump("true")) == pytest.approx(52.53, rel=2e-3)


def test_sep_after_55deg_jump():
    m = paper_two_gfm("circular")
    assert np.degrees(m.delta0() + np.radians(55)) == pytest.approx(90.40, abs=0.1)


def test_energy_ratio_B2():
    m = paper_two_gfm("circular")
    assert m.energy(np.radians(50.07), 9.99)[0] / m.Ecr() == pytest.approx(1.203, rel=3e-3)


# ---- propriedades fisicas -----------------------------------------------------------------
def test_energy_nonincreasing():
    for kind in ("circular", "insertion"):
        m = paper_two_gfm(kind)
        s = m.simulate([m.delta0() + np.radians(40), 0.0], 8.0, dense=True, max_step=1e-3)
        t = np.linspace(0, 8, 4001)
        d, w = s.sol(t)
        E = m.energy(d, w)
        assert np.max(np.diff(E)) < 1e-9
        assert np.degrees(d[-1]) == pytest.approx(np.degrees(m.delta0()), abs=1e-3)


def test_equilibrium_is_stationary():
    m = paper_two_gfm("circular")
    assert abs(m.Pe(m.delta0()) - m.P0) < 1e-9


def test_energy_set_inside_true_roa_samples():
    """O conjunto de energia deve estar contido na ROA verdadeira (certificado e suficiente)."""
    m = paper_two_gfm("circular")
    a, b, Ec = m.energy_set_interval()
    rng = np.random.default_rng(0)
    d = rng.uniform(a, b, 400)
    w = rng.uniform(-20, 20, 400)
    ins = m.in_energy_set(d, w)
    assert ins.any()
    assert np.all(m.in_true_roa(d[ins], w[ins]))


def test_single_gfm_builds():
    m = single_gfm_infinite_bus("circular")
    assert m.in_true_roa(m.delta0(), 0.0)


# ---- rede N>=3 (infraestrutura T6) ---------------------------------------------------------
def test_network_equals_chain_for_N2():
    net = make_network(2, "radial", kind="circular", P0=[0.8, -0.8])
    ch = paper_two_gfm("circular").chain
    for dl in (0.3, 1.2, 2.6):
        assert net.Pe(np.array([dl, 0.0]))[0] == pytest.approx(float(ch.Pe(dl)), rel=1e-5)


def test_network_gradient_is_power():
    net = make_network(2, "radial", kind="circular", P0=[0.8, -0.8])
    th = np.array([1.5, 0.1]); h = 1e-6
    g = [(net.Ueff(th + np.eye(2)[k] * h) - net.Ueff(th - np.eye(2)[k] * h)) / (2 * h) for k in range(2)]
    assert np.allclose(g, net.Pe(th), atol=1e-5)


def test_network_N3_to_N5_radial_and_ring():
    for topo in ("radial", "ring"):
        for N in (3, 4, 5):
            net = make_network(N, topo)
            th0 = net.equilibrium(np.zeros(N))
            assert np.allclose(net.Pe(th0), net.P0, atol=1e-6)
            assert net.is_stable_eq(th0)[0]


def test_metrics_interface_reduced():
    from metrics import roa_true, cct, conservatism
    m = paper_two_gfm("circular")
    r = roa_true(m, N=2, wcap=60.0)
    assert r["kind"] == "reduced2D" and r["area"] > 0
    assert 0 < cct(m, criterion="energy") <= cct(m, criterion="true")
    a, b, _ = m.energy_set_interval()
    rng = np.random.default_rng(1)
    pts = np.column_stack([rng.uniform(a, b, 200), rng.uniform(-30, 30, 200)])
    c = conservatism(lambda p: m.in_energy_set(p[:, 0], p[:, 1]),
                     lambda p: r["contains"](p[:, 0], p[:, 1]), pts)
    assert c["violations"] == 0.0 and 0 < c["ratio"] <= 1.0
