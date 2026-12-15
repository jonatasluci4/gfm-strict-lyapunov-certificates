"""Experimento 2 — Certificados de Lyapunov Acoplados Angulo-Tensao (Nivel 2A)
e Composicional de Perturbacao Singular / ISS para Laco Interno (Nivel 2B).

Implementa os teoremas provados em notas/teoria_exp2.md:
  1. CoupledEnergyCertificate2A (Proposicao 2A.2):
       E_acop(theta, w, E) = 1/2 w^T M w + W_tot(theta, E),  E_acop_dot <= 0.
  2. check_decoupled_iss_2a (Secao 2.4):
       Comparacao direta com ISS desacoplado sobre V_theta do Exp. 1.
  3. StrictCertificate2A (Teorema 2A.3):
       V_2A(theta, w, E) = V_{0,2A}(theta, w, E) * phi(z(theta, w)),  V_2A in C^1,
       com LMI local [PROVADO], constantes (c1, c2, c3, c4, lambda_min),
       garantia de corredor de tensao E_k(t) in [E_min, E_max] e busca adversarial
       normalizada CEGIS (max Vdot/V em V >= 0.03 c*).
  4. CompositionalCertificate2B (Teorema 2B.1):
       V_comp(x_s, x_f_tilde) = (1 - theta_c) V_2A(x_s) + theta_c * 1/2 x_f_tilde^T W_f x_f_tilde,
       com limiar local analitico [PROVADO] tau_i_loc_max, curva regional tau_i_max(c_s),
       encolhimento certificado c_s(tau_i) e auditoria adversarial normalizada em 5N dimensoes.
"""
from __future__ import annotations

from dataclasses import dataclass, field
import time
import numpy as np
from scipy.optimize import minimize

from gfm_extended import GFMExtendedNetwork


# ============================================================================
# 0. Helpers estruturais (Pi_D, base Q, LMI local 2A [PROVADO])
# ============================================================================
def _make_Pi_D(ext: GFMExtendedNetwork) -> np.ndarray:
    n = ext.N
    if not ext.has_inf:
        return np.eye(n) - np.outer(np.ones(n), ext.D) / float(np.sum(ext.D))
    return np.eye(n)


def _check_local_lmi_2a(
    ext: GFMExtendedNetwork,
    H_tt: np.ndarray,
    H_tE: np.ndarray,
    H_EE: np.ndarray,
    Pi_D: np.ndarray,
    eps: float,
    K: np.ndarray,
    beta: float,
    phi0: float = 1.0,
) -> dict:
    """Checa exatamente as LMIs locais acopladas P_loc_2A > 0 e Q_loc_2A > 0
    (eqs. 15-16 de notas/teoria_exp2.md) [PROVADO] e retorna (c1, c2, c3, c4, lambda_min)."""
    Q = ext.orthonormal_basis_theta()
    M_mat = np.diag(ext.M)
    D_mat = np.diag(ext.D)
    R0 = np.diag((ext.nq * ext.E0) / ext.tau_v)

    S_t = 0.5 * (Q.T @ H_tt @ Q + (Q.T @ H_tt @ Q).T)
    S_tE = Q.T @ H_tE
    S_E = 0.5 * (H_EE + H_EE.T)

    evS = np.linalg.eigvalsh(S_t)
    ws = float(np.sqrt(max(float(evS[0]) / float(np.max(ext.M)), 1.0)))

    # P_loc_2A (eq. 15) em coordenadas x_s = [Q^T e, w/ws, E - E0]
    P11 = Q.T @ (Pi_D.T @ K @ Pi_D) @ Q + beta * S_t
    P12 = eps * ws * (Q.T @ Pi_D.T @ M_mat)
    P13 = beta * S_tE
    P22 = (ws * ws) * M_mat
    P23 = np.zeros((ext.N, ext.N))
    P33 = beta * S_E
    P_loc = phi0 * np.block([[P11, P12, P13], [P12.T, P22, P23], [P13.T, P23.T, P33]])
    P_loc = 0.5 * (P_loc + P_loc.T)

    # Q_loc_2A (eq. 16)
    A_eps = D_mat - 0.5 * eps * (Pi_D.T @ M_mat + M_mat @ Pi_D)
    R_th = (beta - 1.0) * H_tt + Pi_D.T @ (K - eps * D_mat) @ Pi_D
    R_E = (beta - 1.0) * H_tE

    Q11 = 2.0 * eps * S_t + 2.0 * beta * (S_tE @ R0 @ S_tE.T)
    Q12 = -ws * (Q.T @ R_th)
    Q13 = eps * S_tE + 2.0 * beta * (S_tE @ R0 @ S_E)
    Q22 = 2.0 * (ws * ws) * A_eps
    Q23 = -ws * R_E
    Q33 = 2.0 * beta * (S_E @ R0 @ S_E)
    Q_loc = phi0 * np.block([[Q11, Q12, Q13], [Q12.T, Q22, Q23], [Q13.T, Q23.T, Q33]])
    Q_loc = 0.5 * (Q_loc + Q_loc.T)

    evP = np.linalg.eigvalsh(P_loc)
    evQ = np.linalg.eigvalsh(Q_loc)
    ok = bool(evP[0] > 1e-12 and evQ[0] > 1e-12)
    if not ok:
        lam = 0.0
    else:
        P_inv_h = np.linalg.inv(np.linalg.cholesky(P_loc))
        M_sym = P_inv_h @ Q_loc @ P_inv_h.T
        lam = float(np.min(np.linalg.eigvalsh(0.5 * (M_sym + M_sym.T))))
    return dict(
        ok=ok,
        ws=ws,
        c1=float(0.5 * evP[0]),
        c2=float(0.5 * evP[-1]),
        c3=float(0.5 * evQ[0]),
        c4=float(evP[-1]),
        lambda_min=lam,
        evP_min=float(evP[0]),
        evQ_min=float(evQ[0]),
        P_loc=P_loc,
        Q_loc=Q_loc,
    )


def _eps_max_2a_analytic(ext: GFMExtendedNetwork, H_tt: np.ndarray, H_tE: np.ndarray, H_EE: np.ndarray, Pi_D: np.ndarray) -> float:
    """Cota analitica exata eps_max_2A (eq. 17 de teoria_exp2.md) [PROVADO]."""
    Q = ext.orthonormal_basis_theta()
    M_mat = np.diag(ext.M)
    D_inv_h = np.diag(1.0 / np.sqrt(ext.D))
    sym_PM = 0.5 * (Pi_D.T @ M_mat + M_mat @ Pi_D)
    eps_max_th = 1.0 / float(np.max(np.linalg.eigvalsh(D_inv_h @ sym_PM @ D_inv_h)))

    S_t = 0.5 * (Q.T @ H_tt @ Q + (Q.T @ H_tt @ Q).T)
    S_tE = Q.T @ H_tE
    S_E = 0.5 * (H_EE + H_EE.T)
    R0_inv = np.diag(ext.tau_v / (ext.nq * ext.E0))
    S_E_inv = np.linalg.inv(S_E)
    S_schur = 0.5 * ((S_t - S_tE @ S_E_inv @ S_tE.T) + (S_t - S_tE @ S_E_inv @ S_tE.T).T)
    if float(np.min(np.linalg.eigvalsh(S_schur))) <= 1e-12:
        return 0.0
    S_sc_inv_h = np.linalg.inv(np.linalg.cholesky(S_schur))
    B_mat = S_tE @ S_E_inv @ R0_inv @ S_E_inv @ S_tE.T
    M_c = S_sc_inv_h @ B_mat @ S_sc_inv_h.T
    lmax_c = float(np.max(np.linalg.eigvalsh(0.5 * (M_c + M_c.T))))
    eps_max_v = (4.0 / lmax_c) if lmax_c > 1e-14 else np.inf
    return float(min(eps_max_th, eps_max_v))


def _ray_in_primary_basin_2a(eval_v_v0_fn, th0, E0, th, w, E, c_limit: float, E_min: float, E_max: float) -> bool:
    """Checagem densa ao longo do raio (11 pontos + refinamento de pico) impedindo
    salto sobre a crista do UEP para pocos secundarios."""
    if np.any(E <= E_min) or np.any(E >= E_max):
        return False
    e_th = th - th0
    e_E = E - E0
    ts = (0.92, 0.84, 0.76, 0.68, 0.60, 0.52, 0.44, 0.36, 0.28, 0.20, 0.10)
    worst_t = 0.0
    worst_v = -1.0
    for t in ts:
        vr, v0r = eval_v_v0_fn(th0 + t * e_th, t * w, E0 + t * e_E)
        if (v0r < -1e-12) or (vr >= c_limit):
            return False
        if vr > worst_v:
            worst_v = vr
            worst_t = t
    # Refinamento local em torno do pico ao longo do raio (anti-salto de crista estreita)
    if worst_v > 0.75 * c_limit:
        for dt in (-0.04, -0.02, 0.02, 0.04):
            t_r = float(np.clip(worst_t + dt, 0.02, 0.98))
            vr, v0r = eval_v_v0_fn(th0 + t_r * e_th, t_r * w, E0 + t_r * e_E)
            if (v0r < -1e-12) or (vr >= c_limit):
                return False
    return True


# ============================================================================
# 1. Baseline Acoplado Natural: Energia E_acop (Proposicao 2A.2)
# ============================================================================
@dataclass
class CoupledEnergyCertificate2A:
    """Extensao direta da energia de Zhou & Gu para tensao dinamica:
    E_acop = 1/2 w^T M w + W_tot(theta, E), com E_acop_dot <= 0 [PROVADO]."""

    ext: GFMExtendedNetwork
    theta0: np.ndarray
    E0: np.ndarray
    Ueff0: float
    Pi_D: np.ndarray
    Ecr_uep: float
    c_volt: float
    c_star: float
    ang_cut: float
    ueps: list
    stats: dict = field(default_factory=dict)

    def V(self, theta: np.ndarray, w: np.ndarray, E: np.ndarray) -> float:
        return self.ext.E_acop(theta, w, E, theta0=self.theta0, E0=self.E0)

    def Vdot(self, theta: np.ndarray, w: np.ndarray, E: np.ndarray) -> float:
        return self.ext.E_acop_dot(theta, w, E)

    def in_certified_set(self, theta: np.ndarray, w: np.ndarray, E: np.ndarray) -> bool:
        th = np.asarray(theta, dtype=float)
        w = np.asarray(w, dtype=float)
        E = np.asarray(E, dtype=float)
        if np.any(E <= self.ext.E_min) or np.any(E >= self.ext.E_max):
            return False
        if float(np.max(np.abs(self.Pi_D @ (th - self.theta0)))) >= self.ang_cut:
            return False
        v = self.V(th, w, E)
        if v >= self.c_star or v < -1e-12:
            return False
        return _ray_in_primary_basin_2a(
            lambda t_, w_, e_: (self.V(t_, w_, e_), self.V(t_, w_, e_)),
            self.theta0, self.E0, th, w, E, self.c_star, self.ext.E_min, self.ext.E_max,
        )


def _find_voltage_boundary_min(
    ext: GFMExtendedNetwork,
    eval_fn,
    theta0: np.ndarray,
    E0: np.ndarray,
    Pi_D: np.ndarray,
    ang_cut: float,
    ueps: list,
    include_omega: bool = False,
    w_opt_fn=None,
    c_vec: np.ndarray | None = None,
    seed: int = 0,
) -> float:
    """Minimiza o pico de raio max_{t in (0,1]} eval_fn(t*x) sobre as faces de fronteira
    de tensao E_k in {E_min, E_max} dentro da bacia primaria (ang_cut), garantindo
    Omega_c* subset (E_min, E_max)^N.

    - Quando include_omega=False e w_opt_fn fornecido (caso phi_min=1), elimina w
      analiticamente via w*(theta) = -eps * Pi_D (theta - theta0).
    - Quando include_omega=True (caso modulado phi_min < 1), otimiza (theta, w, E_other)
      minimizando o pico exato ao longo do raio (evitando rejeitar a asa modulada z < 0).
    """
    n = ext.N
    Q = ext.orthonormal_basis_theta()
    n_r = Q.shape[1]
    rng = np.random.default_rng(seed + 777)
    c_v = float(np.inf)
    ray_ts = (0.15, 0.30, 0.45, 0.60, 0.75, 0.88, 1.0)

    # Sementes estruturadas na direcao do SEP e dos UEPs
    ang_seeds = [np.zeros(n_r)]
    for u_th, _, _ in ueps[:3]:
        eu = Q.T @ (u_th - theta0)
        for fr in (0.35, 0.70, 0.95):
            ang_seeds.append(fr * eu)
            ang_seeds.append(-0.5 * fr * eu)
    for _ in range(6):
        ang_seeds.append(rng.uniform(-0.8, 0.8, n_r))

    def _ray_peak(th_x, w_x, E_x):
        eth = th_x - theta0
        eE = E_x - E0
        peak = 0.0
        for tr in ray_ts:
            vr, v0r = eval_fn(theta0 + tr * eth, tr * w_x, E0 + tr * eE)
            if v0r < -1e-9 or not np.isfinite(vr):
                return 1e3
            if vr > peak:
                peak = vr
        return float(peak)

    for k_face in range(n):
        other_idx = [j for j in range(n) if j != k_face]
        for E_bnd in (ext.E_min, ext.E_max):
            best_x0 = None
            best_val = np.inf
            for zr in ang_seeds:
                th_s = theta0 + Q @ zr
                if float(np.max(np.abs(Pi_D @ (th_s - theta0)))) >= ang_cut:
                    continue
                E_s = E0.copy()
                E_s[k_face] = E_bnd
                w_base = w_opt_fn(th_s) if w_opt_fn is not None else np.zeros(n)
                w_candidates = [w_base]
                if include_omega:
                    w_candidates.append(np.zeros(n))
                    w_candidates.append(-12.0 * (th_s - theta0))
                    if c_vec is not None:
                        w_candidates.append(w_base - 12.0 * c_vec)
                        w_candidates.append(w_base - 24.0 * c_vec)
                for w_s in w_candidates:
                    pk = _ray_peak(th_s, w_s, E_s)
                    if pk < c_v:
                        c_v = float(pk)
                    if pk < best_val:
                        best_val = float(pk)
                        if include_omega:
                            best_x0 = np.concatenate([zr, E_s[other_idx], w_s])
                        else:
                            best_x0 = np.concatenate([zr, E_s[other_idx]])

            if best_x0 is None:
                continue

            def obj(x):
                zr = x[:n_r]
                th_x = theta0 + Q @ zr
                if float(np.max(np.abs(Pi_D @ (th_x - theta0)))) >= ang_cut:
                    return 1e3
                E_x = np.empty(n)
                E_x[k_face] = E_bnd
                if other_idx:
                    E_other = x[n_r : n_r + n - 1]
                    if np.any(E_other < ext.E_min) or np.any(E_other > ext.E_max):
                        return 1e3 + 50.0 * float(np.sum(np.maximum(ext.E_min - E_other, 0.0) + np.maximum(E_other - ext.E_max, 0.0)))
                    E_x[other_idx] = E_other
                if include_omega:
                    w_x = x[n_r + n - 1 :]
                else:
                    w_x = w_opt_fn(th_x) if w_opt_fn is not None else np.zeros(n)
                return _ray_peak(th_x, w_x, E_x)

            res = minimize(obj, best_x0, method="Powell", options=dict(maxiter=45, ftol=1e-4))
            if res.fun < c_v:
                c_v = float(res.fun)
    return float(c_v)


def synthesize_coupled_energy_2a(
    ext: GFMExtendedNetwork,
    ueps: list | None = None,
    safety: float = 0.98,
    seed: int = 0,
) -> CoupledEnergyCertificate2A:
    """Constroi certificado energetico acoplado natural E_acop (Proposicao 2A.2)."""
    th0, E0 = ext.theta0, ext.E0
    Ueff0 = ext.Ueff(th0, E0)
    Pi_D = _make_Pi_D(ext)
    if ueps is None:
        ueps = ext.find_ueps_2a(th0, E0, n_starts=45, seed=seed)
    if not ueps:
        raise RuntimeError(f"Nenhum UEP 2A encontrado para {ext.name}")
    Ecr_uep = float(ueps[0][2])
    closest_uep_inf = float(np.max(np.abs(Pi_D @ (ueps[0][0] - th0))))
    ang_cut = float(min(max(1.25, closest_uep_inf * 1.45 + 0.30), 2.15))

    def _eval_W(th, w, E):
        val = ext.E_acop(th, w, E, theta0=th0, E0=E0)
        return val, val

    c_volt = _find_voltage_boundary_min(ext, _eval_W, th0, E0, Pi_D, ang_cut, ueps, include_omega=False, seed=seed)
    c_star = float(safety * min(Ecr_uep, c_volt))
    return CoupledEnergyCertificate2A(
        ext=ext, theta0=th0, E0=E0, Ueff0=Ueff0, Pi_D=Pi_D,
        Ecr_uep=Ecr_uep, c_volt=c_volt, c_star=c_star, ang_cut=ang_cut, ueps=ueps,
        stats=dict(
            Ecr_uep=Ecr_uep,
            c_volt=c_volt,
            c_star=c_star,
            limiting_constraint="voltage" if c_volt < Ecr_uep else "uep",
            n_ueps=len(ueps),
        ),
    )


# ============================================================================
# 2. Comparacao: ISS Desacoplado sobre V_theta (Exp. 1) para Nivel 2A
# ============================================================================
def check_decoupled_iss_2a(ext: GFMExtendedNetwork) -> dict:
    """Avalia a condicao de ganho pequeno ISS desacoplado (Secao 2.4, eq. 19 de teoria_exp2.md)
    usando local_quadratic_bounds() do Exp. 1 V_theta, demonstrando o conservadorismo frente
    ao potencial acoplado V_2A."""
    from lyapunov_exp1 import synthesize_via_a_network

    cert_th = synthesize_via_a_network(ext.base_net, mode="cancel", n_adv_starts=30, seed=0)
    bnds = cert_th.local_quadratic_bounds()
    c3 = bnds["c3"]
    c4 = bnds["c4"]
    ws = bnds["ws"]

    th0, E0 = ext.theta0, ext.E0
    H_tt, H_tE, H_EE_tot = ext.hessian_W(th0, E0)
    # Sensibilidades locais de Pe e Qe: dPe/dE = H_tE, dQe/dtheta = diag(E0) H_tE^T,
    # dQe/dE = diag(E0) (H_EE_tot - diag(E_eq*/(nq E0^2))) + diag(Qe0/E0)
    Q_b = ext.orthonormal_basis_theta()
    L_PE = float(np.linalg.norm(H_tE, 2))
    L_Qth = float(np.linalg.norm(np.diag(E0) @ H_tE.T @ Q_b, 2))
    ev0 = ext.eval_electrical(th0, E0, need_U=False)
    dQe_dE = np.diag(E0) @ (H_EE_tot - np.diag(ext.E_eq_star / (ext.nq * E0**2))) + np.diag(ev0["Qe"] / E0)
    L_QE_min = float(np.min(np.linalg.eigvalsh(0.5 * (dQe_dE + dQe_dE.T))))

    # Ganho de perturbacao de E em V_theta_dot: ||grad_w V_theta|| * ||M^-1|| * L_PE
    # Como grad_y V_theta ~ P_loc y e y = w/ws => ||grad_w V_theta|| <= (c4 / ws) ||x_theta||
    M_inv_norm = float(1.0 / np.min(ext.M))
    gamma_th_E = (c4 / ws) * M_inv_norm * L_PE

    # Condicao c3 * d_E > gamma_th_E * gamma_E_th, onde d_E = (1 + nq*L_QE_min)/tau_v, gamma_E_th = (nq/tau_v)*L_Qth
    # => nq * (gamma_th_E * L_Qth - c3 * L_QE_min) < c3
    denom = gamma_th_E * L_Qth - c3 * L_QE_min
    nq_max_iss = float(c3 / denom) if denom > 1e-12 else float(np.inf)
    nq_cur = float(np.max(ext.nq))
    passes = bool(nq_cur < nq_max_iss)
    return dict(
        c1_exp1=bnds["c1"],
        c2_exp1=bnds["c2"],
        c3_exp1=c3,
        c4_exp1=c4,
        lambda_min_exp1=bnds["lambda_min"],
        L_PE=L_PE,
        L_Qth=L_Qth,
        L_QE_min=L_QE_min,
        gamma_th_E=gamma_th_E,
        nq_current=nq_cur,
        nq_max_decoupled_iss=nq_max_iss,
        decoupled_iss_passes=passes,
    )


# ============================================================================
# 3. Certificado Estrito Acoplado Nivel 2A (Teorema 2A.3)
# ============================================================================
@dataclass
class StrictCertificate2A:
    """Certificado estrito C^1 acoplado V_2A(theta, w, E) = V_{0,2A} * phi(z) (Teorema 2A.3)."""

    ext: GFMExtendedNetwork
    theta0: np.ndarray
    E0: np.ndarray
    Ueff0: float
    Pi_D: np.ndarray
    c_vec: np.ndarray
    eps: float
    K: np.ndarray
    beta: float
    phi_min: float
    sig_z: float
    z0: float
    c_star: float
    c_volt: float
    ang_cut: float
    lambda_min: float
    lmi_proved: bool
    lmi_info: dict = field(default_factory=dict)
    stats: dict = field(default_factory=dict)

    @property
    def N(self) -> int:
        return self.ext.N

    def _phi_psi(self, z: float):
        if self.phi_min >= 1.0 - 1e-12:
            return 1.0, 0.0
        u = float(np.clip((z - self.z0) / self.sig_z, -60.0, 60.0))
        s = 1.0 / (1.0 + np.exp(-u))
        phi = self.phi_min + (1.0 - self.phi_min) * s
        psi = (1.0 - self.phi_min) * s * (1.0 - s) / (self.sig_z * phi)
        return float(phi), float(psi)

    def V_and_Vdot(self, theta: np.ndarray, w: np.ndarray, E: np.ndarray):
        """Calcula (V_2A, Vdot_2A, V0_2A, ev) exatamente em 1 chamada KCL (eqs. 10-14)."""
        th = np.asarray(theta, dtype=float)
        w = np.asarray(w, dtype=float)
        E = np.asarray(E, dtype=float)
        if np.any(E <= 1e-6):
            return float(np.inf), float(np.inf), float(np.inf), None
        e = th - self.theta0
        psi_th = self.Pi_D @ e
        M = self.ext.M
        D = self.ext.D

        ev = self.ext.eval_potential_and_grad(th, E, theta0=self.theta0, E0=self.E0, Ueff0=self.Ueff0)
        W_tot = ev["W_tot"]
        g_th = ev["g_theta"]
        g_E = ev["g_E"]

        V0 = (
            0.5 * float(np.sum(M * w * w))
            + self.eps * float(np.sum(psi_th * M * w))
            + 0.5 * float(psi_th @ (self.K @ psi_th))
            + self.beta * W_tot
        )

        # Derivada exata V0_dot (eq. 13)
        A_w = D * w - 0.5 * self.eps * (self.Pi_D.T @ (M * w) + M * (self.Pi_D @ w))
        r_th = (self.beta - 1.0) * g_th + self.Pi_D.T @ (self.K @ psi_th - self.eps * (D * psi_th))
        Rv = (self.ext.nq * E) / self.ext.tau_v
        V0dot = -float(w @ A_w) + float(r_th @ w) - self.eps * float(e @ g_th) - self.beta * float(np.sum(Rv * g_E * g_E))

        z = float(self.c_vec @ (D * e + M * w))
        phi, psi_phi = self._phi_psi(z)
        V = V0 * phi
        Vdot = phi * (V0dot - psi_phi * float(self.c_vec @ g_th) * V0)
        return float(V), float(Vdot), float(V0), ev

    def V(self, theta: np.ndarray, w: np.ndarray, E: np.ndarray) -> float:
        return self.V_and_Vdot(theta, w, E)[0]

    def Vdot(self, theta: np.ndarray, w: np.ndarray, E: np.ndarray) -> float:
        return self.V_and_Vdot(theta, w, E)[1]

    def G_grad_V(self, theta: np.ndarray, w: np.ndarray, E: np.ndarray, ev: dict | None = None) -> np.ndarray:
        """Termo fechado exato G_s(x_s)^T grad V_2A(x_s) em R^{2N} (eq. 28 de teoria_exp2.md)."""
        th = np.asarray(theta, dtype=float)
        w = np.asarray(w, dtype=float)
        E = np.asarray(E, dtype=float)
        e = th - self.theta0
        psi_th = self.Pi_D @ e
        M = self.ext.M
        D = self.ext.D
        if ev is None:
            ev = self.ext.eval_potential_and_grad(th, E, theta0=self.theta0, E0=self.E0, Ueff0=self.Ueff0)
        V0 = (
            0.5 * float(np.sum(M * w * w))
            + self.eps * float(np.sum(psi_th * M * w))
            + 0.5 * float(psi_th @ (self.K @ psi_th))
            + self.beta * ev["W_tot"]
        )
        z = float(self.c_vec @ (D * e + M * w))
        phi, psi_phi = self._phi_psi(z)
        g_Id = -phi * E * (w + self.eps * psi_th + psi_phi * V0 * self.c_vec)
        g_Iq = phi * self.beta * ((self.ext.nq * E) / self.ext.tau_v) * ev["g_E"]
        return np.concatenate([g_Id, g_Iq])

    def in_certified_set(self, theta: np.ndarray, w: np.ndarray, E: np.ndarray) -> bool:
        th = np.asarray(theta, dtype=float)
        w = np.asarray(w, dtype=float)
        E = np.asarray(E, dtype=float)
        if np.any(E <= self.ext.E_min) or np.any(E >= self.ext.E_max):
            return False
        if float(np.max(np.abs(self.Pi_D @ (th - self.theta0)))) >= self.ang_cut:
            return False
        v, _, v0, _ = self.V_and_Vdot(th, w, E)
        if not ((v0 >= -1e-12) and (v < self.c_star)):
            return False
        return _ray_in_primary_basin_2a(
            lambda t_, w_, e_: self.V_and_Vdot(t_, w_, e_)[0:3:2],
            self.theta0, self.E0, th, w, E, self.c_star, self.ext.E_min, self.ext.E_max,
        )

    def local_quadratic_bounds(self) -> dict:
        """Retorna constantes quadráticas/ISS locais [PROVADO] (c1, c2, c3, c4, lambda_min, ws)."""
        return dict(
            ws=float(self.lmi_info["ws"]),
            c1=float(self.lmi_info["c1"]),
            c2=float(self.lmi_info["c2"]),
            c3=float(self.lmi_info["c3"]),
            c4=float(self.lmi_info["c4"]),
            lambda_min=float(self.lmi_info["lambda_min"]),
            evP_min=float(self.lmi_info["evP_min"]),
            evQ_min=float(self.lmi_info["evQ_min"]),
        )


def _sample_whitened_2a(cert: StrictCertificate2A, c_lim: float, rng, n_r: int, Q: np.ndarray, k_idx: int):
    """Amostragem adaptada a geometria de P_loc (Cholesky whitening) para garantir alta taxa
    de acerto dentro da casca nao linear de Omega_{c_lim}^0 em qualquer dimensao N e inercia H."""
    ext = cert.ext
    n = ext.N
    P_loc = cert.lmi_info["P_loc"]
    ws = cert.lmi_info["ws"]
    if not hasattr(cert, "_L_inv_cache") or cert._L_inv_cache is None:
        cert._L_inv_cache = np.linalg.inv(np.linalg.cholesky(P_loc)).T  # P_loc^-1 = L_inv @ L_inv^T
    L_inv = cert._L_inv_cache
    dim = P_loc.shape[0]
    u = rng.normal(0.0, 1.0, dim)
    u /= max(float(np.linalg.norm(u)), 1e-12)
    # Intercala raios internos (0.3..1.05) e raios esticados (0.8..1.8) para cobrir asa modulada!
    rho = float(rng.uniform(0.25, 1.05)) if (k_idx % 3 != 2) else float(rng.uniform(0.75, 1.75))
    xs = rho * np.sqrt(max(2.0 * c_lim, 1e-9)) * (L_inv @ u)
    zr = xs[:n_r]
    wr = ws * xs[n_r : n_r + n]
    Er = cert.E0 + xs[n_r + n :]
    th = cert.theta0 + Q @ zr
    return th, wr, Er, zr


def synthesize_strict_2a(
    ext: GFMExtendedNetwork,
    ueps: list | None = None,
    mode: str = "full",
    eps_frac: float = 0.50,
    n_adv_starts: int = 70,
    safety: float = 0.90,
    seed: int = 0,
) -> StrictCertificate2A:
    """Sintetiza o certificado estrito acoplado V_2A (Teorema 2A.3).

    mode:
      - 'cancel': cancelamento puro (K = eps*D, beta = 1, phi_min = 1) — LMI garantida por eq. (17).
      - 'quad':   V_{0,2A} inclinado (phi_min = 1) alinhado ao UEP.
      - 'full':   escolhe o melhor volume certificado entre 'quad' e modulado V_{0,2A}*phi(z).
    """
    t0 = time.perf_counter()
    n = ext.N
    th0, E0 = ext.theta0, ext.E0
    Ueff0 = ext.Ueff(th0, E0)
    Pi_D = _make_Pi_D(ext)
    Q = ext.orthonormal_basis_theta()
    n_r = Q.shape[1]

    H_tt, H_tE, H_EE = ext.hessian_W(th0, E0)
    if ueps is None:
        ueps = ext.find_ueps_2a(th0, E0, n_starts=45, seed=seed)
    if not ueps:
        raise RuntimeError(f"Nenhum UEP 2A encontrado para {ext.name}")

    Ecr_2a = float(ueps[0][2])
    u_th_closest, u_E_closest, _ = ueps[0]

    eps_max_2a = _eps_max_2a_analytic(ext, H_tt, H_tE, H_EE, Pi_D)
    if eps_max_2a <= 1e-8:
        raise RuntimeError(f"SEP de {ext.name} nao e localmente estavel (eps_max_2a={eps_max_2a})")

    # Direcao de momento amortecido c com c^T D 1 = 0 alinhada ao UEP mais proximo
    eu_raw = Pi_D @ (u_th_closest - th0)
    g_mid = ext.eval_electrical(th0 + 0.5 * eu_raw, 0.5 * (E0 + u_E_closest), need_U=False)["Pe"] - ext.P0
    if float(eu_raw @ g_mid) < 0.0:
        eu_raw = -eu_raw
    c_vec = eu_raw / max(float(np.linalg.norm(eu_raw)), 1e-12)
    if not ext.has_inf:
        c_vec = Pi_D @ c_vec
        c_vec /= max(float(np.linalg.norm(c_vec)), 1e-12)

    M_mat = np.diag(ext.M)
    D_mat = np.diag(ext.D)
    closest_uep_inf = float(np.max(np.abs(Pi_D @ (u_th_closest - th0))))
    ang_cut = float(min(max(1.25, closest_uep_inf * 1.50 + 0.35), 2.15))

    # Estima inclinacao do autovetor estavel no UEP mais proximo
    Hu_red = ext.reduced_hessian_W(u_th_closest, u_E_closest)
    evHu = np.linalg.eigvalsh(Hu_red)
    ku = max(-float(evHu[0]), 0.1) / float(np.mean(ext.M))
    gam_vec = ext.D / ext.M
    gam_eff = float(np.min(gam_vec))
    het_ratio = float(np.max(gam_vec) / max(gam_eff, 1e-12))
    lam_s_est = 0.5 * (gam_eff + np.sqrt(gam_eff * gam_eff + 4.0 * ku))

    def _build_cand(eps_c, K_c, beta_c, phi_min_c, sig_z_c, z0_c):
        # phi(0) na origem
        if phi_min_c >= 1.0 - 1e-12:
            phi0 = 1.0
        else:
            u0 = float(np.clip(-z0_c / sig_z_c, -60.0, 60.0))
            phi0 = float(phi_min_c + (1.0 - phi_min_c) / (1.0 + np.exp(-u0)))

        lmi = _check_local_lmi_2a(ext, H_tt, H_tE, H_EE, Pi_D, eps_c, K_c, beta_c, phi0=phi0)
        if not lmi["ok"]:
            return None

        cert = StrictCertificate2A(
            ext=ext, theta0=th0.copy(), E0=E0.copy(), Ueff0=Ueff0, Pi_D=Pi_D, c_vec=c_vec,
            eps=float(eps_c), K=K_c.copy(), beta=float(beta_c),
            phi_min=float(phi_min_c), sig_z=float(sig_z_c), z0=float(z0_c),
            c_star=1e9, c_volt=1e9, ang_cut=ang_cut,
            lambda_min=float(lmi["lambda_min"]), lmi_proved=True, lmi_info=lmi,
        )

        # 1) Valor de V nos proprios UEPs acoplados (w = 0 => Vdot = 0 exatamente!)
        c_min = min(cert.V(u_th, np.zeros(n), u_E) for u_th, u_E, _ in ueps)

        # 2) Fronteira de tensao E_k in {E_min, E_max}
        # Para phi_min == 1, o minimo global exato em w e w*(th) = -eps * Pi_D (th - th0)!
        c_volt = _find_voltage_boundary_min(
            ext, lambda t_, w_, e_: cert.V_and_Vdot(t_, w_, e_)[0:3:2],
            th0, E0, Pi_D, ang_cut, ueps,
            include_omega=(phi_min_c < 0.999),
            w_opt_fn=lambda t_: -cert.eps * (Pi_D @ (t_ - th0)),
            c_vec=c_vec,
            seed=seed,
        )
        c_min = min(c_min, c_volt)

        # 3) Busca multi-start por pontos de Vdot >= 0 na bacia primaria
        rng = np.random.default_rng(seed + 202)
        w_scale = 20.0
        E_scale = 0.20
        starts = []
        for u_th, u_E, _ in ueps:
            eu = Q.T @ (u_th - th0)
            de = u_E - E0
            for frac in (0.65, 0.85, 1.0, 1.15, 1.30):
                E_try = np.clip(E0 + frac * de, ext.E_min + 0.01, ext.E_max - 0.01)
                starts.append(np.concatenate([frac * eu, np.zeros(n), E_try - E0]))
                starts.append(np.concatenate([frac * eu, -12.0 * (u_th - th0), E_try - E0]))
                starts.append(np.concatenate([frac * eu, +8.0 * (u_th - th0), E_try - E0]))
        for _ in range(n_adv_starts):
            zr = rng.uniform(-1.5, 1.6, n_r)
            wr = rng.uniform(-28.0, 28.0, n)
            er = rng.uniform(ext.E_min - E0[0] + 0.01, ext.E_max - E0[0] - 0.01, n)
            if np.linalg.norm(zr) < 0.2 and np.linalg.norm(er) < 0.05:
                zr = zr / max(np.linalg.norm(zr), 1e-6) * 0.45
            starts.append(np.concatenate([zr, wr, er]))

        def _is_primary(th_q, w_q, E_q, v_q):
            lim_v = 1.05 * max(v_q, 1e-9) + 1e-6
            eth = th_q - th0
            eE = E_q - E0
            for tr in (0.85, 0.70, 0.55, 0.40, 0.25):
                vr, _, v0r, _ = cert.V_and_Vdot(th0 + tr * eth, tr * w_q, E0 + tr * eE)
                if v0r <= 0.0 or vr > lim_v:
                    return False
            return True

        scored = []
        for st in starts:
            th_s = th0 + Q @ st[:n_r]
            w_s = st[n_r : n_r + n]
            E_s = E0 + st[n_r + n :]
            if np.any(E_s <= ext.E_min) or np.any(E_s >= ext.E_max):
                continue
            if float(np.max(np.abs(Pi_D @ (th_s - th0)))) >= ang_cut:
                continue
            v, vd, v0, _ = cert.V_and_Vdot(th_s, w_s, E_s)
            nr2 = float(np.sum(st[:n_r] ** 2) + np.sum((w_s / w_scale) ** 2) + np.sum((st[n_r + n :] / E_scale) ** 2))
            if nr2 > 1e-3 and v0 > 0.0 and _is_primary(th_s, w_s, E_s, v):
                if vd >= -1e-9:
                    c_min = min(c_min, v)
                scored.append((v + 5.0 * max(-vd, 0.0), st))
        scored.sort(key=lambda t: t[0])

        for _, st0 in scored[:10]:
            def obj(x):
                zr = x[:n_r]
                wx = x[n_r : n_r + n]
                dE = x[n_r + n :]
                nr2 = float(np.sum(zr**2) + np.sum((wx / w_scale) ** 2) + np.sum((dE / E_scale) ** 2))
                if nr2 < 4e-3:
                    return 100.0 + 10.0 / max(nr2, 1e-6)
                Ex = E0 + dE
                if np.any(Ex <= ext.E_min) or np.any(Ex >= ext.E_max):
                    return 100.0
                thx = th0 + Q @ zr
                if float(np.max(np.abs(Pi_D @ (thx - th0)))) >= ang_cut:
                    return 100.0
                v, vd, v0, _ = cert.V_and_Vdot(thx, wx, Ex)
                if v0 <= 0.0:
                    return 100.0
                if vd >= 0.0:
                    return v
                return v + 80.0 * (-vd) + 20.0 * (-vd) ** 2

            res = minimize(obj, st0, method="Nelder-Mead", options=dict(maxiter=200, xatol=1e-3, fatol=1e-4))
            xo = res.x
            zr, wx, dE = xo[:n_r], xo[n_r : n_r + n], xo[n_r + n :]
            nr2 = float(np.sum(zr**2) + np.sum((wx / w_scale) ** 2) + np.sum((dE / E_scale) ** 2))
            Ex = E0 + dE
            thx = th0 + Q @ zr
            if nr2 >= 4e-3 and np.all((Ex > ext.E_min) & (Ex < ext.E_max)) and float(np.max(np.abs(Pi_D @ (thx - th0)))) < ang_cut:
                v, vd, v0, _ = cert.V_and_Vdot(thx, wx, Ex)
                if vd >= -1e-7 and v0 > 0.0 and _is_primary(thx, wx, Ex, v):
                    c_min = min(c_min, v)

        cert.c_volt = float(c_volt)
        cert.c_star = float(max(0.0, safety * c_min))

        # 4) Laco CEGIS adversarial NORMALIZADO (max Vdot/V em V >= 0.03*c*, Cholesky-whitened!)
        for rd in range(6):
            rng_c = np.random.default_rng(seed + 600 + rd * 37)
            worst_v = None
            in_pts = []
            for k_try in range(1200):
                th_t, wr, Er, zr = _sample_whitened_2a(cert, cert.c_star, rng_c, n_r, Q, k_try)
                if np.any(Er <= ext.E_min) or np.any(Er >= ext.E_max):
                    continue
                if float(np.max(np.abs(Pi_D @ (th_t - th0)))) >= ang_cut:
                    continue
                vt, vdt, v0t, _ = cert.V_and_Vdot(th_t, wr, Er)
                if v0t >= -1e-12 and vt < cert.c_star and vt >= 0.03 * cert.c_star:
                    if cert.in_certified_set(th_t, wr, Er):
                        if vdt >= 0.0:
                            worst_v = vt if worst_v is None else min(worst_v, vt)
                        in_pts.append((vdt / max(vt, 1e-6), np.concatenate([zr, wr, Er - E0])))
                        if len(in_pts) >= 100:
                            break
            in_pts.sort(key=lambda t: -t[0])
            for _, x0 in in_pts[:20]:
                c_cur = cert.c_star

                def neg_ratio_c(x):
                    zr = x[:n_r]
                    wx = x[n_r : n_r + n]
                    Ex = E0 + x[n_r + n :]
                    if np.any(Ex <= ext.E_min) or np.any(Ex >= ext.E_max):
                        return 1e3
                    thx = th0 + Q @ zr
                    if float(np.max(np.abs(Pi_D @ (thx - th0)))) >= ang_cut:
                        return 1e3
                    vx, vdx, v0x, _ = cert.V_and_Vdot(thx, wx, Ex)
                    if v0x < -1e-12 or vx >= c_cur:
                        return 1e3 + max(vx - c_cur, 0.0) * 1e2
                    if vx < 0.03 * c_cur:
                        return 1e2
                    return -(vdx / max(vx, 1e-6))

                rc = minimize(neg_ratio_c, x0, method="Nelder-Mead", options=dict(maxiter=180))
                xo = rc.x
                th_o = th0 + Q @ xo[:n_r]
                w_o = xo[n_r : n_r + n]
                E_o = E0 + xo[n_r + n :]
                if cert.in_certified_set(th_o, w_o, E_o):
                    vo, vdo, v0o, _ = cert.V_and_Vdot(th_o, w_o, E_o)
                    if vo >= 0.03 * cert.c_star and vdo >= 0.0 and v0o > 0.0:
                        worst_v = vo if worst_v is None else min(worst_v, vo)
            if worst_v is None:
                break
            cert.c_star = float(min(cert.c_star, 0.90 * worst_v))

        cert.stats = dict(
            Ecr_2a=float(Ecr_2a),
            c_volt=float(c_volt),
            c_min_adv=float(c_min),
            c_star=float(cert.c_star),
            safety=float(safety),
            eps_max_2a=float(eps_max_2a),
            n_ueps=len(ueps),
            elapsed_s=float(time.perf_counter() - t0),
        )
        return cert

    if mode == "cancel":
        eps_can = float(eps_frac) * eps_max_2a
        cert_can = _build_cand(eps_can, eps_can * D_mat, 1.0, 1.0, 1.0, 0.0)
        if cert_can is None:
            raise RuntimeError(f"LMI local falhou em modo cancel para {ext.name}")
        cert_can.stats["selected_variant"] = f"cancel({eps_frac:.2f})"
        return cert_can

    # Seleciona (eps, K, beta) com margem robusta na LMI local acoplada
    S_t = 0.5 * (Q.T @ H_tt @ Q + (Q.T @ H_tt @ Q).T)
    K0_min = float(np.min(np.linalg.eigvalsh(S_t)))
    eps = (0.70 if het_ratio > 1.2 else 0.80) * eps_max_2a
    s_grid = (0.60, 0.42, 0.28) if het_ratio > 1.2 else (1.10, 0.90, 0.70, 0.50, 0.35)
    chosen = None
    for s_mult in s_grid:
        s_try = max(s_mult * lam_s_est, 1.10 * gam_eff)
        K_try = eps * s_try * M_mat
        beta_try = float(np.clip(1.0 - (eps * s_try * float(np.mean(ext.M)) - eps * float(np.mean(ext.D))) / max(K0_min, 0.2), 0.58, 0.95))
        lmi_try = _check_local_lmi_2a(ext, H_tt, H_tE, H_EE, Pi_D, eps, K_try, beta_try, phi0=1.0)
        if lmi_try["ok"] and lmi_try["lambda_min"] > 0.15 * min(eps_max_2a, 1.0 / float(np.max(ext.tau_v))):
            chosen = (eps, K_try, beta_try)
            break
    if chosen is None:
        eps = 0.55 * eps_max_2a
        K_try = eps * D_mat
        beta_try = 1.0
        chosen = (eps, K_try, beta_try)
    eps, K_c, beta_c = chosen

    cert_quad = _build_cand(eps, K_c, beta_c, 1.0, 1.0, 0.0)
    if cert_quad is None:
        eps_fb = 0.50 * eps_max_2a
        cert_quad = _build_cand(eps_fb, eps_fb * D_mat, 1.0, 1.0, 1.0, 0.0)
    if cert_quad is None:
        raise RuntimeError(f"Falha ao sintetizar V_2A para {ext.name}")
    if mode == "quad":
        cert_quad.stats["selected_variant"] = "quad"
        return cert_quad

    # Avalia tambem versao modulada por momento amortecido phi(z) e escolhe maior volume na sonda multi-escala!
    M_c = float(c_vec @ (ext.M * c_vec))
    cert_mod = _build_cand(eps, K_c, beta_c, 0.30, 12.0 * M_c, 10.0 * M_c)
    if cert_mod is None:
        cert_quad.stats["selected_variant"] = "quad"
        return cert_quad

    rng_p = np.random.default_rng(seed + 888)
    n_p = 200
    TH_p = np.vstack([th0 + rng_p.uniform(-0.8, 0.8, (n_p // 2, n)), th0 + rng_p.uniform(-1.4, 1.4, (n_p // 2, n))])
    if not ext.has_inf:
        TH_p -= TH_p[:, :1]
    W_p = np.vstack([rng_p.uniform(-8.0, 8.0, (n_p // 2, n)), rng_p.uniform(-20.0, 20.0, (n_p // 2, n))])
    if not ext.has_inf and het_ratio <= 1.05:
        W_p -= (W_p @ ext.M)[:, None] / float(np.sum(ext.M))
    E_p = np.clip(E0 + rng_p.uniform(-0.14, 0.14, (n_p, n)), ext.E_min + 0.01, ext.E_max - 0.01)

    cnt_q = sum(1 for i in range(n_p) if cert_quad.in_certified_set(TH_p[i], W_p[i], E_p[i]))
    cnt_m = sum(1 for i in range(n_p) if cert_mod.in_certified_set(TH_p[i], W_p[i], E_p[i]))
    phi0_m, _ = cert_mod._phi_psi(0.0)
    winner = cert_mod if (cnt_m > cnt_q or (cnt_m == cnt_q and cert_mod.c_star / phi0_m > cert_quad.c_star)) else cert_quad
    winner.stats["elapsed_s"] = float(time.perf_counter() - t0)
    winner.stats["selected_variant"] = "modulated" if winner is cert_mod else "quad"
    winner.stats["probe_quad_vs_mod"] = [int(cnt_q), int(cnt_m)]
    return winner


def adversarial_audit_2a(cert: StrictCertificate2A, n_starts: int = 30, seed: int = 0) -> dict:
    """Busca adversarial NORMALIZADA de contraexemplos em 3N-D (max Vdot/V em V >= 0.03*c*)
    e verificacao da margem de corredor de tensao."""
    ext = cert.ext
    Q = ext.orthonormal_basis_theta()
    n_r = Q.shape[1]
    n = ext.N
    th0, E0 = cert.theta0, cert.E0
    rng = np.random.default_rng(seed)

    max_vdot = -np.inf
    max_ratio = -np.inf
    min_E_in = np.inf
    max_E_in = -np.inf
    candidates = []
    n_in = 0
    for k_s in range(max(n_starts * 35, 900)):
        th, wr, Er, zr = _sample_whitened_2a(cert, cert.c_star, rng, n_r, Q, k_s)
        if np.any(Er <= ext.E_min) or np.any(Er >= ext.E_max):
            continue
        if float(np.max(np.abs(cert.Pi_D @ (th - th0)))) >= cert.ang_cut:
            continue
        v, vd, v0, _ = cert.V_and_Vdot(th, wr, Er)
        if v0 >= -1e-12 and v < cert.c_star and v >= 0.03 * cert.c_star:
            if cert.in_certified_set(th, wr, Er):
                n_in += 1
                rat = vd / max(v, 1e-8)
                max_vdot = max(max_vdot, vd)
                max_ratio = max(max_ratio, rat)
                min_E_in = min(min_E_in, float(np.min(Er)))
                max_E_in = max(max_E_in, float(np.max(Er)))
                candidates.append((rat, np.concatenate([zr, wr, Er - E0])))
                if n_in >= n_starts * 4:
                    break

    candidates.sort(key=lambda t: -t[0])
    n_powell = min(n_starts, 12)
    for idx_c, (_, x0) in enumerate(candidates[:n_starts]):
        def neg_ratio(x):
            zr = x[:n_r]
            wx = x[n_r : n_r + n]
            Ex = E0 + x[n_r + n :]
            if np.any(Ex <= ext.E_min) or np.any(Ex >= ext.E_max):
                return 1e3
            thx = th0 + Q @ zr
            if float(np.max(np.abs(cert.Pi_D @ (thx - th0)))) >= cert.ang_cut:
                return 1e3
            vx, vdx, v0x, _ = cert.V_and_Vdot(thx, wx, Ex)
            if v0x < -1e-12 or vx >= cert.c_star:
                return 1e3 + max(vx - cert.c_star, 0.0) * 1e2
            if vx < 0.03 * cert.c_star:
                return 1e2
            return -(vdx / max(vx, 1e-8))

        if idx_c < n_powell:
            res = minimize(neg_ratio, x0, method="Powell", options=dict(maxiter=45, ftol=1e-4))
        else:
            res = minimize(neg_ratio, x0, method="Nelder-Mead", options=dict(maxiter=180))
        xo = res.x
        th_o = th0 + Q @ xo[:n_r]
        w_o = xo[n_r : n_r + n]
        E_o = E0 + xo[n_r + n :]
        if cert.in_certified_set(th_o, w_o, E_o):
            vo, vdo, _, _ = cert.V_and_Vdot(th_o, w_o, E_o)
            if vo >= 0.03 * cert.c_star:
                max_vdot = max(max_vdot, vdo)
                max_ratio = max(max_ratio, vdo / max(vo, 1e-8))
                min_E_in = min(min_E_in, float(np.min(E_o)))
                max_E_in = max(max_E_in, float(np.max(E_o)))

    return dict(
        n_cert_samples_checked=int(n_in),
        max_vdot_adv=float(max_vdot),
        max_vdot_over_v_adv=float(max_ratio),
        min_E_observed=float(min_E_in) if np.isfinite(min_E_in) else None,
        max_E_observed=float(max_E_in) if np.isfinite(max_E_in) else None,
    )


# ============================================================================
# 4. Certificado Composicional Nivel 2B (Saberi-Khalil / ISS — Teorema 2B.1)
# ============================================================================
def compute_hopf_tau_i_limit(ext: GFMExtendedNetwork, tau_max: float = 0.25) -> float:
    """Calcula o limiar fisico exato de estabilidade local (bifurcacao de Hopf) tau_i^Hopf
    do sistema linearizado 5N no SEP via bissecao nos autovalores."""
    n = ext.N
    Q = ext.orthonormal_basis_theta()
    n_r = Q.shape[1]
    th0, E0 = ext.theta0, ext.E0
    H_tt, H_tE, H_EE = ext.hessian_W(th0, E0)
    dh_dth, dh_dE = ext.jac_h(th0, E0)

    # Coordenadas reduzidas: [Q^T e (n_r), w (N), dE (N), dId (N), dIq (N)]
    M_inv = np.diag(1.0 / ext.M)
    D_mat = np.diag(ext.D)
    R0 = np.diag((ext.nq * E0) / ext.tau_v)
    E0_mat = np.diag(E0)
    nq_E_tv = np.diag((ext.nq * E0) / ext.tau_v)

    # d(theta_r)/dt = Q^T w
    # dw/dt = -M^-1 [ (P_e_lin) + D w ] onde Pe_2b = E * Id => dPe_2b = Id0 * dE + E0 * dId
    ev0 = ext.eval_electrical(th0, E0, need_U=False)
    Id0_mat = np.diag(ev0["Id_ref"])
    Iq0_mat = np.diag(ev0["Iq_ref"])
    nq_tv = np.diag(ext.nq / ext.tau_v)

    def max_real_eig(tau_val: float) -> float:
        inv_ti = 1.0 / tau_val
        dim = n_r + 4 * n
        A = np.zeros((dim, dim))
        i_th = slice(0, n_r)
        i_w = slice(n_r, n_r + n)
        i_E = slice(n_r + n, n_r + 2 * n)
        i_Id = slice(n_r + 2 * n, n_r + 3 * n)
        i_Iq = slice(n_r + 3 * n, n_r + 4 * n)

        A[i_th, i_w] = Q.T
        A[i_w, i_w] = -M_inv @ D_mat
        A[i_w, i_E] = -M_inv @ Id0_mat
        A[i_w, i_Id] = -M_inv @ E0_mat
        # dE/dt = (-dE - nq*(-Iq0*dE - E0*dIq)) / tau_v = (-I + nq*Iq0)/tau_v * dE + (nq*E0/tau_v) * dIq
        A[i_E, i_E] = np.diag((-1.0 + ext.nq * ev0["Iq_ref"]) / ext.tau_v)
        A[i_E, i_Iq] = nq_E_tv
        # dId/dt = (dh_d/dth Q th_r + dh_d/dE dE - dId) / tau_i
        A[i_Id, i_th] = inv_ti * (dh_dth[:n, :] @ Q)
        A[i_Id, i_E] = inv_ti * dh_dE[:n, :]
        A[i_Id, i_Id] = -inv_ti * np.eye(n)
        A[i_Iq, i_th] = inv_ti * (dh_dth[n:, :] @ Q)
        A[i_Iq, i_E] = inv_ti * dh_dE[n:, :]
        A[i_Iq, i_Iq] = -inv_ti * np.eye(n)

        eigs = np.linalg.eigvals(A)
        return float(np.max(np.real(eigs)))

    if max_real_eig(1e-5) >= 0.0:
        return 0.0
    if max_real_eig(tau_max) < 0.0:
        return float(tau_max)
    lo, hi = 1e-5, tau_max
    for _ in range(30):
        mid = 0.5 * (lo + hi)
        if max_real_eig(mid) < 0.0:
            lo = mid
        else:
            hi = mid
    return float(lo)


@dataclass
class CompositionalCertificate2B:
    """Certificado composicional Saberi-Khalil / ISS para Nivel 2B (Teorema 2B.1):
    V_comp(x_s, x_f_tilde) = (1 - theta_c) V_2A(x_s) + theta_c * 1/2 x_f_tilde^T W_f x_f_tilde."""

    ext: GFMExtendedNetwork
    cert_2a: StrictCertificate2A
    tau_i_cert: float               # tau_i maximo para o qual este conjunto composto e certificado [s]
    theta_c: float                  # peso otimo Saberi-Khalil in (0, 1)
    w_q: float                      # peso relativo do canal q em W_f = diag(I_N, w_q I_N)
    c_s: float                      # subnivel lento c_s <= cert_2a.c_star certificado para tau_i_cert
    c_comp: float                   # (1 - theta_c) * c_s
    tau_i_loc_max: float            # [PROVADO] limiar local analitico maximo [s]
    tau_i_loc_iss_eucl: float       # [PROVADO] limiar local via ISS euclidiano classico (eq. 32) [s]
    tau_i_hopf: float               # [PROVADO] limiar fisico de Hopf da linearizacao 5N [s]
    tau_i_reg_max: float            # [VERIFICADO_NUM] limiar regional em Omega_{c_s} [s]
    tau_i_vec: np.ndarray | None = None  # vetor efetivo tau_{i,k} usado em Vdot_comp (respeita tau_i_eval!)
    sk_constants: dict = field(default_factory=dict)
    shrinkage_curve: list = field(default_factory=list)

    def __post_init__(self):
        if self.tau_i_vec is None:
            self.tau_i_vec = np.full(self.ext.N, float(self.tau_i_cert), dtype=float)
        else:
            self.tau_i_vec = np.asarray(self.tau_i_vec, dtype=float).copy()
            if self.tau_i_vec.shape != (self.ext.N,):
                self.tau_i_vec = np.full(self.ext.N, float(self.tau_i_cert), dtype=float)

    @property
    def N(self) -> int:
        return self.ext.N

    def _wf_vec(self) -> np.ndarray:
        return np.concatenate([np.ones(self.N), np.full(self.N, self.w_q)])

    def V_and_Vdot(self, theta, w, E, Id, Iq, side: str = "central"):
        """Avalia (V_comp, Vdot_comp, V_s, V_f, V0_s) no estado completo 5N."""
        th = np.asarray(theta, float)
        w = np.asarray(w, float)
        E = np.asarray(E, float)
        Id = np.asarray(Id, float)
        Iq = np.asarray(Iq, float)

        V_s, Vdot_s_nom, V0_s, ev = self.cert_2a.V_and_Vdot(th, w, E)
        if not np.isfinite(V_s):
            return float(np.inf), float(np.inf), float(np.inf), float(np.inf), float(np.inf)

        h_val = np.concatenate([ev["Id_ref"], ev["Iq_ref"]])
        xf = np.concatenate([Id, Iq]) - h_val  # erro de camada limite tilde_x_f
        wf = self._wf_vec()
        V_f = 0.5 * float(np.sum(wf * xf * xf))
        V_comp = (1.0 - self.theta_c) * V_s + self.theta_c * V_f

        # Derivada exata da parte lenta sob perturbacao xf
        g_grad = self.cert_2a.G_grad_V(th, w, E, ev=ev)
        Vdot_s = Vdot_s_nom + float(g_grad @ xf)

        # Dinamica completa de (theta, E) em 2B
        dth_2b = w
        Qe_2b = -E * Iq
        dE_2b = (self.ext.E_star - E - self.ext.nq * (Qe_2b - self.ext.Q_star)) / self.ext.tau_v
        dh_dth, dh_dE = self.ext.jac_h(th, E, h_step=1e-6, side=side)
        dh_dt = dh_dth @ dth_2b + dh_dE @ dE_2b

        inv_tau = np.concatenate([1.0 / self.tau_i_vec, 1.0 / self.tau_i_vec])
        xf_dot = -inv_tau * xf - dh_dt
        Vdot_f = float(np.sum(wf * xf * xf_dot))
        Vdot_comp = (1.0 - self.theta_c) * Vdot_s + self.theta_c * Vdot_f
        return float(V_comp), float(Vdot_comp), float(V_s), float(V_f), float(V0_s)

    def in_certified_set(self, theta, w, E, Id=None, Iq=None) -> bool:
        """Verifica pertinencia a componente conexa primaria Omega_{c_comp}^0 em 5N-D."""
        if self.c_comp <= 0.0:
            return False
        th = np.asarray(theta, float)
        w = np.asarray(w, float)
        E = np.asarray(E, float)
        if np.any(E <= self.ext.E_min) or np.any(E >= self.ext.E_max):
            return False
        if float(np.max(np.abs(self.cert_2a.Pi_D @ (th - self.cert_2a.theta0)))) >= self.cert_2a.ang_cut:
            return False
        ev = self.ext.eval_electrical(th, E, need_U=False)
        Id = ev["Id_ref"] if Id is None else np.asarray(Id, float)
        Iq = ev["Iq_ref"] if Iq is None else np.asarray(Iq, float)

        V_s, _, V0_s, _ = self.cert_2a.V_and_Vdot(th, w, E)
        if V0_s < -1e-12 or V_s >= self.c_s:
            return False
        xf = np.concatenate([Id - ev["Id_ref"], Iq - ev["Iq_ref"]])
        V_f = 0.5 * float(np.sum(self._wf_vec() * xf * xf))
        V_comp = (1.0 - self.theta_c) * V_s + self.theta_c * V_f
        if V_comp >= self.c_comp:
            return False

        # Garante pertinencia a componente conexa primaria no subespaco lento (Omega_{c_s}^0)
        return _ray_in_primary_basin_2a(
            lambda t_, w_, e_: self.cert_2a.V_and_Vdot(t_, w_, e_)[0:3:2],
            self.cert_2a.theta0, self.cert_2a.E0, th, w, E, self.c_s, self.ext.E_min, self.ext.E_max,
        )


def _local_sk_bounds(ext: GFMExtendedNetwork, cert_2a: StrictCertificate2A, w_q: float = 1.0) -> dict:
    """Calcula exatamente as constantes locais Saberi-Khalil [PROVADO] via autovalores generalizados
    (Teorema 2B.1, item 4) e as constantes ISS euclidianas classicas (eq. 32)."""
    n = ext.N
    Q = ext.orthonormal_basis_theta()
    n_r = Q.shape[1]
    th0, E0 = cert_2a.theta0, cert_2a.E0
    H_tt, H_tE, H_EE = ext.hessian_W(th0, E0)
    dh_dth, dh_dE = ext.jac_h(th0, E0)

    lmi = cert_2a.lmi_info
    P_loc = lmi["P_loc"]
    Q_loc = lmi["Q_loc"]
    ws = lmi["ws"]

    # Matrizes linearizadas em x_s = [Q^T e (n_r), y=w/ws (N), dE (N)]
    n_s = n_r + 2 * n
    A_s = np.zeros((n_s, n_s))
    M_inv = np.diag(1.0 / ext.M)
    D_mat = np.diag(ext.D)
    R0 = np.diag((ext.nq * E0) / ext.tau_v)

    A_s[:n_r, n_r : n_r + n] = ws * Q.T
    A_s[n_r : n_r + n, :n_r] = -(1.0 / ws) * (M_inv @ H_tt @ Q)
    A_s[n_r : n_r + n, n_r : n_r + n] = -(M_inv @ D_mat)
    A_s[n_r : n_r + n, n_r + n :] = -(1.0 / ws) * (M_inv @ H_tE)
    A_s[n_r + n :, :n_r] = -(R0 @ H_tE.T @ Q)
    A_s[n_r + n :, n_r + n :] = -(R0 @ H_EE)

    G_s = np.zeros((n_s, 2 * n))
    G_s[n_r : n_r + n, :n] = -np.diag(E0 / (ws * ext.M))
    G_s[n_r + n :, n:] = np.diag((ext.nq * E0) / ext.tau_v)

    J_h = np.zeros((2 * n, n_s))
    J_h[:, :n_r] = dh_dth @ Q
    J_h[:, n_r + n :] = dh_dE

    wf = np.concatenate([np.ones(n), np.full(n, w_q)])
    Wf_h = np.diag(np.sqrt(wf))
    Wf_ih = np.diag(1.0 / np.sqrt(wf))

    # Formula A (norma de dissipacao psi_s = sqrt(-Vdot_s) = sqrt(0.5 x_s^T Q_loc x_s)):
    Q_ih = np.linalg.inv(np.linalg.cholesky(Q_loc))
    M1 = Q_ih @ (P_loc @ G_s @ np.diag(1.0 / wf) @ G_s.T @ P_loc) @ Q_ih.T
    b1_loc = float(np.sqrt(max(2.0 * float(np.max(np.linalg.eigvalsh(0.5 * (M1 + M1.T)))), 0.0)))

    M2 = Q_ih @ (A_s.T @ J_h.T @ np.diag(wf) @ J_h @ A_s) @ Q_ih.T
    b2_loc = float(np.sqrt(max(2.0 * float(np.max(np.linalg.eigvalsh(0.5 * (M2 + M2.T)))), 0.0)))

    Jg_mat = -Wf_h @ (J_h @ G_s) @ Wf_ih
    gf_loc = float(np.max(np.linalg.eigvalsh(0.5 * (Jg_mat + Jg_mat.T))))
    denom_sk = gf_loc + b1_loc * b2_loc
    tau_loc_sk = (1.0 / denom_sk) if denom_sk > 1e-12 else float(np.inf)

    # Formula B (constantes ISS euclidianas classicas, eq. 32):
    c3 = float(lmi["c3"])
    gamma_sf = float(np.linalg.norm(Wf_ih @ G_s.T @ P_loc, 2))
    gamma_fs = float(np.linalg.norm(Wf_h @ J_h @ A_s, 2))
    denom_eucl = c3 * gf_loc + gamma_sf * gamma_fs
    tau_loc_eucl = (c3 / denom_eucl) if denom_eucl > 1e-12 else float(np.inf)

    return dict(
        w_q=float(w_q),
        b1_loc=b1_loc,
        b2_loc=b2_loc,
        gf_loc=gf_loc,
        tau_i_loc_max=float(tau_loc_sk),
        gamma_sf=gamma_sf,
        gamma_fs=gamma_fs,
        tau_i_loc_iss_eucl=float(tau_loc_eucl),
        theta_c_loc=float(b1_loc / max(b1_loc + b2_loc, 1e-12)),
    )


def exact_worst_xf_2b(cert_2b: CompositionalCertificate2B, th: np.ndarray, w: np.ndarray, E: np.ndarray, side: str = "central"):
    """Para x_s = (th, w, E) fixo em Omega_{c_s}^0, maximiza EXATAMENTE (em forma fechada /
    equacao secular de trust-region) a funcao quadratica Vdot_comp(x_s, tilde_x_f) sobre o
    elipsoide {tilde_x_f : V_comp(x_s, tilde_x_f) <= 0.9995 * c_comp}.

    Elimina completamente a cegueira de amostragem aleatoria em 2N dimensoes rapidas!
    """
    ext = cert_2b.ext
    c2a = cert_2b.cert_2a
    n = ext.N
    V_s, Vdot_s_nom, V0_s, ev = c2a.V_and_Vdot(th, w, E)
    if (not np.isfinite(V_s)) or V0_s < -1e-12 or V_s >= cert_2b.c_s:
        return None
    rem = cert_2b.c_comp - (1.0 - cert_2b.theta_c) * V_s
    if rem <= 1e-12:
        return None

    wf = cert_2b._wf_vec()
    tc = cert_2b.theta_c
    g_grad = c2a.G_grad_V(th, w, E, ev=ev)
    dE_nom = -(ext.nq * E / ext.tau_v) * ev["g_E"]
    dh_dth, dh_dE = ext.jac_h(th, E, h_step=1e-6, side=side)
    dh_fs = dh_dth @ w + dh_dE @ dE_nom
    b = (1.0 - tc) * g_grad - tc * wf * dh_fs

    inv_tau = np.concatenate([1.0 / cert_2b.tau_i_vec, 1.0 / cert_2b.tau_i_vec])
    M_jg = np.zeros((2 * n, 2 * n))
    M_jg[:, n:] = dh_dE @ np.diag((ext.nq * E) / ext.tau_v)
    Qf_raw = tc * (np.diag(wf * inv_tau) + np.diag(wf) @ M_jg)
    Qf = 0.5 * (Qf_raw + Qf_raw.T)

    # Em z = sqrt(wf) * xf, maximiza b_z^T z - z^T Q_z z sujeito a ||z||^2 <= 0.9995 * R2
    R2 = 2.0 * rem / max(tc, 1e-12)
    R2_lim = 0.9995 * R2
    wf_ih = 1.0 / np.sqrt(wf)
    b_z = wf_ih * b
    Q_z = (wf_ih[:, None] * Qf) * wf_ih[None, :]
    Q_z = 0.5 * (Q_z + Q_z.T)
    eigs, U = np.linalg.eigh(Q_z)

    if eigs[0] > 1e-12:
        z_unc = 0.5 * (U @ ((U.T @ b_z) / eigs))
        if float(z_unc @ z_unc) <= R2_lim:
            z_star = z_unc
        else:
            c_u = 0.5 * (U.T @ b_z)
            lo, hi = 0.0, 1.0
            while float(np.sum((c_u / (eigs + hi)) ** 2)) > R2_lim:
                hi *= 2.0
            for _ in range(36):
                mid = 0.5 * (lo + hi)
                if float(np.sum((c_u / (eigs + mid)) ** 2)) > R2_lim:
                    lo = mid
                else:
                    hi = mid
            z_star = U @ (c_u / (eigs + hi))
    else:
        v_min = U[:, 0]
        if float(v_min @ b_z) < 0.0:
            v_min = -v_min
        z_star = np.sqrt(R2_lim) * v_min

    xf_star = wf_ih * z_star
    Id = ev["Id_ref"] + xf_star[:n]
    Iq = ev["Iq_ref"] + xf_star[n:]
    V_f = 0.5 * float(z_star @ z_star)
    V_comp = (1.0 - tc) * V_s + tc * V_f
    Vdot_comp = (1.0 - tc) * Vdot_s_nom + float(b @ xf_star) - float(xf_star @ (Qf @ xf_star))
    return float(V_comp), float(Vdot_comp), xf_star, Id, Iq


def sk_theta_interval(tau_i: float, b1: float, b2: float, gf: float):
    """Proposicao 2B.2 [PROVADO]: intervalo aberto EXATO (theta_min, theta_max) dos pesos theta_c para
    os quais M_SK(theta_c, tau_i) > 0. Com a = 1/tau_i - gf, d = b2 - b1, o determinante
      q(theta) = a theta (1-theta) - (b1 + theta d)^2 / 4 = -(a + d^2/4) theta^2 + (a - b1 d/2) theta - b1^2/4
    tem discriminante a (a - b1 b2) (identidade algebrica), logo o intervalo e nao-vazio sse a > b1 b2
    (i.e. tau_i < 1/(gf + b1 b2), eq. 31) e suas raizes sao
      theta_pm = [a - b1 d/2 +- sqrt(a (a - b1 b2))] / (2a + d^2/2).
    Retorna None se vazio."""
    a = 1.0 / max(float(tau_i), 1e-15) - float(gf)
    if a <= 0.0 or a <= b1 * b2:
        return None
    d = b2 - b1
    den = 2.0 * a + 0.5 * d * d
    root = float(np.sqrt(a * (a - b1 * b2)))
    mid = a - 0.5 * b1 * d
    # theta_min * theta_max = (b1^2/4)/(a + d^2/4)  (Vieta) -> theta_min = Vieta / theta_max
    th_max = (mid + root) / den
    th_min = ((b1 * b1 / 4.0) / (a + 0.25 * d * d)) / th_max
    return float(th_min), float(th_max)


def sk_min_eig(theta_c: float, tau_i: float, b1: float, b2: float, gf: float) -> float:
    """lambda_min de M_SK(theta_c, tau_i) (eq. 30) -- verificacao analitica 2x2."""
    a = 1.0 / max(float(tau_i), 1e-15) - float(gf)
    off = -0.5 * ((1.0 - theta_c) * b1 + theta_c * b2)
    Msk = np.array([[1.0 - theta_c, off], [off, theta_c * a]])
    return float(np.min(np.linalg.eigvalsh(Msk)))


def choose_theta_adaptive(tau_i: float, b1: float, b2: float, gf: float, mu: float = 1.0):
    """Escolha tau_i-adaptativa theta_c = min((1+mu) theta_min(tau_i), theta*) dentro do intervalo
    aberto de Prop. 2B.2 (theta* = b1/(b1+b2) e o peso otimo classico; pertence ao intervalo).
    Retorna (theta_c, theta_min, theta_max, lambda_min(M_SK)) ou None se o intervalo for vazio."""
    itv = sk_theta_interval(tau_i, b1, b2, gf)
    if itv is None:
        return None
    th_min, th_max = itv
    th_star = b1 / max(b1 + b2, 1e-15)
    th = min((1.0 + mu) * th_min, th_star)
    th = min(max(th, th_min * (1.0 + 1e-9)), th_max * (1.0 - 1e-9))
    lam = sk_min_eig(th, tau_i, b1, b2, gf)
    if lam <= 0.0:
        th = float(np.clip(th_star, th_min, th_max))
        lam = sk_min_eig(th, tau_i, b1, b2, gf)
        if lam <= 0.0:
            return None
    return float(th), th_min, th_max, float(lam)


def synthesize_compositional_2b(
    ext: GFMExtendedNetwork,
    cert_2a: StrictCertificate2A,
    tau_i_eval: float | None = None,
    n_samples_reg: int = 350,
    safety_sk: float = 1.06,
    seed: int = 0,
    theta_mode: str = "adaptive",
    theta_mu: float = 0.5,
) -> CompositionalCertificate2B:
    """Sintetiza o certificado composicional Saberi-Khalil / ISS (Teorema 2B.1) para Nivel 2B.

    1. Otimiza peso w_q > 0 no limite local analitico [PROVADO] para maximizar tau_i_loc_max.
    2. Calcula a curva regional tau_i_max(c_s) sobre fracoes de Omega_{c_2A*} (incluindo derivadas
       laterais de Clarke proximo a quinas de saturacao) e seleciona o maior c_s certificavel.
    3. Roda CEGIS normalizado exato na camada rapida (maximizacao fechada de tilde_x_f* + Powell
       em x_s + checagem de Clarke left/right) para eliminar qualquer bolso de Vdot_comp >= 0.
    """
    n = ext.N
    if tau_i_eval is None:
        tau_i_vec = ext.tau_i.copy()
        tau_i_val = float(np.max(tau_i_vec))
    else:
        tau_i_val = float(tau_i_eval)
        tau_i_vec = np.full(n, tau_i_val, dtype=float)
    Q = ext.orthonormal_basis_theta()
    n_r = Q.shape[1]
    th0, E0 = cert_2a.theta0, cert_2a.E0

    # 1. Otimiza w_q na cota local analitica [PROVADO]
    best_loc = None
    for w_q_try in (0.1, 0.3, 1.0, 3.0, 10.0):
        loc = _local_sk_bounds(ext, cert_2a, w_q=w_q_try)
        if best_loc is None or loc["tau_i_loc_max"] > best_loc["tau_i_loc_max"]:
            best_loc = loc
    w_q = best_loc["w_q"]
    wf = np.concatenate([np.ones(n), np.full(n, w_q)])
    wf_h = np.sqrt(wf)
    wf_ih = 1.0 / wf_h

    tau_hopf = compute_hopf_tau_i_limit(ext)

    # 2. Amostra densamente Omega_{c_2A*} (multi-escala) para construir a curva regional tau_i_max(c_s)
    rng = np.random.default_rng(seed + 1234)
    pts = []  # lista de (V_s, b1, b2, gf, th, w, E)
    dV_thr = ext.base_net._cache["dV_thr"]

    def _eval_point_sk(th, w, E):
        vs, vds, v0s, ev = cert_2a.V_and_Vdot(th, w, E)
        if v0s < -1e-12 or vs >= cert_2a.c_star or vds >= -1e-12:
            return None
        if vs < 1e-4 * cert_2a.c_star:
            return None
        psi_s = float(np.sqrt(-vds))
        g_grad = cert_2a.G_grad_V(th, w, E, ev=ev)
        b1 = float(np.linalg.norm(wf_ih * g_grad) / psi_s)

        # f_s = (w, dE_nom); perto de quinas de saturacao avalia Clarke left & right!
        dE_nom = -(ext.nq * E / ext.tau_v) * ev["g_E"]
        a_dist = float(np.min(np.abs(np.abs(E * np.exp(1j * th) - ev["V_bus"]) - dV_thr)))
        sides = ("left", "right") if a_dist < 5e-2 else ("central",)
        b2 = 0.0
        gf = -np.inf
        for sd in sides:
            dh_dth, dh_dE = ext.jac_h(th, E, h_step=1e-6, side=sd)
            dh_fs = dh_dth @ w + dh_dE @ dE_nom
            b2 = max(b2, float(np.linalg.norm(wf_h * dh_fs) / psi_s))
            M_gf = np.zeros((2 * n, 2 * n))
            M_gf[:, n:] = -dh_dE @ np.diag((ext.nq * E) / ext.tau_v)
            M_gf_w = (wf_h[:, None] * M_gf) * wf_ih[None, :]
            gf = max(gf, float(np.max(np.linalg.eigvalsh(0.5 * (M_gf_w + M_gf_w.T)))))
        return (float(vs), b1, b2, gf, th.copy(), w.copy(), E.copy())

    for k in range(n_samples_reg * 12):
        th, wr, Er, _ = _sample_whitened_2a(cert_2a, cert_2a.c_star, rng, n_r, Q, k)
        if np.any(Er <= ext.E_min) or np.any(Er >= ext.E_max):
            continue
        if float(np.max(np.abs(cert_2a.Pi_D @ (th - th0)))) >= cert_2a.ang_cut:
            continue
        if not cert_2a.in_certified_set(th, wr, Er):
            continue
        rec = _eval_point_sk(th, wr, Er)
        if rec is not None:
            pts.append(rec)
            if len(pts) >= n_samples_reg:
                break

    # Constroi curva tau_i_max(c_s) em fracoes crescentes de c_2A*
    fracs = [0.05, 0.12, 0.25, 0.40, 0.55, 0.70, 0.85, 1.00]
    curve = []
    for fr in fracs:
        c_lim = fr * cert_2a.c_star
        sub = [p for p in pts if p[0] <= c_lim]
        b1_m = max([best_loc["b1_loc"]] + [p[1] for p in sub]) * safety_sk
        b2_m = max([best_loc["b2_loc"]] + [p[2] for p in sub]) * safety_sk
        gf_m = max([best_loc["gf_loc"]] + [p[3] for p in sub])
        gf_m = gf_m * safety_sk if gf_m > 0 else gf_m
        denom = gf_m + b1_m * b2_m
        tau_m = (1.0 / denom) if denom > 1e-12 else float(np.inf)
        curve.append(dict(
            frac=float(fr),
            c_s=float(c_lim),
            b1=float(b1_m),
            b2=float(b2_m),
            gf=float(gf_m),
            theta_c=float(b1_m / max(b1_m + b2_m, 1e-12)),
            tau_i_max=float(tau_m),
            n_pts=len(sub),
        ))

    # Seleciona o maior nivel c_s onde tau_i_val <= tau_i_max(c_s)
    chosen_entry = None
    for entry in curve:
        if tau_i_val <= entry["tau_i_max"]:
            chosen_entry = entry

    if chosen_entry is None:
        if tau_i_val < best_loc["tau_i_loc_max"]:
            c_s_sel = 0.02 * cert_2a.c_star
            b1_s = best_loc["b1_loc"] * safety_sk
            b2_s = best_loc["b2_loc"] * safety_sk
            gf_s = max(best_loc["gf_loc"], 0.0) * safety_sk
            th_c_sel = float(b1_s / max(b1_s + b2_s, 1e-12))
            tau_reg_sel = float(1.0 / max(gf_s + b1_s * b2_s, 1e-12))
        else:
            c_s_sel = 0.0
            b1_s, b2_s, gf_s = best_loc["b1_loc"], best_loc["b2_loc"], best_loc["gf_loc"]
            th_c_sel = best_loc["theta_c_loc"]
            tau_reg_sel = best_loc["tau_i_loc_max"]
    else:
        c_s_sel = chosen_entry["c_s"]
        b1_s, b2_s, gf_s = chosen_entry["b1"], chosen_entry["b2"], chosen_entry["gf"]
        th_c_sel = chosen_entry["theta_c"]
        tau_reg_sel = chosen_entry["tau_i_max"]

    # Mini-Etapa 2.5 (Prop. 2B.2): peso theta_c tau_i-adaptativo dentro do intervalo exato de M_SK > 0.
    theta_info = dict(theta_mode="optimal", theta_star=float(th_c_sel))
    if theta_mode == "adaptive" and c_s_sel > 0.0:
        ch = choose_theta_adaptive(tau_i_val, b1_s, b2_s, gf_s, mu=theta_mu)
        if ch is not None:
            th_c_sel, th_lo, th_hi, lam_sk = ch
            theta_info = dict(theta_mode="adaptive", theta_star=float(b1_s / max(b1_s + b2_s, 1e-15)),
                              theta_min=float(th_lo), theta_max=float(th_hi), lambda_min_sk=float(lam_sk))
    c_comp_sel = (1.0 - th_c_sel) * c_s_sel
    bnds_2a = cert_2a.local_quadratic_bounds()
    d1 = 0.5 * min(1.0, w_q)
    d2 = 0.5 * max(1.0, w_q)
    d3 = (1.0 / max(tau_i_val, 1e-9)) * min(1.0, w_q) - max(gf_s, 0.0) * max(1.0, w_q)

    cert_2b = CompositionalCertificate2B(
        ext=ext,
        cert_2a=cert_2a,
        tau_i_cert=tau_i_val,
        theta_c=th_c_sel,
        w_q=w_q,
        c_s=c_s_sel,
        c_comp=c_comp_sel,
        tau_i_loc_max=best_loc["tau_i_loc_max"],
        tau_i_loc_iss_eucl=best_loc["tau_i_loc_iss_eucl"],
        tau_i_hopf=tau_hopf,
        tau_i_reg_max=tau_reg_sel,
        tau_i_vec=tau_i_vec,
        sk_constants=dict(
            c1=bnds_2a["c1"], c2=bnds_2a["c2"], c3=bnds_2a["c3"], c4=bnds_2a["c4"],
            lambda_min_2a=bnds_2a["lambda_min"],
            d1=float(d1), d2=float(d2), d3=float(d3),
            gamma_sf_loc=best_loc["gamma_sf"], gamma_fs_loc=best_loc["gamma_fs"],
            b1_loc=best_loc["b1_loc"], b2_loc=best_loc["b2_loc"], gf_loc=best_loc["gf_loc"],
            b1_reg=float(b1_s), b2_reg=float(b2_s), gf_reg=float(gf_s),
            w_q=float(w_q),
            cegis_shrunk=False,
            **theta_info,
        ),
        shrinkage_curve=curve,
    )

    # 3. Verificacao CEGIS exata na camada rapida (tilde_x_f* fechado + Powell em x_s):
    #    se encontrar qualquer Vdot_comp >= 0 em V_comp >= 0.03*c_comp, encolhe c_s!
    if cert_2b.c_comp > 0.0:
        for rd in range(6):
            aud = adversarial_audit_2b(cert_2b, n_starts=10, seed=seed + 900 + rd * 19)
            if aud["max_vdot_over_v_adv"] < 0.0:
                break
            cert_2b.sk_constants["cegis_shrunk"] = True
            if aud["worst_v_violation"] is not None:
                new_c_comp = 0.85 * aud["worst_v_violation"]
                cert_2b.c_comp = float(new_c_comp)
                cert_2b.c_s = float(new_c_comp / max(1.0 - cert_2b.theta_c, 1e-6))
            else:
                cert_2b.c_s *= 0.80
                cert_2b.c_comp = (1.0 - cert_2b.theta_c) * cert_2b.c_s
            if cert_2b.c_comp < 1e-6:
                cert_2b.c_comp = 0.0
                cert_2b.c_s = 0.0
                break
        if cert_2b.sk_constants["cegis_shrunk"]:
            # Atualiza tau_i_reg_max para consistencia com o encolhimento detectado por CEGIS
            cert_2b.tau_i_reg_max = float(max(cert_2b.tau_i_cert, 0.0)) if cert_2b.c_comp > 0.0 else float(cert_2b.tau_i_loc_max)

    return cert_2b


def adversarial_audit_2b(cert_2b: CompositionalCertificate2B, n_starts: int = 16, seed: int = 0) -> dict:
    """Busca adversarial NORMALIZADA em 5N-D usando maximizacao ANALITICA EXATA na camada rapida
    tilde_x_f*(x_s) (exact_worst_xf_2b) + Powell em x_s (3N-1 dimensoes) + checagem de Clarke
    (central, left, right) nas quinas de saturacao."""
    if cert_2b.c_comp <= 0.0:
        return dict(n_cert_samples_checked=0, max_vdot_adv=-np.inf, max_vdot_over_v_adv=-np.inf, worst_v_violation=None)

    ext = cert_2b.ext
    cert_2a = cert_2b.cert_2a
    Q = ext.orthonormal_basis_theta()
    n_r = Q.shape[1]
    n = ext.N
    th0, E0 = cert_2a.theta0, cert_2a.E0

    rng = np.random.default_rng(seed)
    max_vdot = -np.inf
    max_ratio = -np.inf
    worst_v_viol = None
    candidates = []
    n_in = 0

    for k in range(max(n_starts * 35, 700)):
        th, wr, Er, zr = _sample_whitened_2a(cert_2a, cert_2b.c_s, rng, n_r, Q, k)
        if np.any(Er <= ext.E_min) or np.any(Er >= ext.E_max):
            continue
        if float(np.max(np.abs(cert_2a.Pi_D @ (th - th0)))) >= cert_2a.ang_cut:
            continue
        if not cert_2a.in_certified_set(th, wr, Er):
            continue
        out = exact_worst_xf_2b(cert_2b, th, wr, Er, side="central")
        if out is None:
            continue
        vc, vdc, _, Id, Iq = out
        if vc >= 0.03 * cert_2b.c_comp and vc < cert_2b.c_comp and cert_2b.in_certified_set(th, wr, Er, Id, Iq):
            n_in += 1
            rat = vdc / max(vc, 1e-8)
            max_vdot = max(max_vdot, vdc)
            max_ratio = max(max_ratio, rat)
            if vdc >= 0.0:
                worst_v_viol = vc if worst_v_viol is None else min(worst_v_viol, vc)
            candidates.append((rat, np.concatenate([zr, wr, Er - E0])))
            if n_in >= n_starts * 3:
                break

    candidates.sort(key=lambda t: -t[0])
    n_opt = min(n_starts, 10)
    for _, x0 in candidates[:n_opt]:
        def neg_ratio(x):
            zr = x[:n_r]
            wx = x[n_r : n_r + n]
            Ex = E0 + x[n_r + n :]
            if np.any(Ex <= ext.E_min) or np.any(Ex >= ext.E_max):
                return 1e3
            thx = th0 + Q @ zr
            if float(np.max(np.abs(cert_2a.Pi_D @ (thx - th0)))) >= cert_2a.ang_cut:
                return 1e3
            out = exact_worst_xf_2b(cert_2b, thx, wx, Ex, side="central")
            if out is None:
                return 1e3
            vc, vdc, _, _, _ = out
            if vc >= cert_2b.c_comp:
                return 1e3 + max(vc - cert_2b.c_comp, 0.0) * 1e2
            if vc < 0.03 * cert_2b.c_comp:
                return 1e2
            return -(vdc / max(vc, 1e-8))

        res = minimize(neg_ratio, x0, method="Powell", options=dict(maxiter=30, ftol=1e-3))
        xo = res.x
        th_o = th0 + Q @ xo[:n_r]
        w_o = xo[n_r : n_r + n]
        E_o = E0 + xo[n_r + n :]
        if np.all((E_o > ext.E_min) & (E_o < ext.E_max)) and cert_2a.in_certified_set(th_o, w_o, E_o):
            # Verifica os tres lados de Clarke (central, left, right) no ponto otimizado
            for sd in ("central", "left", "right"):
                out_o = exact_worst_xf_2b(cert_2b, th_o, w_o, E_o, side=sd)
                if out_o is None:
                    continue
                vc, vdc, _, Ido, Iqo = out_o
                if vc >= 0.03 * cert_2b.c_comp and cert_2b.in_certified_set(th_o, w_o, E_o, Ido, Iqo):
                    max_vdot = max(max_vdot, vdc)
                    max_ratio = max(max_ratio, vdc / max(vc, 1e-8))
                    if vdc >= 0.0:
                        worst_v_viol = vc if worst_v_viol is None else min(worst_v_viol, vc)

    return dict(
        n_cert_samples_checked=int(n_in),
        max_vdot_adv=float(max_vdot),
        max_vdot_over_v_adv=float(max_ratio),
        worst_v_violation=float(worst_v_viol) if worst_v_viol is not None else None,
    )


def synthesize_best_compositional_2b(
    ext: GFMExtendedNetwork,
    ueps: list | None = None,
    cert_2a_full: StrictCertificate2A | None = None,
    tau_i_eval: float | None = None,
    n_samples_reg: int = 250,
    seed: int = 0,
    theta_mode: str = "adaptive",
    theta_mu: float = 0.5,
) -> CompositionalCertificate2B:
    """Seleciona o melhor certificado composicional 2B sobre um banco compacto de bases 2A
    (full modulado + cancel com eps reduzido), otimizando o compromisso fisico entre
    margem de dissipacao A(eps) = D - eps*M (que controla tau_i^max), volume lento e
    tolerancia a saltos rapidos r_fast = sqrt(2 * c_comp / theta_c)."""
    tau_i_val = float(np.max(ext.tau_i)) if tau_i_eval is None else float(tau_i_eval)
    if ueps is None:
        ueps = ext.find_ueps_2a(ext.theta0, ext.E0, n_starts=45, seed=seed)
    cands_2a = []
    if cert_2a_full is not None:
        cands_2a.append(cert_2a_full)
    else:
        cands_2a.append(synthesize_strict_2a(ext, ueps=ueps, mode="full", n_adv_starts=50, seed=seed))

    for ef in (0.25, 0.10):
        try:
            cands_2a.append(synthesize_strict_2a(ext, ueps=ueps, mode="cancel", eps_frac=ef, n_adv_starts=35, seed=seed))
        except Exception:
            pass

    best_2b = None
    best_score = -1.0
    max_tau_loc = 0.0
    for c2a in cands_2a:
        c2b = synthesize_compositional_2b(ext, c2a, tau_i_eval=tau_i_val, n_samples_reg=n_samples_reg, seed=seed,
                                          theta_mode=theta_mode, theta_mu=theta_mu)
        max_tau_loc = max(max_tau_loc, c2b.tau_i_loc_max)
        phi0 = c2a._phi_psi(0.0)[0]
        rad_xf = float(np.sqrt(2.0 * c2b.c_comp / max(c2b.theta_c, 1e-12))) if c2b.c_comp > 0.0 else 0.0
        c2b.sk_constants["rad_xf"] = rad_xf
        if theta_mode == "adaptive":
            # Equilibra volume lento (c_comp / phi0) e tolerancia ao salto rapido (rad_xf)
            score = (c2b.c_comp / max(phi0, 1e-6)) * min(rad_xf, 2.5) if c2b.c_comp > 0.0 else -1.0
        else:
            score = (c2b.c_s / max(phi0, 1e-6)) if c2b.c_comp > 0.0 else -1.0
        if best_2b is None or (score > best_score + 1e-9) or (score <= 0 and best_score <= 0 and c2b.tau_i_loc_max > best_2b.tau_i_loc_max):
            best_2b = c2b
            best_score = score

    best_2b.sk_constants["bank_max_tau_i_loc_max"] = float(max_tau_loc)
    best_2b.sk_constants["selected_2a_variant"] = best_2b.cert_2a.stats.get("selected_variant", "unknown")
    return best_2b
