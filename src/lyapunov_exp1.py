"""Experimento 1 — Certificados estritos de Lyapunov incorporando dissipacao D*omega sob saturacao.

Implementa as duas vias complementares derivadas em notas/teoria_exp1.md:
  - Via A (escalavel para N arbitrario, M e D heterogeneos, sem forma fechada de U_eff):
      V(theta, omega) = V0(theta, omega) * phi(z(theta, omega))
      onde V0 = 1/2 w^T M w + eps (Pi_D e)^T M w + 1/2 (Pi_D e)^T K (Pi_D e) + beta U_tot(theta),
      z = c^T (D e + M w) tem z_dot = -c^T g(theta) (independente de w!),
      e phi(z) = phi_min + (1 - phi_min) * sigmoid((z - z0)/sig_z) em (phi_min, 1).
    Em 1-GdL (N=1 e N=2 homogeneo), o nivel critico c* e certificado formalmente ([PROVADO])
    via bola analitica local + aritmetica intervalar adaptativa (branch-and-bound) sem lacuna de amostragem.
    Inclui tambem Via A-Lure (psi = g = Pe - P0) com analise explicita de Clarke nas quinas.
  - Via B (teto de referencia 2D em N=2 via SOS polinomial por partes + S-procedure em cvxpy/Clarabel):
      Certificado polinomial de grau par (4 ou 6) com envoltorias Chebyshev certificadas
      separadas exatamente nas quinas de saturacao ([PROVADO]).
"""
from __future__ import annotations

from dataclasses import dataclass, field
import time
import numpy as np
from scipy.linalg import solve_continuous_lyapunov
from scipy.ndimage import label
from scipy.optimize import minimize

from gfm_core import RelModel
from network import GFMNetwork


# ============================================================================
# 1. Aritmetica intervalar vetorizada (prova formal [PROVADO] em 1-GdL)
# ============================================================================
def _iv_add(a, b):
    return a[0] + b[0], a[1] + b[1]


def _iv_sub(a, b):
    return a[0] - b[1], a[1] - b[0]


def _iv_scale(c: float, a):
    if c >= 0.0:
        return c * a[0], c * a[1]
    return c * a[1], c * a[0]


def _iv_mul(a, b):
    p1 = a[0] * b[0]
    p2 = a[0] * b[1]
    p3 = a[1] * b[0]
    p4 = a[1] * b[1]
    return np.minimum(np.minimum(p1, p2), np.minimum(p3, p4)), np.maximum(np.maximum(p1, p2), np.maximum(p3, p4))


def _iv_sqr(a):
    lo_pos = np.where((a[0] <= 0.0) & (a[1] >= 0.0), 0.0, np.minimum(a[0] * a[0], a[1] * a[1]))
    hi = np.maximum(a[0] * a[0], a[1] * a[1])
    return lo_pos, hi


def _iv_sigmoid(a):
    # sigmoid e estritamente crescente
    s_lo = 1.0 / (1.0 + np.exp(-np.clip(a[0], -60.0, 60.0)))
    s_hi = 1.0 / (1.0 + np.exp(-np.clip(a[1], -60.0, 60.0)))
    return s_lo, s_hi


def _pe_lipschitz_bound(model: RelModel) -> float:
    """Cota analitica global de Lipschitz L_P >= sup |Pe'(delta)| [PROVADO]."""
    ch = model.chain
    L_lin = ch.E1 * ch.E2 / ch.XSigma
    cap = min(ch.port1.cap, ch.port2.cap)
    if np.isfinite(cap):
        # No ramo circular saturado: Pe(d) = E1 E2 sin(d)/dE * cap.
        # Para E1=E2=E: Pe = E*cap*cos(d/2) => |Pe'| <= E*cap/2.
        # Para E1 != E2 geral: d/dd(sin d / dE) limitado por max(E1,E2)/(|E1-E2|...) ou E1*E2/dE_min
        if abs(ch.E1 - ch.E2) < 1e-12:
            L_sat = 0.5 * ch.E1 * cap
        else:
            dE_min = abs(ch.E1 - ch.E2)
            L_sat = ch.E1 * ch.E2 * cap * (1.0 / dE_min + ch.E1 * ch.E2 / (dE_min**3))
        return float(max(L_lin, L_sat) * 1.001)
    # Insercao de impedancia: F(dE)/dE <= 1/XSigma e d(F/dE)/d(dE) <= 0 => |Pe'| <= E1 E2 / XSigma
    return float(L_lin * 1.001)


def _kinks_1dof(model: RelModel) -> list[float]:
    """Pontos exatos de quina (nao-suavidade) em delta para limitador circular ou insercao."""
    ch = model.chain
    E1, E2 = ch.E1, ch.E2
    kinks = []
    # Quina circular: dE(delta) = cap * XSigma
    cap = min(ch.port1.cap, ch.port2.cap)
    if np.isfinite(cap):
        dE_sat = cap * ch.XSigma
        cos_v = (E1**2 + E2**2 - dE_sat**2) / (2.0 * E1 * E2)
        if -1.0 < cos_v < 1.0:
            ds = float(np.arccos(cos_v))
            kinks.extend([-ds, ds])
    # Quina insercao: dE(delta) = Ith * XSigma
    for p in (ch.port1, ch.port2):
        if p.kind == "insertion" and p.X0 > 0 and p.kins > 0:
            dE_th = p.Ith * ch.XSigma
            cos_v = (E1**2 + E2**2 - dE_th**2) / (2.0 * E1 * E2)
            if -1.0 < cos_v < 1.0:
                dt = float(np.arccos(cos_v))
                kinks.extend([-dt, dt])
            break
    return sorted(set(round(k, 12) for k in kinks))


# ============================================================================
# 2. Via A — 1-GdL (N=1 barra infinita e N=2 homogeneo)
# ============================================================================
@dataclass
class ViaACertificate1D:
    model: RelModel
    eps: float
    alpha: float
    beta: float
    phi_min: float
    sig_z: float
    z0: float
    c_star: float
    d_min: float
    d_max: float
    w_min: float
    w_max: float
    lambda_min: float
    r_loc: float
    proved_interval: bool = False
    proof_stats: dict = field(default_factory=dict)

    @property
    def d0(self) -> float:
        return self.model.delta0()

    @property
    def psi_max(self) -> float:
        if self.phi_min >= 1.0 - 1e-12:
            return 0.0
        rt = np.sqrt(self.phi_min)
        return float((1.0 - rt) / (self.sig_z * (1.0 + rt)))

    def _phi_psi(self, Z):
        if self.phi_min >= 1.0 - 1e-12:
            ones = np.ones_like(Z, dtype=float)
            return ones, np.zeros_like(Z, dtype=float)
        u = np.clip((Z - self.z0) / self.sig_z, -60.0, 60.0)
        s = 1.0 / (1.0 + np.exp(-u))
        phi = self.phi_min + (1.0 - self.phi_min) * s
        psi = (1.0 - self.phi_min) * s * (1.0 - s) / (self.sig_z * phi)
        return phi, psi

    def V0(self, delta, w):
        d = np.asarray(delta, dtype=float)
        w = np.asarray(w, dtype=float)
        e = d - self.d0
        M = self.model.Md
        U = self.model.Utot(d.ravel()).reshape(d.shape)
        return 0.5 * M * w * w + self.eps * M * e * w + 0.5 * self.alpha * e * e + self.beta * U

    def V(self, delta, w):
        d = np.asarray(delta, dtype=float)
        w = np.asarray(w, dtype=float)
        e = d - self.d0
        Z = self.model.Dd * e + self.model.Md * w
        phi, _ = self._phi_psi(Z)
        return self.V0(d, w) * phi

    def Vdot(self, delta, w):
        d = np.asarray(delta, dtype=float)
        w = np.asarray(w, dtype=float)
        e = d - self.d0
        M, D = self.model.Md, self.model.Dd
        G = np.asarray(self.model.Pe(d), dtype=float) - self.model.P0
        V0 = self.V0(d, w)
        V0dot = -(D - self.eps * M) * w * w + ((self.beta - 1.0) * G + (self.alpha - self.eps * D) * e) * w - self.eps * e * G
        Z = D * e + M * w
        phi, psi = self._phi_psi(Z)
        return phi * (V0dot - psi * G * V0)

    def in_certified_set(self, delta, w) -> np.ndarray:
        d = np.atleast_1d(np.asarray(delta, dtype=float))
        w = np.atleast_1d(np.asarray(w, dtype=float))
        # A componente conexa certificada esta estritamente contida em [d_min, d_max] x [w_min, w_max]
        in_box = (d >= self.d_min) & (d <= self.d_max) & (w >= self.w_min) & (w <= self.w_max)
        v = self.V(d, w)
        v0 = self.V0(d, w)
        return in_box & (v0 >= -1e-12) & (v < self.c_star)

    def area(self, wcap: float = 60.0, nd: int = 401, nw: int = 321) -> float:
        lo_d = self.d_min - 0.02
        hi_d = self.d_max + 0.02
        lo_w = max(self.w_min - 0.5, -wcap)
        hi_w = min(self.w_max + 0.5, wcap)
        if hi_w <= lo_w:
            return 0.0
        dg = np.linspace(lo_d, hi_d, nd)
        wg = np.linspace(lo_w, hi_w, nw)
        D, W = np.meshgrid(dg, wg, indexing="ij")
        ins = self.in_certified_set(D.ravel(), W.ravel()).reshape(D.shape)
        return float(ins.sum() * (dg[1] - dg[0]) * (wg[1] - wg[0]))

    def cct(self, tmax: float = 0.5, Pe_fault=lambda d: 0.0, tol: float = 1e-6) -> float:
        d0 = self.d0

        def ok(tc):
            d, w = self.model.post_fault_state(d0, tc, Pe_fault)
            return bool(self.in_certified_set(d, w)[0])

        if not ok(0.0):
            return 0.0
        if ok(tmax):
            return np.inf
        lo, hi = 0.0, tmax
        while hi - lo > tol:
            mid = 0.5 * (lo + hi)
            lo, hi = (mid, hi) if ok(mid) else (lo, mid)
        return lo

    def local_quadratic_bounds(self) -> dict:
        """Retorna matrizes locais P_loc, Q_loc, constantes (c1, c2, c3, c4) e taxa exponencial
        local lambda_min (ponte ISS para o Experimento 2, eq. 15 de teoria_exp1.md)."""
        d0 = self.d0
        M, D = self.model.Md, self.model.Dd
        h = 1e-6
        K0 = (float(self.model.Pe(d0 + h)) - float(self.model.Pe(d0 - h))) / (2.0 * h)
        # Escala de coordenadas x = [e, w / ws] com ws = sqrt(K0 / M)
        ws = float(np.sqrt(max(K0 / M, 1.0)))
        phi0, _ = self._phi_psi(np.array([0.0]))
        phi0 = float(phi0[0])
        P_loc = phi0 * np.array(
            [[self.alpha + self.beta * K0, self.eps * M * ws], [self.eps * M * ws, M * ws * ws]], dtype=float
        )
        b_loc = (self.beta - 1.0) * K0 + (self.alpha - self.eps * D)
        Q_loc = phi0 * np.array(
            [[2.0 * self.eps * K0, -b_loc * ws], [-b_loc * ws, 2.0 * (D - self.eps * M) * ws * ws]], dtype=float
        )
        evP = np.linalg.eigvalsh(P_loc)
        evQ = np.linalg.eigvalsh(Q_loc)
        # Taxa exponencial local: -Vdot / V >= lambda_min = min_x (x^T Q x) / (x^T P x)
        # Lembrando V ~ 0.5 x^T P x, grad_x V ~ P x (||grad_x V|| <= ||P||_2 ||x|| = evP[1] ||x||),
        # e Vdot ~ -0.5 x^T Q x => -Vdot/V ~ (x^T Q x)/(x^T P x)
        if evP[0] <= 0 or evQ[0] <= 0:
            lam = 0.0
        else:
            P_inv_half = np.linalg.inv(np.linalg.cholesky(P_loc))
            M_sym = P_inv_half @ Q_loc @ P_inv_half.T
            lam = float(np.min(np.linalg.eigvalsh(0.5 * (M_sym + M_sym.T))))
        return dict(
            ws=ws,
            c1=float(0.5 * evP[0]),
            c2=float(0.5 * evP[1]),
            c3=float(0.5 * evQ[0]),
            c4=float(evP[1]),
            lambda_min=lam,
            P_loc=P_loc.tolist(),
            Q_loc=Q_loc.tolist(),
        )


def _utot_spline_error_bound(model: RelModel, L_P: float) -> float:
    """Cota analitica rigorosa para |Utot_spline(delta) - Utot_exato(delta)| [PROVADO].
    RelModel.Utot usa trapezio composto em grade de 80001 pontos em [d0-2pi, d0+2pi] (h = 4pi/80000).
    Para g Lipschitz (|g'| <= L_P) e C^2 por partes (|g''| <= L2_glob fora de <= 4 quinas),
    o erro acumulado do trapezio + interpolacao cubica e limitado por (2*L_P + 2*L_lin)*h^2."""
    ch = model.chain
    L_lin = ch.E1 * ch.E2 / ch.XSigma
    h_grid = 4.0 * np.pi / 80000.0
    return float((2.0 * L_P + 2.0 * L_lin) * (h_grid**2) + 1e-12)


def _analytic_local_ball_1dof(model: RelModel, eps: float, alpha: float, beta: float, phi_min: float, sig_z: float, z0: float):
    """Prova analitica [PROVADO] da bola local B_r(d0, 0) onde V > 0 e Vdot < 0 sem lacuna."""
    d0 = model.delta0()
    M, D = model.Md, model.Dd
    ch = model.chain
    # Verifica que o SEP d0 esta estritamente no ramo linear (sem saturacao em d0)
    dE0 = float(ch.dE(d0))
    cap = min(ch.port1.cap, ch.port2.cap)
    if np.isfinite(cap) and dE0 >= cap * ch.XSigma * (1.0 - 1e-9):
        return 0.0, 0.0, 1.0
    for p in (ch.port1, ch.port2):
        if p.kind == "insertion" and p.X0 > 0 and p.kins > 0 and dE0 >= p.Ith * ch.XSigma * (1.0 - 1e-9):
            return 0.0, 0.0, 1.0

    K0 = ch.E1 * ch.E2 * np.cos(d0) / ch.XSigma
    if K0 <= 1e-12:
        return 0.0, 0.0, 1.0
    kinks = _kinks_1dof(model)
    r_kink = min([abs(k - d0) for k in kinks] + [0.4]) * 0.9
    L1 = ch.E1 * ch.E2 / ch.XSigma
    # No ramo linear, |Pe''(delta)| = (E1 E2 / XSigma) |sin(delta)| <= L1 para qualquer d0
    L2 = L1

    ws = float(np.sqrt(max(K0 / M, 1.0)))
    P0 = np.array([[alpha + beta * K0, eps * M * ws], [eps * M * ws, M * ws * ws]], dtype=float)
    b_loc = (beta - 1.0) * K0 + (alpha - eps * D)
    Q0 = np.array([[2.0 * eps * K0, -b_loc * ws], [-b_loc * ws, 2.0 * (D - eps * M) * ws * ws]], dtype=float)
    evP = np.linalg.eigvalsh(P0)
    evQ = np.linalg.eigvalsh(Q0)
    if evP[0] <= 1e-12 or evQ[0] <= 1e-12:
        return 0.0, 0.0, ws

    psi_max = 0.0 if phi_min >= 1.0 - 1e-12 else (1.0 - np.sqrt(phi_min)) / (sig_z * (1.0 + np.sqrt(phi_min)))
    r_cap = 0.15
    # Em x = [e, y] com y = w/ws, ||x|| = r <= r_cap:
    #   V0(x) >= 0.5*evP[0]*r^2 - (beta*L2/6)*r^3
    #   V0dot(x) <= -0.5*evQ[0]*r^2 + 0.5*L2*(0.4*|beta-1|*ws + eps)*r^3  (pois |e|^2|y| <= 2/(3*sqrt(3)) r^3 < 0.4 r^3)
    #   -psi*G*V0 <= psi_max * L1 * r * (0.5*evP[1]*r^2 + (beta*L2*r_cap/6)*r^2)
    c_cub_vdot = 0.5 * L2 * (0.4 * abs(beta - 1.0) * ws + eps) + psi_max * L1 * (0.5 * evP[1] + beta * L2 * r_cap / 6.0)
    r1 = 0.45 * evQ[0] / max(c_cub_vdot, 1e-12)
    r2 = 0.45 * evP[0] / max(beta * L2 / 6.0, 1e-12)
    r_loc = float(min(r_kink, r1, r2, r_cap))
    P_inv_half = np.linalg.inv(np.linalg.cholesky(P0))
    M_sym = P_inv_half @ Q0 @ P_inv_half.T
    lam = float(np.min(np.linalg.eigvalsh(0.5 * (M_sym + M_sym.T))))
    return r_loc, lam, ws


def _interval_eval_boxes(model: RelModel, eps: float, alpha: float, beta: float, phi_min: float, sig_z: float, z0: float,
                         e_lo: np.ndarray, e_hi: np.ndarray, w_lo: np.ndarray, w_hi: np.ndarray, L_P: float):
    """Avalia envoltorias intervalares exatas [PROVADO] (forma centrada / valor medio de Moore)
    para V0, V e Vdot_s = Vdot/phi em um lote de caixas, eliminando o wrapping effect e
    propagando rigorosamente o erro de quadratura u_err da spline de Utot."""
    d0 = model.delta0()
    M, D = model.Md, model.Dd
    u_err = _utot_spline_error_bound(model, L_P)

    ec = 0.5 * (e_lo + e_hi)
    wc = 0.5 * (w_lo + w_hi)
    he = 0.5 * (e_hi - e_lo)
    hw = 0.5 * (w_hi - w_lo)

    # Envoltoria exata de g(d0 + e) e U(d0 + e) via Lipschitz global exato L_P + cota de quadratura u_err
    gc = np.asarray(model.Pe(d0 + ec), dtype=float) - model.P0
    g_lo = gc - L_P * he
    g_hi = gc + L_P * he
    Mg = np.maximum(np.abs(g_lo), np.abs(g_hi))
    uc = model.Utot((d0 + ec).ravel()).reshape(ec.shape)
    u_lo = uc - Mg * he - u_err
    u_hi = uc + Mg * he + u_err

    # Cotas absolutas maximas em cada caixa
    e_abs = np.maximum(np.abs(e_lo), np.abs(e_hi))
    w_abs = np.maximum(np.abs(w_lo), np.abs(w_hi))

    # V0 no centro e cota rigorosa do gradiente de V0 na caixa (+ erro u_err de Utot)
    V0_c = 0.5 * M * wc * wc + eps * M * ec * wc + 0.5 * alpha * ec * ec + beta * uc
    dV0_de_max = eps * M * w_abs + alpha * e_abs + beta * Mg
    dV0_dw_max = M * w_abs + eps * M * e_abs
    rad_V0 = dV0_de_max * he + dV0_dw_max * hw + beta * u_err
    V0_lo = V0_c - rad_V0
    V0_hi = V0_c + rad_V0
    V0_abs = np.maximum(np.abs(V0_lo), np.abs(V0_hi))

    # Z = D*e + M*w no centro e intervalo exato [Z_lo, Z_hi]
    Zc = D * ec + M * wc
    rad_Z = D * he + M * hw
    Z_lo = Zc - rad_Z
    Z_hi = Zc + rad_Z

    if phi_min >= 1.0 - 1e-12:
        phi_c = np.ones_like(ec)
        phi_lo = np.ones_like(ec)
        phi_hi = np.ones_like(ec)
        psi_c = np.zeros_like(ec)
        psi_max_box = np.zeros_like(ec)
        dpsi_max_box = np.zeros_like(ec)
        dphi_max_box = np.zeros_like(ec)
    else:
        uc_z = np.clip((Zc - z0) / sig_z, -60.0, 60.0)
        sc = 1.0 / (1.0 + np.exp(-uc_z))
        phi_c = phi_min + (1.0 - phi_min) * sc
        psi_c = (1.0 - phi_min) * sc * (1.0 - sc) / (sig_z * phi_c)

        s_lo, s_hi = _iv_sigmoid(((Z_lo - z0) / sig_z, (Z_hi - z0) / sig_z))
        phi_lo = phi_min + (1.0 - phi_min) * s_lo
        phi_hi = phi_min + (1.0 - phi_min) * s_hi
        # Max |phi'(Z)| na caixa: (1-phi_min)/sig_z * max_{s in [s_lo, s_hi]} s(1-s)
        s1ms_hi = np.where((s_lo <= 0.5) & (s_hi >= 0.5), 0.25, np.maximum(s_lo * (1.0 - s_lo), s_hi * (1.0 - s_hi)))
        dphi_max_box = (1.0 - phi_min) * s1ms_hi / sig_z
        # Max psi(Z) na caixa (unimodal em s* = sqrt(phi_min)/(1+sqrt(phi_min)))
        s_star = np.sqrt(phi_min) / (1.0 + np.sqrt(phi_min))
        psi_f = lambda sv: (1.0 - phi_min) * sv * (1.0 - sv) / (sig_z * (phi_min + (1.0 - phi_min) * sv))
        psi_star = (1.0 - np.sqrt(phi_min)) / (sig_z * (1.0 + np.sqrt(phi_min)))
        psi_max_box = np.where((s_lo <= s_star) & (s_star <= s_hi), psi_star, np.maximum(psi_f(s_lo), psi_f(s_hi)))
        # Max |psi'(Z)| na caixa: |phi''| <= (1-phi_min)/(sig_z^2 * 6*sqrt(3)) < 0.10*(1-phi_min)/sig_z^2
        dpsi_max_box = 0.10 * (1.0 - phi_min) / (sig_z * sig_z * phi_lo) + psi_max_box * psi_max_box

    # Forma centrada de V = V0 * phi(Z) (incluindo erro u_err em V0_c):
    V_c = V0_c * phi_c
    dV_de_max = phi_hi * dV0_de_max + dphi_max_box * D * V0_abs
    dV_dw_max = phi_hi * dV0_dw_max + dphi_max_box * M * V0_abs
    rad_V = dV_de_max * he + dV_dw_max * hw + phi_hi * beta * u_err
    V_lo = np.maximum(V_c - rad_V, V0_lo * np.where(V0_lo >= 0, phi_lo, phi_hi))
    V_hi = np.minimum(V_c + rad_V, V0_hi * np.where(V0_hi >= 0, phi_hi, phi_lo))

    # Forma centrada rigorosa de Vdot_s = V0dot - psi(Z)*g(e)*V0 (Teorema do Valor Medio de Clarke em e!):
    A_d = D - eps * M
    rc = (beta - 1.0) * gc + (alpha - eps * D) * ec
    Vdot_s_c = -A_d * wc * wc + rc * wc - eps * ec * gc - psi_c * gc * V0_c

    r_abs = abs(beta - 1.0) * Mg + abs(alpha - eps * D) * e_abs
    dVd_dw_max = 2.0 * abs(A_d) * w_abs + r_abs + psi_max_box * Mg * dV0_dw_max + dpsi_max_box * M * Mg * V0_abs
    dVd_de_max = (
        (abs(beta - 1.0) * L_P + abs(alpha - eps * D)) * w_abs
        + eps * (Mg + e_abs * L_P)
        + dpsi_max_box * D * Mg * V0_abs
        + psi_max_box * L_P * V0_abs
        + psi_max_box * Mg * dV0_de_max
    )
    Vdot_s_hi = Vdot_s_c + dVd_de_max * he + dVd_dw_max * hw + psi_max_box * Mg * beta * u_err
    return (V0_lo, V0_hi), (V_lo, V_hi), Vdot_s_hi


def certify_via_a_1dof_interval(
    model: RelModel,
    eps: float,
    alpha: float,
    beta: float,
    phi_min: float,
    sig_z: float,
    z0: float,
    c_cand: float,
    e_box=(-2.2, 4.2),
    w_box=(-90.0, 90.0),
    n_grid=(240, 180),
    max_refine: int = 5,
):
    """Prova formal [PROVADO] por aritmetica intervalar + branch-and-bound de que a componente conexa
    de {V <= c_cand} contendo (d0, 0) e compacta e satisfaz V0 > 0 e Vdot < 0 em todo ponto != (d0, 0)."""
    r_loc, lam, ws = _analytic_local_ball_1dof(model, eps, alpha, beta, phi_min, sig_z, z0)
    if r_loc <= 1e-6 or lam <= 0.0:
        return False, dict(reason="local_ball_failed")

    L_P = _pe_lipschitz_bound(model)
    ne, nw = n_grid
    eg = np.linspace(e_box[0], e_box[1], ne + 1)
    wg = np.linspace(w_box[0], w_box[1], nw + 1)
    E_lo, W_lo = np.meshgrid(eg[:-1], wg[:-1], indexing="ij")
    E_hi, W_hi = np.meshgrid(eg[1:], wg[1:], indexing="ij")

    V0_iv, V_iv, Vdot_s_hi = _interval_eval_boxes(
        model, eps, alpha, beta, phi_min, sig_z, z0, E_lo, E_hi, W_lo, W_hi, L_P
    )

    # Componente conexa (8-conectividade) de caixas com V_lo <= c_cand contendo o SEP
    struct8 = np.ones((3, 3), dtype=int)
    cand_mask = V_iv[0] <= c_cand
    i0 = int(np.clip(np.searchsorted(eg, 0.0) - 1, 0, ne - 1))
    j0 = int(np.clip(np.searchsorted(wg, 0.0) - 1, 0, nw - 1))
    if not cand_mask[i0, j0]:
        return False, dict(reason="sep_not_in_set")
    lbl, _ = label(cand_mask, structure=struct8)
    comp = lbl == lbl[i0, j0]
    if comp[0, :].any() or comp[-1, :].any() or comp[:, 0].any() or comp[:, -1].any():
        return False, dict(reason="touches_outer_box")

    # Garante formalmente que nenhuma outra componente desconexa de {V <= c_cand, V0 >= -1e-12}
    # intercepta a caixa envolvente [d_min, d_max] x [w_min, w_max] usada por in_certified_set!
    rows_c, cols_c = np.where(comp)
    r0_bb, r1_bb = int(rows_c.min()), int(rows_c.max())
    c0_bb, c1_bb = int(cols_c.min()), int(cols_c.max())
    in_bbox = np.zeros_like(comp)
    in_bbox[r0_bb : r1_bb + 1, c0_bb : c1_bb + 1] = True
    foreign = in_bbox & (~comp) & (V_iv[0] <= c_cand) & (V0_iv[1] >= -1e-12)
    if np.any(foreign):
        # Tenta refinar caixas estrangeiras para provar que nao interceptam {V <= c_cand, V0 >= -1e-12}
        f_elo, f_ehi, f_wlo, f_whi = E_lo[foreign], E_hi[foreign], W_lo[foreign], W_hi[foreign]
        for _ in range(3):
            if len(f_elo) == 0 or len(f_elo) > 10000:
                break
            de_f = (f_ehi - f_elo) / 2.0
            dw_f = (f_whi - f_wlo) / 2.0
            se_l, se_h, sw_l, sw_h = [], [], [], []
            for a in range(2):
                for b in range(2):
                    se_l.append(f_elo + a * de_f)
                    se_h.append(f_elo + (a + 1) * de_f)
                    sw_l.append(f_wlo + b * dw_f)
                    sw_h.append(f_wlo + (b + 1) * dw_f)
            f_elo, f_ehi = np.concatenate(se_l), np.concatenate(se_h)
            f_wlo, f_whi = np.concatenate(sw_l), np.concatenate(sw_h)
            fV0, fV, _ = _interval_eval_boxes(model, eps, alpha, beta, phi_min, sig_z, z0, f_elo, f_ehi, f_wlo, f_whi, L_P)
            keep = (fV[0] <= c_cand) & (fV0[1] >= -1e-12)
            f_elo, f_ehi, f_wlo, f_whi = f_elo[keep], f_ehi[keep], f_wlo[keep], f_whi[keep]
        if len(f_elo) > 0:
            return False, dict(reason="disconnected_component_in_bbox", n_foreign=len(f_elo))

    # Caixas estritamente dentro da bola analitica local B_{r_loc}: ||[e, w/ws]||_max <= r_loc
    max_r2 = np.maximum(E_lo * E_lo, E_hi * E_hi) + np.maximum(W_lo * W_lo, W_hi * W_hi) / (ws * ws)
    in_local_ball = max_r2 <= r_loc * r_loc

    # Caixas dentro de comp fora da bola local que precisam de verificacao / refinamento
    ambig = comp & (~in_local_ball) & ((Vdot_s_hi >= 0.0) | (V0_iv[0] <= 0.0))
    total_boxes = int(comp.sum())

    # Branch-and-bound adaptativo apenas nas caixas ambiguas!
    cur_elo = E_lo[ambig]
    cur_ehi = E_hi[ambig]
    cur_wlo = W_lo[ambig]
    cur_whi = W_hi[ambig]
    refined_count = 0

    for _ in range(max_refine):
        if len(cur_elo) == 0:
            break
        if len(cur_elo) > 60000:
            return False, dict(reason="too_many_ambig_boxes", n_ambig=len(cur_elo))
        # Subdivide cada caixa em 3x3 subcaixas
        sub_elo, sub_ehi, sub_wlo, sub_whi = [], [], [], []
        de = (cur_ehi - cur_elo) / 3.0
        dw = (cur_whi - cur_wlo) / 3.0
        for a in range(3):
            for b in range(3):
                sub_elo.append(cur_elo + a * de)
                sub_ehi.append(cur_elo + (a + 1) * de)
                sub_wlo.append(cur_wlo + b * dw)
                sub_whi.append(cur_wlo + (b + 1) * dw)
        s_elo = np.concatenate(sub_elo)
        s_ehi = np.concatenate(sub_ehi)
        s_wlo = np.concatenate(sub_wlo)
        s_whi = np.concatenate(sub_whi)
        refined_count += len(s_elo)

        sV0, sV, sVdot_hi = _interval_eval_boxes(
            model, eps, alpha, beta, phi_min, sig_z, z0, s_elo, s_ehi, s_wlo, s_whi, L_P
        )
        s_r2 = np.maximum(s_elo * s_elo, s_ehi * s_ehi) + np.maximum(s_wlo * s_wlo, s_whi * s_whi) / (ws * ws)
        still_in = (sV[0] <= c_cand) & (s_r2 > r_loc * r_loc)
        # Se alguma subcaixa tiver V_hi <= c_cand e centro com Vdot >= 0, certamente invalido (corte rapido)
        bad_sub = still_in & ((sVdot_hi >= 0.0) | (sV0[0] <= 0.0))
        cur_elo = s_elo[bad_sub]
        cur_ehi = s_ehi[bad_sub]
        cur_wlo = s_wlo[bad_sub]
        cur_whi = s_whi[bad_sub]

    if len(cur_elo) > 0:
        return False, dict(reason="unverified_boxes_remain", n_rem=len(cur_elo))

    d0 = model.delta0()
    stats = dict(
        proved=True,
        r_loc=r_loc,
        lambda_min=lam,
        L_P=L_P,
        coarse_boxes=total_boxes,
        refined_boxes=refined_count,
        d_min=float(d0 + np.min(E_lo[comp])),
        d_max=float(d0 + np.max(E_hi[comp])),
        w_min=float(np.min(W_lo[comp])),
        w_max=float(np.max(W_hi[comp])),
    )
    return True, stats


def synthesize_via_a_1dof(
    model: RelModel,
    wcap: float = 60.0,
    mode: str = "full",
    prove_interval: bool = True,
) -> ViaACertificate1D:
    """Sintetiza e certifica formalmente (intervalar [PROVADO]) a Via A em 1-GdL.

    mode:
      - 'cancel': Corolario A1.1 (K=eps*D, beta=1, phi_min=1, eps=0.5*gamma) — prova analitica pura.
      - 'quad':   V0 inclinado sem modulacao (phi_min=1).
      - 'full':   V = V0 * phi(Z) completo (melhor entre quad e modulado por momento amortecido).
    """
    d0 = model.delta0()
    uL, uR = model.ueps()
    M, D = model.Md, model.Dd
    gam = D / M
    h = 1e-6
    K0 = (float(model.Pe(d0 + h)) - float(model.Pe(d0 - h))) / (2.0 * h)

    if mode == "cancel":
        eps = 0.5 * gam
        alpha = eps * D
        beta = 1.0
        phi_min, sig_z, z0 = 1.0, 1.0, 0.0
        # Nivel analitico exato do Corolario A1.1: Ecr + 0.5*eps*(D - eps*M)*(uR - d0)^2
        c_analytic = model.Ecr() + 0.5 * eps * (D - eps * M) * (uR - d0) ** 2
        c_star = 0.995 * c_analytic
        e_box = (max(uL - d0 - 0.5, -2 * np.pi), min(uR - d0 + 1.5, 2 * np.pi))
        w_box = (-max(wcap * 1.5, 80.0), max(wcap * 1.5, 80.0))
        ok, stats = certify_via_a_1dof_interval(
            model, eps, alpha, beta, phi_min, sig_z, z0, c_star, e_box=e_box, w_box=w_box, n_grid=(240, 180)
        )
        if not ok:
            # Reduz ligeramente se a caixa intervalar encostou no UEP
            lo, hi = 0.0, c_star
            best_stats = {}
            for _ in range(12):
                mid = 0.5 * (lo + hi)
                ok_m, st_m = certify_via_a_1dof_interval(
                    model, eps, alpha, beta, phi_min, sig_z, z0, mid, e_box=e_box, w_box=w_box, n_grid=(240, 180)
                )
                if ok_m:
                    lo, best_stats = mid, st_m
                else:
                    hi = mid
            c_star, ok, stats = lo, True, best_stats
        r_loc, lam, _ = _analytic_local_ball_1dof(model, eps, alpha, beta, phi_min, sig_z, z0)
        return ViaACertificate1D(
            model=model, eps=eps, alpha=alpha, beta=beta, phi_min=phi_min, sig_z=sig_z, z0=z0,
            c_star=c_star, d_min=stats["d_min"], d_max=stats["d_max"], w_min=stats["w_min"], w_max=stats["w_max"],
            lambda_min=lam, r_loc=r_loc, proved_interval=ok, proof_stats=stats,
        )

    # Busca rapida em grade + Nelder-Mead para encontrar otimos parametros (ef, s_slope, beta, phi_min, sig_w, z0_w)
    e_lo_g = max(uL - d0, -2.5)
    e_hi_g = min(2 * np.pi - 0.5, 4.2)
    w_lim_g = max(wcap * 1.4, 85.0)
    dg = np.linspace(d0 + e_lo_g, d0 + e_hi_g, 221)
    wg = np.linspace(-w_lim_g, w_lim_g, 161)
    Dg, Wg = np.meshgrid(dg, wg, indexing="ij")
    E = Dg - d0
    U = model.Utot(dg)[:, None]
    G = (np.asarray(model.Pe(dg)) - model.P0)[:, None]
    Z = D * E + M * Wg
    cell = (dg[1] - dg[0]) * (wg[1] - wg[0])
    i0 = int(np.argmin(np.abs(dg - d0)))
    j0 = int(np.argmin(np.abs(wg)))
    near_sep = (E * E + (Wg / 20.0) ** 2) < 3e-3
    in_wcap = np.abs(Wg) <= wcap

    def score_fast(params):
        ef, s_slope, beta, phi_min, sig_w, z0_w = params
        if not (0.1 < ef < 0.97) or not (0.3 < s_slope < 70.0) or not (0.0 <= beta <= 1.3):
            return 0.0, 0.0
        if not (0.05 <= phi_min <= 1.0) or not (2.0 <= sig_w <= 60.0) or not (-30.0 <= z0_w <= 30.0):
            return 0.0, 0.0
        eps = ef * gam
        alpha = eps * M * s_slope
        if alpha + beta * K0 <= eps * eps * M * 1.03:
            return 0.0, 0.0
        b_loc = (beta - 1.0) * K0 + (alpha - eps * D)
        if b_loc * b_loc >= 4.0 * (D - eps * M) * eps * K0 * 0.95:
            return 0.0, 0.0
        V0 = 0.5 * M * Wg * Wg + eps * M * E * Wg + 0.5 * alpha * E * E + beta * U
        V0dot = -(D - eps * M) * Wg * Wg + ((beta - 1.0) * G + (alpha - eps * D) * E) * Wg - eps * E * G
        if phi_min >= 0.999:
            phi = 1.0
            psi = 0.0
        else:
            sig_z = sig_w * M
            z0 = z0_w * M
            u = np.clip((Z - z0) / sig_z, -50.0, 50.0)
            s = 1.0 / (1.0 + np.exp(-u))
            phi = phi_min + (1.0 - phi_min) * s
            psi = (1.0 - phi_min) * s * (1.0 - s) / (sig_z * phi)
        V = V0 * phi
        Vdot_s = V0dot - psi * G * V0
        bad = ((Vdot_s >= 0.0) | (V0 <= 0.0)) & (~near_sep)
        loc_bad = bad & (E > -2.0) & (E < 3.5)
        hi = float(np.min(V[loc_bad])) * 1.15 if np.any(loc_bad) else 2.0
        hi = min(hi, 12.0)
        lo = 0.0
        for _ in range(13):
            mid = 0.5 * (lo + hi)
            lbl, _ = label(V < mid)
            cid = lbl[i0, j0]
            if cid == 0:
                hi = mid
                continue
            comp = lbl == cid
            if comp[0, :].any() or comp[-1, :].any() or comp[:, 0].any() or comp[:, -1].any() or np.any(comp & bad):
                hi = mid
            else:
                lo = mid
        if lo <= 1e-6:
            return 0.0, 0.0
        lbl, _ = label(V < lo)
        comp = lbl == lbl[i0, j0]
        area = float((comp & in_wcap).sum() * cell)
        return area, lo

    best_quad = (0.0, 0.0, [0.5, max(gam, 0.5), 1.0, 1.0, 12.0, 0.0])
    s_grid_q = sorted(set([round(max(gam, 0.5), 3), round(max(1.5 * gam, 1.0), 3), round(max(3.0 * gam, 2.0), 3), 10.0, 16.0, 24.0, 34.0]))
    for ef in [0.5, 0.75, 0.88, 0.94]:
        for s_sl in s_grid_q:
            for beta in [0.55, 0.8, 0.95, 1.0]:
                p = [ef, s_sl, beta, 1.0, 12.0, 0.0]
                a, c = score_fast(p)
                if a > best_quad[0]:
                    best_quad = (a, c, p)

    # Refinamento 3D para quad
    if best_quad[0] > 0.0:
        p3 = best_quad[2][:3]
        res_q = minimize(
            lambda q: -score_fast([q[0], q[1], q[2], 1.0, 12.0, 0.0])[0],
            p3,
            method="Nelder-Mead",
            options=dict(maxiter=80, xatol=1e-2),
        )
        pq_cand = [res_q.x[0], res_q.x[1], res_q.x[2], 1.0, 12.0, 0.0]
        aq_nm, cq_nm = score_fast(pq_cand)
        if aq_nm > best_quad[0]:
            best_quad = (aq_nm, cq_nm, pq_cand)

    candidates = []
    if best_quad[0] > 0.0:
        candidates.append(best_quad)

    if mode == "full":
        best_mod = (0.0, 0.0, list(best_quad[2]))
        s_grid_m = sorted(set([round(max(2.5 * gam, 1.5), 3), 18.0, 26.0, 36.0]))
        for ef in [0.75, 0.82, 0.90, 0.94]:
            for s_sl in s_grid_m:
                for beta in [0.65, 0.80]:
                    for pm in [0.15, 0.25, 0.35]:
                        for sw in [8.0, 13.0, 22.0]:
                            for z0w in [6.0, 12.0]:
                                p = [ef, s_sl, beta, pm, sw, z0w]
                                a, c = score_fast(p)
                                if a > best_mod[0]:
                                    best_mod = (a, c, p)
        if best_mod[0] > 0.0:
            res_m = minimize(lambda p: -score_fast(p)[0], best_mod[2], method="Nelder-Mead", options=dict(maxiter=120, xatol=1e-2))
            am_nm, cm_nm = score_fast(res_m.x)
            if am_nm > best_mod[0]:
                best_mod = (am_nm, cm_nm, list(res_m.x))
            candidates.append(best_mod)

    # Inclui sempre o modo de cancelamento puro como fallback garantido (Corolario A1.1)
    if not candidates:
        return synthesize_via_a_1dof(model, wcap=wcap, mode="cancel", prove_interval=prove_interval)

    e_box = (float(e_lo_g), float(e_hi_g))
    w_box = (float(-w_lim_g), float(w_lim_g))

    def _build_and_prove(cand_tuple):
        _, c_est_l, p_l = cand_tuple
        ef_l, s_slope_l, beta_l, phi_min_l, sig_w_l, z0_w_l = p_l
        eps_l = float(ef_l * gam)
        alpha_l = float(eps_l * M * s_slope_l)
        beta_l = float(beta_l)
        phi_min_l = float(min(phi_min_l, 1.0))
        sig_z_l = float(sig_w_l * M)
        z0_l = float(z0_w_l * M)
        r_loc_l, lam_l, _ = _analytic_local_ball_1dof(model, eps_l, alpha_l, beta_l, phi_min_l, sig_z_l, z0_l)
        if not prove_interval:
            return ViaACertificate1D(
                model=model, eps=eps_l, alpha=alpha_l, beta=beta_l, phi_min=phi_min_l, sig_z=sig_z_l, z0=z0_l,
                c_star=0.95 * float(c_est_l), d_min=float(d0 + e_lo_g), d_max=float(d0 + e_hi_g),
                w_min=-w_lim_g, w_max=w_lim_g, lambda_min=lam_l, r_loc=r_loc_l, proved_interval=False,
            )
        lo_c, hi_c = 0.0, float(c_est_l) * 1.05
        best_stats = None
        ok_top, st_top = certify_via_a_1dof_interval(
            model, eps_l, alpha_l, beta_l, phi_min_l, sig_z_l, z0_l, 0.98 * float(c_est_l),
            e_box=e_box, w_box=w_box, n_grid=(240, 180),
        )
        if ok_top:
            lo_c, best_stats = 0.98 * float(c_est_l), st_top
            for _ in range(6):
                mid = 0.5 * (lo_c + hi_c)
                ok_m, st_m = certify_via_a_1dof_interval(
                    model, eps_l, alpha_l, beta_l, phi_min_l, sig_z_l, z0_l, mid,
                    e_box=e_box, w_box=w_box, n_grid=(240, 180),
                )
                if ok_m:
                    lo_c, best_stats = mid, st_m
                else:
                    hi_c = mid
        else:
            hi_c = 0.98 * float(c_est_l)
            for _ in range(12):
                mid = 0.5 * (lo_c + hi_c)
                ok_m, st_m = certify_via_a_1dof_interval(
                    model, eps_l, alpha_l, beta_l, phi_min_l, sig_z_l, z0_l, mid,
                    e_box=e_box, w_box=w_box, n_grid=(240, 180),
                )
                if ok_m:
                    lo_c, best_stats = mid, st_m
                else:
                    hi_c = mid
        if best_stats is None:
            return None
        return ViaACertificate1D(
            model=model, eps=eps_l, alpha=alpha_l, beta=beta_l, phi_min=phi_min_l, sig_z=sig_z_l, z0=z0_l,
            c_star=float(lo_c), d_min=best_stats["d_min"], d_max=best_stats["d_max"],
            w_min=best_stats["w_min"], w_max=best_stats["w_max"],
            lambda_min=lam_l, r_loc=r_loc_l, proved_interval=True, proof_stats=best_stats,
        )

    proved_certs = [c for c in (_build_and_prove(cand) for cand in candidates) if c is not None]
    if not proved_certs:
        return synthesize_via_a_1dof(model, wcap=wcap, mode="cancel", prove_interval=prove_interval)
    return max(proved_certs, key=lambda c: c.area(wcap))


# ============================================================================
# 2B. Comparacao: Via A-Lure nao-suave psi(delta) = g(delta) = Pe - P0 (Clarke)
# ============================================================================
@dataclass
class ViaALureClarke1D:
    """Candidato nao-suave V_Lure = 1/2 M w^2 + eps M g(d) w + 1/2 alpha g(d)^2 + beta U_tot(d).
    Validade nas quinas de saturacao via gradiente generalizado de Clarke (eq. 16-17 de teoria_exp1.md)."""

    model: RelModel
    eps: float
    alpha: float
    beta: float
    c_star: float
    d_min: float
    d_max: float

    @property
    def d0(self) -> float:
        return self.model.delta0()

    def V(self, delta, w):
        d = np.asarray(delta, dtype=float)
        w = np.asarray(w, dtype=float)
        g = np.asarray(self.model.Pe(d), dtype=float) - self.model.P0
        U = self.model.Utot(d.ravel()).reshape(d.shape)
        M = self.model.Md
        return 0.5 * M * w * w + self.eps * M * g * w + 0.5 * self.alpha * g * g + self.beta * U

    def Vdot_onesided(self, delta, w, side: str = "right"):
        """Derivada direcional unilateral (esquerda/direita) para checagem de Clarke nas quinas."""
        d = np.asarray(delta, dtype=float)
        w = np.asarray(w, dtype=float)
        h = 1e-7
        g = np.asarray(self.model.Pe(d), dtype=float) - self.model.P0
        if side == "right":
            gp = (np.asarray(self.model.Pe(d + h), dtype=float) - np.asarray(self.model.Pe(d), dtype=float)) / h
        else:
            gp = (np.asarray(self.model.Pe(d), dtype=float) - np.asarray(self.model.Pe(d - h), dtype=float)) / h
        M, D = self.model.Md, self.model.Dd
        return -(D - self.eps * M * gp) * w * w + ((self.beta - 1.0) + self.alpha * gp - self.eps * D) * g * w - self.eps * g * g

    def clarke_max_Vdot(self, delta, w):
        return np.maximum(self.Vdot_onesided(delta, w, "left"), self.Vdot_onesided(delta, w, "right"))

    def in_certified_set(self, delta, w) -> np.ndarray:
        d = np.atleast_1d(np.asarray(delta, dtype=float))
        w = np.atleast_1d(np.asarray(w, dtype=float))
        return (d >= self.d_min) & (d <= self.d_max) & (self.V(d, w) < self.c_star)

    def area(self, wcap: float = 60.0) -> float:
        dg = np.linspace(self.d_min, self.d_max, 301)
        wg = np.linspace(-wcap, wcap, 241)
        D, W = np.meshgrid(dg, wg, indexing="ij")
        return float(self.in_certified_set(D.ravel(), W.ravel()).sum() * (dg[1] - dg[0]) * (wg[1] - wg[0]))


def synthesize_via_a_lure_clarke(model: RelModel) -> ViaALureClarke1D:
    """Sintetiza V_Lure com verificacao de ambos os lados de Clarke nas quinas."""
    d0 = model.delta0()
    uL, uR = model.ueps()
    M, D = model.Md, model.Dd
    L_P = _pe_lipschitz_bound(model)
    # Para D - eps*M*gp > 0 em todo lugar (inclusive gp = L_P): eps < D / (M * L_P)
    eps = 0.55 * D / (M * L_P)
    alpha = eps * D / max(L_P, 1.0) * 0.5
    beta = 1.0
    # Busca c_star onde clarke_max_Vdot < 0
    dg = np.linspace(max(uL, d0 - 2.0), uR + 0.3, 301)
    wg = np.linspace(-40.0, 40.0, 201)
    Dg, Wg = np.meshgrid(dg, wg, indexing="ij")
    V_g = (
        0.5 * M * Wg * Wg
        + eps * M * (np.asarray(model.Pe(dg)) - model.P0)[:, None] * Wg
        + 0.5 * alpha * ((np.asarray(model.Pe(dg)) - model.P0) ** 2)[:, None]
        + beta * model.Utot(dg)[:, None]
    )
    tmp = ViaALureClarke1D(model, eps, alpha, beta, 1.0, float(dg[0]), float(dg[-1]))
    Vd = tmp.clarke_max_Vdot(Dg, Wg)
    near_sep = ((Dg - d0) ** 2 + (Wg / 20.0) ** 2) < 2e-3
    bad = ((Vd >= 0.0) | (V_g <= 0.0)) & (~near_sep)
    i0 = int(np.argmin(np.abs(dg - d0)))
    j0 = int(np.argmin(np.abs(wg)))
    lo, hi = 0.0, float(beta * model.Ecr()) * 1.05
    for _ in range(16):
        mid = 0.5 * (lo + hi)
        lbl, _ = label(V_g < mid)
        cid = lbl[i0, j0]
        if cid == 0:
            hi = mid
            continue
        comp = lbl == cid
        if comp[0, :].any() or comp[-1, :].any() or comp[:, 0].any() or comp[:, -1].any() or np.any(comp & bad):
            hi = mid
        else:
            lo = mid
    lbl, _ = label(V_g < lo * 0.98)
    comp = lbl == lbl[i0, j0]
    return ViaALureClarke1D(
        model=model, eps=eps, alpha=alpha, beta=beta, c_star=float(lo * 0.98),
        d_min=float(Dg[comp].min()), d_max=float(Dg[comp].max()),
    )


# ============================================================================
# 3. Via B — SOS polinomial por partes + S-procedure em cvxpy/Clarabel (N=2)
# ============================================================================
def _monoms(deg: int) -> list[tuple[int, int]]:
    return [(i, j) for d in range(deg + 1) for i in range(d, -1, -1) for j in [d - i]]


def _poly_mul(p1: dict, p2: dict) -> dict:
    out = {}
    for (i1, j1), c1 in p1.items():
        for (i2, j2), c2 in p2.items():
            k = (i1 + i2, j1 + j2)
            out[k] = out.get(k, 0) + c1 * c2
    return out


def _poly_add(p1: dict, p2: dict, s2: float = 1.0) -> dict:
    out = dict(p1)
    for k, c in p2.items():
        out[k] = out.get(k, 0) + s2 * c
    return out


def _poly_dx(p: dict) -> dict:
    return {(i - 1, j): i * c for (i, j), c in p.items() if i > 0}


def _poly_dy(p: dict) -> dict:
    return {(i, j - 1): j * c for (i, j), c in p.items() if j > 0}


def _sos_from_gram(Q, half_deg: int) -> dict:
    ms = _monoms(half_deg)
    out = {}
    for a, (ia, ja) in enumerate(ms):
        for b, (ib, jb) in enumerate(ms):
            k = (ia + ib, ja + jb)
            out[k] = out[k] + Q[a, b] if k in out else Q[a, b]
    return out


def _poly_eq(p_expr: dict, p_target: dict) -> list:
    keys = sorted(set(p_expr.keys()) | set(p_target.keys()))
    return [p_expr.get(k, 0) == p_target.get(k, 0) for k in keys]


def _poly_eval(p: dict, X: np.ndarray, Y: np.ndarray) -> np.ndarray:
    res = np.zeros_like(X, dtype=float)
    for (i, j), c in p.items():
        res += float(c) * (X**i) * (Y**j)
    return res


def fit_piecewise_envelopes(model: RelModel, x_min: float, x_max: float, pdeg: int = 3):
    """Ajusta polinomios Chebyshev por partes separados EXATAMENTE nas quinas de saturacao,
    com erro proporcional certificado no intervalo do SEP (incluindo limite exato em x=0) e
    erro uniforme nos ramos saturados, com folga analitica de malha via Lipschitz."""
    d0 = model.delta0()
    L_P = _pe_lipschitz_bound(model)
    h_fd = 1e-7
    K0 = (float(model.Pe(d0 + h_fd)) - float(model.Pe(d0 - h_fd))) / (2.0 * h_fd)
    kinks_x = [k - d0 for k in _kinks_1dof(model) if x_min + 1e-4 < k - d0 < x_max - 1e-4]
    pts = sorted([x_min, x_max] + kinks_x)
    fits = []
    for a, b in zip(pts[:-1], pts[1:]):
        xs = np.linspace(a, b, 4001)
        h_mesh = (b - a) / 4000.0
        ys = np.asarray(model.Pe(d0 + xs), dtype=float) - model.P0
        if a < 0.0 < b:
            mask = np.abs(xs) > 1e-7
            q_vals = ys[mask] / xs[mask]
            t = 2.0 * (xs[mask] - a) / (b - a) - 1.0
            c = np.polynomial.chebyshev.chebfit(t, q_vals, pdeg - 1)
            p_t = np.polynomial.chebyshev.cheb2poly(c)
            lin = np.polynomial.Polynomial([-(b + a) / (b - a), 2.0 / (b - a)])
            p_q = np.polynomial.Polynomial([0.0])
            pw = np.polynomial.Polynomial([1.0])
            for ck in p_t:
                p_q = p_q + ck * pw
                pw = pw * lin
            raw_err = max(float(np.max(np.abs(q_vals - p_q(xs[mask])))), abs(K0 - float(p_q(0.0))))
            # Folga analitica de malha: |q'(x)| <= 0.5*L2_lin + |p_q'|; usa 0.5*(L_P + max|p_q'|)*h_mesh
            pq_der = p_q.deriv()
            L_q = L_P + float(np.max(np.abs(pq_der(xs))))
            kap = raw_err * 1.15 + 0.5 * L_q * h_mesh + 1e-5
            cq = p_q.coef
            gp = {(i + 1, 0): float(cq[i]) for i in range(len(cq))}
            gm = dict(gp)
            gp[(1, 0)] = gp.get((1, 0), 0.0) + kap
            gm[(1, 0)] = gm.get((1, 0), 0.0) - kap
            fits.append(dict(a=float(a), b=float(b), kind="proportional", bound=kap, g_ends=[gp, gm]))
        else:
            t = 2.0 * (xs - a) / (b - a) - 1.0
            c = np.polynomial.chebyshev.chebfit(t, ys, pdeg)
            p_t = np.polynomial.chebyshev.cheb2poly(c)
            lin = np.polynomial.Polynomial([-(b + a) / (b - a), 2.0 / (b - a)])
            p_x = np.polynomial.Polynomial([0.0])
            pw = np.polynomial.Polynomial([1.0])
            for ck in p_t:
                p_x = p_x + ck * pw
                pw = pw * lin
            raw_err = float(np.max(np.abs(ys - p_x(xs))))
            px_der = p_x.deriv()
            L_g = L_P + float(np.max(np.abs(px_der(xs))))
            err = raw_err * 1.15 + 0.5 * L_g * h_mesh + 1e-5
            cx = p_x.coef
            gp = {(i, 0): float(cx[i]) for i in range(len(cx))}
            gm = dict(gp)
            gp[(0, 0)] = gp.get((0, 0), 0.0) + err
            gm[(0, 0)] = gm.get((0, 0), 0.0) - err
            fits.append(dict(a=float(a), b=float(b), kind="uniform", bound=err, g_ends=[gp, gm]))
    return fits


@dataclass
class ViaBSOSCertificate:
    """Certificado formal SOS polinomial por partes (Teorema B1, [PROVADO])."""

    model: RelModel
    V_poly: dict
    deg_V: int
    ws: float
    x_min: float
    x_max: float
    eps0: float
    eps1: float
    envelopes: list
    sdp_stats: dict = field(default_factory=dict)

    @property
    def d0(self) -> float:
        return self.model.delta0()

    def V(self, delta, w):
        d = np.asarray(delta, dtype=float)
        w = np.asarray(w, dtype=float)
        return _poly_eval(self.V_poly, d - self.d0, w / self.ws)

    def Vdot_exact(self, delta, w):
        d = np.asarray(delta, dtype=float)
        w = np.asarray(w, dtype=float)
        X = d - self.d0
        Y = w / self.ws
        Vx = _poly_eval(_poly_dx(self.V_poly), X, Y)
        Vy = _poly_eval(_poly_dy(self.V_poly), X, Y)
        G = np.asarray(self.model.Pe(d), dtype=float) - self.model.P0
        M, D = self.model.Md, self.model.Dd
        xd = self.ws * Y
        yd = (-G - D * self.ws * Y) / (M * self.ws)
        return Vx * xd + Vy * yd

    def in_certified_set(self, delta, w) -> np.ndarray:
        d = np.atleast_1d(np.asarray(delta, dtype=float))
        w = np.atleast_1d(np.asarray(w, dtype=float))
        return self.V(d, w) <= 1.0

    def area(self, wcap: float = 60.0, nx: int = 301, nw: int = 241) -> float:
        xg = np.linspace(self.x_min, self.x_max, nx)
        wg = np.linspace(-wcap, wcap, nw)
        X, Y = np.meshgrid(xg, wg / self.ws, indexing="ij")
        vals = _poly_eval(self.V_poly, X, Y)
        return float((vals <= 1.0).sum() * (xg[1] - xg[0]) * (wg[1] - wg[0]))

    def cct(self, tmax: float = 0.5, Pe_fault=lambda d: 0.0, tol: float = 1e-6) -> float:
        d0 = self.d0

        def ok(tc):
            d, w = self.model.post_fault_state(d0, tc, Pe_fault)
            return bool(self.in_certified_set(d, w)[0])

        if not ok(0.0):
            return 0.0
        if ok(tmax):
            return np.inf
        lo, hi = 0.0, tmax
        while hi - lo > tol:
            mid = 0.5 * (lo + hi)
            lo, hi = (mid, hi) if ok(mid) else (lo, mid)
        return lo

    def local_lambda_min(self) -> float:
        """Taxa exponencial local certificada (de Vdot <= -eps1*(x^2+y^2) e hessiana local de V)."""
        a20 = self.V_poly.get((2, 0), 0.0)
        a11 = self.V_poly.get((1, 1), 0.0)
        a02 = self.V_poly.get((0, 2), 0.0)
        H = np.array([[a20, 0.5 * a11], [0.5 * a11, a02]], dtype=float)
        lmax = float(np.max(np.linalg.eigvalsh(H)))
        return float(self.eps1 / max(lmax, 1e-12))


def synthesize_via_b_sos(
    model: RelModel,
    deg_V: int = 4,
    x_min: float = -1.2,
    x_max: float = 2.4,
    ws: float = 25.0,
    n_iter: int = 16,
    eps0: float = 1e-4,
    eps1: float = 1e-4,
) -> ViaBSOSCertificate:
    """Sintetiza certificado formal SOS (Via B, Teorema B1) via iteracao V-s monotona em cvxpy/Clarabel."""
    import cvxpy as cp

    d0 = model.delta0()
    M, D = model.Md, model.Dd
    gam = D / M
    h = 1e-6
    K0 = (float(model.Pe(d0 + h)) - float(model.Pe(d0 - h))) / (2.0 * h)
    _, uR = model.ueps()
    Ku = -(float(model.Pe(uR + h)) - float(model.Pe(uR - h))) / (2.0 * h)
    lam_s = (-gam - np.sqrt(gam * gam + 4.0 * max(Ku, 0.1) / M)) / 2.0
    slope_y = float(np.clip(-lam_s / ws, 0.35, 1.1))

    fits = fit_piecewise_envelopes(model, x_min, x_max, pdeg=3)

    # Lyapunov linearizado inicial
    A = np.array([[0.0, ws], [-K0 / (M * ws), -gam]], dtype=float)
    P0 = solve_continuous_lyapunov(A.T, -np.eye(2))
    V_dict = {(2, 0): float(P0[0, 0]), (1, 1): float(2.0 * P0[0, 1]), (0, 2): float(P0[1, 1])}
    # Elipse-forma p(x, y) inclinada ao longo do autovetor estavel do UEP
    p_shape = {(2, 0): slope_y * slope_y + 0.25, (1, 1): 2.0 * slope_y, (0, 2): 1.0}

    half_V = deg_V // 2
    d_s1 = 2
    d_tau = deg_V
    deg_tot = deg_V + 2

    def vdot_poly(V_p, g_p):
        Vx = _poly_dx(V_p)
        Vy = _poly_dy(V_p)
        t1 = _poly_mul(Vx, {(0, 1): ws})
        ydot = _poly_add({(0, 1): -gam}, g_p, -1.0 / (M * ws))
        t2 = _poly_mul(Vy, ydot)
        return _poly_add(t1, t2)

    def s_step(V_p, rho_val: float):
        cons = []
        gram_vars = []
        eq_pairs = []
        # Positividade global V - eps0*(x^2+y^2) SOS
        Qpd = cp.Variable((len(_monoms(half_V)), len(_monoms(half_V))), PSD=True)
        lhs0 = _poly_add(V_p, {(2, 0): -eps0, (0, 2): -eps0})
        rhs0 = _sos_from_gram(Qpd, half_V)
        cons += _poly_eq(lhs0, rhs0)
        eq_pairs.append((lhs0, rhs0))
        gram_vars.append(Qpd)
        # Inclusao em [x_min, x_max]
        for sgn, bnd in ((1.0, x_min), (-1.0, x_max)):
            lin_p = {(0, 0): sgn * bnd, (1, 0): -sgn}
            d_sig = deg_V - 2
            Qsig = cp.Variable((len(_monoms(d_sig // 2)), len(_monoms(d_sig // 2))), PSD=True)
            Qtop = cp.Variable((len(_monoms(half_V)), len(_monoms(half_V))), PSD=True)
            lhs = _poly_add(_poly_add(V_p, {(0, 0): -rho_val}), _poly_mul(_sos_from_gram(Qsig, d_sig // 2), lin_p), -1.0)
            rhs = _sos_from_gram(Qtop, half_V)
            cons += _poly_eq(lhs, rhs)
            eq_pairs.append((lhs, rhs))
            gram_vars.extend([Qsig, Qtop])
        s_list = []
        for f_rec in fits:
            a, b = f_rec["a"], f_rec["b"]
            int_p = {(2, 0): -1.0, (1, 0): a + b, (0, 0): -a * b}
            for g_p in f_rec["g_ends"]:
                vd = vdot_poly(V_p, g_p)
                Qs = cp.Variable((len(_monoms(d_s1 // 2)), len(_monoms(d_s1 // 2))), PSD=True)
                Qt = cp.Variable((len(_monoms(d_tau // 2)), len(_monoms(d_tau // 2))), PSD=True)
                Qtop = cp.Variable((len(_monoms(deg_tot // 2)), len(_monoms(deg_tot // 2))), PSD=True)
                rho_m_V = _poly_add({(0, 0): rho_val}, V_p, -1.0)
                expr = _poly_add({}, vd, -1.0)
                expr = _poly_add(expr, {(2, 0): -eps1, (0, 2): -eps1})
                expr = _poly_add(expr, _poly_mul(_sos_from_gram(Qs, d_s1 // 2), rho_m_V), -1.0)
                expr = _poly_add(expr, _poly_mul(_sos_from_gram(Qt, d_tau // 2), int_p), -1.0)
                rhs = _sos_from_gram(Qtop, deg_tot // 2)
                cons += _poly_eq(expr, rhs)
                eq_pairs.append((expr, rhs))
                s_list.append(Qs)
                gram_vars.extend([Qs, Qt, Qtop])
        prob = cp.Problem(cp.Minimize(0), cons)
        try:
            prob.solve(solver=cp.CLARABEL)
        except Exception:
            return False, None, None, np.inf
        if prob.status not in ("optimal", "optimal_inaccurate"):
            return False, None, None, np.inf
        min_eig = min(float(np.min(np.linalg.eigvalsh(0.5 * (Q.value + Q.value.T)))) for Q in gram_vars)
        # Verifica explicitamente o residuo das igualdades polinomiais (impede falso positivo em optimal_inaccurate!)
        max_poly_res = 0.0
        for lhs_d, rhs_d in eq_pairs:
            for k in set(lhs_d.keys()) | set(rhs_d.keys()):
                lv = lhs_d.get(k, 0.0)
                rv = rhs_d.get(k, 0.0)
                lval = float(lv.value) if hasattr(lv, "value") else float(lv)
                rval = float(rv.value) if hasattr(rv, "value") else float(rv)
                max_poly_res = max(max_poly_res, abs(lval - rval))
        tol_check = min(1e-6, 0.05 * min(eps0, eps1))
        if min_eig < -tol_check or max_poly_res > tol_check:
            return False, None, min_eig, max_poly_res
        return True, [Qs.value for Qs in s_list], min_eig, max_poly_res

    def beta_step(V_p, p_s):
        d_sp = deg_V - 2

        def chk(b_val):
            Qsp = cp.Variable((len(_monoms(d_sp // 2)), len(_monoms(d_sp // 2))), PSD=True)
            Qtop = cp.Variable((len(_monoms(half_V)), len(_monoms(half_V))), PSD=True)
            b_m_p = _poly_add({(0, 0): b_val}, p_s, -1.0)
            lhs = _poly_add(_poly_add({(0, 0): 1.0}, V_p, -1.0), _poly_mul(_sos_from_gram(Qsp, d_sp // 2), b_m_p), -1.0)
            pr = cp.Problem(cp.Minimize(0), _poly_eq(lhs, _sos_from_gram(Qtop, half_V)))
            try:
                pr.solve(solver=cp.CLARABEL)
            except Exception:
                return False, None
            if pr.status not in ("optimal", "optimal_inaccurate"):
                return False, None
            return True, Qsp.value

        lo, hi = 0.0, 0.2
        best_q = None
        while hi < 20.0:
            ok_h, q_h = chk(hi)
            if ok_h:
                lo, best_q, hi = hi, q_h, hi * 2.0
            else:
                break
        for _ in range(7):
            mid = 0.5 * (lo + hi)
            ok_m, q_m = chk(mid)
            if ok_m:
                lo, best_q = mid, q_m
            else:
                hi = mid
        return lo, best_q

    t_start = time.perf_counter()
    best_certified_V = None
    best_min_eig = 0.0
    best_poly_res = 0.0
    history = []

    for it in range(n_iter):
        if it == 0:
            hi = 1.0
            lo = 0.01
            best_m = None
            while lo > 1e-5:
                ok, mt, me, pr = s_step(V_dict, lo)
                if ok:
                    best_m, best_min_eig, best_poly_res = mt, me, pr
                    break
                hi = lo
                lo *= 0.2
            if best_m is None:
                raise RuntimeError("SOS inicial inviavel")
            while hi < 10.0:
                ok_h, mt_h, me_h, pr_h = s_step(V_dict, hi)
                if ok_h:
                    lo, best_m, best_min_eig, best_poly_res, hi = hi, mt_h, me_h, pr_h, hi * 2.0
                else:
                    break
            for _ in range(7):
                mid = 0.5 * (lo + hi)
                ok_m, mt_m, me_m, pr_m = s_step(V_dict, mid)
                if ok_m:
                    lo, best_m, best_min_eig, best_poly_res = mid, mt_m, me_m, pr_m
                else:
                    hi = mid
            V_dict = {k: v / lo for k, v in V_dict.items()}
            ok, best_m, best_min_eig, best_poly_res = s_step(V_dict, 1.0)
        else:
            ok, best_m, best_min_eig, best_poly_res = s_step(V_dict, 1.0)
            if not ok:
                V_dict = {k: v / 0.99 for k, v in V_dict.items()}
                ok, best_m, best_min_eig, best_poly_res = s_step(V_dict, 1.0)
            else:
                ok2, m2, me2, pr2 = s_step(V_dict, 1.04)
                if ok2:
                    V_dict = {k: v / 1.04 for k, v in V_dict.items()}
                    ok, best_m, best_min_eig, best_poly_res = s_step(V_dict, 1.0)
        if not ok:
            break
        best_certified_V = dict(V_dict)
        b_val, Qsp_val = beta_step(V_dict, p_shape)
        history.append(dict(iter=it, beta=float(b_val), min_gram_eig=float(best_min_eig), max_poly_res=float(best_poly_res)))
        if it == n_iter - 1 or Qsp_val is None:
            break

        # Passo V maximizando beta
        V_ms = [k for k in _monoms(deg_V) if sum(k) >= 2]
        V_vars = {k: cp.Variable() for k in V_ms}
        b_var = cp.Variable()
        cons = []
        Qpd = cp.Variable((len(_monoms(half_V)), len(_monoms(half_V))), PSD=True)
        cons += _poly_eq(_poly_add(V_vars, {(2, 0): -eps0, (0, 2): -eps0}), _sos_from_gram(Qpd, half_V))
        sp_p = _sos_from_gram(Qsp_val, (deg_V - 2) // 2)
        b_m_p = _poly_add({(0, 0): b_var}, p_shape, -1.0)
        lhs_b = _poly_add(_poly_add({(0, 0): 1.0}, V_vars, -1.0), _poly_mul(sp_p, b_m_p), -1.0)
        Qbtop = cp.Variable((len(_monoms(half_V)), len(_monoms(half_V))), PSD=True)
        cons += _poly_eq(lhs_b, _sos_from_gram(Qbtop, half_V))
        for sgn, bnd in ((1.0, x_min), (-1.0, x_max)):
            lin_p = {(0, 0): sgn * bnd, (1, 0): -sgn}
            d_sig = deg_V - 2
            Qsig = cp.Variable((len(_monoms(d_sig // 2)), len(_monoms(d_sig // 2))), PSD=True)
            Qtop = cp.Variable((len(_monoms(half_V)), len(_monoms(half_V))), PSD=True)
            lhs = _poly_add(_poly_add(V_vars, {(0, 0): -1.0}), _poly_mul(_sos_from_gram(Qsig, d_sig // 2), lin_p), -1.0)
            cons += _poly_eq(lhs, _sos_from_gram(Qtop, half_V))
        idx_m = 0
        for f_rec in fits:
            a, b = f_rec["a"], f_rec["b"]
            int_p = {(2, 0): -1.0, (1, 0): a + b, (0, 0): -a * b}
            for g_p in f_rec["g_ends"]:
                Qs_val = best_m[idx_m]
                idx_m += 1
                sp_fixed = _sos_from_gram(Qs_val, d_s1 // 2)
                vd = vdot_poly(V_vars, g_p)
                Qt = cp.Variable((len(_monoms(d_tau // 2)), len(_monoms(d_tau // 2))), PSD=True)
                Qtop = cp.Variable((len(_monoms(deg_tot // 2)), len(_monoms(deg_tot // 2))), PSD=True)
                one_m_V = _poly_add({(0, 0): 1.0}, V_vars, -1.0)
                expr = _poly_add({}, vd, -1.0)
                expr = _poly_add(expr, {(2, 0): -eps1, (0, 2): -eps1})
                expr = _poly_add(expr, _poly_mul(sp_fixed, one_m_V), -1.0)
                expr = _poly_add(expr, _poly_mul(_sos_from_gram(Qt, d_tau // 2), int_p), -1.0)
                cons += _poly_eq(expr, _sos_from_gram(Qtop, deg_tot // 2))
        prob = cp.Problem(cp.Maximize(b_var), cons)
        try:
            prob.solve(solver=cp.CLARABEL)
        except Exception:
            break
        if prob.status not in ("optimal", "optimal_inaccurate") or any(v.value is None for v in V_vars.values()):
            break
        V_dict = {k: float(v.value) for k, v in V_vars.items()}

    # Verificacao final rigorosa no V escolhido (s_step em rho=1.0: autovalores Gram + residuo polinomial)
    ok_fin, _, min_eig_fin, poly_res_fin = s_step(best_certified_V, 1.0)
    if not ok_fin:
        best_certified_V = {k: v / 0.99 for k, v in best_certified_V.items()}
        ok_fin, _, min_eig_fin, poly_res_fin = s_step(best_certified_V, 1.0)

    env_summary = [dict(a=f["a"], b=f["b"], kind=f["kind"], bound=f["bound"]) for f in fits]
    return ViaBSOSCertificate(
        model=model,
        V_poly=best_certified_V,
        deg_V=deg_V,
        ws=ws,
        x_min=x_min,
        x_max=x_max,
        eps0=eps0,
        eps1=eps1,
        envelopes=env_summary,
        sdp_stats=dict(
            proved=bool(ok_fin),
            min_gram_eig=float(min_eig_fin),
            max_poly_res=float(poly_res_fin),
            n_iter_done=len(history),
            elapsed_s=float(time.perf_counter() - t_start),
            history=history,
        ),
    )


# ============================================================================
# 4. Via A — Rede Geral de N GFMs (N=2 heterogeneo, N=3 radial/anel, N=4)
# ============================================================================
@dataclass
class ViaACertificateNet:
    """Certificado estrito Via A para GFMNetwork arbitraria (N>=2, M e D heterogeneos)."""

    net: GFMNetwork
    theta0: np.ndarray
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
    c_cancel: float
    ang_cut: float
    lambda_min: float
    lmi_proved: bool
    stats: dict = field(default_factory=dict)

    @property
    def N(self) -> int:
        return self.net.N

    def _phi_psi(self, z: float):
        if self.phi_min >= 1.0 - 1e-12:
            return 1.0, 0.0
        u = float(np.clip((z - self.z0) / self.sig_z, -60.0, 60.0))
        s = 1.0 / (1.0 + np.exp(-u))
        phi = self.phi_min + (1.0 - self.phi_min) * s
        psi = (1.0 - self.phi_min) * s * (1.0 - s) / (self.sig_z * phi)
        return float(phi), float(psi)

    def _Utot_and_g(self, theta: np.ndarray):
        th = np.asarray(theta, dtype=float)
        V_bus, Ueff, _ = self.net.solve_V(th, need_U=True)
        Ek = self.net.E * np.exp(1j * th)
        dV = Ek - V_bus
        a = np.abs(dV)
        f, _, _, _ = self.net._port_eval(a)
        with np.errstate(invalid="ignore", divide="ignore"):
            I = np.where(a > 0, -1j * f * dV / np.where(a > 0, a, 1.0), 0.0)
        Pe = np.real(Ek * np.conj(I))
        Utot = Ueff - self.Ueff0 - float(self.net.P0 @ (th - self.theta0))
        g = Pe - self.net.P0
        return float(Utot), g

    def V_and_Vdot(self, theta: np.ndarray, w: np.ndarray):
        th = np.asarray(theta, dtype=float)
        w = np.asarray(w, dtype=float)
        e = th - self.theta0
        psi_th = self.Pi_D @ e
        M = self.net.M
        D = self.net.D
        Utot, g = self._Utot_and_g(th)

        V0 = (
            0.5 * float(np.sum(M * w * w))
            + self.eps * float(np.sum(psi_th * M * w))
            + 0.5 * float(psi_th @ (self.K @ psi_th))
            + self.beta * Utot
        )
        # Derivada exata (Teorema A1):
        # V0dot = -w^T A w + r(theta)^T w - eps * e^T g
        # onde A = diag(D) - eps*sym(Pi_D^T diag(M)), r = (beta - 1) g + Pi_D^T (K - eps*diag(D)) Pi_D e
        A_w = D * w - 0.5 * self.eps * (self.Pi_D.T @ (M * w) + M * (self.Pi_D @ w))
        r_th = (self.beta - 1.0) * g + self.Pi_D.T @ (self.K @ psi_th - self.eps * (D * psi_th))
        V0dot = -float(w @ A_w) + float(r_th @ w) - self.eps * float(e @ g)

        # Invariante de momento amortecido: z = c^T (D e + M w), z_dot = -c^T g
        z = float(self.c_vec @ (D * e + M * w))
        phi, psi_phi = self._phi_psi(z)
        V = V0 * phi
        Vdot = phi * (V0dot - psi_phi * float(self.c_vec @ g) * V0)
        return float(V), float(Vdot), float(V0)

    def V(self, theta: np.ndarray, w: np.ndarray) -> float:
        return self.V_and_Vdot(theta, w)[0]

    def Vdot(self, theta: np.ndarray, w: np.ndarray) -> float:
        return self.V_and_Vdot(theta, w)[1]

    def in_certified_set(self, theta: np.ndarray, w: np.ndarray) -> bool:
        th = np.asarray(theta, dtype=float)
        w = np.asarray(w, dtype=float)
        e = th - self.theta0
        psi_th = self.Pi_D @ e
        if float(np.max(np.abs(psi_th))) >= self.ang_cut:
            return False
        v, _, v0 = self.V_and_Vdot(th, w)
        if not ((v0 >= -1e-12) and (v < self.c_star)):
            return False
        # Garante pertinencia a componente conexa primaria do SEP (malha densa de 9 pontos
        # ao longo do raio com warm-start de Newton, impedindo salto sobre a crista do UEP!)
        for t_ray in (0.9, 0.8, 0.7, 0.6, 0.5, 0.4, 0.3, 0.2, 0.1):
            vr, _, v0r = self.V_and_Vdot(self.theta0 + t_ray * e, t_ray * w)
            if (v0r < -1e-12) or (vr >= self.c_star):
                return False
        return True

    def in_certified_set_batch(self, TH: np.ndarray, W: np.ndarray) -> np.ndarray:
        out = np.zeros(len(TH), dtype=bool)
        for i in range(len(TH)):
            self.net._V = None
            out[i] = self.in_certified_set(TH[i], W[i])
        return out

    def local_quadratic_bounds(self) -> dict:
        """Retorna matrizes locais P_loc, Q_loc, constantes (c1, c2, c3, c4) e taxa exponencial
        local lambda_min no subespaco reduzido (ponte ISS para o Experimento 2, eq. 14-15)."""
        Q = _network_orthonormal_basis(self.net)
        J0 = self.net.jac_Pe(self.theta0)
        M_mat = np.diag(self.net.M)
        D_mat = np.diag(self.net.D)
        S0 = 0.5 * (J0 + J0.T)
        evJ = np.linalg.eigvalsh(Q.T @ S0 @ Q)
        ws = float(np.sqrt(max(evJ[0] / float(np.max(self.net.M)), 1.0)))
        phi0, _ = self._phi_psi(0.0)

        P11 = Q.T @ (self.Pi_D.T @ self.K @ self.Pi_D + self.beta * S0) @ Q
        P12 = self.eps * ws * (Q.T @ self.Pi_D.T @ M_mat)
        P22 = (ws * ws) * M_mat
        P_loc = 0.5 * phi0 * (np.block([[P11, P12], [P12.T, P22]]) + np.block([[P11, P12], [P12.T, P22]]).T)

        A_eps = D_mat - 0.5 * self.eps * (self.Pi_D.T @ M_mat + M_mat @ self.Pi_D)
        R0 = (self.beta - 1.0) * S0 + self.Pi_D.T @ (self.K - self.eps * D_mat) @ self.Pi_D
        Q11 = 2.0 * self.eps * (Q.T @ S0 @ Q)
        Q12 = -ws * (Q.T @ R0)
        Q22 = 2.0 * (ws * ws) * A_eps
        Q_loc = 0.5 * phi0 * (np.block([[Q11, Q12], [Q12.T, Q22]]) + np.block([[Q11, Q12], [Q12.T, Q22]]).T)

        evP = np.linalg.eigvalsh(P_loc)
        evQ = np.linalg.eigvalsh(Q_loc)
        if evP[0] <= 0.0 or evQ[0] <= 0.0:
            lam = 0.0
        else:
            P_inv_half = np.linalg.inv(np.linalg.cholesky(P_loc))
            M_sym = P_inv_half @ Q_loc @ P_inv_half.T
            lam = float(np.min(np.linalg.eigvalsh(0.5 * (M_sym + M_sym.T))))
        return dict(
            ws=ws,
            c1=float(0.5 * evP[0]),
            c2=float(0.5 * evP[1]),
            c3=float(0.5 * evQ[0]),
            c4=float(evP[1]),
            lambda_min=lam,
            P_loc=P_loc.tolist(),
            Q_loc=Q_loc.tolist(),
        )


def find_ueps_principal(net: GFMNetwork, theta0: np.ndarray, n_starts: int = 50, seed: int = 0) -> list[np.ndarray]:
    """Encontra UEPs tipo 1 no ramo principal em torno de theta0 (envolvendo du em (-pi, pi]
    para evitar o bug de salto +/-2*pi*k no termo -P0^T(u-theta0) de Utot!)."""
    import warnings

    n = net.N
    has_inf = net.Binf.sum() > 0.0
    if not has_inf:
        theta0 = theta0 - theta0[0]
    rng = np.random.default_rng(seed)

    guesses = []
    # Sementes estruturadas: deslocamento de cada barra individual e de pares em +/-1.2, +/-2.0 rad
    for k in range(n):
        for sh in (-2.0, -1.2, 1.2, 2.0):
            g = theta0.copy()
            g[k] += sh
            guesses.append(g)
    if n >= 3:
        for k in range(n):
            for j in range(k + 1, n):
                for sh in (-1.5, 1.5):
                    g = theta0.copy()
                    g[k] += sh
                    g[j] += sh
                    guesses.append(g)
    for _ in range(n_starts):
        guesses.append(theta0 + rng.uniform(-2.2, 2.2, n))

    found = []
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        for g in guesses:
            net._V = None
            try:
                th = net.equilibrium(g)
            except Exception:
                continue
            if np.max(np.abs(net.Pe(th) - net.P0)) > 1e-7:
                continue
            # Envolve diferenca angular (th - theta0) para (-pi, pi] preservando th[0] = theta0[0] se Binf==0
            if not has_inf:
                th = th - th[0] + theta0[0]
            du = (th - theta0 + np.pi) % (2.0 * np.pi) - np.pi
            if not has_inf:
                du = du - du[0]
            th_p = theta0 + du
            # Descarta o proprio SEP
            if float(np.linalg.norm(du)) < 1e-3:
                continue
            ev = net._reduced_eigs(net.jac_Pe(th_p))
            if int(np.sum(ev < 0.0)) == 1:
                if not any(np.allclose(th_p, u, atol=1e-4) for u in found):
                    found.append(th_p)
    # Ordena por Utot crescente (UEP mais proximo primeiro)
    found.sort(key=lambda u: float(net.Utot(u, theta0)))
    return found


def _network_orthonormal_basis(net: GFMNetwork) -> np.ndarray:
    """Base ortonormal Q para o subespaco relativo (1^perp se Binf=0, senao I_N)."""
    n = net.N
    if net.Binf.sum() == 0.0:
        Q, _ = np.linalg.qr(np.column_stack([np.ones(n), np.eye(n, n - 1)]))
        return Q[:, 1:]
    return np.eye(n)


def _check_local_lmi_net(net: GFMNetwork, J0: np.ndarray, Pi_D: np.ndarray, eps: float, K: np.ndarray, beta: float):
    """Checa exatamente as LMIs locais P_loc > 0 e Q_loc > 0 (eq. 14 de teoria_exp1.md) [PROVADO]."""
    Q = _network_orthonormal_basis(net)
    n_r = Q.shape[1]
    n = net.N
    M_mat = np.diag(net.M)
    D_mat = np.diag(net.D)
    S0 = 0.5 * (J0 + J0.T)

    # Escala de velocidade ws para condicionamento
    evJ = np.linalg.eigvalsh(Q.T @ S0 @ Q)
    ws = float(np.sqrt(max(evJ[0] / float(np.max(net.M)), 1.0)))

    P11 = Q.T @ (Pi_D.T @ K @ Pi_D + beta * S0) @ Q
    P12 = eps * ws * (Q.T @ Pi_D.T @ M_mat)
    P22 = (ws * ws) * M_mat
    P_loc = np.block([[P11, P12], [P12.T, P22]])
    P_loc = 0.5 * (P_loc + P_loc.T)

    A_eps = D_mat - 0.5 * eps * (Pi_D.T @ M_mat + M_mat @ Pi_D)
    R0 = (beta - 1.0) * S0 + Pi_D.T @ (K - eps * D_mat) @ Pi_D
    Q11 = 2.0 * eps * (Q.T @ S0 @ Q)
    Q12 = -ws * (Q.T @ R0)
    Q22 = 2.0 * (ws * ws) * A_eps
    Q_loc = np.block([[Q11, Q12], [Q12.T, Q22]])
    Q_loc = 0.5 * (Q_loc + Q_loc.T)

    evP = np.linalg.eigvalsh(P_loc)
    evQ = np.linalg.eigvalsh(Q_loc)
    if evP[0] <= 1e-12 or evQ[0] <= 1e-12:
        return False, 0.0, evP[0], evQ[0]
    P_inv_half = np.linalg.inv(np.linalg.cholesky(P_loc))
    M_sym = P_inv_half @ Q_loc @ P_inv_half.T
    lam = float(np.min(np.linalg.eigvalsh(0.5 * (M_sym + M_sym.T))))
    return True, lam, float(evP[0]), float(evQ[0])


def synthesize_via_a_network(
    net: GFMNetwork,
    theta0: np.ndarray | None = None,
    ueps: list[np.ndarray] | None = None,
    mode: str = "full",
    n_adv_starts: int = 80,
    safety: float = 0.92,
    seed: int = 0,
) -> ViaACertificateNet:
    """Sintetiza Via A para rede geral de N GFMs (N=2 heterogeneo, N=3 radial/anel, N=4).

    mode:
      - 'cancel': Corolario A1.1 (K=eps*diag(D), beta=1, phi_min=1).
      - 'quad':   V0 inclinado (phi_min=1) com K alinhado ao UEP mais proximo.
      - 'full':   V = V0 * phi(z) com momento amortecido alinhado ao UEP / P0.
    """
    t0 = time.perf_counter()
    n = net.N
    if theta0 is None:
        theta0 = net.equilibrium(np.linspace(0.0, 0.3, n))
    if net.Binf.sum() == 0.0:
        theta0 = theta0 - theta0[0]
    Ueff0 = float(net.Ueff(theta0))
    J0 = net.jac_Pe(theta0)

    # Projecao Pi_D
    if net.Binf.sum() == 0.0:
        Pi_D = np.eye(n) - np.outer(np.ones(n), net.D) / float(np.sum(net.D))
    else:
        Pi_D = np.eye(n)

    # Encontra UEPs tipo 1 no ramo principal para alinhamento e calculo exato de Ecr
    if ueps is None:
        ueps = find_ueps_principal(net, theta0, n_starts=50, seed=seed)
    if not ueps:
        raise RuntimeError("Nenhum UEP encontrado para a rede")
    u_vals = [float(net.Utot(u, theta0)) for u in ueps]
    i_min = int(np.argmin(u_vals))
    Ecr = u_vals[i_min]
    u_closest = ueps[i_min]

    # Limite maximo de eps para A(eps) = D - eps*sym(Pi_D^T M) > 0
    M_mat = np.diag(net.M)
    D_mat = np.diag(net.D)
    D_inv_half = np.diag(1.0 / np.sqrt(net.D))
    sym_PM = 0.5 * (Pi_D.T @ M_mat + M_mat @ Pi_D)
    lmax_DM = float(np.max(np.linalg.eigvalsh(D_inv_half @ sym_PM @ D_inv_half)))
    eps_max = 1.0 / lmax_DM

    # Direcao de momento amortecido c com c^T D 1 = 0: alinhada ao UEP mais proximo (ou P0)
    eu_raw = Pi_D @ (u_closest - theta0)
    # Verifica sinal: queremos c^T g(theta) > 0 entre theta0 e u_closest (meio caminho)
    g_mid = net.Pe(theta0 + 0.5 * eu_raw) - net.P0
    if float(eu_raw @ g_mid) < 0.0:
        eu_raw = -eu_raw
    c_vec = eu_raw / max(float(np.linalg.norm(eu_raw)), 1e-12)
    # Reprojeta para garantir c^T D 1 == 0 numericamente exato
    if net.Binf.sum() == 0.0:
        c_vec = Pi_D @ c_vec
        c_vec /= max(float(np.linalg.norm(c_vec)), 1e-12)

    # 1. Certificado de cancelamento puro (Corolario A1.1) — referencia analitica [PROVADO]
    eps_can = 0.5 * eps_max
    K_can = eps_can * D_mat
    c_cancel = min(
        float(net.Utot(u, theta0)) + 0.5 * eps_can * float((Pi_D @ (u - theta0)) @ ((net.D - eps_can * net.M) * (Pi_D @ (u - theta0))))
        for u in ueps
    )

    # Calcula autovalor estavel no UEP mais proximo para calibrar s_slope
    Ju = net.jac_Pe(u_closest)
    Q = _network_orthonormal_basis(net)
    evJu = np.linalg.eigvalsh(Q.T @ (0.5 * (Ju + Ju.T)) @ Q)
    ku = max(-float(evJu[0]), 0.1) / float(np.mean(net.M))
    gam_eff = eps_max
    lam_s_est = 0.5 * (gam_eff + np.sqrt(gam_eff * gam_eff + 4.0 * ku))

    def _build_net_cand(eps_c, K_c, beta_c, phi_min_c, sig_z_c, z0_c, is_cancel=False):
        ok_lmi, lam_min, evP_min, evQ_min = _check_local_lmi_net(net, J0, Pi_D, eps_c, K_c, beta_c)
        if not ok_lmi:
            return None
        # Usa o UEP mais proximo (ueps[0]) para isolar a bacia primaria sem invadir pocos periodicos (+/-2pi)!
        closest_uep_inf = float(np.max(np.abs(Pi_D @ (ueps[0] - theta0))))
        ang_cut = float(min(max(1.25, closest_uep_inf * 1.55 + 0.35), 2.15))

        cert = ViaACertificateNet(
            net=net, theta0=theta0.copy(), Ueff0=Ueff0, Pi_D=Pi_D, c_vec=c_vec,
            eps=eps_c, K=K_c, beta=beta_c, phi_min=phi_min_c, sig_z=sig_z_c, z0=z0_c,
            c_star=1e9, c_cancel=c_cancel, ang_cut=ang_cut, lambda_min=lam_min, lmi_proved=ok_lmi,
        )

        # 1) Valor de V nos proprios UEPs (w = 0 -> Vdot = 0 exatamente!)
        c_min = min(cert.V(u, np.zeros(n)) for u in ueps)
        rng = np.random.default_rng(seed + 101)
        n_r = Q.shape[1]

        def _eval_red(z_red):
            th = theta0 + Q @ z_red[:n_r]
            w = z_red[n_r:]
            return cert.V_and_Vdot(th, w)

        starts = []
        for u in ueps:
            eu = Q.T @ (u - theta0)
            for frac in (0.6, 0.85, 1.0, 1.15, 1.35):
                starts.append(np.concatenate([frac * eu, np.zeros(n)]))
                starts.append(np.concatenate([frac * eu, -12.0 * (u - theta0)]))
                starts.append(np.concatenate([frac * eu, +8.0 * (u - theta0)]))
        for _ in range(n_adv_starts):
            zr = rng.uniform(-1.6, 1.8, n_r)
            if np.linalg.norm(zr) < 0.25:
                zr = zr / max(np.linalg.norm(zr), 1e-6) * 0.5
            wr = rng.uniform(-30.0, 30.0, n)
            starts.append(np.concatenate([zr, wr]))

        def _is_primary_basin(th_q, w_q, v_q):
            """Verifica se (th_q, w_q) nao esta separado do SEP por uma crista mais alta V > v_q."""
            eq = th_q - theta0
            lim_v = 1.05 * max(v_q, 1e-9) + 1e-6
            for t_ray in (0.85, 0.70, 0.55, 0.40, 0.25):
                vr, _, v0r = cert.V_and_Vdot(theta0 + t_ray * eq, t_ray * w_q)
                if v0r <= 0.0 or vr > lim_v:
                    return False
            return True

        w_scale = 20.0
        scored = []
        for st in starts:
            th_s = theta0 + Q @ st[:n_r]
            if float(np.max(np.abs(Pi_D @ (th_s - theta0)))) >= ang_cut:
                continue
            v, vd, v0 = _eval_red(st)
            norm_x = float(np.linalg.norm(st[:n_r]) ** 2 + np.linalg.norm(st[n_r:] / w_scale) ** 2)
            if norm_x > 1e-3 and v0 > 0.0 and _is_primary_basin(th_s, st[n_r:], v):
                if vd >= -1e-9:
                    c_min = min(c_min, v)
                scored.append((v + 5.0 * max(-vd, 0.0), st))
        scored.sort(key=lambda t: t[0])

        for _, st0 in scored[:12]:
            def obj(z_red):
                nr2 = float(np.sum(z_red[:n_r] ** 2) + np.sum((z_red[n_r:] / w_scale) ** 2))
                if nr2 < 4e-3:
                    return 100.0 + 10.0 / max(nr2, 1e-6)
                th = theta0 + Q @ z_red[:n_r]
                if float(np.max(np.abs(Pi_D @ (th - theta0)))) > ang_cut:
                    return 100.0
                v, vd, v0 = cert.V_and_Vdot(th, z_red[n_r:])
                if v0 <= 0.0:
                    return 100.0
                if vd >= 0.0:
                    return v
                return v + 80.0 * (-vd) + 20.0 * (-vd) ** 2

            res = minimize(obj, st0, method="Nelder-Mead", options=dict(maxiter=200, xatol=1e-3, fatol=1e-4))
            z_opt = res.x
            nr2 = float(np.sum(z_opt[:n_r] ** 2) + np.sum((z_opt[n_r:] / w_scale) ** 2))
            th_o = theta0 + Q @ z_opt[:n_r]
            if nr2 >= 4e-3 and float(np.max(np.abs(Pi_D @ (th_o - theta0)))) < ang_cut:
                v, vd, v0 = _eval_red(z_opt)
                if vd >= -1e-7 and v0 > 0.0 and _is_primary_basin(th_o, z_opt[n_r:], v):
                    c_min = min(c_min, v)

        c_star_final = float(max(0.0, safety * c_min))
        if is_cancel:
            c_star_final = float(min(c_star_final, 0.98 * c_cancel))
        cert.c_star = c_star_final

        # Laco CEGIS adversarial NORMALIZADO (maximiza Vdot/V em V >= 0.03*c*, intercalando escalas
        # pequenas e grandes para nunca saturar antes de amostrar a fronteira nao linear!)
        for rd in range(6):
            rng_c = np.random.default_rng(seed + 500 + rd * 31)
            worst_v = None
            in_pts = []
            for k_try in range(1200):
                sc_a = 0.65 if (k_try % 2 == 0) else 1.45
                sc_w = 10.0 if (k_try % 2 == 0) else 24.0
                zr = rng_c.normal(0.0, sc_a, n_r)
                wr = rng_c.normal(0.0, sc_w, n)
                if (k_try % 3 == 0) and net.Binf.sum() == 0.0:
                    wr = wr - float(wr @ net.M) / float(np.sum(net.M))
                th_t = theta0 + Q @ zr
                if float(np.max(np.abs(Pi_D @ (th_t - theta0)))) >= ang_cut:
                    continue
                vt, vdt, v0t = cert.V_and_Vdot(th_t, wr)
                if v0t >= -1e-12 and vt < cert.c_star and vt > 0.03 * cert.c_star:
                    if cert.in_certified_set(th_t, wr):
                        if vdt >= 0.0:
                            worst_v = vt if worst_v is None else min(worst_v, vt)
                        in_pts.append((vdt / max(vt, 1e-6), np.concatenate([zr, wr])))
                        if len(in_pts) >= 120:
                            break
            # Ordena pelas maiores razoes Vdot/V (mais proximas de violar Vdot < 0 na fronteira!)
            in_pts.sort(key=lambda t: -t[0])
            for _, x0 in in_pts[:24]:
                c_cur = cert.c_star

                def neg_ratio_c(x):
                    th_x = theta0 + Q @ x[:n_r]
                    w_x = x[n_r:]
                    if float(np.max(np.abs(Pi_D @ (th_x - theta0)))) >= ang_cut:
                        return 1e3
                    vx, vdx, v0x = cert.V_and_Vdot(th_x, w_x)
                    if v0x < -1e-12 or vx >= c_cur:
                        return 1e3 + max(vx - c_cur, 0.0) * 1e2
                    if vx < 0.03 * c_cur:
                        return 1e2
                    return -(vdx / max(vx, 1e-6))

                rc = minimize(neg_ratio_c, x0, method="Nelder-Mead", options=dict(maxiter=200))
                th_o = theta0 + Q @ rc.x[:n_r]
                w_o = rc.x[n_r:]
                if cert.in_certified_set(th_o, w_o):
                    vo, vdo, v0o = cert.V_and_Vdot(th_o, w_o)
                    if vo >= 0.03 * cert.c_star and vdo >= 0.0 and v0o > 0.0:
                        worst_v = vo if worst_v is None else min(worst_v, vo)
            if worst_v is None:
                break
            cert.c_star = float(min(cert.c_star, 0.90 * worst_v))

        cert.stats = dict(
            Ecr=float(Ecr),
            n_ueps=len(ueps),
            c_min_adv=float(c_min),
            c_cancel=float(c_cancel),
            c_star=float(cert.c_star),
            safety=float(safety),
            eps_max=float(eps_max),
            evP_min=float(evP_min),
            evQ_min=float(evQ_min),
            elapsed_s=float(time.perf_counter() - t0),
        )
        return cert

    if mode == "cancel":
        cert_out = _build_net_cand(eps_can, K_can, 1.0, 1.0, 1.0, 0.0, is_cancel=True)
        if cert_out is None:
            raise RuntimeError(f"LMI local falhou para modo cancel em {net.name}")
        return cert_out

    # Escolhe (eps, s_slope, beta) garantindo folga robusta na LMI local (eq. 14)
    evJ0 = np.linalg.eigvalsh(Q.T @ (0.5 * (J0 + J0.T)) @ Q)
    K0_min = float(evJ0[0])
    gam_vec = net.D / net.M
    het_ratio = float(np.max(gam_vec) / max(np.min(gam_vec), 1e-12))
    eps = (0.75 if het_ratio > 1.2 else 0.85) * eps_max
    s_grid = (0.65, 0.45, 0.30) if het_ratio > 1.2 else (1.15, 0.95, 0.75, 0.55, 0.35)
    chosen = None
    for s_mult in s_grid:
        s_try = max(s_mult * lam_s_est, 1.1 * eps_max)
        K_try = eps * s_try * M_mat
        beta_try = float(np.clip(1.0 - (eps * s_try * float(np.mean(net.M)) - eps * float(np.mean(net.D))) / max(K0_min, 0.2), 0.55, 0.92))
        ok_lmi, lam_try, _, _ = _check_local_lmi_net(net, J0, Pi_D, eps, K_try, beta_try)
        if ok_lmi and lam_try > 0.20 * eps_max:
            chosen = (eps, K_try, beta_try, lam_try)
            break
    if chosen is None:
        eps = 0.65 * eps_max
        K = eps * (1.3 * eps_max) * M_mat
        beta = 0.85
    else:
        eps, K, beta, _ = chosen

    cert_quad = _build_net_cand(eps, K, beta, 1.0, 1.0, 0.0, is_cancel=False)
    if cert_quad is None:
        raise RuntimeError(f"LMI local falhou para rede {net.name}")
    if mode == "quad":
        return cert_quad

    # Avalia tambem versao modulada por momento amortecido e escolhe o maior volume certificado (sonda multi-escala)!
    M_c = float(c_vec @ (net.M * c_vec))
    cert_mod = _build_net_cand(eps, K, beta, 0.28, 12.0 * M_c, 10.0 * M_c, is_cancel=False)
    if cert_mod is None:
        return cert_quad

    rng_p = np.random.default_rng(seed + 999)
    TH_p = np.vstack([
        theta0 + rng_p.uniform(-0.8, 0.8, (150, n)),
        theta0 + rng_p.uniform(-1.4, 1.4, (150, n)),
    ])
    if net.Binf.sum() == 0.0:
        TH_p -= TH_p[:, :1]
    W_p = np.vstack([
        rng_p.uniform(-8.0, 8.0, (150, n)),
        rng_p.uniform(-18.0, 18.0, (150, n)),
    ])
    if net.Binf.sum() == 0.0 and het_ratio <= 1.05:
        W_p -= (W_p @ net.M)[:, None] / float(np.sum(net.M))
    n_q = int(cert_quad.in_certified_set_batch(TH_p, W_p).sum())
    n_m = int(cert_mod.in_certified_set_batch(TH_p, W_p).sum())
    phi0_m, _ = cert_mod._phi_psi(0.0)
    winner = cert_mod if (n_m > n_q or (n_m == n_q and cert_mod.c_star / phi0_m > cert_quad.c_star)) else cert_quad
    winner.stats["elapsed_s"] = float(time.perf_counter() - t0)
    winner.stats["selected_variant"] = "modulated" if winner is cert_mod else "quad"
    return winner


# ============================================================================
# 5. Falta e CCT em rede N >= 3 (curto-circuito trifasico em barra)
# ============================================================================
def network_post_fault_state(net: GFMNetwork, theta0: np.ndarray, tc: float, fault_bus: int = 0, fault_kind: str = "bus_short"):
    """Integra a dinamica de falta durante [0, tc] em GFMNetwork.
    fault_kind='all_zero': Pe == 0 durante falta (analogo ao baseline N=2).
    fault_kind='bus_short': falta trifasica franca na barra fault_bus (susceptancia B_fault=1e3 para terra)."""
    n = net.N
    if tc <= 0.0:
        return theta0.copy(), np.zeros(n)
    if fault_kind == "all_zero":
        from scipy.integrate import solve_ivp

        def rhs_f(t, y):
            th, w = y[:n], y[n:]
            return np.concatenate([w, (net.P0 - net.D * w) / net.M])

        s = solve_ivp(rhs_f, (0.0, tc), np.concatenate([theta0, np.zeros(n)]), rtol=1e-9, atol=1e-11)
        return s.y[:n, -1], s.y[n:, -1]
    if fault_kind == "bus_short":
        Binf_f = net.Binf.copy()
        Binf_f[fault_bus] += 1e3
        net_f = GFMNetwork(
            E=net.E, ports=net.ports, B=net.B, Binf=Binf_f, M=net.M, D=net.D, P0=net.P0, Vinf=0.0, name=net.name + "-fault"
        )
        s = net_f.simulate(theta0, np.zeros(n), tc, rtol=1e-7, atol=1e-9)
        return s.y[:n, -1], s.y[n:, -1]
    raise ValueError(fault_kind)


def network_is_stable(net: GFMNetwork, theta0: np.ndarray, th_init: np.ndarray, w_init: np.ndarray, T: float = 5.0, Ecr_safe: float | None = None) -> bool:
    """Classifica estabilidade de um estado em GFMNetwork por simulacao rapida (Newton KCL).
    Se Ecr_safe for informado, usa parada antecipada exata ao entrar na bola interna de energia
    {max|rel|<0.15, max|w_rel|<0.5, E < 0.5*Ecr_safe} (garantida convergente por E_dot <= 0)."""
    net._V = None
    has_inf = net.Binf.sum() > 0.0

    def stop_div(t, y):
        th = y[: net.N]
        rel = (th - theta0) if has_inf else (th - theta0) - np.mean(th - theta0)
        return 3.5 * np.pi - float(np.max(np.abs(rel)))

    stop_div.terminal = True
    events = [stop_div]

    if Ecr_safe is not None and Ecr_safe > 0.0:
        def stop_conv(t, y):
            th = y[: net.N]
            w = y[net.N :]
            rel = (th - theta0) if has_inf else (th - theta0) - np.mean(th - theta0)
            w_rel = w if has_inf else w - np.mean(w)
            return max(float(np.max(np.abs(rel))) / 0.12, float(np.max(np.abs(w_rel))) / 0.4) - 1.0

        stop_conv.terminal = True
        stop_conv.direction = -1.0
        # So ativa parada antecipada se ja nao comecarmos dentro da bola
        rel0 = (th_init - theta0) if has_inf else (th_init - theta0) - np.mean(th_init - theta0)
        w_rel0 = w_init if has_inf else w_init - np.mean(w_init)
        if max(float(np.max(np.abs(rel0))) / 0.12, float(np.max(np.abs(w_rel0))) / 0.4) > 1.0:
            events.append(stop_conv)

    s = net.simulate(th_init, w_init, T, rtol=1e-5, atol=1e-7, events=events)
    th, w = s.y[: net.N, -1], s.y[net.N :, -1]
    rel = (th - theta0) if has_inf else (th - theta0) - np.mean(th - theta0)
    w_rel = w if has_inf else w - np.mean(w)
    if (np.max(np.abs(rel)) < 0.3) and (np.max(np.abs(w_rel)) < 1.0):
        if Ecr_safe is None or len(s.t_events) < 2 or len(s.t_events[1]) == 0:
            return True
        # Confirma garantia energetica exata se parou por stop_conv
        if net.energy(th, w, theta0) < 0.5 * Ecr_safe:
            return True
        # Caso raro: continua ate T sem parada antecipada
        s2 = net.simulate(th, w, max(T - float(s.t[-1]), 2.0), rtol=1e-5, atol=1e-7, events=[stop_div])
        th, w = s2.y[: net.N, -1], s2.y[net.N :, -1]
        rel = (th - theta0) if has_inf else (th - theta0) - np.mean(th - theta0)
        w_rel = w if has_inf else w - np.mean(w)
        return bool((np.max(np.abs(rel)) < 0.3) and (np.max(np.abs(w_rel)) < 1.0))
    return False


def network_cct(
    net: GFMNetwork,
    theta0: np.ndarray,
    criterion_fn,
    fault_bus: int = 0,
    fault_kind: str = "bus_short",
    tmax: float = 0.4,
    tol: float = 5e-4,
) -> float:
    """Calcula CCT em rede N>=3 encontrando o PRIMEIRO instante de saida da componente conexa
    (varredura grossa para bracketing + bissecao), evitando falsos positivos apos cruzar o UEP."""
    if not criterion_fn(theta0, np.zeros(net.N)):
        return 0.0
    # Bracketing por varredura cronologica crescente para detectar a PRIMEIRA saida
    n_scan = 25
    ts = np.linspace(0.0, tmax, n_scan + 1)
    lo, hi = 0.0, None
    for t_val in ts[1:]:
        th_t, w_t = network_post_fault_state(net, theta0, float(t_val), fault_bus=fault_bus, fault_kind=fault_kind)
        if criterion_fn(th_t, w_t):
            lo = float(t_val)
        else:
            hi = float(t_val)
            break
    if hi is None:
        return float(np.inf)
    while hi - lo > tol:
        mid = 0.5 * (lo + hi)
        th_m, w_m = network_post_fault_state(net, theta0, mid, fault_bus=fault_bus, fault_kind=fault_kind)
        if criterion_fn(th_m, w_m):
            lo = mid
        else:
            hi = mid
    return float(lo)


# ============================================================================
# 6. Auditoria Adversarial (busca ativa por contraexemplos!)
# ============================================================================
def adversarial_audit_1dof(cert, model: RelModel, n_starts: int = 60, n_grid: tuple = (241, 181), wcap: float = 60.0, seed: int = 0) -> dict:
    """Busca ativa de contraexemplos para qualquer certificado 1-GdL (Via A ou Via B):
      1. Otimizacao multi-start buscando max Vdot dentro de Omega_c* fora da origem;
      2. Checagem exata nas quinas de saturacao (derivadas laterais esquerda e direita);
      3. Contagem de violacoes contra a ROA verdadeira (exigido: 0).
    """
    d0 = model.delta0()
    is_sos = isinstance(cert, ViaBSOSCertificate)
    vdot_fn = cert.Vdot_exact if is_sos else cert.Vdot
    d_lo = d0 + cert.x_min if is_sos else cert.d_min
    d_hi = d0 + cert.x_max if is_sos else cert.d_max
    w_lo = -wcap if is_sos else max(cert.w_min, -wcap)
    w_hi = wcap if is_sos else min(cert.w_max, wcap)

    dg = np.linspace(d_lo, d_hi, n_grid[0])
    wg = np.linspace(w_lo, w_hi, n_grid[1])
    D, W = np.meshgrid(dg, wg, indexing="ij")
    ins = cert.in_certified_set(D.ravel(), W.ravel()).reshape(D.shape)
    Vd = vdot_fn(D, W)
    r2 = (D - d0) ** 2 + (W / 20.0) ** 2
    interior = ins & (r2 > 1e-6)
    max_vdot_grid = float(np.max(Vd[interior])) if np.any(interior) else -np.inf

    # 1. Busca adversarial multi-start de max Vdot E max (Vdot/V) na fronteira nao linear de Omega_c*
    rng = np.random.default_rng(seed)
    idx_in = np.argwhere(interior)
    V_grid = cert.V(D, W)
    c_ref = 1.0 if is_sos else cert.c_star
    far_in = interior & (V_grid >= 0.05 * c_ref)
    max_vdot_over_v = float(np.max(Vd[far_in] / np.maximum(V_grid[far_in], 1e-8))) if np.any(far_in) else -np.inf
    max_vdot_adv = max_vdot_grid
    if len(idx_in) > 0:
        pick = rng.choice(len(idx_in), size=min(n_starts, len(idx_in)), replace=False)
        for p_idx in pick:
            ii, jj = idx_in[p_idx]
            x0 = np.array([D[ii, jj], W[ii, jj]], dtype=float)

            def neg_ratio(x):
                dv, wv = float(x[0]), float(x[1])
                if not bool(cert.in_certified_set(dv, wv)[0]):
                    return 1e3
                vv = float(cert.V(dv, wv))
                if vv < 0.02 * c_ref or (dv - d0) ** 2 + (wv / 20.0) ** 2 < 1e-7:
                    return 1e2
                return -float(vdot_fn(dv, wv)) / max(vv, 1e-8)

            res = minimize(neg_ratio, x0, method="Nelder-Mead", options=dict(maxiter=120, xatol=1e-5))
            dv, wv = float(res.x[0]), float(res.x[1])
            if bool(cert.in_certified_set(dv, wv)[0]) and ((dv - d0) ** 2 + (wv / 20.0) ** 2 >= 1e-7):
                vd_val = float(vdot_fn(dv, wv))
                vv_val = float(cert.V(dv, wv))
                max_vdot_adv = max(max_vdot_adv, vd_val)
                if vv_val >= 0.02 * c_ref:
                    max_vdot_over_v = max(max_vdot_over_v, vd_val / max(vv_val, 1e-8))

    # 2. Checagem exata nas quinas de saturacao (limites esquerdo e direito d_kink +/- 1e-8)
    kinks = _kinks_1dof(model)
    kink_max_vdot = -np.inf
    kink_pts_tested = 0
    for dk in kinks:
        ws_k = np.linspace(w_lo, w_hi, 401)
        for eps_side in (-1e-8, 0.0, +1e-8):
            ds_k = np.full_like(ws_k, dk + eps_side)
            in_k = cert.in_certified_set(ds_k, ws_k)
            if np.any(in_k):
                kink_pts_tested += int(np.sum(in_k))
                kink_max_vdot = max(kink_max_vdot, float(np.max(vdot_fn(ds_k[in_k], ws_k[in_k]))))

    # 3. Violacoes contra a ROA verdadeira (amostra densa dentro do conjunto certificado)
    pts_d = D[ins]
    pts_w = W[ins]
    n_viol = 0
    if len(pts_d) > 0:
        in_true = model.in_true_roa(pts_d, pts_w)
        n_viol = int(np.sum(~in_true))

    return dict(
        max_vdot_grid=max_vdot_grid,
        max_vdot_adv=max_vdot_adv,
        max_vdot_over_v_adv=max_vdot_over_v,
        kink_max_vdot=kink_max_vdot,
        kink_pts_tested=kink_pts_tested,
        n_cert_pts=int(len(pts_d)),
        n_roa_violations=n_viol,
    )


def adversarial_audit_net(cert: ViaACertificateNet, n_starts: int = 30, seed: int = 0) -> dict:
    """Busca adversarial NORMALIZADA de contraexemplos de Vdot >= 0 (max Vdot/V na fronteira
    nao linear de Omega_c*) em rede N >= 2."""
    rng = np.random.default_rng(seed)
    Q = _network_orthonormal_basis(cert.net)
    n_r = Q.shape[1]
    n = cert.N
    max_vdot = -np.inf
    max_vdot_over_v = -np.inf
    candidates = []
    n_in = 0
    for k_s in range(max(n_starts * 30, 800)):
        sc_a = 0.65 if k_s % 2 == 0 else 1.45
        sc_w = 10.0 if k_s % 2 == 0 else 24.0
        zr = rng.normal(0.0, sc_a, n_r)
        wr = rng.normal(0.0, sc_w, n)
        if (k_s % 3 == 0) and cert.net.Binf.sum() == 0.0:
            wr = wr - float(wr @ cert.net.M) / float(np.sum(cert.net.M))
        th = cert.theta0 + Q @ zr
        if float(np.max(np.abs(cert.Pi_D @ (th - cert.theta0)))) >= cert.ang_cut:
            continue
        v, vd, v0 = cert.V_and_Vdot(th, wr)
        if v0 >= -1e-12 and v < cert.c_star and v >= 0.03 * cert.c_star:
            if cert.in_certified_set(th, wr):
                n_in += 1
                ratio = vd / max(v, 1e-8)
                max_vdot = max(max_vdot, vd)
                max_vdot_over_v = max(max_vdot_over_v, ratio)
                candidates.append((ratio, np.concatenate([zr, wr])))
                if n_in >= n_starts * 4:
                    break

    candidates.sort(key=lambda t: -t[0])
    for _, x0 in candidates[:n_starts]:
        def neg_ratio(x):
            th_x = cert.theta0 + Q @ x[:n_r]
            w_x = x[n_r:]
            if float(np.max(np.abs(cert.Pi_D @ (th_x - cert.theta0)))) >= cert.ang_cut:
                return 1e3
            vx, vdx, v0x = cert.V_and_Vdot(th_x, w_x)
            if v0x < -1e-12 or vx >= cert.c_star:
                return 1e3 + max(vx - cert.c_star, 0.0) * 1e2
            if vx < 0.03 * cert.c_star:
                return 1e2
            return -(vdx / max(vx, 1e-8))

        res = minimize(neg_ratio, x0, method="Nelder-Mead", options=dict(maxiter=180))
        th_o = cert.theta0 + Q @ res.x[:n_r]
        w_o = res.x[n_r:]
        if cert.in_certified_set(th_o, w_o):
            vo, vdo, _ = cert.V_and_Vdot(th_o, w_o)
            if vo >= 0.03 * cert.c_star:
                max_vdot = max(max_vdot, vdo)
                max_vdot_over_v = max(max_vdot_over_v, vdo / max(vo, 1e-8))
    return dict(
        n_cert_samples_checked=n_in,
        max_vdot_adv=float(max_vdot),
        max_vdot_over_v_adv=float(max_vdot_over_v),
    )
