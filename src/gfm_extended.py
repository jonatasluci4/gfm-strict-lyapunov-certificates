"""Experimento 2 — Simulador Estendido de Redes GFM com Dinamica de Tensao (Nivel 2A)
e Laco Interno de Corrente / Filtro (Nivel 2B), incluindo Rede Kundur N=4.

Reutiliza a parametrizacao de GFMNetwork (src/network.py) sem alterar baselines nem Exp. 1.

Niveis fisicos:
  - Nivel 2A (3N estados: theta, omega, E):
      theta_dot = omega
      M * omega_dot = P0 - Pe(theta, E) - D * omega
      tau_v * E_dot = E* - E - nq * (Qe(theta, E) - Q*)
    Identidade exata provada (Teorema 2A.1):
      dUeff/dtheta = Pe(theta, E),   E * dUeff/dE = Qe(theta, E),   Ueff in C^1.
  - Nivel 2B (5N estados: theta, omega, E, Id_loc, Iq_loc no referencial dq local):
      tau_i * I_loc_dot = I_ref_loc_sat(theta, E) - I_loc
      Pe_2B = E * Id_loc,   Qe_2B = -E * Iq_loc.
"""
from __future__ import annotations

from dataclasses import dataclass, field
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import minimize, root

from gfm_core import OMEGA0, Port
from network import GFMNetwork, make_network


@dataclass
class GFMExtendedNetwork:
    """Rede GFM estendida com dinamica de tensao q-V droop (2A) e laco interno de corrente (2B)."""

    base_net: GFMNetwork
    E_star: np.ndarray                  # (N,) tensao de referencia nominal E*_k [pu]
    nq: np.ndarray                      # (N,) ganho de droop q-V [pu]
    tau_v: np.ndarray                   # (N,) constante de tempo do filtro de tensao [s]
    tau_i: np.ndarray                   # (N,) constante de tempo do laco interno de corrente [s] (0 => 2A)
    Q_star: np.ndarray | None = None    # (N,) referencia reativa Q*_k (None => casada com equilibrio nominal)
    E_min: float = 0.75                 # [ASSUMIDO] limite inferior seguro de tensao interna [pu]
    E_max: float = 1.25                 # [ASSUMIDO] limite superior seguro de tensao interna [pu]
    name: str = ""
    _V: np.ndarray = field(default=None, repr=False)
    _theta0_nom: np.ndarray = field(default=None, repr=False)
    _E0_nom: np.ndarray = field(default=None, repr=False)
    _Ueff0_nom: float = field(default=0.0, repr=False)

    def __post_init__(self):
        n = self.base_net.N
        self.E_star = np.asarray(self.E_star, dtype=float).copy()
        self.nq = np.asarray(self.nq, dtype=float).copy()
        self.tau_v = np.asarray(self.tau_v, dtype=float).copy()
        self.tau_i = np.asarray(self.tau_i, dtype=float).copy()
        if self.E_star.shape != (n,):
            self.E_star = np.full(n, float(self.E_star))
        if self.nq.shape != (n,):
            self.nq = np.full(n, float(self.nq))
        if self.tau_v.shape != (n,):
            self.tau_v = np.full(n, float(self.tau_v))
        if self.tau_i.shape != (n,):
            self.tau_i = np.full(n, float(self.tau_i))

        # Equilibrio nominal do modelo de angulo com E = E_star para casar Q_star se nao fornecido
        if self.Q_star is None:
            th_nom = self._solve_angle_eq_fixed_E(self.E_star)
            ev = self.eval_electrical(th_nom, self.E_star, need_U=True)
            self.Q_star = ev["Qe"].copy()
            self._theta0_nom = th_nom
            self._E0_nom = self.E_star.copy()
            self._Ueff0_nom = float(ev["Ueff"])
        else:
            self.Q_star = np.asarray(self.Q_star, dtype=float).copy()
            if self.Q_star.shape != (n,):
                self.Q_star = np.full(n, float(self.Q_star))
            th_g = self._solve_angle_eq_fixed_E(self.E_star)
            th0, E0 = self.equilibrium_2a(th_g, self.E_star)
            ev = self.eval_electrical(th0, E0, need_U=True)
            self._theta0_nom = th0
            self._E0_nom = E0
            self._Ueff0_nom = float(ev["Ueff"])

        if np.any(self.E_eq_star <= 0.0):
            raise ValueError(f"E_eq_star = E_star + nq*Q_star deve ser > 0; obtido {self.E_eq_star}")

    @property
    def N(self) -> int:
        return self.base_net.N

    @property
    def M(self) -> np.ndarray:
        return self.base_net.M

    @property
    def D(self) -> np.ndarray:
        return self.base_net.D

    @property
    def P0(self) -> np.ndarray:
        return self.base_net.P0

    @property
    def B(self) -> np.ndarray:
        return self.base_net.B

    @property
    def Binf(self) -> np.ndarray:
        return self.base_net.Binf

    @property
    def Vinf(self) -> float:
        return self.base_net.Vinf

    @property
    def has_inf(self) -> bool:
        return bool(np.sum(self.Binf) > 0.0)

    @property
    def E_eq_star(self) -> np.ndarray:
        """Tensao efetiva a vazio E_eq,k* = E*_k + nq_k * Q*_k > 0."""
        return self.E_star + self.nq * self.Q_star

    @property
    def theta0(self) -> np.ndarray:
        return self._theta0_nom.copy()

    @property
    def E0(self) -> np.ndarray:
        return self._E0_nom.copy()

    # ------------------------------------------------------------------
    # 1. Solver KCL rapido com vetor E dinamico (sem mutar base_net!)
    # ------------------------------------------------------------------
    def _Unet(self, theta: np.ndarray, E: np.ndarray, V: np.ndarray) -> float:
        Ek = E * np.exp(1j * theta)
        dV = np.abs(Ek - V)
        _, _, _, Up = self.base_net._port_eval(dV)
        c = self.base_net._cache
        Vr, Vi = V.real, V.imag
        L = c["L"]
        u = float(np.sum(Up)) + 0.5 * float(Vr @ (L @ Vr) + Vi @ (L @ Vi))
        if np.any(self.Binf != 0.0):
            u += 0.5 * float(np.sum(self.Binf * ((Vr - self.Vinf) ** 2 + Vi * Vi)))
        return u

    def _solve_V_lbfgs(self, theta: np.ndarray, E: np.ndarray, V0=None, tol: float = 1e-13):
        n = self.N
        Ek = E * np.exp(1j * theta)
        c = self.base_net._cache
        if V0 is None:
            V0 = self._V if self._V is not None else 0.9 * Ek
        x0 = np.concatenate([V0.real, V0.imag])

        def fun(x):
            V = x[:n] + 1j * x[n:]
            d = Ek - V
            a = np.abs(d)
            _, y, _, Up = self.base_net._port_eval(a)
            g = -y * d + c["L_eff"] @ V - c["Binf_Vinf"]
            Vr, Vi = V.real, V.imag
            L = c["L"]
            u = float(np.sum(Up)) + 0.5 * float(Vr @ (L @ Vr) + Vi @ (L @ Vi))
            if np.any(self.Binf != 0.0):
                u += 0.5 * float(np.sum(self.Binf * ((Vr - self.Vinf) ** 2 + Vi * Vi)))
            return u, np.concatenate([g.real, g.imag])

        r = minimize(fun, x0, jac=True, method="L-BFGS-B", options=dict(ftol=1e-15, gtol=max(tol, 1e-11), maxiter=200, maxcor=20))
        V = r.x[:n] + 1j * r.x[n:]
        self._V = V
        return V, float(r.fun), dict(method="lbfgs", nit=int(r.nit), gnorm=float(np.max(np.abs(r.jac))))

    def solve_V(self, theta: np.ndarray, E: np.ndarray, V0=None, tol: float = 1e-13, maxiter: int = 50, need_U: bool = True):
        """Solver KCL rapido via Newton semissuave amortecido com Hessiana exata por partes
        e regularizacao Levenberg-Marquardt para E dinamico arbitrario."""
        theta = np.asarray(theta, dtype=float)
        E = np.asarray(E, dtype=float)
        c = self.base_net._cache
        n = self.N
        Ek = E * np.exp(1j * theta)
        L = c["L"]
        L_eff = c["L_eff"]
        Binf_Vinf = c["Binf_Vinf"]
        dV_thr = c["dV_thr"]

        if V0 is None:
            V_lin = c["A_lin_inv"] @ (c["invX0"] * Ek + Binf_Vinf)
            if np.all(np.abs(Ek - V_lin) <= dV_thr):
                self._V = V_lin
                u = self._Unet(theta, E, V_lin) if need_U else 0.0
                return V_lin, u, dict(method="linear", nit=0, gnorm=0.0)
            V = self._V.copy() if self._V is not None else V_lin
        else:
            V = np.asarray(V0, dtype=complex).copy()

        Vr = V.real.copy()
        Vi = V.imag.copy()
        Er = Ek.real
        Ei = Ek.imag
        idx = np.arange(n)
        H = np.empty((2 * n, 2 * n), dtype=float)
        has_binf = bool(np.any(self.Binf != 0.0))

        def eval_state(vr, vi):
            dr = Er - vr
            di = Ei - vi
            a = np.hypot(dr, di)
            _, y, fp, Up = self.base_net._port_eval(a)
            gr = -y * dr + L_eff @ vr - Binf_Vinf
            gi = -y * di + L_eff @ vi
            u = float(np.sum(Up)) + 0.5 * float(vr @ (L @ vr) + vi @ (L @ vi))
            if has_binf:
                u += 0.5 * float(np.sum(self.Binf * ((vr - self.Vinf) ** 2 + vi * vi)))
            return u, gr, gi, dr, di, a, y, fp

        u, gr, gi, dr, di, a, y, fp = eval_state(Vr, Vi)
        gnorm = max(float(np.max(np.abs(gr))), float(np.max(np.abs(gi))))
        if gnorm <= tol:
            V = Vr + 1j * Vi
            self._V = V
            return V, u, dict(method="newton", nit=0, gnorm=gnorm)

        for nit in range(1, maxiter + 1):
            if np.all(a <= dV_thr):
                V_lin = c["A_lin_inv"] @ (c["invX0"] * Ek + Binf_Vinf)
                if np.all(np.abs(Ek - V_lin) <= dV_thr):
                    Vr, Vi = V_lin.real.copy(), V_lin.imag.copy()
                    u, gr, gi, dr, di, a, y, fp = eval_state(Vr, Vi)
                    gnorm = max(float(np.max(np.abs(gr))), float(np.max(np.abs(gi))))
                    if gnorm <= tol:
                        V = Vr + 1j * Vi
                        self._V = V
                        return V, u, dict(method="linear_shortcut", nit=nit, gnorm=gnorm)

            inv_a = np.where(a > 1e-15, 1.0 / np.where(a > 1e-15, a, 1.0), 0.0)
            ur = dr * inv_a
            ui = di * inv_a
            coef = fp - y

            H[:n, :n] = L_eff
            H[:n, :n][idx, idx] += y + coef * ur * ur
            H[n:, n:] = L_eff
            H[n:, n:][idx, idx] += y + coef * ui * ui
            H[:n, n:] = 0.0
            H[:n, n:][idx, idx] = coef * ur * ui
            H[n:, :n] = H[:n, n:]

            gvec = np.concatenate([gr, gi])
            dx = None
            slope = 0.0
            for mu in (0.0, 1e-12, 1e-9, 1e-6, 1e-3, 1e-1):
                try:
                    if mu > 0.0:
                        Hm = H.copy()
                        Hm[np.arange(2 * n), np.arange(2 * n)] += mu
                        cand = -np.linalg.solve(Hm, gvec)
                    else:
                        cand = -np.linalg.solve(H, gvec)
                except np.linalg.LinAlgError:
                    continue
                sl = float(gvec @ cand)
                if np.isfinite(sl) and sl < -1e-16 * float(np.linalg.norm(gvec) * np.linalg.norm(cand)) and np.max(np.abs(cand)) < 1e3:
                    dx = cand
                    slope = sl
                    break

            if dx is None:
                dx = -gvec / max(float(np.linalg.norm(gvec)), 1.0)
                slope = float(gvec @ dx)

            alpha = 1.0
            accepted = False
            for _ in range(25):
                vr_n = Vr + alpha * dx[:n]
                vi_n = Vi + alpha * dx[n:]
                u_n, gr_n, gi_n, dr_n, di_n, a_n, y_n, fp_n = eval_state(vr_n, vi_n)
                if u_n <= u + 1e-4 * alpha * slope + 1e-15 * max(1.0, abs(u)):
                    Vr, Vi = vr_n, vi_n
                    u, gr, gi, dr, di, a, y, fp = u_n, gr_n, gi_n, dr_n, di_n, a_n, y_n, fp_n
                    accepted = True
                    break
                alpha *= 0.5

            gnorm = max(float(np.max(np.abs(gr))), float(np.max(np.abs(gi))))
            if gnorm <= tol:
                V = Vr + 1j * Vi
                self._V = V
                return V, u, dict(method="newton", nit=nit, gnorm=gnorm)
            if not accepted:
                if gnorm <= max(tol * 100.0, 1e-11):
                    V = Vr + 1j * Vi
                    self._V = V
                    return V, u, dict(method="newton_stall_ok", nit=nit, gnorm=gnorm)
                break

        V = Vr + 1j * Vi
        if gnorm <= max(tol * 100.0, 1e-11):
            self._V = V
            return V, u, dict(method="newton_ok", nit=maxiter, gnorm=gnorm)
        return self._solve_V_lbfgs(theta, E, V0=V, tol=tol)

    def _can_use_closed_form(self) -> bool:
        n = self.N
        ports = self.base_net.ports
        if n == 1 and self.has_inf:
            return ports[0].kind in ("none", "circular", "insertion")
        if n == 2 and (not self.has_inf) and self.B[0, 1] > 0.0:
            kinds = {p.kind for p in ports}
            if kinds <= {"none", "circular"}:
                return True
            if kinds == {"insertion"} and ports[0].Ith == ports[1].Ith and ports[0].kins == ports[1].kins:
                return True
        return False

    def _eval_closed_form(self, theta: np.ndarray, E: np.ndarray) -> dict:
        """Solucao fechada exata O(1) para N=1 (barra infinita) e N=2 (serie),
        identica a solve_V em precisao de maquina (inclusive no vale plano degenerado!)."""
        n = self.N
        ports = self.base_net.ports
        ejth = np.exp(1j * theta)
        Ek = E * ejth
        if n == 1:
            Xline = 1.0 / float(self.Binf[0])
            XSigma = ports[0].X0 + Xline
            dE_vec = Ek[0] - complex(self.Vinf, 0.0)
            cap = ports[0].cap
            is_ins = ports[0].kind == "insertion" and ports[0].kins > 0.0
            nk = ports[0].kins if is_ins else 0.0
            Ith = ports[0].Ith
        else:
            Xline = 1.0 / float(self.B[0, 1])
            XSigma = ports[0].X0 + Xline + ports[1].X0
            dE_vec = Ek[0] - Ek[1]
            cap = min(ports[0].cap, ports[1].cap)
            is_ins = ports[0].kind == "insertion" and ports[0].kins > 0.0
            nk = 2.0 * ports[0].kins if is_ins else 0.0
            Ith = ports[0].Ith

        a = float(abs(dE_vec))
        if not is_ins:
            a_sat = cap * XSigma if np.isfinite(cap) else np.inf
            if a <= a_sat:
                I_mag = a / XSigma
                Ueff = 0.5 * a * a / XSigma
                sat_mask = np.zeros(n, dtype=bool)
            else:
                I_mag = cap
                Ueff = 0.5 * XSigma * cap * cap + cap * (a - a_sat)
                sat_mask = np.array([p.cap <= cap + 1e-12 for p in ports], dtype=bool)
        else:
            a_th = XSigma * Ith
            if a <= a_th:
                I_mag = a / XSigma
                Ueff = 0.5 * a * a / XSigma
                sat_mask = np.zeros(n, dtype=bool)
            else:
                b = XSigma - nk * Ith
                I_mag = float((-b + np.sqrt(b * b + 4.0 * nk * a)) / (2.0 * nk))
                Ueff = (
                    0.5 * XSigma * Ith * Ith
                    + 0.5 * b * (I_mag * I_mag - Ith * Ith)
                    + (2.0 / 3.0) * nk * (I_mag**3 - Ith**3)
                )
                sat_mask = np.ones(n, dtype=bool)

        I1 = (-1j * I_mag * dE_vec / a) if a > 1e-15 else 0.0j
        if n == 1:
            I_alg = np.array([I1], dtype=complex)
            V_bus = np.array([complex(self.Vinf, 0.0) + 1j * Xline * I1], dtype=complex)
        else:
            I_alg = np.array([I1, -I1], dtype=complex)
            V1 = Ek[0] - 1j * (ports[0].X0 if not sat_mask[0] else 0.5 * (a - Xline * I_mag) / max(I_mag, 1e-15)) * I1
            V2 = V1 - 1j * Xline * I1
            V_bus = np.array([V1, V2], dtype=complex)

        I_loc = np.conj(ejth) * I_alg
        S = Ek * np.conj(I_alg)
        return dict(
            V_bus=V_bus,
            Ueff=float(Ueff),
            I_alg=I_alg,
            I_loc=I_loc,
            Id_ref=I_loc.real,
            Iq_ref=I_loc.imag,
            Pe=np.real(S),
            Qe=np.imag(S),
            sat_mask=sat_mask,
            info=dict(method="closed_form", nit=0, gnorm=0.0),
        )

    def eval_electrical(self, theta: np.ndarray, E: np.ndarray, need_U: bool = True, force_newton: bool = False) -> dict:
        """Avalia rede completa (V_bus, Ueff, I_alg, I_loc, Pe, Qe, sat_mask) em 1 chamada KCL."""
        theta = np.asarray(theta, dtype=float)
        E = np.asarray(E, dtype=float)
        if (not force_newton) and self._can_use_closed_form():
            return self._eval_closed_form(theta, E)
        V_bus, Ueff, info = self.solve_V(theta, E, need_U=need_U)
        ejth = np.exp(1j * theta)
        Ek = E * ejth
        dV = Ek - V_bus
        a = np.abs(dV)
        f, _, _, _ = self.base_net._port_eval(a)
        with np.errstate(invalid="ignore", divide="ignore"):
            I_alg = np.where(a > 0.0, -1j * f * dV / np.where(a > 0.0, a, 1.0), 0.0)
        I_loc = np.conj(ejth) * I_alg
        # Pe = Re{Ek * conj(I_alg)} = E * Id_loc; Qe = Im{Ek * conj(I_alg)} = -E * Iq_loc
        S = Ek * np.conj(I_alg)
        Pe = np.real(S)
        Qe = np.imag(S)
        sat_mask = a > self.base_net._cache["dV_thr"]
        return dict(
            V_bus=V_bus,
            Ueff=float(Ueff),
            I_alg=I_alg,
            I_loc=I_loc,
            Id_ref=I_loc.real,
            Iq_ref=I_loc.imag,
            Pe=Pe,
            Qe=Qe,
            sat_mask=sat_mask,
            info=info,
        )

    def Pe_Qe(self, theta: np.ndarray, E: np.ndarray):
        ev = self.eval_electrical(theta, E, need_U=False)
        return ev["Pe"], ev["Qe"]

    def Ueff(self, theta: np.ndarray, E: np.ndarray) -> float:
        return self.eval_electrical(theta, E, need_U=True)["Ueff"]

    def h_ref(self, theta: np.ndarray, E: np.ndarray) -> np.ndarray:
        """Referencia da camada limite rapida h(theta, E) = [Id_ref; Iq_ref] in R^{2N}."""
        ev = self.eval_electrical(theta, E, need_U=False)
        return np.concatenate([ev["Id_ref"], ev["Iq_ref"]])

    # ------------------------------------------------------------------
    # 2. Potencial Acoplado W_tot, Energia Natural E_acop e Jacobianas
    # ------------------------------------------------------------------
    def W_v(self, E: np.ndarray, E0: np.ndarray | None = None) -> float:
        """Potencial logaritmico/Bregman de tensao W_v(E) (eq. 5 de teoria_exp2.md)."""
        E = np.asarray(E, dtype=float)
        if np.any(E <= 0.0):
            return float(np.inf)
        E0 = self._E0_nom if E0 is None else np.asarray(E0, dtype=float)
        return float(np.sum(((E - E0) - self.E_eq_star * np.log(E / E0)) / self.nq))

    def eval_potential_and_grad(self, theta: np.ndarray, E: np.ndarray, theta0: np.ndarray | None = None,
                                E0: np.ndarray | None = None, Ueff0: float | None = None) -> dict:
        """Calcula W_tot, g_theta = Pe - P0, g_E = dW_tot/dE em uma unica chamada KCL."""
        theta = np.asarray(theta, dtype=float)
        E = np.asarray(E, dtype=float)
        th0 = self._theta0_nom if theta0 is None else np.asarray(theta0, dtype=float)
        e0 = self._E0_nom if E0 is None else np.asarray(E0, dtype=float)
        u0 = self._Ueff0_nom if Ueff0 is None else float(Ueff0)

        ev = self.eval_electrical(theta, E, need_U=True)
        W_ang = ev["Ueff"] - u0 - float(self.P0 @ (theta - th0))
        W_v = self.W_v(E, e0)
        W_tot = W_ang + W_v
        g_theta = ev["Pe"] - self.P0
        g_E = (E - self.E_eq_star + self.nq * ev["Qe"]) / (self.nq * E)
        ev.update(W_tot=float(W_tot), W_ang=float(W_ang), W_v=float(W_v), g_theta=g_theta, g_E=g_E)
        return ev

    def E_acop(self, theta: np.ndarray, w: np.ndarray, E: np.ndarray,
               theta0: np.ndarray | None = None, E0: np.ndarray | None = None) -> float:
        w = np.asarray(w, dtype=float)
        ev = self.eval_potential_and_grad(theta, E, theta0=theta0, E0=E0)
        return 0.5 * float(np.sum(self.M * w * w)) + ev["W_tot"]

    def E_acop_dot(self, theta: np.ndarray, w: np.ndarray, E: np.ndarray) -> float:
        w = np.asarray(w, dtype=float)
        E = np.asarray(E, dtype=float)
        ev = self.eval_potential_and_grad(theta, E)
        Rv = (self.nq * E) / self.tau_v
        return -float(np.sum(self.D * w * w)) - float(np.sum(Rv * ev["g_E"] ** 2))

    def hessian_W(self, theta: np.ndarray, E: np.ndarray, h: float = 1e-6):
        """Hessiana simetrica de W_tot(theta, E): retorna (H_tt, H_tE, H_EE)."""
        n = self.N
        theta = np.asarray(theta, dtype=float)
        E = np.asarray(E, dtype=float)
        H_tt = np.zeros((n, n))
        H_tE = np.zeros((n, n))
        H_Et = np.zeros((n, n))
        H_EE = np.zeros((n, n))
        for j in range(n):
            d = np.zeros(n)
            d[j] = h
            ev_p = self.eval_potential_and_grad(theta + d, E)
            ev_m = self.eval_potential_and_grad(theta - d, E)
            H_tt[:, j] = (ev_p["g_theta"] - ev_m["g_theta"]) / (2.0 * h)
            H_Et[:, j] = (ev_p["g_E"] - ev_m["g_E"]) / (2.0 * h)

            ev_ep = self.eval_potential_and_grad(theta, E + d)
            ev_em = self.eval_potential_and_grad(theta, E - d)
            H_tE[:, j] = (ev_ep["g_theta"] - ev_em["g_theta"]) / (2.0 * h)
            H_EE[:, j] = (ev_ep["g_E"] - ev_em["g_E"]) / (2.0 * h)

        H_tt = 0.5 * (H_tt + H_tt.T)
        H_tE = 0.5 * (H_tE + H_Et.T)
        H_EE = 0.5 * (H_EE + H_EE.T)
        return H_tt, H_tE, H_EE

    def jac_h(self, theta: np.ndarray, E: np.ndarray, h_step: float = 1e-6, side: str = "central"):
        """Jacobianas (dh/dtheta, dh/dE) em R^{(2N)xN} de h(theta, E) = [Id_ref; Iq_ref]."""
        n = self.N
        theta = np.asarray(theta, dtype=float)
        E = np.asarray(E, dtype=float)
        dh_dth = np.zeros((2 * n, n))
        dh_dE = np.zeros((2 * n, n))
        h0 = None if side == "central" else self.h_ref(theta, E)
        for j in range(n):
            d = np.zeros(n)
            d[j] = h_step
            if side == "central":
                dh_dth[:, j] = (self.h_ref(theta + d, E) - self.h_ref(theta - d, E)) / (2.0 * h_step)
                dh_dE[:, j] = (self.h_ref(theta, E + d) - self.h_ref(theta, E - d)) / (2.0 * h_step)
            elif side == "right":
                dh_dth[:, j] = (self.h_ref(theta + d, E) - h0) / h_step
                dh_dE[:, j] = (self.h_ref(theta, E + d) - h0) / h_step
            elif side == "left":
                dh_dth[:, j] = (h0 - self.h_ref(theta - d, E)) / h_step
                dh_dE[:, j] = (h0 - self.h_ref(theta, E - d)) / h_step
            else:
                raise ValueError(side)
        return dh_dth, dh_dE

    # ------------------------------------------------------------------
    # 3. Equilibrios e UEPs acoplados (theta, E)
    # ------------------------------------------------------------------
    def _solve_angle_eq_fixed_E(self, E_vec: np.ndarray) -> np.ndarray:
        n = self.N
        guess = np.linspace(0.0, 0.3, n)
        if self.has_inf:
            res = root(lambda th: self.eval_electrical(th, E_vec, need_U=False)["Pe"] - self.P0, guess, tol=1e-12)
            return res.x
        else:
            def f(z):
                th = np.concatenate([[0.0], z])
                return (self.eval_electrical(th, E_vec, need_U=False)["Pe"] - self.P0)[1:]

            res = root(f, guess[1:] - guess[0], tol=1e-12)
            return np.concatenate([[0.0], res.x])

    def equilibrium_2a(self, theta_guess: np.ndarray, E_guess: np.ndarray | None = None):
        """Resolve equilibrio acoplado Pe(theta, E)=P0 e E* - E - nq*(Qe(theta, E) - Q*)=0."""
        n = self.N
        th_g = np.asarray(theta_guess, dtype=float)
        E_g = self.E_star.copy() if E_guess is None else np.asarray(E_guess, dtype=float)

        if self.has_inf:
            x0 = np.concatenate([th_g, E_g])

            def fun(x):
                th, E = x[:n], np.maximum(x[n:], 1e-3)
                ev = self.eval_electrical(th, E, need_U=False)
                r1 = ev["Pe"] - self.P0
                r2 = self.E_star - E - self.nq * (ev["Qe"] - self.Q_star)
                return np.concatenate([r1, r2])

            res = root(fun, x0, method="hybr", tol=1e-12)
            th_s, E_s = res.x[:n], res.x[n:]
        else:
            x0 = np.concatenate([th_g[1:] - th_g[0], E_g])

            def fun(x):
                th = np.concatenate([[0.0], x[: n - 1]])
                E = np.maximum(x[n - 1 :], 1e-3)
                ev = self.eval_electrical(th, E, need_U=False)
                r1 = (ev["Pe"] - self.P0)[1:]
                r2 = self.E_star - E - self.nq * (ev["Qe"] - self.Q_star)
                return np.concatenate([r1, r2])

            res = root(fun, x0, method="hybr", tol=1e-12)
            th_s = np.concatenate([[0.0], res.x[: n - 1]])
            E_s = res.x[n - 1 :]

        return th_s, E_s

    def orthonormal_basis_theta(self) -> np.ndarray:
        """Base ortonormal Q para o subespaco relativo de theta (1^perp se Binf=0, senao I_N)."""
        n = self.N
        if not self.has_inf:
            Q, _ = np.linalg.qr(np.column_stack([np.ones(n), np.eye(n, n - 1)]))
            return Q[:, 1:]
        return np.eye(n)

    def reduced_hessian_W(self, theta: np.ndarray, E: np.ndarray) -> np.ndarray:
        """Hessiana reduzida de W_tot em (Q^T e, E) (simetrica, (2N-1) ou (2N))."""
        Q = self.orthonormal_basis_theta()
        H_tt, H_tE, H_EE = self.hessian_W(theta, E)
        S_t = Q.T @ H_tt @ Q
        S_tE = Q.T @ H_tE
        H_red = np.block([[S_t, S_tE], [S_tE.T, H_EE]])
        return 0.5 * (H_red + H_red.T)

    def is_stable_eq_2a(self, theta: np.ndarray, E: np.ndarray):
        ev = np.linalg.eigvalsh(self.reduced_hessian_W(theta, E))
        return bool(np.all(ev > 0.0)), ev

    def find_ueps_2a(self, theta0: np.ndarray | None = None, E0: np.ndarray | None = None,
                     n_starts: int = 45, seed: int = 0) -> list[tuple[np.ndarray, np.ndarray, float]]:
        """Encontra UEPs tipo 1 acoplados (theta_u, E_u) no ramo principal (-pi, pi],
        ordenados por W_tot crescente."""
        import warnings

        n = self.N
        th0 = self._theta0_nom if theta0 is None else np.asarray(theta0, dtype=float)
        e0 = self._E0_nom if E0 is None else np.asarray(E0, dtype=float)
        if not self.has_inf:
            th0 = th0 - th0[0]
        rng = np.random.default_rng(seed)

        guesses = []
        for k in range(n):
            for sh in (-1.8, -1.1, 1.1, 1.8):
                g_th = th0.copy()
                g_th[k] += sh
                guesses.append((g_th, e0 * 0.92))
                guesses.append((g_th, e0 * 0.78))
        if n >= 3:
            for k in range(n):
                for j in range(k + 1, n):
                    for sh in (-1.4, 1.4):
                        g_th = th0.copy()
                        g_th[k] += sh
                        g_th[j] += sh
                        guesses.append((g_th, e0 * 0.88))
        for _ in range(n_starts):
            g_th = th0 + rng.uniform(-2.1, 2.1, n)
            g_E = np.clip(e0 + rng.uniform(-0.35, 0.15, n), 0.35, 1.35)
            guesses.append((g_th, g_E))

        found = []
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            for g_th, g_E in guesses:
                self._V = None
                try:
                    th, E = self.equilibrium_2a(g_th, g_E)
                except Exception:
                    continue
                if np.any(E <= 0.15) or np.any(E >= 2.5):
                    continue
                ev = self.eval_electrical(th, E, need_U=False)
                r1 = float(np.max(np.abs(ev["Pe"] - self.P0)))
                r2 = float(np.max(np.abs(self.E_star - E - self.nq * (ev["Qe"] - self.Q_star))))
                if max(r1, r2) > 1e-7:
                    continue
                if not self.has_inf:
                    th = th - th[0] + th0[0]
                du = (th - th0 + np.pi) % (2.0 * np.pi) - np.pi
                if not self.has_inf:
                    du = du - du[0]
                th_p = th0 + du
                if float(np.linalg.norm(du)) < 1e-3 and float(np.linalg.norm(E - e0)) < 1e-3:
                    continue
                eigs = np.linalg.eigvalsh(self.reduced_hessian_W(th_p, E))
                if int(np.sum(eigs < 0.0)) == 1:
                    if not any(np.allclose(th_p, u[0], atol=1e-3) and np.allclose(E, u[1], atol=1e-3) for u in found):
                        w_val = self.eval_potential_and_grad(th_p, E, theta0=th0, E0=e0)["W_tot"]
                        if w_val > 1e-6:
                            found.append((th_p, E, float(w_val)))
        found.sort(key=lambda t: t[2])
        return found

    # ------------------------------------------------------------------
    # 4. Dinamica e Simulacao — Nivel 2A (3N) e Nivel 2B (5N)
    # ------------------------------------------------------------------
    def rhs_2a(self, t: float, y: np.ndarray) -> np.ndarray:
        n = self.N
        th = y[:n]
        w = y[n : 2 * n]
        E = np.maximum(y[2 * n : 3 * n], 1e-4)
        ev = self.eval_electrical(th, E, need_U=False)
        dth = w
        dw = (self.P0 - ev["Pe"] - self.D * w) / self.M
        dE = (self.E_star - E - self.nq * (ev["Qe"] - self.Q_star)) / self.tau_v
        return np.concatenate([dth, dw, dE])

    def simulate_2a(self, th0, w0, E0, T: float, method: str = "RK45", rtol: float = 1e-7, atol: float = 1e-9, **kw):
        y0 = np.concatenate([np.asarray(th0, float), np.asarray(w0, float), np.asarray(E0, float)])
        return solve_ivp(self.rhs_2a, (0.0, T), y0, method=method, rtol=rtol, atol=atol, **kw)

    def rhs_2b(self, t: float, y: np.ndarray) -> np.ndarray:
        n = self.N
        th = y[:n]
        w = y[n : 2 * n]
        E = np.maximum(y[2 * n : 3 * n], 1e-4)
        Id = y[3 * n : 4 * n]
        Iq = y[4 * n : 5 * n]
        ev = self.eval_electrical(th, E, need_U=False)
        Pe_2b = E * Id
        Qe_2b = -E * Iq
        dth = w
        dw = (self.P0 - Pe_2b - self.D * w) / self.M
        dE = (self.E_star - E - self.nq * (Qe_2b - self.Q_star)) / self.tau_v
        dId = (ev["Id_ref"] - Id) / self.tau_i
        dIq = (ev["Iq_ref"] - Iq) / self.tau_i
        return np.concatenate([dth, dw, dE, dId, dIq])

    def simulate_2b(self, th0, w0, E0, Id0=None, Iq0=None, T: float = 5.0, method: str = "BDF",
                    rtol: float = 1e-6, atol: float = 1e-8, **kw):
        th0 = np.asarray(th0, float)
        w0 = np.asarray(w0, float)
        E0 = np.asarray(E0, float)
        if Id0 is None or Iq0 is None:
            ev = self.eval_electrical(th0, E0, need_U=False)
            Id0 = ev["Id_ref"] if Id0 is None else np.asarray(Id0, float)
            Iq0 = ev["Iq_ref"] if Iq0 is None else np.asarray(Iq0, float)
        else:
            Id0 = np.asarray(Id0, float)
            Iq0 = np.asarray(Iq0, float)
        y0 = np.concatenate([th0, w0, E0, Id0, Iq0])
        return solve_ivp(self.rhs_2b, (0.0, T), y0, method=method, rtol=rtol, atol=atol, **kw)

    # ------------------------------------------------------------------
    # 5. Faltas e Classificadores de Estabilidade Verdadeira (2A e 2B)
    # ------------------------------------------------------------------
    def _fault_network(self, fault_bus: int = 0, fault_kind: str = "bus_short") -> GFMExtendedNetwork:
        Binf_f = self.Binf.copy()
        if fault_kind == "bus_short":
            Binf_f[fault_bus] += 1e3
        elif fault_kind == "all_zero":
            Binf_f[:] += 1e3
        else:
            raise ValueError(fault_kind)
        base_f = GFMNetwork(
            E=self.E_star,
            ports=self.base_net.ports,
            B=self.B,
            Binf=Binf_f,
            M=self.M,
            D=self.D,
            P0=self.P0,
            Vinf=0.0,
            name=self.name + "-fault",
        )
        # Reusa Q_star exato do pre-falta (sem recalcular equilibrio na falta!)
        ext_f = GFMExtendedNetwork.__new__(GFMExtendedNetwork)
        ext_f.base_net = base_f
        ext_f.E_star = self.E_star.copy()
        ext_f.nq = self.nq.copy()
        ext_f.tau_v = self.tau_v.copy()
        ext_f.tau_i = self.tau_i.copy()
        ext_f.Q_star = self.Q_star.copy()
        ext_f.E_min = self.E_min
        ext_f.E_max = self.E_max
        ext_f.name = self.name + "-fault"
        ext_f._V = None
        ext_f._theta0_nom = self._theta0_nom.copy()
        ext_f._E0_nom = self._E0_nom.copy()
        ext_f._Ueff0_nom = self._Ueff0_nom
        return ext_f

    def post_fault_state_2a(self, tc: float, fault_bus: int = 0, fault_kind: str = "bus_short"):
        """Integra dinamica 2A durante falta [0, tc] a partir do SEP (theta0, 0, E0)."""
        n = self.N
        th0, E0 = self._theta0_nom, self._E0_nom
        if tc <= 0.0:
            return th0.copy(), np.zeros(n), E0.copy()
        ext_f = self._fault_network(fault_bus=fault_bus, fault_kind=fault_kind)
        s = ext_f.simulate_2a(th0, np.zeros(n), E0, tc, method="RK45", rtol=1e-8, atol=1e-10)
        return s.y[:n, -1], s.y[n : 2 * n, -1], s.y[2 * n : 3 * n, -1]

    def post_fault_state_2b(self, tc: float, fault_bus: int = 0, fault_kind: str = "bus_short"):
        """Integra dinamica 2B completa durante falta [0, tc] a partir do SEP."""
        n = self.N
        th0, E0 = self._theta0_nom, self._E0_nom
        ev0 = self.eval_electrical(th0, E0, need_U=False)
        if tc <= 0.0:
            return th0.copy(), np.zeros(n), E0.copy(), ev0["Id_ref"].copy(), ev0["Iq_ref"].copy()
        ext_f = self._fault_network(fault_bus=fault_bus, fault_kind=fault_kind)
        s = ext_f.simulate_2b(th0, np.zeros(n), E0, ev0["Id_ref"], ev0["Iq_ref"], tc, method="Radau", rtol=1e-7, atol=1e-9)
        return (
            s.y[:n, -1],
            s.y[n : 2 * n, -1],
            s.y[2 * n : 3 * n, -1],
            s.y[3 * n : 4 * n, -1],
            s.y[4 * n : 5 * n, -1],
        )

    def classify_trajectory_2a(self, th_init, w_init, E_init, T: float = 6.0, method: str = "RK45",
                               rtol: float = 1e-6, atol: float = 1e-8, E_safe_stop: float | None = None) -> dict:
        """Simula 2A e classifica sincronismo angular, corredor de tensao [E_min, E_max] e conjunto.
        Se E_safe_stop > 0 for fornecido, usa parada antecipada exata certificada por E_acop_dot <= 0."""
        self._V = None
        n = self.N
        th0, E0 = self._theta0_nom, self._E0_nom
        has_inf = self.has_inf

        def stop_div(t, y):
            th = y[:n]
            rel = (th - th0) if has_inf else (th - th0) - np.mean(th - th0)
            return 3.5 * np.pi - float(np.max(np.abs(rel)))

        def stop_collapse(t, y):
            return float(np.min(y[2 * n : 3 * n])) - 0.05

        stop_div.terminal = True
        stop_collapse.terminal = True
        events = [stop_div, stop_collapse]

        if E_safe_stop is not None and E_safe_stop > 0.0:
            def stop_conv(t, y):
                th = y[:n]
                w = y[n : 2 * n]
                E = y[2 * n : 3 * n]
                rel = (th - th0) if has_inf else (th - th0) - np.mean(th - th0)
                w_rel = w if has_inf else w - np.mean(w)
                return max(
                    float(np.max(np.abs(rel))) / 0.10,
                    float(np.max(np.abs(w_rel))) / 0.35,
                    float(np.max(np.abs(E - E0))) / 0.03,
                ) - 1.0

            stop_conv.terminal = True
            stop_conv.direction = -1.0
            rel0 = (np.asarray(th_init) - th0) if has_inf else (np.asarray(th_init) - th0) - np.mean(np.asarray(th_init) - th0)
            w_rel0 = np.asarray(w_init) if has_inf else np.asarray(w_init) - np.mean(w_init)
            if max(float(np.max(np.abs(rel0))) / 0.10, float(np.max(np.abs(w_rel0))) / 0.35, float(np.max(np.abs(np.asarray(E_init) - E0))) / 0.03) > 1.0:
                events.append(stop_conv)

        s = self.simulate_2a(th_init, w_init, E_init, T, method=method, rtol=rtol, atol=atol, events=events)
        E_traj = s.y[2 * n : 3 * n, :]
        min_E = float(np.min(E_traj))
        max_E = float(np.max(E_traj))
        th_f = s.y[:n, -1]
        w_f = s.y[n : 2 * n, -1]
        E_f = s.y[2 * n : 3 * n, -1]
        rel = (th_f - th0) if has_inf else (th_f - th0) - np.mean(th_f - th0)
        w_rel = w_f if has_inf else w_f - np.mean(w_f)
        collapsed = len(s.t_events[1]) > 0
        diverged = len(s.t_events[0]) > 0
        sync_ok = (not diverged) and (not collapsed) and (float(np.max(np.abs(rel))) < 0.25) and (float(np.max(np.abs(w_rel))) < 0.8) and (float(np.max(np.abs(E_f - E0))) < 0.10)
        if sync_ok and E_safe_stop is not None and len(s.t_events) >= 3 and len(s.t_events[2]) > 0:
            # Confirma energeticamente E_acop < 0.35 * E_safe_stop (garantido convergir sem sair de [E_min, E_max])
            if self.E_acop(th_f, w_f, E_f) >= 0.35 * E_safe_stop:
                s2 = self.simulate_2a(th_f, w_f, E_f, max(T - float(s.t[-1]), 2.0), method=method, rtol=rtol, atol=atol,
                                      events=[stop_div, stop_collapse])
                E_traj2 = s2.y[2 * n : 3 * n, :]
                min_E = min(min_E, float(np.min(E_traj2)))
                max_E = max(max_E, float(np.max(E_traj2)))
                th_f, w_f, E_f = s2.y[:n, -1], s2.y[n : 2 * n, -1], s2.y[2 * n : 3 * n, -1]
                rel = (th_f - th0) if has_inf else (th_f - th0) - np.mean(th_f - th0)
                w_rel = w_f if has_inf else w_f - np.mean(w_f)
                sync_ok = (len(s2.t_events[0]) == 0) and (len(s2.t_events[1]) == 0) and (float(np.max(np.abs(rel))) < 0.25) and (float(np.max(np.abs(w_rel))) < 0.8) and (float(np.max(np.abs(E_f - E0))) < 0.10)
        volt_ok = (min_E >= self.E_min - 1e-6) and (max_E <= self.E_max + 1e-6)
        return dict(
            sync_ok=bool(sync_ok),
            volt_ok=bool(volt_ok),
            joint_ok=bool(sync_ok and volt_ok),
            min_E=min_E,
            max_E=max_E,
            t_end=float(s.t[-1]),
            final_ang_err=float(np.max(np.abs(rel))),
            final_w_err=float(np.max(np.abs(w_rel))),
            final_E_err=float(np.max(np.abs(E_f - E0))),
        )

    def classify_trajectory_2b(self, th_init, w_init, E_init, Id_init=None, Iq_init=None,
                               T: float = 6.0, method: str = "BDF", rtol: float = 1e-5, atol: float = 1e-7) -> dict:
        """Simula 2B (5N estados) e classifica sincronismo, corredor de tensao e conjunto."""
        self._V = None
        n = self.N
        th0, E0 = self._theta0_nom, self._E0_nom
        has_inf = self.has_inf

        def stop_div(t, y):
            th = y[:n]
            rel = (th - th0) if has_inf else (th - th0) - np.mean(th - th0)
            return 3.5 * np.pi - float(np.max(np.abs(rel)))

        def stop_collapse(t, y):
            return float(np.min(y[2 * n : 3 * n])) - 0.05

        stop_div.terminal = True
        stop_collapse.terminal = True

        s = self.simulate_2b(th_init, w_init, E_init, Id_init, Iq_init, T=T, method=method,
                             rtol=rtol, atol=atol, events=[stop_div, stop_collapse])
        E_traj = s.y[2 * n : 3 * n, :]
        min_E = float(np.min(E_traj))
        max_E = float(np.max(E_traj))
        th_f = s.y[:n, -1]
        w_f = s.y[n : 2 * n, -1]
        E_f = s.y[2 * n : 3 * n, -1]
        rel = (th_f - th0) if has_inf else (th_f - th0) - np.mean(th_f - th0)
        w_rel = w_f if has_inf else w_f - np.mean(w_f)
        collapsed = len(s.t_events[1]) > 0
        diverged = len(s.t_events[0]) > 0
        # Em 2B proximo a bifurcao de Hopf, checa oscilacao residual nos ultimos 20% do tempo
        sync_ok = (not diverged) and (not collapsed) and (float(np.max(np.abs(rel))) < 0.25) and (float(np.max(np.abs(w_rel))) < 0.8) and (float(np.max(np.abs(E_f - E0))) < 0.10)
        if sync_ok and s.y.shape[1] >= 10:
            i_tail = int(0.8 * s.y.shape[1])
            w_tail = s.y[n : 2 * n, i_tail:]
            w_rel_tail = w_tail if has_inf else w_tail - np.mean(w_tail, axis=0, keepdims=True)
            if float(np.max(np.abs(w_rel_tail))) > 1.5:
                sync_ok = False
        volt_ok = (min_E >= self.E_min - 1e-6) and (max_E <= self.E_max + 1e-6)
        return dict(
            sync_ok=bool(sync_ok),
            volt_ok=bool(volt_ok),
            joint_ok=bool(sync_ok and volt_ok),
            min_E=min_E,
            max_E=max_E,
            t_end=float(s.t[-1]),
            final_ang_err=float(np.max(np.abs(rel))),
            final_w_err=float(np.max(np.abs(w_rel))),
            final_E_err=float(np.max(np.abs(E_f - E0))),
        )

    def cct_2a(self, criterion_fn, fault_bus: int = 0, fault_kind: str = "bus_short",
               tmax: float = 0.35, tol: float = 5e-4) -> float:
        """CCT em Nivel 2A (bracketing cronologico + bissecao)."""
        n = self.N
        if not criterion_fn(self._theta0_nom, np.zeros(n), self._E0_nom):
            return 0.0
        ts = np.linspace(0.0, tmax, 26)
        lo, hi = 0.0, None
        for t_val in ts[1:]:
            th, w, E = self.post_fault_state_2a(float(t_val), fault_bus=fault_bus, fault_kind=fault_kind)
            if criterion_fn(th, w, E):
                lo = float(t_val)
            else:
                hi = float(t_val)
                break
        if hi is None:
            return float(np.inf)
        while hi - lo > tol:
            mid = 0.5 * (lo + hi)
            th, w, E = self.post_fault_state_2a(mid, fault_bus=fault_bus, fault_kind=fault_kind)
            if criterion_fn(th, w, E):
                lo = mid
            else:
                hi = mid
        return float(lo)

    def cct_2b(self, criterion_fn, fault_bus: int = 0, fault_kind: str = "bus_short",
               tmax: float = 0.35, tol: float = 5e-4) -> float:
        """CCT em Nivel 2B (bracketing cronologico + bissecao)."""
        n = self.N
        ev0 = self.eval_electrical(self._theta0_nom, self._E0_nom, need_U=False)
        if not criterion_fn(self._theta0_nom, np.zeros(n), self._E0_nom, ev0["Id_ref"], ev0["Iq_ref"]):
            return 0.0
        ts = np.linspace(0.0, tmax, 26)
        lo, hi = 0.0, None
        for t_val in ts[1:]:
            st = self.post_fault_state_2b(float(t_val), fault_bus=fault_bus, fault_kind=fault_kind)
            if criterion_fn(*st):
                lo = float(t_val)
            else:
                hi = float(t_val)
                break
        if hi is None:
            return float(np.inf)
        while hi - lo > tol:
            mid = 0.5 * (lo + hi)
            st = self.post_fault_state_2b(mid, fault_bus=fault_bus, fault_kind=fault_kind)
            if criterion_fn(*st):
                lo = mid
            else:
                hi = mid
        return float(lo)


# ============================================================================
# Construtores de Redes Estendidas (N=1, 2, 3 e Kundur N=4)
# ============================================================================
def make_extended_network(
    N: int,
    topology: str = "radial",
    kind: str = "circular",
    Imax: float = 1.2,
    X0: float = 0.1618,
    Xline: float = 0.4,
    E: float = 1.0,
    H: float = 1.0,
    Dp: float = 10.0,
    P0=None,
    infinite_bus: bool = False,
    Xinf: float = 0.4,
    kins: float = 2.35767,
    Ith: float = 1.0,
    Imax_list=None,
    nq: float = 0.05,
    tau_v: float = 0.05,
    tau_i: float = 0.002,
    E_min: float = 0.75,
    E_max: float = 1.25,
    Q_star=None,
) -> GFMExtendedNetwork:
    """Constroi GFMExtendedNetwork reaproveitando make_network (src/network.py)."""
    base = make_network(
        N=N, topology=topology, kind=kind, Imax=Imax, X0=X0, Xline=Xline, E=E, H=H, Dp=Dp,
        P0=P0, infinite_bus=infinite_bus, Xinf=Xinf, kins=kins, Ith=Ith, Imax_list=Imax_list,
    )
    return GFMExtendedNetwork(
        base_net=base,
        E_star=np.full(N, E),
        nq=np.full(N, nq) if np.ndim(nq) == 0 else np.asarray(nq, dtype=float),
        tau_v=np.full(N, tau_v) if np.ndim(tau_v) == 0 else np.asarray(tau_v, dtype=float),
        tau_i=np.full(N, tau_i) if np.ndim(tau_i) == 0 else np.asarray(tau_i, dtype=float),
        Q_star=Q_star,
        E_min=E_min,
        E_max=E_max,
        name=f"ext-{base.name}-nq{nq}-tv{tau_v}-ti{tau_i}",
    )


def make_kundur_network(
    kind: str = "circular",
    nq: float = 0.05,
    tau_v: float = 0.05,
    tau_i: float = 0.002,
    E_min: float = 0.75,
    E_max: float = 1.25,
    P0=None,
) -> GFMExtendedNetwork:
    """Rede N=4 estilo Kundur Duas Areas 100% GFM (notas/esboco_kundur_vsclib.md).

    Rastreabilidade:
      - [LIDO] arXiv:2405.06103, Sec. IV e Tabela 5 (p. 21):
          S_base = 900 MVA, f_0 = 50 Hz (omega_0 = 100*pi),
          H = [4.5, 4.5, 4.175, 6.175] s, D = 20 pu, Imax = 1.25 pu,
          X_f = 0.15 pu (porta GFM), X_tr = 0.15 pu (transformadores G1..G4).
      - [ASSUMIDO] Topologia padrao de 11 barras de Kundur (1994, Ex. 12.6, citado como [19] em 2405.06103),
          convertida para base 900 MVA (x_L = 0.009 pu/km) e Kron-reduzida sem perdas das barras
          5..11 para os 4 terminais dos GFMs (1..4):
            5-6: 25 km (0.225 pu); 6-7: 10 km (0.090 pu); 7-8: 2x110 km (0.495 pu);
            8-9: 2x110 km (0.495 pu); 9-10: 10 km (0.090 pu); 10-11: 25 km (0.225 pu).
          Transferencia inter-area (Area 1 -> Area 2): P0 = [0.30, 0.20, -0.25, -0.25] pu (~450 MW).
    """
    # Indices 0..3 = terminais GFM 1..4; indices 4..10 = barras 5..11 de Kundur
    n_tot = 11
    L_full = np.zeros((n_tot, n_tot))

    def add_line(i, j, X):
        b = 1.0 / X
        L_full[i, i] += b
        L_full[j, j] += b
        L_full[i, j] -= b
        L_full[j, i] -= b

    # Transformadores [LIDO: 0.15 pu em 900 MVA]
    add_line(0, 4, 0.15)   # G1 - bus 5
    add_line(1, 5, 0.15)   # G2 - bus 6
    add_line(2, 10, 0.15)  # G3 - bus 11
    add_line(3, 9, 0.15)   # G4 - bus 10

    # Linhas de transmissao [ASSUMIDO: Kundur 1994 Ex. 12.6 convertido para base 900 MVA]
    add_line(4, 5, 0.225)   # bus 5 - bus 6 (25 km)
    add_line(5, 6, 0.090)   # bus 6 - bus 7 (10 km)
    add_line(6, 7, 0.495)   # bus 7 - bus 8 (110 km x 2 circuitos paralelos)
    add_line(7, 8, 0.495)   # bus 8 - bus 9 (110 km x 2 circuitos paralelos)
    add_line(8, 9, 0.090)   # bus 9 - bus 10 (10 km)
    add_line(9, 10, 0.225)  # bus 10 - bus 11 (25 km)

    # Reducao de Kron exata para as 4 barras terminais (0..3)
    L_gg = L_full[:4, :4]
    L_gl = L_full[:4, 4:]
    L_lg = L_full[4:, :4]
    L_ll = L_full[4:, 4:]
    L_red = L_gg - L_gl @ np.linalg.solve(L_ll, L_lg)
    L_red = 0.5 * (L_red + L_red.T)
    B = -L_red.copy()
    np.fill_diagonal(B, 0.0)
    B = np.maximum(B, 0.0)

    H_vec = np.array([4.5, 4.5, 4.175, 6.175], dtype=float)  # [LIDO] 2405.06103 Tab. 5
    D_val = 20.0                                              # [LIDO] 2405.06103 Tab. 5
    Imax_val = 1.25                                           # [LIDO] 2405.06103 Tab. 5
    X0_val = 0.15                                             # [LIDO] 2405.06103 Tab. 5 (filtro)
    M = 2.0 * H_vec / OMEGA0
    D = np.full(4, D_val / OMEGA0)
    P0_vec = np.array([0.30, 0.20, -0.25, -0.25], dtype=float) if P0 is None else np.asarray(P0, dtype=float)
    ports = [Port(X0_val, kind, Imax=Imax_val, Ith=1.0, kins=0.49) for _ in range(4)]

    base = GFMNetwork(
        E=np.ones(4),
        ports=ports,
        B=B,
        Binf=np.zeros(4),
        M=M,
        D=D,
        P0=P0_vec,
        name=f"kundur-N4-{kind}",
    )
    return GFMExtendedNetwork(
        base_net=base,
        E_star=np.ones(4),
        nq=np.full(4, nq),
        tau_v=np.full(4, tau_v),
        tau_i=np.full(4, tau_i),
        E_min=E_min,
        E_max=E_max,
        name=f"ext-kundur-N4-{kind}",
    )


# ============================================================================
# 6. Diagnostico de Falsos Positivos dos Modelos Reduzidos (2609.36978 e Exp. 1)
# ============================================================================
def diagnose_reduced_false_positives_n2(
    kind: str = "circular",
    Dp: float = 10.0,
    H: float = 1.0,
    nq: float = 0.05,
    tau_v: float = 0.05,
    tau_i: float = 0.002,
    E_min: float = 0.75,
    E_max: float = 1.25,
    n_samples: int = 200,
    seed: int = 0,
) -> dict:
    """Demonstra numericamente onde os certificados reduzidos de angulo (2609.36978 energia
    e Exp. 1 Via A) produzem FALSOS POSITIVOS (violacoes reais > 0) nos modelos estendidos 2A e 2B."""
    from gfm_core import paper_two_gfm
    from lyapunov_exp1 import synthesize_via_a_1dof

    rel_model = paper_two_gfm(kind=kind, H=H, Dp=Dp)
    d0 = rel_model.delta0()
    a_en, b_en, Ecr_red = rel_model.energy_set_interval()
    via_a_red = synthesize_via_a_1dof(rel_model, prove_interval=False)

    ext = make_extended_network(
        N=2, topology="radial", kind=kind, H=H, Dp=Dp, P0=[0.8, -0.8],
        nq=nq, tau_v=tau_v, tau_i=tau_i, E_min=E_min, E_max=E_max,
    )
    th0_ext, E0_ext = ext.theta0, ext.E0

    # Amostra estados iniciais (delta, w_delta) dentro da energia reduzida e da Via A reduzida,
    # inicializando E(0) = E0 (1.0 pu) e tambem pequenas perturbacoes de tensao
    rng = np.random.default_rng(seed)

    def _sample_in_reduced(cert_fn, d_lo, d_hi, w_lo, w_hi, n_pts):
        pts = []
        for _ in range(n_pts * 40):
            dv = float(rng.uniform(d_lo, d_hi))
            wv = float(rng.uniform(w_lo, w_hi))
            if bool(cert_fn(dv, wv)):
                pts.append((dv, wv))
                if len(pts) >= n_pts:
                    break
        return pts

    pts_en = _sample_in_reduced(lambda d, w: rel_model.in_energy_set(d, w)[0], a_en, b_en, -35.0, 35.0, n_samples)
    pts_va = _sample_in_reduced(lambda d, w: via_a_red.in_certified_set(d, w)[0],
                                via_a_red.d_min, via_a_red.d_max, max(via_a_red.w_min, -45.0), min(via_a_red.w_max, 45.0), n_samples)

    def _eval_pts(pts, level="2a"):
        n_sync_fail = 0
        n_volt_fail = 0
        n_joint_fail = 0
        worst_min_E = 10.0
        examples = []
        for dv, wv in pts:
            # Em N=2 com P0=[0.8, -0.8], delta = theta_1 - theta_2, logo th = [0, -dv] ou [dv, 0]
            # Nota: em make_network(N=2), P0=[0.8, -0.8] => theta_1 > theta_2 => th = [dv, 0.0], w = [wv/2, -wv/2]
            th_i = np.array([dv, 0.0], dtype=float)
            w_i = np.array([0.5 * wv, -0.5 * wv], dtype=float)
            if level == "2a":
                res = ext.classify_trajectory_2a(th_i, w_i, E0_ext, T=5.0)
            else:
                res = ext.classify_trajectory_2b(th_i, w_i, E0_ext, T=5.0)
            worst_min_E = min(worst_min_E, res["min_E"])
            if not res["sync_ok"]:
                n_sync_fail += 1
            if not res["volt_ok"]:
                n_volt_fail += 1
            if not res["joint_ok"]:
                n_joint_fail += 1
                if len(examples) < 5:
                    examples.append(dict(delta_deg=float(np.degrees(dv)), w_delta=float(wv),
                                         sync_ok=res["sync_ok"], volt_ok=res["volt_ok"], min_E=res["min_E"]))
        return dict(
            n_tested=len(pts),
            n_sync_fail=n_sync_fail,
            n_volt_fail=n_volt_fail,
            n_joint_fail=n_joint_fail,
            rate_sync_fail=float(n_sync_fail / max(len(pts), 1)),
            rate_joint_fail=float(n_joint_fail / max(len(pts), 1)),
            worst_min_E=float(worst_min_E),
            examples=examples,
        )

    # Tambem compara salto critico de angulo (w=0, E=E0) e CCT (falta bus_short)
    def _crit_jump(level="2a", joint=True):
        lo, hi = 0.0, np.pi - d0
        # Bracketing fino
        for dj in np.linspace(0.1, np.pi - d0, 30):
            th_i = np.array([d0 + dj, 0.0])
            res = ext.classify_trajectory_2a(th_i, np.zeros(2), E0_ext, T=5.0) if level == "2a" else ext.classify_trajectory_2b(th_i, np.zeros(2), E0_ext, T=5.0)
            ok = res["joint_ok"] if joint else res["sync_ok"]
            if not ok:
                hi = float(dj)
                break
            lo = float(dj)
        for _ in range(12):
            mid = 0.5 * (lo + hi)
            th_i = np.array([d0 + mid, 0.0])
            res = ext.classify_trajectory_2a(th_i, np.zeros(2), E0_ext, T=5.0) if level == "2a" else ext.classify_trajectory_2b(th_i, np.zeros(2), E0_ext, T=5.0)
            ok = res["joint_ok"] if joint else res["sync_ok"]
            lo, hi = (mid, hi) if ok else (lo, mid)
        return float(np.degrees(lo))

    jump_red = float(np.degrees(rel_model.critical_jump("energy")))
    jump_2a_sync = _crit_jump("2a", joint=False)
    jump_2a_joint = _crit_jump("2a", joint=True)
    jump_2b_sync = _crit_jump("2b", joint=False) if tau_i > 0 else jump_2a_sync

    return dict(
        params=dict(kind=kind, Dp=Dp, H=H, nq=nq, tau_v=tau_v, tau_i=tau_i, E_min=E_min, E_max=E_max),
        reduced_energy_on_2a=_eval_pts(pts_en, "2a"),
        reduced_via_a_on_2a=_eval_pts(pts_va, "2a"),
        reduced_energy_on_2b=_eval_pts(pts_en, "2b") if tau_i > 0 else None,
        reduced_via_a_on_2b=_eval_pts(pts_va, "2b") if tau_i > 0 else None,
        critical_jump_deg=dict(
            reduced_energy=jump_red,
            ext_2a_sync=jump_2a_sync,
            ext_2a_joint=jump_2a_joint,
            ext_2b_sync=jump_2b_sync,
        ),
    )
