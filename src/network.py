"""Rede de N GFM (Kron-reduzida, indutiva) com portas limitadas - Zhou & Gu 2609.36978 (eq. 1-14).

Ueff(theta) = min_V Unet(theta, V)  (convexo em V) e Pe = grad_theta Ueff (eq. 10).
Opcionalmente uma barra infinita (V=Vinf angulo 0) ligada por susceptancia Binf_k.
"""
from __future__ import annotations

from dataclasses import dataclass, field
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import fsolve, minimize

from gfm_core import OMEGA0, Port


@dataclass
class GFMNetwork:
    E: np.ndarray            # (N,) modulo das tensoes internas (constantes)
    ports: list              # N Port
    B: np.ndarray            # (N,N) susceptancias 1/X_ij (0 = sem linha), simetrica, diag 0
    Binf: np.ndarray         # (N,) susceptancia para a barra infinita (0 = nenhuma)
    M: np.ndarray            # (N,) inercias M_k = 2H_k/w0
    D: np.ndarray            # (N,) amortecimentos D_k
    P0: np.ndarray           # (N,) potencias efetivas P0 (eq. 12)
    Vinf: float = 1.0
    name: str = ""
    _V: np.ndarray = field(default=None, repr=False)
    _cache: dict = field(default_factory=dict, repr=False)

    def __post_init__(self):
        self._build_cache()

    def _build_cache(self):
        L = np.diag(self.B.sum(1)) - self.B
        L_eff = L + np.diag(self.Binf)
        X0 = np.array([p.X0 for p in self.ports], dtype=float)
        invX0 = 1.0 / X0
        Imax = np.array([p.Imax for p in self.ports], dtype=float)
        Ith = np.array([p.Ith for p in self.ports], dtype=float)
        kins = np.array([p.kins for p in self.ports], dtype=float)
        is_circ = np.array([p.kind == "circular" for p in self.ports], dtype=bool)
        is_ins = np.array([p.kind == "insertion" for p in self.ports], dtype=bool)
        dV_thr = np.where(is_circ, X0 * Imax, np.where(is_ins & (kins > 0), X0 * Ith, np.inf))
        A_lin = L_eff + np.diag(invX0)
        self._cache = dict(
            L=L,
            L_eff=L_eff,
            X0=X0,
            invX0=invX0,
            Imax=Imax,
            Ith=Ith,
            kins=kins,
            is_circ=is_circ,
            is_ins=is_ins,
            dV_thr=dV_thr,
            A_lin_inv=np.linalg.inv(A_lin),
            Binf_Vinf=self.Binf * self.Vinf,
        )

    @property
    def N(self):
        return len(self.E)

    # ------------------------------------------------------------------ rede
    def _unpack(self, x):
        n = self.N
        return x[:n] + 1j * x[n:]

    def _port_eval(self, a):
        """Avaliacao vetorizada de f(a), y=f(a)/a, f'(a), U(a) para todas as N portas."""
        c = self._cache
        invX0 = c["invX0"]
        X0 = c["X0"]
        f = a * invX0
        y = invX0.copy()
        fp = invX0.copy()
        U = 0.5 * a * a * invX0

        mc = c["is_circ"] & (a > c["dV_thr"])
        if np.any(mc):
            Im = c["Imax"][mc]
            X0m = X0[mc]
            am = a[mc]
            f[mc] = Im
            y[mc] = Im / am
            fp[mc] = 0.0
            U[mc] = 0.5 * X0m * Im * Im + Im * (am - X0m * Im)

        mi = c["is_ins"] & (c["kins"] > 0.0) & (a > c["dV_thr"])
        if np.any(mi):
            X0m = X0[mi]
            km = c["kins"][mi]
            Ithm = c["Ith"][mi]
            am = a[mi]
            bm = X0m - km * Ithm
            disc = np.sqrt(bm * bm + 4.0 * km * am)
            Im = (-bm + disc) / (2.0 * km)
            f[mi] = Im
            y[mi] = Im / am
            fp[mi] = 1.0 / disc
            U[mi] = (
                0.5 * X0m * Ithm * Ithm
                + 0.5 * bm * (Im * Im - Ithm * Ithm)
                + (2.0 / 3.0) * km * (Im**3 - Ithm**3)
            )
        return f, y, fp, U

    def Unet(self, theta, V):
        Ek = self.E * np.exp(1j * theta)
        dV = np.abs(Ek - V)
        _, _, _, Up = self._port_eval(dV)
        c = self._cache
        Vr, Vi = V.real, V.imag
        L = c["L"]
        u = float(np.sum(Up))
        u += 0.5 * float(Vr @ (L @ Vr) + Vi @ (L @ Vi))
        u += 0.5 * float(np.sum(self.Binf * ((Vr - self.Vinf) ** 2 + Vi**2)))
        return u

    def _grad(self, theta, V):
        Ek = self.E * np.exp(1j * theta)
        d = Ek - V
        a = np.abs(d)
        _, y, _, _ = self._port_eval(a)
        c = self._cache
        return -y * d + c["L_eff"] @ V - c["Binf_Vinf"]

    def solve_V_lbfgs(self, theta, V0=None, tol=1e-13):
        """Solver KCL de referencia via L-BFGS-B (usado tambem como fallback)."""
        theta = np.asarray(theta, dtype=float)
        if V0 is None:
            V0 = self._V if self._V is not None else 0.9 * self.E * np.exp(1j * theta)
        x0 = np.concatenate([V0.real, V0.imag])

        def fun(x):
            V = self._unpack(x)
            g = self._grad(theta, V)
            return self.Unet(theta, V), np.concatenate([g.real, g.imag])

        r = minimize(fun, x0, jac=True, method="L-BFGS-B", options=dict(ftol=0.0, gtol=tol, maxiter=2000, maxcor=30))
        V = self._unpack(r.x)
        self._V = V
        return V, r.fun, r

    def solve_V_newton(self, theta, V0=None, tol=1e-13, maxiter=50, need_U=True):
        """Solver KCL rapido via Newton semissuave amortecido com Hessiana exata por partes,
        regularizacao Levenberg-Marquardt para degenerescencia total, warm-start e fallback L-BFGS-B."""
        theta = np.asarray(theta, dtype=float)
        c = self._cache
        n = self.N
        Ek = self.E * np.exp(1j * theta)
        L = c["L"]
        L_eff = c["L_eff"]
        Binf_Vinf = c["Binf_Vinf"]
        dV_thr = c["dV_thr"]

        # Caminho rapido: testa solucao linear exata (1 matvec O(N^2)); se nenhuma porta satura, e exata!
        if V0 is None:
            V_lin = c["A_lin_inv"] @ (c["invX0"] * Ek + Binf_Vinf)
            if np.all(np.abs(Ek - V_lin) <= dV_thr):
                self._V = V_lin
                u = self.Unet(theta, V_lin) if need_U else 0.0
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

        def eval_state(vr, vi):
            dr = Er - vr
            di = Ei - vi
            a = np.hypot(dr, di)
            _, y, fp, Up = self._port_eval(a)
            gr = -y * dr + L_eff @ vr - Binf_Vinf
            gi = -y * di + L_eff @ vi
            u = float(np.sum(Up)) + 0.5 * float(vr @ (L @ vr) + vi @ (L @ vi))
            if np.any(self.Binf != 0.0):
                u += 0.5 * float(np.sum(self.Binf * ((vr - self.Vinf) ** 2 + vi * vi)))
            return u, gr, gi, dr, di, a, y, fp

        u, gr, gi, dr, di, a, y, fp = eval_state(Vr, Vi)
        gnorm = max(float(np.max(np.abs(gr))), float(np.max(np.abs(gi))))
        if gnorm <= tol:
            V = Vr + 1j * Vi
            self._V = V
            return V, u, dict(method="newton", nit=0, gnorm=gnorm)

        nit = 0
        for nit in range(1, maxiter + 1):
            # Verifica se estamos estritamente no regime linear -> passo exato unico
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

            # Monta Hessiana exata por partes (2N x 2N, SPD fora da degenerescencia total)
            inv_a = np.where(a > 1e-15, 1.0 / np.where(a > 1e-15, a, 1.0), 0.0)
            ur = dr * inv_a
            ui = di * inv_a
            coef = fp - y  # <= 0 (0 no regime linear)

            H[:n, :n] = L_eff
            H[:n, :n][idx, idx] += y + coef * ur * ur
            H[n:, n:] = L_eff
            H[n:, n:][idx, idx] += y + coef * ui * ui
            H[:n, n:] = 0.0
            H[:n, n:][idx, idx] = coef * ur * ui
            H[n:, :n] = H[:n, n:]

            gvec = np.concatenate([gr, gi])
            # Resolve (H + mu*I) dx = -g com regularizacao adaptativa para casos singulares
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
                # Passo de gradiente normalizado como ultimo recurso antes de fallback
                dx = -gvec / max(float(np.linalg.norm(gvec)), 1.0)
                slope = float(gvec @ dx)

            # Armijo backtracking sobre Unet (convexo)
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
                break

        # Fallback seguro para L-BFGS-B se Newton nao atingir tol
        V = Vr + 1j * Vi
        return self.solve_V_lbfgs(theta, V0=V, tol=tol)

    def solve_V(self, theta, V0=None, tol=1e-13, method="newton", need_U=True):
        if method == "lbfgs":
            return self.solve_V_lbfgs(theta, V0=V0, tol=tol)
        return self.solve_V_newton(theta, V0=V0, tol=tol, need_U=need_U)

    def Ueff(self, theta):
        return self.solve_V(theta)[1]

    def saturation_mask(self, theta):
        """Retorna mascara booleana (N,) indicando quais GFMs estao saturados/nao-lineares."""
        theta = np.asarray(theta, dtype=float)
        V, _, _ = self.solve_V(theta, need_U=False)
        Ek = self.E * np.exp(1j * theta)
        return np.abs(Ek - V) > self._cache["dV_thr"]

    def Pe(self, theta):
        theta = np.asarray(theta, dtype=float)
        V, _, _ = self.solve_V(theta, need_U=False)
        Ek = self.E * np.exp(1j * theta)
        dV = Ek - V
        a = np.abs(dV)
        f, _, _, _ = self._port_eval(a)
        with np.errstate(invalid="ignore", divide="ignore"):
            I = np.where(a > 0, -1j * f * dV / np.where(a > 0, a, 1.0), 0.0)
        return np.real(Ek * np.conj(I))

    # ------------------------------------------------------------ dinamica
    def rhs(self, t, y):
        n = self.N
        th, w = y[:n], y[n:]
        return np.concatenate([w, (self.P0 - self.Pe(th) - self.D * w) / self.M])

    def simulate(self, th0, w0, T, rtol=1e-8, atol=1e-10, **kw):
        y0 = np.concatenate([th0, w0])
        return solve_ivp(self.rhs, (0, T), y0, method="RK45", rtol=rtol, atol=atol, **kw)

    # ------------------------------------------------------------ equilibrio
    def jac_Pe(self, theta, h=1e-5):
        n = self.N
        J = np.zeros((n, n))
        for j in range(n):
            e = np.zeros(n)
            e[j] = h
            J[:, j] = (self.Pe(theta + e) - self.Pe(theta - e)) / (2 * h)
        return J

    def equilibrium(self, theta_guess):
        """Resolve Pe(theta)=P0 (theta_1 fixo se nao ha barra infinita)."""
        n = self.N
        free_all = self.Binf.sum() > 0
        if free_all:
            f = lambda th: self.Pe(th) - self.P0
            th = fsolve(f, theta_guess, xtol=1e-12)
        else:
            def f(z):
                th = np.concatenate([[0.0], z])
                return (self.Pe(th) - self.P0)[1:]

            z = fsolve(f, np.asarray(theta_guess)[1:] - theta_guess[0], xtol=1e-12)
            th = np.concatenate([[0.0], z])
        return th

    def Utot(self, theta, theta0):
        return self.Ueff(theta) - self.Ueff(theta0) - self.P0 @ (np.asarray(theta) - theta0)

    def energy(self, theta, w, theta0):
        return 0.5 * np.sum(self.M * np.asarray(w) ** 2) + self.Utot(theta, theta0)

    def _reduced_eigs(self, J):
        S = 0.5 * (J + J.T)
        if self.Binf.sum() == 0:
            # Projeta no complemento ortogonal ao modo uniforme 1 (evita ruido numerico no autovalor 0)
            n = self.N
            Q, _ = np.linalg.qr(np.column_stack([np.ones(n), np.eye(n, n - 1)]))
            B = Q[:, 1:]
            return np.linalg.eigvalsh(B.T @ S @ B)
        return np.linalg.eigvalsh(S)

    def is_stable_eq(self, theta):
        ev = self._reduced_eigs(self.jac_Pe(theta))
        return bool(np.all(ev > 0)), ev

    def find_ueps(self, theta0, n_starts=40, spread=2.0, seed=0):
        """UEPs tipo 1 por multistart [ASSUMIDO: enumeracao heuristica, sem garantia de completude]."""
        rng = np.random.default_rng(seed)
        found = []
        for _ in range(n_starts):
            g = theta0 + rng.uniform(-spread, spread, self.N)
            try:
                th = self.equilibrium(g)
            except Exception:
                continue
            if np.max(np.abs(self.Pe(th) - self.P0)) > 1e-8:
                continue
            if self.Binf.sum() == 0:
                th = th - th[0]
            ev = self._reduced_eigs(self.jac_Pe(th))
            if np.sum(ev < 0) == 1:
                if not any(np.allclose(np.sin(th - u), 0, atol=1e-5) and np.allclose(np.cos(th - u), 1, atol=1e-5) for u in found):
                    found.append(th)
        return found

    def Ecr(self, theta0, **kw):
        ueps = self.find_ueps(theta0, **kw)
        if not ueps:
            raise RuntimeError("nenhum UEP tipo 1 encontrado")
        vals = [self.Utot(u, theta0) for u in ueps]
        i = int(np.argmin(vals))
        return float(vals[i]), ueps[i], len(ueps)


# --------------------------------------------------------------------------
def make_network(N, topology="radial", kind="circular", Imax=1.2, X0=0.1618, Xline=0.4, E=1.0, H=1.0, Dp=10.0,
                 P0=None, infinite_bus=False, Xinf=0.4, kins=2.35767, Ith=1.0, Imax_list=None) -> GFMNetwork:
    """Geradores de rede: 'radial' (caminho 1-2-...-N), 'star' (barra 1 central), 'ring' (ciclo).
    P0 padrao (soma zero sem barra infinita): geradores em 1..N-1 com 0.8/(N-1)... [ASSUMIDO]."""
    B = np.zeros((N, N))

    def link(i, j):
        B[i, j] = B[j, i] = 1.0 / Xline

    if topology == "radial":
        for i in range(N - 1):
            link(i, i + 1)
    elif topology == "star":
        for i in range(1, N):
            link(0, i)
    elif topology == "ring":
        if N < 3:
            raise ValueError("anel precisa de N>=3")
        for i in range(N):
            link(i, (i + 1) % N)
    else:
        raise ValueError(topology)
    Imax_list = [Imax] * N if Imax_list is None else Imax_list
    ports = [Port(X0, kind, Imax=Imax_list[k], Ith=Ith, kins=kins) for k in range(N)]
    Binf = np.zeros(N)
    if infinite_bus:
        Binf[0] = 1.0 / Xinf
    if P0 is None:
        if infinite_bus:
            P0 = np.full(N, 0.8 / N)
        else:
            P0 = np.concatenate([np.full(N - 1, 0.8 / (N - 1)) if N > 1 else [], [-0.8]]) if N > 1 else np.array([0.0])
    P0 = np.asarray(P0, dtype=float)
    M = np.full(N, 2 * H / OMEGA0)
    D = np.full(N, Dp / OMEGA0)
    return GFMNetwork(np.full(N, E), ports, B, Binf, M, D, P0, name=f"{topology}-N{N}-{kind}")
