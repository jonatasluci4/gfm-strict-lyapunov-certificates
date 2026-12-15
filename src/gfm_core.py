"""Núcleo do modelo reduzido de GFM com limitação de corrente (Zhou & Gu, arXiv:2609.36978).

Todas as equações referem-se ao artigo central (seção/eq. entre parênteses).
Marcações: [LIDO] = no artigo; [ASSUMIDO] = escolha minha.

Modelo (N GFM, rede indutiva Kron-reduzida):  theta_dot = omega,
    M omega_dot = P0 - Pe(theta) - D omega           (eq. 11)
Porta: I_k = -j f_k(dV_k) dV_k/|dV_k|                (eq. 1 com phi=pi/2, eq. 2)
Potencial: U_k = int_0^dV f_k ; Unet (eq. 6) ; Ueff = min_V Unet (eq. 7; a minimização
convexa em V é [DERIVADO]: f_k não decrescente => U_k convexo em V; grad=0 <=> KCL, eq. 9).
Pe_k = dUeff/dtheta_k = Re{E_k conj(I_k)}            (eq. 10)

Casos fechados (N=2 série, ou N=1 contra barra infinita = porta 2 ideal X0=0):
    Pe(delta) = E1 E2 sin(delta)/dE * F(dE)          (eq. 24)
"""
from __future__ import annotations

from dataclasses import dataclass, field
import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq

OMEGA0 = 2 * np.pi * 50.0  # [LIDO] Tabela I do artigo central


# ----------------------------------------------------------------------------
# Porta de um GFM: caracteristica corrente-tensao f_k e potencial U_k
# ----------------------------------------------------------------------------
@dataclass(frozen=True)
class Port:
    """kind: 'none' (sem limite), 'circular' (eq. 3), 'insertion' (X_eq(I)=X0+k max(I-Ith,0))."""

    X0: float
    kind: str = "circular"
    Imax: float = 1.2
    Ith: float = 1.0
    kins: float = 0.0

    def f(self, dV):
        dV = np.asarray(dV, dtype=float)
        if self.X0 == 0.0:
            raise ValueError("porta ideal (X0=0) nao tem f(dV)")
        if self.kind == "none":
            return dV / self.X0
        if self.kind == "circular":
            return np.minimum(dV / self.X0, self.Imax)
        if self.kind == "insertion":
            return self._finv_ins(dV)
        raise ValueError(self.kind)

    def _finv_ins(self, dV):
        # dV = I (X0 + k max(I-Ith,0)); resolve I >= 0 monotono
        X0, k, Ith = self.X0, self.kins, self.Ith
        dV = np.asarray(dV, dtype=float)
        I_lin = dV / X0
        if k == 0.0:
            return I_lin
        # I > Ith: k I^2 + (X0 - k Ith) I - dV = 0
        b = X0 - k * Ith
        I_quad = (-b + np.sqrt(b * b + 4 * k * dV)) / (2 * k)
        return np.where(dV <= X0 * Ith, I_lin, I_quad)

    def U(self, dV):
        """Potencial de porta, eq. (4): U = int_0^dV f(s) ds (forma fechada)."""
        dV = np.asarray(dV, dtype=float)
        X0 = self.X0
        if self.kind == "none":
            return dV**2 / (2 * X0)
        if self.kind == "circular":
            dVs = X0 * self.Imax
            return np.where(dV <= dVs, dV**2 / (2 * X0), X0 * self.Imax**2 / 2 + self.Imax * (dV - dVs))
        if self.kind == "insertion":
            I = self._finv_ins(dV)
            k, Ith = self.kins, self.Ith
            # int f d(dV) = int I d(dV(I)) = int I (X0 + 2kI - k Ith) dI  (I>Ith)
            U_lin = X0 * np.minimum(I, Ith) ** 2 / 2
            U_q = ((X0 - k * Ith) * (I**2 - Ith**2) / 2 + 2 * k * (I**3 - Ith**3) / 3) * (I > Ith)
            return U_lin + U_q
        raise ValueError(self.kind)

    def Xeq_unsat(self, I):
        """Reatancia equivalente no ramo nao saturado (circular => X0)."""
        if self.X0 == 0.0:
            return 0.0 * np.asarray(I, dtype=float)
        if self.kind == "insertion":
            return self.X0 + self.kins * np.maximum(np.asarray(I, dtype=float) - self.Ith, 0.0)
        return self.X0 + 0.0 * np.asarray(I, dtype=float)

    @property
    def cap(self) -> float:
        return self.Imax if self.kind == "circular" else np.inf


IDEAL_BUS = Port(X0=0.0, kind="none")  # barramento infinito (porta 2 ideal) [DERIVADO]


# ----------------------------------------------------------------------------
# Cadeia em serie (N=2 do artigo; N=1 contra barramento infinito)
# ----------------------------------------------------------------------------
@dataclass
class SeriesChain:
    port1: Port
    port2: Port
    X12: float
    E1: float = 1.0
    E2: float = 1.0

    @property
    def XSigma(self) -> float:
        return self.port1.X0 + self.X12 + self.port2.X0

    def F(self, dE):
        """I = F(dE) (eq. 21-22). Teto = menor Imax entre portas circulares (eq. 32)."""
        dE = np.atleast_1d(np.asarray(dE, dtype=float))
        cap = min(self.port1.cap, self.port2.cap)
        has_ins = "insertion" in (self.port1.kind, self.port2.kind)
        if not has_ins:
            I_un = dE / self.XSigma
        else:
            # forma fechada (eq. 33): dE = I [XSigma + n k max(I-Ith,0)], n = no. de portas com insercao
            ins = [p for p in (self.port1, self.port2) if p.kind == "insertion" and p.X0 > 0]
            k, Ith = ins[0].kins, ins[0].Ith
            if any(p.kins != k or p.Ith != Ith for p in ins):
                raise NotImplementedError("insercao com k/Ith distintos")
            nk = len(ins) * k
            b = self.XSigma - nk * Ith
            I_q = (-b + np.sqrt(b * b + 4 * nk * dE)) / (2 * nk)
            I_un = np.where(dE <= self.XSigma * Ith, dE / self.XSigma, I_q)
        return np.minimum(cap, I_un)

    def dE(self, delta):
        delta = np.asarray(delta, dtype=float)
        return np.sqrt(np.maximum(self.E1**2 + self.E2**2 - 2 * self.E1 * self.E2 * np.cos(delta), 0.0))

    def Pe(self, delta):
        """Eq. (24); limite dE->0 definido por continuidade (eq. 25)."""
        delta = np.asarray(delta, dtype=float)
        dE = self.dE(delta)
        F = self.F(dE.ravel()).reshape(dE.shape)
        with np.errstate(divide="ignore", invalid="ignore"):
            ratio = np.where(dE > 1e-12, F / dE, 1.0 / self.XSigma)
        return self.E1 * self.E2 * np.sin(delta) * ratio


# ----------------------------------------------------------------------------
# Modelo reduzido 1-GdL (delta, omega_delta)
# ----------------------------------------------------------------------------
@dataclass
class RelModel:
    """M_d w' = P0 - Pe(delta) - D_d w ;  delta' = w   (eq. 28; rad e rad/s).

    chain: SeriesChain. Mdelta/Ddelta: para N=2 M_d=M1M2/(M1+M2), D_d=gamma M_d.
    Para N=1 vs barramento infinito M_d=M, D_d=D.
    """

    chain: SeriesChain
    P0: float
    Md: float
    Dd: float
    name: str = ""
    _cache: dict = field(default_factory=dict, repr=False)

    # ---- equilibrios
    def Pe(self, d):
        return self.chain.Pe(d)

    def delta0(self) -> float:
        """SEP: primeira intersecao ascendente de Pe com P0 em (0, pi)."""
        f = lambda d: float(self.Pe(d)) - self.P0
        grid = np.linspace(1e-6, np.pi, 4001)
        v = np.asarray(self.Pe(grid)) - self.P0
        idx = np.where((v[:-1] < 0) & (v[1:] >= 0))[0]
        if len(idx) == 0:
            raise RuntimeError("sem SEP")
        i = idx[0]
        return brentq(f, grid[i], grid[i + 1], xtol=1e-14)

    def ueps(self):
        """UEPs adjacentes: (esquerdo, direito) em torno do SEP."""
        d0 = self.delta0()
        f = lambda d: float(self.Pe(d)) - self.P0
        gR = np.linspace(d0, d0 + 2 * np.pi, 8001)
        vR = np.asarray(self.Pe(gR)) - self.P0
        iR = np.where((vR[:-1] > 0) & (vR[1:] <= 0))[0]
        gL = np.linspace(d0, d0 - 2 * np.pi, 8001)
        vL = np.asarray(self.Pe(gL)) - self.P0
        iL = np.where((vL[:-1] < 0) & (vL[1:] >= 0))[0]
        if len(iR) == 0 or len(iL) == 0:
            raise RuntimeError("UEP nao encontrado")
        uR = brentq(f, gR[iR[0]], gR[iR[0] + 1], xtol=1e-14)
        uL = brentq(f, gL[iL[0] + 1], gL[iL[0]], xtol=1e-14)
        return uL, uR

    # ---- energia
    def Utot(self, delta):
        # integral cumulativa (Simpson composto via grade fina) + interpolacao cubica
        if "Ugrid" not in self._cache:
            from scipy.interpolate import CubicSpline

            d0 = self.delta0()
            g = np.linspace(d0 - 2 * np.pi, d0 + 2 * np.pi, 80001)
            integrand = np.asarray(self.Pe(g)) - self.P0
            h = g[1] - g[0]
            # trapezio com correcao de 2a ordem (erro O(h^2) ~ 1e-10): suficiente
            cum = np.concatenate([[0.0], np.cumsum((integrand[1:] + integrand[:-1]) * h / 2)])
            cum -= np.interp(d0, g, cum)
            self._cache["Ugrid"] = CubicSpline(g, cum)
        delta = np.atleast_1d(np.asarray(delta, dtype=float))
        return self._cache["Ugrid"](delta)

    def Ecr(self) -> float:
        uL, uR = self.ueps()
        return float(min(self.Utot(uL)[0], self.Utot(uR)[0]))

    def energy(self, delta, w):
        return 0.5 * self.Md * np.asarray(w) ** 2 + self.Utot(delta)

    def energy_set_interval(self):
        """Intervalo de delta onde U<Ecr contendo o SEP."""
        Ec = self.Ecr()
        d0 = self.delta0()
        uL, uR = self.ueps()
        gr = np.linspace(uL, uR, 4001)
        U = self.Utot(gr)
        i0 = np.argmin(np.abs(gr - d0))
        lo = i0
        while lo > 0 and U[lo - 1] < Ec:
            lo -= 1
        hi = i0
        while hi < len(gr) - 1 and U[hi + 1] < Ec:
            hi += 1
        a, b = gr[lo], gr[hi]
        Uf = lambda d: float(self.Utot(d)[0]) - Ec
        def _refine(x0, x1, fallback):
            try:
                return brentq(Uf, x0, x1, xtol=1e-13)
            except ValueError:  # U(x1)==Ecr a menos de arredondamento (UEP de fronteira)
                return fallback

        if lo > 0:
            a = _refine(gr[lo - 1], gr[lo], gr[lo])
        if hi < len(gr) - 1:
            b = _refine(gr[hi], gr[hi + 1], gr[hi + 1])
        return a, b, Ec

    def energy_area(self, wcap: float = np.inf, n: int = 4001) -> float:
        a, b, Ec = self.energy_set_interval()
        gr = np.linspace(a, b, n)
        U = self.Utot(gr)
        half = np.sqrt(np.maximum(2 * (Ec - U) / self.Md, 0.0))
        half = np.minimum(half, wcap)
        return float(np.trapezoid(2 * half, gr))

    def in_energy_set(self, delta, w) -> np.ndarray:
        a, b, Ec = self.energy_set_interval()
        delta = np.atleast_1d(delta).astype(float)
        w = np.atleast_1d(w).astype(float)
        E = self.energy(delta, w)
        return (delta > a) & (delta < b) & (E < Ec)

    # ---- dinamica
    def rhs(self, t, x):
        return [x[1], (self.P0 - float(self.Pe(x[0])) - self.Dd * x[1]) / self.Md]

    def simulate(self, x0, T, rtol=1e-9, atol=1e-11, dense=False, **kw):
        return solve_ivp(self.rhs, (0, T), x0, rtol=rtol, atol=atol, dense_output=dense, **kw)

    # ---- ROA "verdadeira" (variedades estaveis dos UEPs, Chiang-Hirsch-Wu) -------
    def _stable_branch(self, which: str, eps=1e-6, wcap=200.0, tmax=20.0):
        """Ramo parametrico (em ordem cronologica reversa, SEM ordenar por delta) da variedade
        estavel do UEP direito uR. 'upper' sai para delta<uR, w>0; 'lower' para delta>uR, w<0."""
        _, uR = self.ueps()
        h = 1e-6
        dPe = (float(self.Pe(uR + h)) - float(self.Pe(uR - h))) / (2 * h)
        k = -dPe / self.Md
        c = self.Dd / self.Md
        lam_s = (-c - np.sqrt(c * c + 4 * k)) / 2  # autovalor estavel (<0)
        if which == "upper":
            x0 = [uR - eps, -lam_s * eps]  # delta<uR, w>0
        else:
            x0 = [uR + eps, lam_s * eps]  # delta>uR, w<0

        def back(t, x):  # tempo reverso
            r = self.rhs(t, x)
            return [-r[0], -r[1]]

        def ev(t, x):
            return abs(x[1]) - wcap

        ev.terminal = True
        sol = solve_ivp(back, (0, tmax), x0, rtol=1e-11, atol=1e-13, events=ev, dense_output=False, max_step=1e-3)
        return sol.y[0], sol.y[1]

    def roa_boundary(self, wcap=200.0):
        key = ("roa", wcap)
        if key not in self._cache:
            self._cache[key] = (self._stable_branch("upper", wcap=wcap), self._stable_branch("lower", wcap=wcap))
        return self._cache[key]

    def in_true_roa(self, delta, w, T=8.0, dt=5e-3) -> np.ndarray:
        """ROA verdadeira por definicao: o estado (delta, w) converge ao SEP delta0 (fase NAO
        desenrolada, i.e. sem trocar para delta0+-2*pi*k). Classificacao por simulacao RK4
        vetorizado (ou solve_ivp para escalar).
        [CORRECAO] A versao anterior (interp das variedades estaveis ordenadas por delta) era
        invalida: a variedade estavel de uR faz um laco em torno do SEP no plano de fase."""
        delta = np.atleast_1d(delta).astype(float)
        w = np.atleast_1d(w).astype(float)
        if delta.size == 1:
            d0 = self.delta0()
            def stop_far(t, x):
                return 4 * np.pi - abs(x[0] - d0)
            stop_far.terminal = True
            s = self.simulate([float(delta[0]), float(w[0])], T, rtol=1e-7, atol=1e-9, events=stop_far)
            xf, vf = s.y[0, -1], s.y[1, -1]
            return np.array([(abs(xf - d0) < 0.2) and (abs(vf) < 1.0)], dtype=bool)
        return self._converges(delta, w, T=T, dt=dt)

    def _converges(self, x0, v0, T=8.0, dt=5e-3):
        d0 = self.delta0()
        x = np.array(x0, dtype=float).ravel().copy()
        v = np.array(v0, dtype=float).ravel().copy()
        Pe_tab_x = np.linspace(-8 * np.pi, 8 * np.pi, 20001)
        Pe_tab = np.asarray(self.Pe(Pe_tab_x))
        P0, Md, Dd = self.P0, self.Md, self.Dd

        def acc(xx, vv):
            return (P0 - np.interp(xx, Pe_tab_x, Pe_tab) - Dd * vv) / Md

        for _ in range(int(T / dt)):
            k1x, k1v = v, acc(x, v)
            k2x, k2v = v + 0.5 * dt * k1v, acc(x + 0.5 * dt * k1x, v + 0.5 * dt * k1v)
            k3x, k3v = v + 0.5 * dt * k2v, acc(x + 0.5 * dt * k2x, v + 0.5 * dt * k2v)
            k4x, k4v = v + dt * k3v, acc(x + dt * k3x, v + dt * k3v)
            x += (dt / 6) * (k1x + 2 * k2x + 2 * k3x + k4x)
            v += (dt / 6) * (k1v + 2 * k2v + 2 * k3v + k4v)
            np.clip(x, -8 * np.pi + 1e-3, 8 * np.pi - 1e-3, out=x)
        return (np.abs(x - d0) < 0.2) & (np.abs(v) < 1.0)

    def roa_area(self, wcap: float = 60.0, nd: int = 241, nw: int = 161, dwin=None) -> float:
        """Area da ROA verdadeira na janela delta in [d0-2pi, d0+2pi], |w|<=wcap
        [ASSUMIDO: janela], por classificacao em grade (forca bruta)."""
        d0 = self.delta0()
        lo, hi = dwin if dwin is not None else (d0 - 2 * np.pi, d0 + 2 * np.pi)
        key = ("roa_area", wcap, nd, nw, lo, hi)
        if key not in self._cache:
            dg = np.linspace(lo, hi, nd)
            wg = np.linspace(-wcap, wcap, nw)
            ok = self.roa_grid_bruteforce(dg, wg, T=8.0, dt=5e-3)
            cell = (dg[1] - dg[0]) * (wg[1] - wg[0])
            self._cache[key] = float(ok.sum() * cell)
        return self._cache[key]

    def roa_grid_bruteforce(self, dgrid, wgrid, T=8.0, dt=5e-3):
        """ROA por forca bruta: RK4 vetorizado; estavel se |delta-d0|<0.2 e |w|<1 em T."""
        D, W = np.meshgrid(dgrid, wgrid, indexing="ij")
        return self._converges(D, W, T=T, dt=dt).reshape(D.shape)

    # ---- eventos de grande sinal
    def post_fault_state(self, d_init, tc, Pe_fault=lambda d: 0.0):
        """Falta: Pe_fault(delta) durante [0,tc] [ASSUMIDO Pe_fault=0: falta trifasica no
        terminal do GFM1 => V1=0 => ambas as potencias nulas num modelo indutivo]."""
        if tc <= 0:
            return d_init, 0.0
        f = lambda t, x: [x[1], (self.P0 - Pe_fault(x[0]) - self.Dd * x[1]) / self.Md]
        s = solve_ivp(f, (0, tc), [d_init, 0.0], rtol=1e-11, atol=1e-13)
        return float(s.y[0, -1]), float(s.y[1, -1])

    def is_stable_state(self, d, w) -> bool:
        return bool(self.in_true_roa(d, w)[0])

    def cct(self, tmax=0.5, Pe_fault=lambda d: 0.0, criterion="true", tol=1e-6):
        """Tempo critico de eliminacao. criterion: 'true' (ROA exata do modelo reduzido) ou
        'energy' (E < Ecr: certificado). Assume monotonicidade (limiar unico)."""
        d0 = self.delta0()
        Ec = self.Ecr()

        def ok(tc):
            d, w = self.post_fault_state(d0, tc, Pe_fault)
            if criterion == "true":
                return self.is_stable_state(d, w)
            return bool(self.energy(d, w) < Ec) and self.in_energy_set(d, w)[0]

        if not ok(0.0):
            return 0.0
        if ok(tmax):
            return np.inf
        lo, hi = 0.0, tmax
        while hi - lo > tol:
            mid = 0.5 * (lo + hi)
            lo, hi = (mid, hi) if ok(mid) else (lo, mid)
        return lo

    def critical_jump(self, criterion="energy"):
        """Salto de angulo maximo (delta0 + dj, w=0) certificado/estavel (rad)."""
        d0 = self.delta0()
        uL, uR = self.ueps()
        if criterion == "energy":
            a, b, _ = self.energy_set_interval()
            return b - d0
        return uR - d0  # com w=0, ROA exata termina no UEP


# ----------------------------------------------------------------------------
# Construtores do caso do artigo
# ----------------------------------------------------------------------------
PAPER = dict(E=1.0, X0=0.1618, X12=0.4, P0=0.8, H=1.0, Dp=10.0, Imax=1.2, Ith=1.0, kins=2.35767)  # [LIDO] Tabela I


def paper_two_gfm(kind="circular", H=None, Dp=None, Imax=None, Imax2=None, Dunit="Dp/omega0") -> RelModel:
    """Caso de 2 GFM da Tabela I. M_i=2H/w0, D_i=Dp/w0 [LIDO p.6]; M_d=M/2, D_d=D/2 (iguais)."""
    p = PAPER
    H = p["H"] if H is None else H
    Dp = p["Dp"] if Dp is None else Dp
    I1 = p["Imax"] if Imax is None else Imax
    I2 = I1 if Imax2 is None else Imax2
    mk = lambda Im: Port(p["X0"], kind, Imax=Im, Ith=p["Ith"], kins=p["kins"])
    chain = SeriesChain(mk(I1), mk(I2), p["X12"], p["E"], p["E"])
    M = 2 * H / OMEGA0
    D = Dp / OMEGA0 if Dunit == "Dp/omega0" else Dp
    return RelModel(chain, p["P0"], Md=M / 2, Dd=D / 2, name=f"paper2GFM-{kind}")


def single_gfm_infinite_bus(kind="circular", Xg=0.4, E=1.0, Vg=1.0, X0=0.1618, P0=0.8, H=1.0, Dp=10.0, Imax=1.2) -> RelModel:
    """1 GFM contra barramento infinito [DERIVADO do modelo central: porta 2 ideal]. Parametros
    de rede/controle = os da Tabela I (X_g=X12) [ASSUMIDO]."""
    port = Port(X0, kind, Imax=Imax, Ith=PAPER["Ith"], kins=PAPER["kins"])
    chain = SeriesChain(port, IDEAL_BUS, Xg, E, Vg)
    M = 2 * H / OMEGA0
    D = Dp / OMEGA0
    return RelModel(chain, P0, Md=M, Dd=D, name=f"1GFM-inf-{kind}")
