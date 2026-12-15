"""Interface/metricas da fase futura (T6): roa_true, cct, conservatism e geradores de rede.

roa_true(model, N): 
  - RelModel (N=1 vs barra infinita, ou N=2 em serie): ROA exata do modelo reduzido 2D (variedades estaveis).
  - GFMNetwork (N>=3): Monte Carlo de condicoes iniciais classificado por simulacao (custo alto).
conservatism(cert, roa): volume certificado interno a ROA / volume da ROA (e violacoes: certificado fora da ROA).
"""
from __future__ import annotations

import time
import numpy as np

from gfm_core import RelModel
from network import GFMNetwork, make_network  # noqa: F401  (reexport: geradores de rede N=2..5)


def roa_true(model, N=None, wcap=60.0, n_samples=200, box=(1.5, 30.0), T=4.0, seed=0):
    """Retorna dict com 'contains' (callable) e, quando possivel, 'area'.

    Para GFMNetwork: amostra theta = theta0 + U(-a,a), omega = U(-w,w) (box=(a,w)),
    simula T s e classifica como sincronizado se |theta-theta0-media|<0.3 rad e |omega|<1 rad/s.
    """
    if isinstance(model, RelModel):
        return dict(kind="reduced2D", contains=lambda d, w: model.in_true_roa(d, w), area=model.roa_area(wcap), wcap=wcap)
    if isinstance(model, GFMNetwork):
        rng = np.random.default_rng(seed)
        th0 = model.equilibrium(np.linspace(0, 0.3, model.N))
        a, wmax = box
        TH = th0 + rng.uniform(-a, a, (n_samples, model.N))
        W = rng.uniform(-wmax, wmax, (n_samples, model.N))
        if model.Binf.sum() == 0:
            TH -= TH[:, :1]
            TH += th0[0] * 0
        lab = np.zeros(n_samples, dtype=bool)
        t0 = time.time()
        for i in range(n_samples):
            model._V = None
            s = model.simulate(TH[i], W[i], T)
            th, w = s.y[: model.N, -1], s.y[model.N :, -1]
            rel = (th - th0) - np.mean(th - th0) if model.Binf.sum() == 0 else (th - th0)
            lab[i] = (np.max(np.abs(rel)) < 0.3) and (np.max(np.abs(w - (np.mean(w) if model.Binf.sum() == 0 else 0))) < 1.0)
        return dict(kind="montecarlo", theta0=th0, TH=TH, W=W, label=lab, cost_s=time.time() - t0, n=n_samples)
    raise TypeError(type(model))


def cct(model, fault="short", criterion="true", tmax=0.5):
    """Tempo critico de eliminacao (s). fault='short': Pe=0 durante a falta [ASSUMIDO]."""
    if isinstance(model, RelModel):
        if fault != "short":
            raise NotImplementedError(fault)
        return model.cct(tmax=tmax, criterion=criterion)
    raise NotImplementedError("CCT de rede N>=3: usar bissecao sobre simulacao (nao implementado nesta fase)")


def conservatism(cert_contains, true_contains, points):
    """cert_contains/true_contains: callables(points)->bool[n]; points: amostra uniforme sobre a mesma janela.
    Retorna dict(ratio=|cert & true|/|true|, violations=|cert & ~true|/|cert| (deve ser 0 se o certificado e valido))."""
    c = np.asarray(cert_contains(points), dtype=bool)
    t = np.asarray(true_contains(points), dtype=bool)
    nt = t.sum()
    nc = c.sum()
    return dict(ratio=float((c & t).sum() / nt) if nt else np.nan, violations=float((c & ~t).sum() / nc) if nc else 0.0,
                n_cert=int(nc), n_true=int(nt))


def conservatism_reduced(model: RelModel, wcap=60.0):
    """Razao de areas energia/ROA exata do modelo reduzido 2D, na janela |w|<=wcap [ASSUMIDO: janela]."""
    return model.energy_area(wcap) / model.roa_area(wcap)
