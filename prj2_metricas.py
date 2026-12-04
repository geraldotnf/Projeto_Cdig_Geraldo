# -*- coding: utf-8 -*-
"""
prj2_metricas.py - metricas do roteiro do Prj2CDig (Grupo 4), as mesmas do prj2_g4_sim.m:
  - tr (10-90 %), Mp e ts (faixa de 2 %) a partir da transicao da referencia em te = 2800 s.
    O ts e procurado ate 3000 s, quando o triangulo acaba e a perturbacao da um degrau.
  - ISE = integral de (r - y)^2 de 2100 a 3000 s (trapezios sobre o tempo real das amostras).
  - erro maximo |r - y| com o triangulo, longe das trocas de referencia (2150-2400 e 2550-2800 s).
Usado pelo prj2_logger.py (ao vivo) e pelo prj2_analise.py (depois do ensaio).
"""
import numpy as np

T_DEGRAU = 2800.0
T_FIM_TS = 3000.0
ISE_JANELA = (2100.0, 3000.0)
TRI_JANELAS = ((2150.0, 2400.0), (2550.0, 2800.0))


def ise(te, r, y, janela=ISE_JANELA, ate=None):
    """ISE na janela; com 'ate', integra so ate esse instante (valor parcial, ao vivo)."""
    te = np.asarray(te, float); e2 = (np.asarray(r, float) - np.asarray(y, float)) ** 2
    fim = janela[1] if ate is None else min(janela[1], ate)
    j = (te >= janela[0]) & (te <= fim)
    if j.sum() < 2:
        return 0.0
    return float(np.trapezoid(e2[j], te[j]))


def degrau(te, r, y, t_degrau=T_DEGRAU, t_fim=T_FIM_TS):
    """tr, Mp, ts do degrau de referencia em t_degrau. Devolve dict (valores None se ainda nao ha dados)."""
    te = np.asarray(te, float); r = np.asarray(r, float); y = np.asarray(y, float)
    antes = te < t_degrau - 0.5
    depois = (te >= t_degrau) & (te < t_fim)
    # t10, t90, tpico: instantes (relativos ao degrau) usados para marcar tr e Mp no grafico do logger
    out = dict(tr=None, Mp=None, ts=None, r0=None, rf=None, pico=None, completo=False,
               t10=None, t90=None, tpico=None)
    if antes.sum() < 1 or depois.sum() < 2:
        return out
    r0 = r[antes][-1]; rf = r[depois][-1]; dy = rf - r0
    if abs(dy) < 1e-6:
        return out
    t = te[depois] - t_degrau; yd = y[depois]
    s = np.sign(dy)
    out.update(r0=r0, rf=rf)
    pico = yd.max() if s > 0 else yd.min()
    out['pico'] = float(pico)
    out['tpico'] = float(t[np.argmax(s * yd)])
    out['Mp'] = float(100 * (pico - rf) / dy)
    i10 = np.flatnonzero(s * (yd - (r0 + 0.1 * dy)) >= 0)
    i90 = np.flatnonzero(s * (yd - (r0 + 0.9 * dy)) >= 0)
    if len(i10) and len(i90):
        out['tr'] = float(t[i90[0]] - t[i10[0]])
        out['t10'] = float(t[i10[0]]); out['t90'] = float(t[i90[0]])
    fora = np.flatnonzero(np.abs(yd - rf) > 0.02 * abs(dy))
    if len(fora):
        out['ts'] = float(t[fora[-1]])           # ultimo instante fora da faixa (como no prj2_g4_sim.m)
    else:
        out['ts'] = 0.0
    out['completo'] = te.max() >= t_fim - 1.0
    return out


def erro_triangulo(te, r, y, janelas=TRI_JANELAS):
    te = np.asarray(te, float); e = np.abs(np.asarray(r, float) - np.asarray(y, float))
    j = np.zeros_like(te, bool)
    for a, b in janelas:
        j |= (te >= a) & (te < b)
    return float(e[j].max()) if j.any() else None
