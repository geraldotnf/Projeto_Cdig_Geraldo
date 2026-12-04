# -*- coding: utf-8 -*-
"""
prj2_lib.py - Prj2CDig (Grupo 4): controlador do firmware em Python e simulacao do ensaio.

  - ganhos lidos do prj2_g4_firmware/prj2_ganhos.h (o mesmo arquivo que o firmware compila);
  - Controle: copia linha a linha do prj2_controle.h (mesmas equacoes do Prj2CDig.slx);
  - Planta: P2DZ continuo em forma modal com atraso (como o bloco 'Processo Termico' do slx),
    integrado exatamente com passo dt e u segurado (ZOH) durante Ts;
  - perfil do ensaio igual ao do Prj2CDig.slx / comando E do firmware.
"""
import os
import re
import numpy as np

AQUI = os.path.dirname(os.path.abspath(__file__))
ARQ_GANHOS = os.path.join(AQUI, 'prj2_g4_firmware', 'prj2_ganhos.h')
MODELO = dict(Kp=0.0517343, Tz=108.275, Tp1=131.113, Tp2=25.084, Td=1.666)
W0 = 2 * np.pi / 96.0
AMPW0 = 0.02


def carrega_ganhos(arq=ARQ_GANHOS):
    g = {}
    with open(arq, encoding='utf-8') as f:
        for linha in f:
            m = re.match(r'#define\s+P2_(\w+)\s+(\S+)', linha)
            if m:
                g[m.group(1)] = float(m.group(2))
    return g


class Controle:
    """Copia do prj2_controle.h (double)."""
    def __init__(self, g=None, aw=1, obs=1, umax=1024.0):
        self.g = g or carrega_ganhos()
        self.aw = aw; self.obs = obs; self.umax = umax
        self.x1e = self.x2e = self.x3e = self.x4e = self.x5 = self.x6 = self.xi = 0.0
        self.uc = self.ucmd = self.u = self.we = self.ee = 0.0

    def inicia(self, y0, u0, r):
        g = self.g
        S = g['AM'] * g['L1'] + g['BM'] * g['L2'] + g['L3'] + g['L4']
        gg = (g['LO1'] - g['LO2']) / (2.0 - g['C2']) if self.obs else 0.0
        Ee = (y0 - g['KP'] * u0) / (1.0 + S + g['KP'] * gg)
        uc = u0 + gg * Ee
        self.x1e = (g['TP1'] / g['TS']) * (g['KP'] * uc + g['L1'] * Ee)
        self.x2e = (g['TP2'] / g['TS']) * (g['KP'] * uc + g['L2'] * Ee)
        self.x3e = g['AM'] * (g['TS'] / g['TP1']) * self.x1e + g['BM'] * (g['TS'] / g['TP2']) * self.x2e + g['L3'] * Ee
        self.x4e = self.x3e + g['L4'] * Ee
        self.x6 = (g['LO1'] - g['LO2']) * Ee / (2.0 - g['C2'])
        self.x5 = self.x6 + g['LO2'] * Ee
        self.xi = (uc - g['NB'] * r + g['K1'] * self.x1e + g['K2'] * self.x2e + g['K3'] * self.x3e
                   + g['K4'] * self.x4e) / g['KI']
        self.uc = uc; self.we = self.x6 if self.obs else 0.0; self.ucmd = self.u = u0; self.ee = Ee

    def passo(self, r, y):
        g = self.g
        Ee = y - self.x4e
        self.ee = Ee
        self.uc = g['NB'] * r + g['KI'] * self.xi - (g['K1'] * self.x1e + g['K2'] * self.x2e
                                                      + g['K3'] * self.x3e + g['K4'] * self.x4e)
        self.we = self.x6 if self.obs else 0.0
        self.ucmd = self.uc - self.we
        self.u = min(max(self.ucmd, 0.0), self.umax)
        integra = (not self.aw) or (self.u == self.ucmd)
        n5 = g['KP'] * self.uc
        x1n = self.x1e - (g['TS'] / g['TP1']) * self.x1e + n5 + g['L1'] * Ee
        x2n = self.x2e - (g['TS'] / g['TP2']) * self.x2e + n5 + g['L2'] * Ee
        x3n = g['AM'] * (g['TS'] / g['TP1']) * self.x1e + g['BM'] * (g['TS'] / g['TP2']) * self.x2e + g['L3'] * Ee
        x4n = self.x3e + g['L4'] * Ee
        x6n = g['C2'] * self.x6 - self.x5 + g['LO1'] * Ee
        x5n = self.x6 + g['LO2'] * Ee
        if integra:
            self.xi += r - y
        self.x1e, self.x2e, self.x3e, self.x4e, self.x5, self.x6 = x1n, x2n, x3n, x4n, x5n, x6n
        return self.u


class Planta:
    """Y = [Am/(Tp1 s+1) + Bm/(Tp2 s+1)] e^{-Td s} (Ta + W + Kp Us), estados em graus C."""
    def __init__(self, m=MODELO, dt=0.01, y0=0.0):
        self.m = m; self.dt = dt
        self.Am = (m['Tz'] - m['Tp1']) / (m['Tp2'] - m['Tp1']); self.Bm = 1 - self.Am
        self.e1 = np.exp(-dt / m['Tp1']); self.e2 = np.exp(-dt / m['Tp2'])
        self.x1 = self.x2 = y0
        self.buf = np.full(max(int(round(m['Td'] / dt)), 0) + 1, float(y0)); self.i = 0

    def passo(self, v):
        self.x1 = self.e1 * self.x1 + (1 - self.e1) * v
        self.x2 = self.e2 * self.x2 + (1 - self.e2) * v
        n = len(self.buf)
        self.buf[self.i % n] = self.Am * self.x1 + self.Bm * self.x2
        self.i += 1
        return self.buf[self.i % n]


def tri01(t, per=96.0):
    f = np.mod(t, per) / per
    return np.where(f < 0.5, 2 * f, 2 - 2 * f)


def perfil_slx(t, PO=45.0, amp=5.0, per=800.0, Wc=-8.0):
    """Perfil do Prj2CDig.slx: R comeca em PO - amp; W = Wc a partir de 1000 s e, entre 1800 e 3000 s,
       W = Wc*(1 + tri) com tri = integral da quadrada AmpW0 (comeca negativa, x0 = AmpW0)."""
    t = np.asarray(t, float)
    R = PO + amp * np.where(np.mod(t, per) < per / 2, -1.0, 1.0)
    tri = AMPW0 - AMPW0 * (np.pi / W0) * tri01(t, 2 * np.pi / W0)
    W = Wc * (t >= 1000) + Wc * tri * ((t >= 1800) & (t < 3000))
    return R, W


def simula(t_fim, Ta, R_de_t, W_de_t, aw=1, obs=1, umax=1024.0, y0=None, dt=0.01, m=MODELO, Ts=None,
           kW=0.0, yW=45.0):
    """Simula controle + planta. Ta, R_de_t, W_de_t: funcoes do tempo (s). Parte em regime em y0 = R(0).
       kW: efeito do cooler proporcional a Tp, W = W_de_t*(1 + kW*(y - yW)) (medido: kW = 0,47/11,15 por C;
       kW = 0 e o W aditivo do slx). Devolve dict com t (amostras do controle), r, y, u, ucmd, we, xi."""
    g = carrega_ganhos(); Ts = Ts or g['TS']
    y0 = R_de_t(0.0) if y0 is None else y0
    u0 = (y0 - Ta(0.0)) / m['Kp']
    pl = Planta(m, dt, y0)
    c = Controle(g, aw, obs, umax); c.inicia(y0, u0, R_de_t(0.0))
    n_sub = int(round(Ts / dt)); nk = int(t_fim / Ts)
    out = {k: np.zeros(nk) for k in ('t', 'r', 'y', 'u', 'ucmd', 'we', 'xi', 'W', 'Ta')}
    y = y0; tt = 0.0
    for k in range(nk):
        r = R_de_t(tt)
        u = c.passo(r, y)
        for kk, v in zip(out, (tt, r, y, u, c.ucmd, c.we, c.xi, W_de_t(tt), Ta(tt))):
            out[kk][k] = v
        for _ in range(n_sub):
            y = pl.passo(Ta(tt) + W_de_t(tt) * (1.0 + kW * (y - yW)) + m['Kp'] * u)
            tt += dt
    return out
