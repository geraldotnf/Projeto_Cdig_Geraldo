# -*- coding: utf-8 -*-
"""
prj1_lib.py - Biblioteca do Prj1CDig (Grupo 4)
Controle PI Anti-Windup de Processo Termico - ENE0167 Controle Digital (UnB)

Funcoes:
  - leitura de logs (CSV do firmware v2, CSV do firmware v1 e .mat do professor)
  - filtro de media movel (centrado, para analise offline)
  - simulacao exata do modelo P2DZ discretizado por ZOH com atraso fracionario
  - identificacao P2DZ por minimos quadrados (projecao de variaveis)
  - projeto do PI continuo e discreto pelo LGR (condicao de angulo e modulo)
    com ajuste fino numerico de Mp e tp
  - simulacao nao linear do ensaio completo (saturacao, anti-windup,
    perturbacao constante e triangular, ISE)
"""
import json
import numpy as np
from scipy import signal, linalg, optimize

# ----------------------------------------------------------------------------
# Especificacoes do Grupo 4 (tabela do roteiro)
# ----------------------------------------------------------------------------
G4 = dict(grupo=4, w0=0.065, PO=60.0, Mp=25.0, tp=30.0)
W0_G4 = 2 * np.pi / 96.0          # 0.0654498... rad/s (periodo de 96 s, mesmo valor do Prj1CDig_m.m)


# ----------------------------------------------------------------------------
# Leitura de dados
# ----------------------------------------------------------------------------
def carrega_log(caminho):
    """Retorna dict com t, u, y (Tp), ta, w e o DataFrame completo.
    Aceita: CSV do firmware v2 (cabecalho t_s,modo,r,Tp,Tp_f,Ta,u,w,...),
            CSV do firmware v1 (t_s,u,w,Tp_C,Ta_C) e ma31500.mat do professor."""
    if str(caminho).lower().endswith('.mat'):
        import scipy.io as sio
        ma = sio.loadmat(caminho, squeeze_me=True, struct_as_record=False)['ma']
        y = np.asarray(ma.signals[0].values, float)
        u = np.asarray(ma.signals[1].values, float)
        t = np.arange(len(u), dtype=float)
        return dict(t=t, u=u, y=y, ta=np.full_like(y, np.nan), w=np.zeros_like(u), df=None)
    import pandas as pd
    df = pd.read_csv(caminho, comment='#')
    df.columns = [c.strip() for c in df.columns]
    col = lambda *nomes: next(n for n in nomes if n in df.columns)
    t = df[col('t_s', 't')].to_numpy(float)
    u = df[col('u')].to_numpy(float)
    y = df[col('Tp', 'Tp_C', 'y')].to_numpy(float)
    ta = df[col('Ta', 'Ta_C')].to_numpy(float) if any(c in df.columns for c in ('Ta', 'Ta_C')) else np.full_like(y, np.nan)
    w = df['w'].to_numpy(float) if 'w' in df.columns else np.zeros_like(u)
    return dict(t=t, u=u, y=y, ta=ta, w=w, df=df)


# ----------------------------------------------------------------------------
# Filtro de media movel
# ----------------------------------------------------------------------------
def media_movel_centrada(x, M):
    """Media movel de M amostras CENTRADA (fase zero). Uso: analise offline.
    Retorna vetor do mesmo tamanho; as (M-1)/2 amostras de cada borda usam
    janela truncada. M=1 devolve o proprio sinal."""
    x = np.asarray(x, float)
    if M <= 1:
        return x.copy()
    M = int(M) | 1                     # forca impar para ficar centrada
    k = np.ones(M)
    num = np.convolve(x, k, mode='same')
    den = np.convolve(np.ones_like(x), k, mode='same')
    return num / den


def media_movel_causal(x, M):
    """Media movel causal (a usada em tempo real): atraso medio de (M-1)/2 amostras."""
    x = np.asarray(x, float)
    if M <= 1:
        return x.copy()
    return signal.lfilter(np.ones(M) / M, [1.0], x, zi=np.full(M - 1, x[0] / M))[0]


# ----------------------------------------------------------------------------
# Modelo P2DZ:  G(s) = Kp (Tz s + 1) e^{-Td s} / ((Tp1 s + 1)(Tp2 s + 1))
# ----------------------------------------------------------------------------
def _ss_den(Tp1, Tp2):
    a1 = (Tp1 + Tp2) / (Tp1 * Tp2)
    a0 = 1.0 / (Tp1 * Tp2)
    A = np.array([[0.0, 1.0], [-a0, -a1]])
    B = np.array([[0.0], [1.0]])
    C0 = np.array([[a0, 0.0]])        # 1 / ((Tp1 s+1)(Tp2 s+1))
    C1 = np.array([[0.0, a0]])        # s / ((Tp1 s+1)(Tp2 s+1))
    return A, B, C0, C1


def _int_expm(A, B, h):
    """Retorna (e^{A h}, integral_0^h e^{A r} dr B)."""
    n = A.shape[0]
    M = np.zeros((n + 1, n + 1))
    M[:n, :n] = A * h
    M[:n, n:] = B * h
    E = linalg.expm(M)
    return E[:n, :n], E[:n, n:]


def zoh_atraso(Tp1, Tp2, Td, T):
    """Discretizacao ZOH exata de 1/den e s/den com atraso Td (fracionario).
    Retorna (b0, b1, a): b0 para 1/den, b1 para s/den, mesmo denominador a,
    coeficientes em potencias de z^-1 (prontos para lfilter)."""
    A, B, C0, C1 = _ss_den(Tp1, Tp2)
    d = int(np.floor(Td / T + 1e-12))
    tau = Td - d * T
    Phi, G0 = _int_expm(A, B, T - tau)          # parte u[k-d]
    Phi_full = linalg.expm(A * T)
    if tau > 1e-12:
        _, Gt = _int_expm(A, B, tau)
        G1 = Phi @ Gt                            # parte u[k-d-1]
    else:
        G1 = np.zeros_like(G0)
    Phi = Phi_full
    a = np.poly(Phi)                             # [1, a1, a2]
    out = []
    for C in (C0, C1):
        n0, _ = signal.ss2tf(Phi, G0, C, np.zeros((1, 1)))
        n1, _ = signal.ss2tf(Phi, G1, C, np.zeros((1, 1)))
        n0 = np.r_[n0.ravel(), 0.0]               # grau 2 -> 4 coef. (z^-1 ... )
        n1 = np.r_[0.0, n1.ravel()]               # multiplicado por z^-1
        b = n0 + n1
        b = np.r_[np.zeros(d), b]                 # atraso inteiro
        out.append(b)
    a = np.r_[a, np.zeros(len(out[0]) - len(a))]
    return out[0], out[1], a


def simula_p2dz(u, Kp, Tz, Tp1, Tp2, Td, T=1.0):
    """Resposta (condicao inicial nula) do modelo P2DZ ao sinal u amostrado em T."""
    b0, b1, a = zoh_atraso(Tp1, Tp2, Td, T)
    return Kp * (signal.lfilter(b0, a, u) + Tz * signal.lfilter(b1, a, u))


def fit_percent(y, yhat):
    """Indice de ajuste usado pelo compare() do MATLAB (NRMSE em %)."""
    y = np.asarray(y); yhat = np.asarray(yhat)
    return 100.0 * (1 - np.linalg.norm(y - yhat) / np.linalg.norm(y - y.mean()))


def _regressores(u, Tp1, Tp2, Td, T, n_ic=True, ta=None):
    b0, b1, a = zoh_atraso(Tp1, Tp2, Td, T)
    f0 = signal.lfilter(b0, a, u)
    f1 = signal.lfilter(b1, a, u)
    cols = [f0, f1]
    if ta is not None:                           # Ta pelos mesmos polos, com ganho e zero ESTIMADOS. Nao usado
        cols += [signal.lfilter(b0, a, ta), signal.lfilter(b1, a, ta)]   # pelo id/checa: no PRBS do G4 o
        # ganho variou de 0,05 a 1,26 conforme o trecho; eles descontam Ta com ganho 1, como o .m e o Simulink
    if n_ic:                                     # resposta livre (condicao inicial)
        k = np.arange(len(u))
        cols += [np.exp(-T / Tp1) ** k, np.exp(-T / Tp2) ** k]
    return np.column_stack(cols)


def identifica_p2dz(u, y, T=1.0, chute=None, Td_max=20.0, ta=None):
    """Identifica Kp, Tz, Tp1, Tp2, Td minimizando o erro de simulacao (output error).
    u e y ja devem estar sem media (ou detrended). Kp e Tz entram de forma linear
    (minimos quadrados), Tp1, Tp2 e Td por busca nao linear com varios chutes.
    ta (opcional, sem media): temperatura ambiente medida, usada como 2a entrada
    para que a deriva de Ta ao longo do dia nao contamine o modelo."""
    u = np.asarray(u, float); y = np.asarray(y, float)

    def resid(p):
        Tp1, Tp2, Td = np.exp(p[0]), np.exp(p[1]), p[2]
        X = _regressores(u, Tp1, Tp2, Td, T, ta=ta)
        th, *_ = np.linalg.lstsq(X, y, rcond=None)
        return y - X @ th

    chutes = chute and [chute] or []
    chutes += [(Tp1, Tp2, Td) for Tp1 in (200, 400) for Tp2 in (20, 50) for Td in (3, 7)]
    melhor = None
    for c in chutes:
        p0 = [np.log(c[0]), np.log(c[1]), c[2]]
        try:
            r = optimize.least_squares(resid, p0, bounds=([np.log(5), np.log(1), 0.0],
                                                          [np.log(5000), np.log(1000), Td_max]),
                                       x_scale=[0.3, 0.3, 1.0], max_nfev=400)
        except Exception:
            continue
        if melhor is None or r.cost < melhor.cost:
            melhor = r
    Tp1, Tp2, Td = np.exp(melhor.x[0]), np.exp(melhor.x[1]), melhor.x[2]
    X = _regressores(u, Tp1, Tp2, Td, T, ta=ta)
    th, *_ = np.linalg.lstsq(X, y, rcond=None)
    if Tp2 > Tp1:                                # convencao: Tp1 = polo lento
        Tp1, Tp2 = Tp2, Tp1
    Kp = th[0]; Tz = th[1] / th[0]
    yhat = X @ th
    return dict(Kp=float(Kp), Tz=float(Tz), Tp1=float(Tp1), Tp2=float(Tp2), Td=float(Td),
                fit=float(fit_percent(y, yhat)), yhat=yhat)


def degenerado(m, Tlento_max=2000.0):
    """Minimo degenerado: Tz e Tp1 enormes e quase iguais (o modo lento vira um 'integrador' que absorve a
    deriva da sala). No PRBS do G4 isso deu Td = 0,39 s e Ts = 0,2 s no procest sem tratar Ta."""
    return m['Tp1'] > Tlento_max or abs(m['Tz']) > Tlento_max


def valida_p2dz(m, u, y, T=1.0):
    """Simula o modelo m no trecho de validacao estimando apenas a condicao inicial
    (como o compare() do MATLAB) e devolve (fit %, yhat)."""
    yk = simula_p2dz(u, m['Kp'], m['Tz'], m['Tp1'], m['Tp2'], m['Td'], T)
    k = np.arange(len(u))
    X = np.column_stack([np.exp(-T / m['Tp1']) ** k, np.exp(-T / m['Tp2']) ** k])
    c, *_ = np.linalg.lstsq(X, y - yk, rcond=None)
    yhat = yk + X @ c
    return fit_percent(y, yhat), yhat


def tf_continua(m):
    """Numerador/denominador (sem o atraso) e o atraso."""
    num = m['Kp'] * np.array([m['Tz'], 1.0])
    den = np.polymul([m['Tp1'], 1.0], [m['Tp2'], 1.0])
    return num, den, m['Td']


def modal(m):
    Am = (m['Tz'] - m['Tp1']) / (m['Tp2'] - m['Tp1'])
    return Am, 1 - Am


# ----------------------------------------------------------------------------
# Especificacoes -> polos desejados
# ----------------------------------------------------------------------------
def polos_desejados(Mp, tp):
    """Mp em %, tp em s -> (zeta, wn, s_d) para 2a ordem padrao."""
    L = np.log(Mp / 100.0)
    zeta = -L / np.sqrt(np.pi ** 2 + L ** 2)
    wd = np.pi / tp
    wn = wd / np.sqrt(1 - zeta ** 2)
    s_d = complex(-zeta * wn, wd)
    return zeta, wn, s_d


def G_s(m, s):
    num, den, Td = tf_continua(m)
    return np.polyval(num, s) / np.polyval(den, s) * np.exp(-Td * s)


def G_z(m, z, Ts):
    b0, b1, a = zoh_atraso(m['Tp1'], m['Tp2'], m['Td'], Ts)
    zi = 1.0 / z
    pv = lambda c: np.sum(c * zi ** np.arange(len(c)))
    return m['Kp'] * (pv(b0) + m['Tz'] * pv(b1)) / pv(a)


# ----------------------------------------------------------------------------
# Projeto do PI pelo LGR
# ----------------------------------------------------------------------------
def pi_continuo_lgr(m, s_d):
    """C(s) = Kc (s + zc)/s.  Retorna zc, Kc tal que s_d pertence ao LGR."""
    ang_G = np.angle(G_s(m, s_d))
    ang_int = np.angle(s_d)                       # polo do PI em s=0
    phi_z = -np.pi - ang_G + ang_int              # angulo que o zero deve fornecer
    phi_z = (phi_z + np.pi) % (2 * np.pi) - np.pi
    if not (0 < phi_z < np.pi):
        raise ValueError('Zero do PI nao fornece a fase necessaria (phi=%.1f graus).' % np.degrees(phi_z))
    zc = -s_d.real + s_d.imag / np.tan(phi_z)
    Kc = 1.0 / abs((s_d + zc) / s_d * G_s(m, s_d))
    return zc, Kc


def pi_discreto_lgr(m, s_d, Ts):
    """C(z) = Kc (z - zc)/(z - 1). Retorna zc, Kc tal que z_d = e^{s_d Ts} pertence ao LGR."""
    z_d = np.exp(s_d * Ts)
    ang_G = np.angle(G_z(m, z_d, Ts))
    phi_z = -np.pi - ang_G + np.angle(z_d - 1)
    phi_z = (phi_z + np.pi) % (2 * np.pi) - np.pi
    if not (0 < phi_z < np.pi):
        raise ValueError('Zero do PI discreto nao fornece a fase necessaria (phi=%.1f graus).' % np.degrees(phi_z))
    zc = z_d.real - z_d.imag / np.tan(phi_z)
    Kc = 1.0 / abs((z_d - zc) / (z_d - 1) * G_z(m, z_d, Ts))
    return zc, Kc


def pi_cont_para_paralelo(zc, Kc):
    """Kc (s+zc)/s = KP + KI/s"""
    return dict(KP=Kc, KI=Kc * zc)


def pi_disc_para_paralelo(zc, Kc, Ts):
    """Kc (z - zc)/(z - 1) = KPd + KId*Ts * z/(z-1)   (integrador Euler para tras)
       u[k] = KPd e[k] + I[k],  I[k] = I[k-1] + KId*Ts*e[k]"""
    return dict(KP=Kc * zc, KI=Kc * (1 - zc) / Ts)


# ----------------------------------------------------------------------------
# Simulacao (degrau linear e ensaio completo nao linear)
# ----------------------------------------------------------------------------
class PlantaP2DZ:
    """Planta P2DZ em forma modal (igual ao bloco 'Processo Termico' do Simulink):
       Y = [Am/(Tp1 s+1) + Bm/(Tp2 s+1)] e^{-Td s} (Ta + W + Kp U)"""
    def __init__(self, m, dt, y0=0.0):
        self.m = m; self.dt = dt
        self.Am, self.Bm = modal(m)
        self.e1 = np.exp(-dt / m['Tp1']); self.e2 = np.exp(-dt / m['Tp2'])
        self.x1 = y0; self.x2 = y0                      # estados em graus C
        nd = max(int(round(m['Td'] / dt)), 0)
        self.buf = np.full(nd + 1, float(y0))
        self.i = 0

    def passo(self, v):
        """v = Ta + W + Kp*Us (constante no passo dt, ZOH). Retorna y atrasado."""
        self.x1 = self.e1 * self.x1 + (1 - self.e1) * v
        self.x2 = self.e2 * self.x2 + (1 - self.e2) * v
        ynow = self.Am * self.x1 + self.Bm * self.x2
        n = len(self.buf)
        self.buf[self.i % n] = ynow
        self.i += 1
        return self.buf[self.i % n]


def degrau_malha_fechada(m, ctrl, Tsim=300.0, dt=0.05, discreto=False, Ts=None):
    """Resposta linear (sem saturacao) a degrau unitario de referencia.
       ctrl = dict(KP, KI). Retorna t, y, u."""
    p = PlantaP2DZ(m, dt)
    n = int(Tsim / dt)
    t = np.arange(n) * dt
    y = np.zeros(n); u = np.zeros(n)
    I = 0.0; yk = 0.0; uk = 0.0
    passos_ts = int(round(Ts / dt)) if discreto else 1
    for k in range(n):
        if k % passos_ts == 0:
            e = 1.0 - yk
            if discreto:
                I += ctrl['KI'] * Ts * e
                uk = ctrl['KP'] * e + I
            else:
                I += ctrl['KI'] * dt * e
                uk = ctrl['KP'] * e + I
        u[k] = uk
        yk = p.passo(m['Kp'] * uk)
        y[k] = yk
    return t, y, u


def mede_degrau(t, y, yfinal=1.0, y0=0.0):
    """Mp (%) e tp (s) de uma resposta ao degrau."""
    amp = yfinal - y0
    k = np.argmax((y - y0) * np.sign(amp))
    Mp = 100 * ((y[k] - y0) / amp - 1)
    return max(Mp, 0.0), t[k]


def ajusta_pi(m, Mp_alvo, tp_alvo, zc0, Kc0, discreto=False, Ts=None):
    """Ajuste fino (o 'arrastar o zero e o ganho no sisotool' feito numericamente):
    encontra (zc, Kc) cuja resposta LINEAR ao degrau tem Mp e tp alvo.
    Continuo: zc > 0 (zero em s=-zc). Discreto: 0 < zc < 1 (zero em z=zc)."""
    if discreto:
        conv = lambda zc, Kc: pi_disc_para_paralelo(zc, Kc, Ts)
        de_q = lambda q: 1.0 / (1.0 + np.exp(-q))           # (0,1)
        para_q = lambda zc: np.log(zc / (1 - zc))
    else:
        conv = pi_cont_para_paralelo
        de_q = np.exp                                        # (0,inf)
        para_q = np.log
    Tsim = max(8 * tp_alvo, 240.0)

    def custo(p):
        zc, Kc = de_q(p[0]), np.exp(p[1])
        t, y, _ = degrau_malha_fechada(m, conv(zc, Kc), Tsim=Tsim, dt=0.1, discreto=discreto, Ts=Ts)
        if not np.all(np.isfinite(y)) or np.max(np.abs(y)) > 10:
            return 1e6
        Mp, tp = mede_degrau(t, y)
        erro_final = abs(np.mean(y[-int(20 / 0.1):]) - 1.0)  # tem que assentar
        return ((Mp - Mp_alvo) / 2.0) ** 2 + ((tp - tp_alvo) / 2.0) ** 2 + (20 * erro_final) ** 2

    zc0 = min(max(zc0, 1e-4), 0.9999) if discreto else max(zc0, 1e-4)
    # 1) varredura grossa ao redor da solucao do LGR (zero mais lento, ganho menor)
    q0 = para_q(zc0)
    grade = [(q, np.log(Kc0 * fk)) for q in q0 + np.linspace(-0.5, 3.0, 15)
             for fk in np.linspace(0.4, 1.3, 13)]
    custos = [custo(p) for p in grade]
    p_ini = grade[int(np.argmin(custos))]
    # 2) refinamento local
    r = optimize.minimize(custo, p_ini, method='Nelder-Mead',
                          options=dict(xatol=1e-4, fatol=1e-4, maxiter=300))
    p = r.x if r.fun <= min(custos) else p_ini
    return float(de_q(p[0])), float(np.exp(p[1]))


def perfil_ensaio(t, PO, amp_r=5.0, per_r=800.0, W_c=-20.0, W_tri=-20.0, w0=W0_G4, AmpW0=0.02,
                  t_wc=1000.0, t_tri=(1800.0, 3000.0)):
    """Mesmo perfil do Prj1CDig.slx:
       R = PO + amp_r*quadrada(periodo per_r)
       W = W_c*degrau(t_wc) + W_tri*tri(t)*[t_tri0 <= t < t_tri1]
       A onda quadrada do Signal Generator do Simulink comeca NEGATIVA. Na referencia (bloco Ref2), R comeca
       em PO - amp_r (conferido no MATLAB: R = 55 em t = 100 s e 65 em t = 500 s, com PO 60); no firmware,
       o mesmo perfil sai de E <PO> <-amp_r> ...  tri = integral de AmpW0*quadrada(w0), vai de 0 a
       -AmpW0*pi/w0 (-0.96): com W_c = W_tri = -20, W varia entre -20 e -0.8 C (o triangulo REDUZ o
       resfriamento). Conferido simulando os blocos no MATLAB R2025b."""
    t = np.asarray(t, float)
    R = PO + amp_r * np.where((t % per_r) < per_r / 2, -1.0, 1.0)
    Ttri = 2 * np.pi / w0
    fase = (t % Ttri) / Ttri
    tri = -AmpW0 * Ttri / 2 * np.where(fase < 0.5, 2 * fase, 2 - 2 * fase)
    W = W_c * (t >= t_wc) + W_tri * tri * ((t >= t_tri[0]) & (t < t_tri[1]))
    return R, W


def simula_ensaio(m, ctrl, PO, Ta=28.0, Sat=1024.0, antiwindup=True, discreto=True, Ts=None,
                  Tsim=3600.0, dt=0.1, inicia_no_PO=True, W_c=-20.0, W_tri=-20.0, w0=W0_G4,
                  amp_r=5.0, ruido=0.0, M_ma=1, seed=0):
    """Replica do Prj1CDig.slx (com opcao de partir do PO em equilibrio, como no ensaio real).
       ctrl = dict(KP, KI) (continuos se discreto=False, discretos se True).
       Retorna dict com t, r, y, u, us, w e ISE (2100-3000 s)."""
    rng = np.random.default_rng(seed)
    n = int(Tsim / dt)
    t = np.arange(n) * dt
    R, W = perfil_ensaio(t, PO, amp_r=amp_r, W_c=W_c, W_tri=W_tri, w0=w0)
    y0 = PO if inicia_no_PO else 0.0
    p = PlantaP2DZ(m, dt, y0=y0)
    u_eq = (PO - Ta) / m['Kp'] if inicia_no_PO else 0.0
    I = u_eq
    ys = np.zeros(n); us = np.zeros(n); uu = np.zeros(n)
    yk = y0; uk = u_eq; usk = min(max(uk, 0), Sat)
    passos_ts = int(round(Ts / dt)) if discreto else 1
    hist = [y0] * max(M_ma, 1)
    for k in range(n):
        if k % passos_ts == 0:
            ymed = yk + (ruido * rng.standard_normal() if ruido else 0.0)
            hist = hist[1:] + [ymed]
            yf = float(np.mean(hist))
            e = R[k] - yf
            h = Ts if discreto else dt
            u_atual = ctrl['KP'] * e + I
            satura = (u_atual > Sat) or (u_atual < 0)
            if not (antiwindup and satura):
                I += ctrl['KI'] * h * e
            uk = ctrl['KP'] * e + I
            usk = min(max(uk, 0.0), Sat)
        uu[k] = uk; us[k] = usk
        yk = p.passo(Ta + W[k] + m['Kp'] * usk)
        ys[k] = yk
    e = R - ys
    jan = (t >= 2100) & (t < 3000)
    ISE = float(np.sum(e[jan] ** 2) * dt)
    return dict(t=t, r=R, y=ys, u=uu, us=us, W=W, ISE=ISE)


def salva_json(obj, caminho):
    def conv(o):
        if isinstance(o, (np.floating,)):
            return float(o)
        if isinstance(o, np.ndarray):
            return o.tolist()
        raise TypeError
    with open(caminho, 'w', encoding='utf-8') as f:
        json.dump(obj, f, indent=2, ensure_ascii=False, default=conv)


def carrega_json(caminho):
    with open(caminho, encoding='utf-8') as f:
        return json.load(f)
