# Compara caminhos para o ts: A (atual), B (Mp maior, modelo atual), C (modelo re-identificado com ventilador).
# Planta "verdadeira": P2DZ do Prj1 + efeito do cooler proporcional a Tp (kW), que reproduziu o ensaio TRI 1.
import sys, numpy as np
from scipy.optimize import least_squares, brentq
import os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
import prj2_lib as pl, prj2_metricas as pm

TS = 0.83; W0 = 0.06544984694979; FO = 6
KW = 0.47 / 11.15; WC = -11.15; TA = 28.0; PO = 45.0
M0 = pl.MODELO


def acker(A, B, p):
    n = A.shape[0]; Cm = np.hstack([np.linalg.matrix_power(A, i) @ B for i in range(n)])
    c = np.real(np.poly(p)); phi = sum(c[i] * np.linalg.matrix_power(A, n - i) for i in range(n + 1))
    e = np.zeros((1, n)); e[0, -1] = 1
    return e @ np.linalg.solve(Cm, phi)


def modelo_d(m):
    Kp, Tz, Tp1, Tp2 = m['Kp'], m['Tz'], m['Tp1'], m['Tp2']
    Am = (Tz - Tp1) / (Tp2 - Tp1); Bm = 1 - Am
    A = np.array([[1 - TS / Tp1, 0, 0, 0], [0, 1 - TS / Tp2, 0, 0], [Am * TS / Tp1, Bm * TS / Tp2, 0, 0], [0, 0, 1, 0]])
    B = np.array([[Kp], [Kp], [0], [0]]); C = np.array([[0, 0, 0, 1.0]])
    return A, B, C, Am, Bm


def controlador(m, zeta, wn):
    A, B, C, Am, Bm = modelo_d(m)
    Aa = np.block([[A, np.zeros((4, 1))], [-C, np.ones((1, 1))]]); Ba = np.vstack([B, [[0]]])
    sd = -zeta * wn + 1j * wn * np.sqrt(1 - zeta ** 2)
    p = list(np.exp(TS * np.array([-1 / m['Tp2'], -1 / m['Tz'], sd, np.conj(sd)]))) + [0]
    Ka = acker(Aa, Ba, p)[0]; Ki = -Ka[4]; K = Ka[:4]; Nb = -Ki / (np.real(p[0]) - 1)
    return K, Ki, Nb


def tr_proprio(m, K, Ki, Nb, n=600):
    A, B, C, _, _ = modelo_d(m)
    Acl = np.block([[A - B @ K[None, :], B * Ki], [-C, np.ones((1, 1))]]); Bcl = np.vstack([B * Nb, [[1]]])
    x = np.zeros((5, 1)); y = []
    for _ in range(n):
        y.append(x[3, 0]); x = Acl @ x + Bcl
    y = np.array(y) / y[-1]; t = np.arange(n) * TS
    return t[np.argmax(y >= 0.9)] - t[np.argmax(y >= 0.1)], 100 * (y.max() - 1)


def ganhos(m, Mp, tr_alvo=20.0, wn=None):
    zeta = -np.log(Mp / 100) / np.sqrt(np.pi ** 2 + np.log(Mp / 100) ** 2)
    if wn is None:
        wn = brentq(lambda w: tr_proprio(m, *controlador(m, zeta, w))[0] - tr_alvo, 0.03, 0.4)
    K, Ki, Nb = controlador(m, zeta, wn)
    A, B, C, Am, Bm = modelo_d(m)
    Phi = np.array([[2 * np.cos(W0 * TS), -1], [1, 0]])
    Pha = np.block([[A, B @ np.array([[1, 0]])], [np.zeros((2, 4)), Phi]]); Ca = np.hstack([C, [[0, 0]]])
    ov = -25 / m['Tp1'] * np.array([1 + 1j, 1 - 1j, 1])
    o = np.exp(TS * FO * np.concatenate([[-1 / m['Tp2'], -1 / m['Tz'], -1 / m['Tp1']], ov]))
    L = acker(Pha.T, Ca.T, o).T[:, 0]
    g = dict(TS=TS, KP=m['Kp'], TP1=m['Tp1'], TP2=m['Tp2'], AM=Am, BM=Bm, K1=K[0], K2=K[1], K3=K[2], K4=K[3],
             KI=Ki, NB=Nb, L1=L[0], L2=L[1], L3=L[2], L4=L[3], LO1=L[4], LO2=L[5], C2=2 * np.cos(W0 * TS))
    return g, zeta, wn


def ensaio(g, kW=KW, dt=0.02, Wc=WC):
    R = lambda t: float(pl.perfil_slx(t, PO, 5.0, Wc=Wc)[0]); W = lambda t: float(pl.perfil_slx(t, PO, 5.0, Wc=Wc)[1])
    y0 = R(0.0); u0 = (y0 - TA) / M0['Kp']
    P = pl.Planta(M0, dt, y0); c = pl.Controle(g, 1, 1, 1024.0); c.inicia(y0, u0, y0)
    nsub = int(round(TS / dt)); nk = int(3600 / TS); y = y0; tt = 0.0
    T = np.zeros(nk); Rr = np.zeros(nk); Y = np.zeros(nk); U = np.zeros(nk)
    for k in range(nk):
        r = R(tt); u = c.passo(r, y); T[k], Rr[k], Y[k], U[k] = tt, r, y, u
        for _ in range(nsub):
            y = P.passo(TA + W(tt) * (1 + kW * (y - PO)) + M0['Kp'] * u); tt += dt
    d = pm.degrau(T, Rr, Y); out = dict(Mp=d['Mp'], tr=d['tr'], ts=d['ts'], ISE=pm.ise(T, Rr, Y),
                                       etri=pm.erro_triangulo(T, Rr, Y), umax=U[T > 300].max(), umin=U[T > 300].min())
    for t0 in (400.0, 1200.0):     # degraus 40->50 sem cooler (400) e com cooler constante (1200)
        out[f'ts{int(t0)}'] = pm.degrau(T, Rr, Y, t_degrau=t0, t_fim=t0 + 400)['ts']
        out[f'Mp{int(t0)}'] = pm.degrau(T, Rr, Y, t_degrau=t0, t_fim=t0 + 400)['Mp']
    return out


def identifica_com_ventilador(Wbar, dt=0.01, du=200.0):
    """Degrau de u com o ventilador fixo em Wbar (C): planta P2DZ + realimentacao Wbar*kW*y. Ajusta um P2DZ."""
    a = Wbar * KW; P = pl.Planta(M0, dt, 0.0); n = int(1500 / dt); y = 0.0; t = np.arange(n) * dt; Y = np.zeros(n)
    for k in range(n):
        Y[k] = y; y = P.passo(a * y + M0['Kp'] * du)
    tt = t[::50]; yy = Y[::50] / du

    def resp(q):
        Kp, Tz, Tp1, Tp2, Td = q; Am = (Tz - Tp1) / (Tp2 - Tp1); s = np.clip(tt - Td, 0, None)
        return np.where(tt > Td, Kp * (1 - Am * np.exp(-s / Tp1) - (1 - Am) * np.exp(-s / Tp2)), 0)
    q = least_squares(lambda q: resp(q) - yy, [M0['Kp'] / (1 - a), M0['Tz'], M0['Tp1'] / (1 - a), M0['Tp2'], M0['Td']],
                      bounds=([1e-3, 1, 5, 1, 0.1], [1, 1e3, 1e3, 300, 5])).x
    fit = 100 * (1 - np.linalg.norm(resp(q) - yy) / np.linalg.norm(yy - yy.mean()))
    return dict(Kp=q[0], Tz=q[1], Tp1=q[2], Tp2=q[3], Td=q[4]), fit


def linha(nome, g, zeta, wn, r):
    print(f"{nome:34s} zeta {zeta:.3f} wn {wn:.4f} | Mp {r['Mp']:5.1f} tr {r['tr']:5.1f} ts {r['ts']:6.1f} "
          f"ISE {r['ISE']:6.0f} etri {r['etri']:.3f} u {r['umin']:4.0f}..{r['umax']:4.0f} | "
          f"sem cooler: Mp {r['Mp400']:5.1f} ts {r['ts400']:6.1f} | cooler cte: ts {r['ts1200']:6.1f}", flush=True)


if __name__ == '__main__':
    g0 = pl.carrega_ganhos(); gA, z, w = ganhos(M0, 15, wn=0.085)
    print('confere receita:', max(abs(gA[k] - g0[k]) / max(abs(g0[k]), 1e-9) for k in g0), flush=True)
    linha('A  atual (Mp 15, wn 0.085)', gA, z, w, ensaio(gA))
    for Mp in (20, 25, 30, 40):
        g, z, w = ganhos(M0, Mp); linha(f'B  Mp {Mp} (tr 20)', g, z, w, ensaio(g))
    for Mp, tr in ((15, 15), (25, 15)):
        g, z, w = ganhos(M0, Mp, tr_alvo=tr); linha(f'B  Mp {Mp} (tr {tr})', g, z, w, ensaio(g))
    for nome, Wb in (('C  ident. ventilador 1023', WC), ('C  ident. ventilador medio tri', 0.54 * WC)):
        m, fit = identifica_com_ventilador(Wb)
        print(f"   modelo {nome[3:]}: Kp {m['Kp']:.5f} Tz {m['Tz']:.1f} Tp1 {m['Tp1']:.1f} Tp2 {m['Tp2']:.2f} Td {m['Td']:.3f} (fit {fit:.2f} %)")
        for Mp in (15, 20):
            g, z, w = ganhos(m, Mp); linha(f'{nome} Mp {Mp}', g, z, w, ensaio(g))
