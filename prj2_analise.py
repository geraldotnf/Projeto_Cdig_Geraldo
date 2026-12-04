#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
prj2_analise.py - analise dos logs do firmware do Prj2CDig (Grupo 4)

Uso:
  python prj2_analise.py degraus <log.csv>            degraus de referencia dados com R (modo EE):
                                                       Mp, tr, ts de cada um, comparados com a simulacao
  python prj2_analise.py cooler <log.csv> <t_liga> <t_desliga>
                                                       efeito do cooler: W = -Kp*du - dTa (medias de 2 min
                                                       antes de ligar e antes de desligar; t em t_s do log)
  python prj2_analise.py curva <log.csv> [--desde t_s]  curva estatica do cooler (patamares de w com r fixo)
  python prj2_analise.py ensaio <log.csv> [--Wc -11.1]   ensaio de 1 h (comando E): metricas do roteiro
                                                       (tr, Mp, ts a partir de 2800 s; ISE 2100-3000 s),
                                                       figura e comparacao com a simulacao (Ta medido, Wc)
Saidas (figuras .png e resultados .json) na pasta resultados/.
"""
import argparse
import json
import os

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

import prj2_lib as pl
import prj2_metricas as pm

AQUI = os.path.dirname(os.path.abspath(__file__))
SAIDA = os.path.join(AQUI, 'resultados')
plt.rcParams.update({'font.size': 12, 'axes.titlesize': 13, 'legend.fontsize': 10})


def carrega(arq):
    d = pd.read_csv(arq, comment='#')
    d = d.rename(columns={'uc': 'ucmd'})          # nos CSV ate 23/11 a coluna ucmd (= uc - We) se chamava uc
    return d.apply(pd.to_numeric, errors='coerce').dropna().reset_index(drop=True)


def nome_base(arq):
    return os.path.splitext(os.path.basename(arq))[0]


def salva(fig, nome):
    os.makedirs(SAIDA, exist_ok=True)
    caminho = os.path.join(SAIDA, nome)
    fig.savefig(caminho, dpi=200, bbox_inches='tight')
    print('Figura:', caminho)


def salva_json(obj, nome):
    os.makedirs(SAIDA, exist_ok=True)
    caminho = os.path.join(SAIDA, nome)
    with open(caminho, 'w', encoding='utf-8') as f:
        json.dump(obj, f, indent=2, ensure_ascii=False, default=float)
    print('Resultados:', caminho)


def fmt(v, f='%.1f'):
    return '--' if v is None else f % v


# ---------------------------------------------------------------------------------------------------
def cmd_degraus(a):
    d = carrega(a.log)
    ee = d[d.modo == 3].reset_index(drop=True)
    mud = np.flatnonzero(np.abs(np.diff(ee.r.values)) > 0.5) + 1
    # so trocas de r dentro de um trecho continuo de controle (descarta a volta ao EE depois de um ensaio)
    mud = np.array([k for k in mud if ee.t_s[k] - ee.t_s[k - 1] < 2.0], int)
    res = []
    fig, axs = plt.subplots(len(mud), 2, figsize=(8.5, 3.0 * max(len(mud), 1)), squeeze=False)  # tamanho para o relatorio
    for i, k in enumerate(mud):
        t0 = ee.t_s[k]
        fim = ee.t_s[mud[i + 1]] if i + 1 < len(mud) else ee.t_s.iloc[-1]
        fim = min(fim, t0 + 400)
        jan = (ee.t_s >= t0 - 60) & (ee.t_s < fim)
        s = ee[jan]
        te = s.t_s.values - t0 + 2800                  # reaproveita pm.degrau (degrau em 2800)
        m = pm.degrau(te, s.r.values, s.Tp_f.values, t_fim=2800 + (fim - t0))
        # simulacao do mesmo degrau, sem perturbacao, com o Ta equivalente do regime antes do degrau
        # (Ta_eq = Tp - Kp*u: a temperatura "ambiente" que o modelo P2DZ enxerga; fica acima do Ta medido)
        reg = s[s.t_s < t0]
        Ta0 = float(reg.Ta.mean()); Taeq = float((reg.Tp_f - pl.MODELO['Kp'] * reg.u).mean())
        r0 = m['r0']; rf = m['rf']
        S = pl.simula(fim - t0 + 60, lambda t: Taeq, lambda t: r0 if t < 60 else rf, lambda t: 0.0)
        ms = pm.degrau(S['t'] - 60 + 2800, S['r'], S['y'], t_fim=2800 + (fim - t0))
        res.append(dict(t_degrau=float(t0), r0=r0, rf=rf, Ta=Ta0, Ta_eq=Taeq,
                        medido=dict(Mp=m['Mp'], tr=m['tr'], ts=m['ts']),
                        simulado=dict(Mp=ms['Mp'], tr=ms['tr'], ts=ms['ts'])))
        print(f'Degrau {r0:.1f} -> {rf:.1f} C em t = {t0:.0f} s (Ta {Ta0:.2f}, Ta_eq {Taeq:.2f}): '
              f'medido Mp {fmt(m["Mp"])} %  tr {fmt(m["tr"])} s  ts {fmt(m["ts"])} s | '
              f'simulado Mp {fmt(ms["Mp"])} %  tr {fmt(ms["tr"])} s  ts {fmt(ms["ts"])} s')
        ax = axs[i, 0]
        ax.plot(s.t_s - t0, s.r, 'k--', lw=1, label='r')
        ax.plot(S['t'] - 60, S['y'], color='0.55', lw=1.5, label='simulado')
        ax.plot(s.t_s - t0, s.Tp_f, color='C3', lw=1.5, label='Tp medido')
        faixa = 0.02 * abs(rf - r0)
        ax.axhspan(rf - faixa, rf + faixa, color='C2', alpha=.12, label='faixa de 2 %')
        ax.set_xlim(-60, fim - t0); ax.grid(alpha=.3); ax.set_ylabel('T (°C)')
        ax.set_title(f'Degrau {r0:.0f} → {rf:.0f} °C: Mp {fmt(m["Mp"])} %, tr {fmt(m["tr"])} s, ts {fmt(m["ts"])} s', fontsize=10)
        ax.legend(loc='best')
        ax = axs[i, 1]
        ax.plot(s.t_s - t0, s.u, color='C1', lw=1.3, label='u medido')
        ax.plot(S['t'] - 60, S['u'], color='0.55', lw=1, label='u simulado')
        ax.plot(s.t_s - t0, s.we, color='C4', lw=1, label='We')
        ax.set_xlim(-60, fim - t0); ax.grid(alpha=.3); ax.set_ylabel('u'); ax.legend(loc='best')
    for ax in axs[-1]:
        ax.set_xlabel('t a partir do degrau (s)')
    fig.tight_layout()
    salva(fig, f'degraus_{nome_base(a.log)}.png')
    salva_json(res, f'degraus_{nome_base(a.log)}.json')


# ---------------------------------------------------------------------------------------------------
def cmd_cooler(a):
    d = carrega(a.log)
    Kp = pl.MODELO['Kp']
    antes = d[(d.t_s >= a.t_liga - 120) & (d.t_s < a.t_liga)]
    depois = d[(d.t_s >= a.t_desliga - 120) & (d.t_s < a.t_desliga)]
    du = depois.u.mean() - antes.u.mean()
    dTa = depois.Ta.mean() - antes.Ta.mean()
    dTp = depois.Tp.mean() - antes.Tp.mean()
    W = dTp - Kp * du - dTa                                  # Tp = Ta_ef + W + Kp*u em regime
    r = dict(u_antes=antes.u.mean(), u_depois=depois.u.mean(), Ta_antes=antes.Ta.mean(),
             Ta_depois=depois.Ta.mean(), Tp_antes=antes.Tp.mean(), Tp_depois=depois.Tp.mean(),
             w_depois=depois.w.mean(), du=du, dTa=dTa, W=W)
    print(f'u: {r["u_antes"]:.1f} -> {r["u_depois"]:.1f} (du = {du:.1f}) | Ta: {r["Ta_antes"]:.2f} -> '
          f'{r["Ta_depois"]:.2f} | Tp: {r["Tp_antes"]:.2f} -> {r["Tp_depois"]:.2f}')
    print(f'W equivalente = dTp - Kp*du - dTa = {W:.2f} C  (cooler em {r["w_depois"]:.0f})')
    salva_json(r, f'cooler_{nome_base(a.log)}.json')


# ---------------------------------------------------------------------------------------------------
def cmd_curva(a):
    """Curva estatica do cooler: com o controle regulando (modo 3, r fixo), patamares de w constante;
       em cada um, media dos ultimos 'final' segundos. Regime quase estatico: Tp = Ta_ef + W + Kp*u, entao
       W(w) = (Tp_w - Tp_0) - Kp*(u_w - u_0) - (Ta_w - Ta_0) (o Tp ainda pode estar um pouco fora de r)."""
    d = carrega(a.log)
    d = d[(d.modo == 3) & (d.t_s >= (a.desde or 0))].reset_index(drop=True)
    r0 = d.r.iloc[-1]
    d = d[np.abs(d.r - r0) < 1e-6].reset_index(drop=True)
    troca = np.flatnonzero(np.diff(d.w.values) != 0) + 1
    ini = np.r_[0, troca]; fim = np.r_[troca, len(d)]
    pat = []
    for i0, i1 in zip(ini, fim):
        s = d.iloc[i0:i1]
        if s.t_s.iloc[-1] - s.t_s.iloc[0] < a.final + 20:
            continue
        s = s[s.t_s >= s.t_s.iloc[-1] - a.final]
        pat.append(dict(w=float(s.w.iloc[0]), u=float(s.u.mean()), Ta=float(s.Ta.mean()), Tp=float(s.Tp.mean()),
                        t=float(s.t_s.iloc[0])))
    base = [p for p in pat if p['w'] == 0]
    u0 = np.mean([p['u'] for p in base]); Ta0 = np.mean([p['Ta'] for p in base]); Tp0 = np.mean([p['Tp'] for p in base])
    Kp = pl.MODELO['Kp']
    for p in pat:
        p['W'] = (p['Tp'] - Tp0) - Kp * (p['u'] - u0) - (p['Ta'] - Ta0)
    Wmax = min(p['W'] for p in pat)
    print(f'r = {r0:.1f} C | base (w = 0, {len(base)} patamares): u = {u0:.1f}, Tp = {Tp0:.2f}, Ta = {Ta0:.2f}')
    for p in sorted(pat, key=lambda p: p['w']):
        p['f'] = p['W'] / Wmax
        print(f"  w = {p['w']:6.0f}: u = {p['u']:6.1f}  Tp = {p['Tp']:.2f}  W = {p['W']:6.2f} C  W/W(max) = {p['f']:.3f}")
    salva_json(dict(r=r0, u0=u0, Tp0=Tp0, Ta0=Ta0, patamares=pat), f'curva_cooler_{nome_base(a.log)}.json')
    fig, ax = plt.subplots(figsize=(6.5, 4))
    ps = sorted(pat, key=lambda p: p['w'])
    ax.plot([p['w'] for p in ps], [p['W'] for p in ps], 'o-', color='C2')
    ax.set_xlabel('PWM do cooler w'); ax.set_ylabel('W (°C)'); ax.grid(alpha=.3)
    ax.set_title(f'Curva estática do cooler em {r0:.0f} °C (controle regulando)')
    fig.tight_layout()
    salva(fig, f'curva_cooler_{nome_base(a.log)}.png')


# ---------------------------------------------------------------------------------------------------
def estima_W(t, y, u, Ta, m=pl.MODELO, janela=15.0):
    """Perturbacao W(t) reconstruida invertendo o modelo: y = Gw (Ta + W + Kp u), com
       Gw = (Tz s+1) e^{-Td s}/((Tp1 s+1)(Tp2 s+1)). Derivadas de y por Savitzky-Golay (janela em s);
       z = Tp1 Tp2 y'' + (Tp1+Tp2) y' + y;  v(t - Td) = z/(Tz s + 1);  W = v - Ta - Kp u."""
    from scipy.signal import savgol_filter, lfilter
    dt = float(np.median(np.diff(t)))
    n = int(round(janela / dt)) | 1
    y1 = savgol_filter(y, n, 3, deriv=1, delta=dt)
    y2 = savgol_filter(y, n, 3, deriv=2, delta=dt)
    ys = savgol_filter(y, n, 3)
    z = m['Tp1'] * m['Tp2'] * y2 + (m['Tp1'] + m['Tp2']) * y1 + ys
    a1 = np.exp(-dt / m['Tz'])
    v = lfilter([1 - a1], [1, -a1], z, zi=[a1 * z[0]])[0]         # 1/(Tz s + 1), partindo do regime
    k = int(round(m['Td'] / dt))
    v = np.r_[v[k:], np.full(k, np.nan)]                          # v(t) = v_calc(t + Td)
    return v - Ta - m['Kp'] * u


def harmonicas(t, e, w0=pl.W0, kmax=5):
    """Amplitude das harmonicas k*w0 (k = 1..kmax) de e(t) por minimos quadrados (com nivel DC)."""
    cols = [np.ones_like(t)]
    for k in range(1, kmax + 1):
        cols += [np.cos(k * w0 * t), np.sin(k * w0 * t)]
    c, *_ = np.linalg.lstsq(np.column_stack(cols), e, rcond=None)
    return [float(np.hypot(c[2 * k - 1], c[2 * k])) for k in range(1, kmax + 1)]


# ---------------------------------------------------------------------------------------------------
def cmd_ensaio(a):
    d = carrega(a.log)
    e = d[(d.modo == 4) & (d.te >= 0)].reset_index(drop=True)
    if e.empty:
        raise SystemExit('Nenhum ensaio (modo 4) no log.')
    # ultimo ensaio do arquivo (te recomeca em 0 a cada E)
    ini = np.flatnonzero(np.diff(e.te.values) < 0)
    if len(ini):
        e = e.iloc[ini[-1] + 1:].reset_index(drop=True)
    te, r, y = e.te.values, e.r.values, e.Tp_f.values
    m = pm.degrau(te, r, y)
    ise = pm.ise(te, r, y)
    etri = pm.erro_triangulo(te, r, y)
    sat = 100 * np.mean((e.u.values >= e.u.max() - 1e-6) & (e.ucmd.values > e.u.values) | (e.ucmd.values < 0))
    # simulacao com o Ta medido (mais a diferenca para o Ta equivalente, estimada no regime dos
    # primeiros 400 s, sem cooler) e o perfil do slx (W = Wc e triangulo do slx)
    reg = e[(e.te >= 200) & (e.te < 400)]
    dTa = float((reg.Tp_f - pl.MODELO['Kp'] * reg.u - reg.Ta).mean()) if len(reg) else 0.0
    Ta_i = lambda t: float(np.interp(t, te, e.Ta.values)) + dTa
    PO = float((r.max() + r.min()) / 2); amp = float(abs(r.max() - r.min()) / 2)
    R_f = lambda t: float(pl.perfil_slx(t, PO, amp, Wc=a.Wc)[0])
    W_f = lambda t: float(pl.perfil_slx(t, PO, amp, Wc=a.Wc)[1])
    aw = int(e.aw.iloc[0]); obs = int(e.obs.iloc[0])
    S = pl.simula(te[-1], Ta_i, R_f, W_f, aw=aw, obs=obs)
    ms = pm.degrau(S['t'], S['r'], S['y'])
    ises = pm.ise(S['t'], S['r'], S['y'])
    etris = pm.erro_triangulo(S['t'], S['r'], S['y'])
    # 2a simulacao: efeito do cooler proporcional a Tp (curva medida: W(1023) = -11,15 - 0,47*(Tp - 45))
    S2 = pl.simula(te[-1], Ta_i, R_f, W_f, aw=aw, obs=obs, kW=a.kW, yW=PO)
    ms2 = pm.degrau(S2['t'], S2['r'], S2['y'])
    ises2 = pm.ise(S2['t'], S2['r'], S2['y']); etris2 = pm.erro_triangulo(S2['t'], S2['r'], S2['y'])
    res = dict(arquivo=os.path.basename(a.log), AW=aw, OBS=obs, Wc_simulacao=a.Wc, Ta_eq_menos_Ta=dTa,
               Ta_media=float(e.Ta.mean()), Ta_min=float(e.Ta.min()), Ta_max=float(e.Ta.max()),
               medido=dict(Mp=m['Mp'], tr=m['tr'], ts=m['ts'], ISE=ise, erro_triangulo=etri,
                           Tp_max=float(e.Tp.max()), u_min=float(e.u.min()), u_max=float(e.u.max()),
                           saturado_pct=float(sat)),
               simulado=dict(Mp=ms['Mp'], tr=ms['tr'], ts=ms['ts'], ISE=ises, erro_triangulo=etris),
               simulado_W_prop_Tp=dict(kW=a.kW, Mp=ms2['Mp'], tr=ms2['tr'], ts=ms2['ts'], ISE=ises2,
                                       erro_triangulo=etris2))
    print(f'Ensaio AW={aw} OBS={obs} | Ta {res["Ta_media"]:.2f} C ({res["Ta_min"]:.2f} a {res["Ta_max"]:.2f})')
    print(f'  medido  : Mp {fmt(m["Mp"])} %  tr {fmt(m["tr"])} s  ts {fmt(m["ts"])} s  ISE {ise:.1f}  '
          f'|e| tri {fmt(etri, "%.3f")} C  u {e.u.min():.0f}..{e.u.max():.0f}')
    print(f'  simulado: Mp {fmt(ms["Mp"])} %  tr {fmt(ms["tr"])} s  ts {fmt(ms["ts"])} s  ISE {ises:.1f}  '
          f'|e| tri {fmt(etris, "%.3f")} C  (Ta medido, Wc = {a.Wc}, W aditivo como no slx)')
    print(f'  simulado: Mp {fmt(ms2["Mp"])} %  tr {fmt(ms2["tr"])} s  ts {fmt(ms2["ts"])} s  ISE {ises2:.1f}  '
          f'|e| tri {fmt(etris2, "%.3f")} C  (efeito do cooler proporcional a Tp, kW = {a.kW:.4f}/C)')
    # figura
    fig, (a1, a2, a3) = plt.subplots(3, 1, sharex=True, figsize=(13, 10),
                                     gridspec_kw=dict(height_ratios=[3, 2, 1.2]))
    a1.plot(te, r, 'k--', lw=1, label='r (referência)')
    a1.plot(S['t'], S['y'], color='0.6', lw=1.2, label='Tp simulado')
    a1.plot(te, e.Tp_f, color='C3', lw=1.3, label='Tp medido')
    a1.set_ylabel('T (°C)'); a1.grid(alpha=.3)
    a1b = a1.twinx(); a1b.plot(te, e.Ta, color='C0', lw=1); a1b.set_ylabel('Ta (°C)', color='C0')
    for t_ in (1000, 1800, 2100, 2800, 3000):
        a1.axvline(t_, color='0.8', lw=.8, zorder=0)
    a1.legend(loc='upper left', ncol=3)
    a1.set_title(f'Ensaio Prj2CDig G4 (AW={aw}, ObsW={obs}): Mp {fmt(m["Mp"])} %, tr {fmt(m["tr"])} s, '
                 f'ts {fmt(m["ts"])} s, ISE(2100–3000) {ise:.1f}, |e| triângulo {fmt(etri, "%.2f")} °C')
    a2.plot(te, e.u, color='C1', lw=1.2, label='u aplicado')
    a2.plot(te, e.we, color='C4', lw=1, label='We (perturbação estimada)')
    a2.plot(S['t'], S['u'], color='0.6', lw=.9, label='u simulado')
    a2.set_ylabel('u'); a2.grid(alpha=.3); a2.legend(loc='upper left', ncol=3)
    a3.plot(te, e.w, color='C2', lw=1.2); a3.set_ylabel('w (ventilador)'); a3.grid(alpha=.3)
    a3.set_xlabel('te (s)')
    fig.tight_layout()
    salva(fig, f'ensaio_{nome_base(a.log)}.png')
    # zoom no degrau de 2800 s
    fig, ax = plt.subplots(figsize=(8, 4.2))
    j = (te >= 2750) & (te < 3000); js = (S['t'] >= 2750) & (S['t'] < 3000)
    ax.plot(te[j], r[j], 'k--', lw=1, label='r')
    ax.plot(S['t'][js], S['y'][js], color='0.6', lw=1.5, label='Sim. 1 (W aditivo, .slx)')
    ax.plot(S2['t'][js], S2['y'][js], color='C0', lw=1.2, ls='--', label='Sim. 2 (ventilador ∝ Tp)')
    ax.plot(te[j], y[j], color='C3', lw=1.6, label='medido')
    if m['rf'] is not None:
        f2 = 0.02 * abs(m['rf'] - m['r0'])
        ax.axhspan(m['rf'] - f2, m['rf'] + f2, color='C2', alpha=.12, label='faixa de 2 %')
    ax.set_xlabel('te (s)'); ax.set_ylabel('T (°C)'); ax.grid(alpha=.3); ax.legend(loc='lower right')
    ax.set_title(f'Degrau de 2800 s: Mp {fmt(m["Mp"])} % (sim. {fmt(ms["Mp"])}), tr {fmt(m["tr"])} s '
                 f'(sim. {fmt(ms["tr"])}), ts {fmt(m["ts"])} s (sim. {fmt(ms["ts"])})', fontsize=11)
    fig.tight_layout()
    salva(fig, f'ensaio_degrau2800_{nome_base(a.log)}.png')
    # perturbacao real reconstruida e harmonicas do erro no triangulo
    Wr = estima_W(te, y, e.u.values, e.Ta.values + dTa)
    Wm = pl.perfil_slx(te, PO, amp, Wc=a.Wc)[1]
    harm = {}
    for (t0, t1), nome in zip(pm.TRI_JANELAS, ('r_alto', 'r_baixo')):
        j = (te >= t0) & (te < t1)
        harm[nome] = dict(r=float(np.median(r[j])), erro=harmonicas(te[j], (r - y)[j]),
                          W=harmonicas(te[j], np.nan_to_num(Wr[j], nan=np.nanmean(Wr[j]))))
        print(f'  harmonicas (k = 1..5) com r = {harm[nome]["r"]:.0f} C: erro {np.round(harm[nome]["erro"], 3)} C | '
              f'W {np.round(harm[nome]["W"], 2)} C')
    res['harmonicas'] = harm
    fig, ax = plt.subplots(figsize=(8, 3.4))
    j = (te >= 900) & (te < 3100)
    ax.plot(te[j], Wm[j], color='0.55', lw=1.3, label=f'modelo do .slx ($W_c$ = {a.Wc:g} °C)')
    ax.plot(te[j], Wr[j], color='C2', lw=1.2, label='reconstruído da planta')
    ax.set_xlabel('te (s)'); ax.set_ylabel('W (°C)'); ax.grid(alpha=.3)
    y0, y1 = ax.get_ylim(); ax.set_ylim(y0 - 3.5, y1)          # espaco para a legenda embaixo
    ax.legend(loc='lower center', ncol=2, fontsize=9)
    ax.set_title('Perturbação do ventilador: reconstruída da planta × modelo do .slx')
    fig.tight_layout()
    salva(fig, f'ensaio_W_{nome_base(a.log)}.png')
    salva_json(res, f'ensaio_{nome_base(a.log)}.json')


def main():
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest='cmd', required=True)
    p = sub.add_parser('degraus'); p.add_argument('log')
    p = sub.add_parser('cooler'); p.add_argument('log'); p.add_argument('t_liga', type=float)
    p.add_argument('t_desliga', type=float)
    p = sub.add_parser('ensaio'); p.add_argument('log'); p.add_argument('--Wc', type=float, default=-11.1)
    p.add_argument('--kW', type=float, default=0.47 / 11.15, help='efeito do cooler por C de Tp (relativo)')
    p = sub.add_parser('curva'); p.add_argument('log'); p.add_argument('--desde', type=float, default=None)
    p.add_argument('--final', type=float, default=40.0, help='segundos finais de cada patamar usados na media')
    a = ap.parse_args()
    dict(degraus=cmd_degraus, cooler=cmd_cooler, ensaio=cmd_ensaio, curva=cmd_curva)[a.cmd](a)


if __name__ == '__main__':
    main()
