#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
prj1_analise.py - analises do Prj1CDig (Grupo 4): ponto de operacao, identificacao,
projeto do PI e analise do ensaio em malha fechada.

  python prj1_analise.py base LOG.csv [--descarta 60]
  python prj1_analise.py po  LOG.csv [--PO 60] [--janela 900] [--umax 1024] [--acomoda 180]
  python prj1_analise.py degrau LOG.csv [--u0 N] [--swing 6] [--horas 8.75] [--umax 1024] [--t0 S] [--t1 S]
  python prj1_analise.py id  LOG.csv | ma31500.mat [--transit 300] [--ma 5] [--ta] [--particao auto]
  python prj1_analise.py pi  resultados/modelo_<log>.json [--Mp 25] [--tp 30] [--Ts auto] [--sat 1024] [--ma 1]
                     [--Ta (do modelo)] [--Wc <Medida 2>] [--Wtri <Medida 2>]
  python prj1_analise.py mf  LOG.csv [--modelo modelo_*.json] [--ganhos pi_*.json] [--umax 1024]
  python prj1_analise.py cooler LOG.csv [--modelo modelo_*.json] [--minimo 4] [--alvo 0.9]

Saidas (figuras PNG, JSON e .mat) vao para a pasta --saida (padrao: resultados/).
NENHUMA saida sobrescreve outra: o nome leva o do arquivo analisado (base_2026-10-05_21-49-47.csv ->
resultados/base_2026-10-05_21-49-47.png/.json) e, se ja existir, ganha o sufixo _2, _3... Cada comando imprime
os caminhos que gravou. Em mf, sem --modelo/--ganhos vale o arquivo mais recente da pasta.
Dependencias: pip install numpy scipy pandas matplotlib
"""
import argparse
import os
import sys

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
try:                                    # nome original
    from prj1_lib import *  # noqa: E402,F401,F403
    import prj1_lib as L  # noqa: E402
except ModuleNotFoundError:             # nome com prefixo, como fica na pasta do projeto
    from prj1_lib import *  # noqa: E402,F401,F403
    import prj1_lib as L  # noqa: E402

plt.rcParams.update({'figure.dpi': 110, 'axes.grid': True, 'grid.alpha': 0.3, 'font.size': 9})


def _df(caminho):
    import pandas as pd
    df = pd.read_csv(caminho, comment='#')
    df.columns = [c.strip() for c in df.columns]
    return df


def _segmentos(mask):
    """Indices [ini, fim) de trechos contiguos onde mask e True."""
    m = np.r_[False, np.asarray(mask, bool), False]
    d = np.diff(m.astype(int))
    return list(zip(np.flatnonzero(d == 1), np.flatnonzero(d == -1)))


def _base_saida(a, prefixo, origem, exts):
    """Caminho-base (sem extensao) para os arquivos de uma analise, SEM sobrescrever nada.
    Forma: <saida>/<prefixo>_<nome de origem>[_2, _3, ...]; o 1o sufixo em que nenhuma das
    extensoes de `exts` existe ainda. Se o nome de origem ja comeca por '<prefixo>_', nao repete."""
    stem = os.path.splitext(os.path.basename(origem))[0]
    nome = stem if stem.startswith(prefixo + '_') else f'{prefixo}_{stem}'
    k = 1
    while True:
        base = os.path.join(a.saida, nome + ('' if k == 1 else f'_{k}'))
        if not any(os.path.exists(base + e) for e in exts):
            return base
        k += 1


def _mais_recente(pasta, padrao):
    import glob
    arqs = glob.glob(os.path.join(pasta, padrao))
    return max(arqs, key=os.path.getmtime) if arqs else None


# =============================================================================
# po: ponto de operacao a partir do rele
# =============================================================================
def cmd_po(a):
    df = _df(a.log)
    segs = _segmentos((df['modo'] == 1).to_numpy())
    if not segs:
        sys.exit('Nenhuma linha em modo rele (modo=1) no arquivo. Envie F 60 no logger.')
    rel = df.iloc[slice(*segs[-1])]          # so o ultimo trecho continuo de rele (o F mais recente)
    if len(rel) < 300:
        sys.exit('Menos de 300 s em modo rele (F). Deixe o rele rodar ~20 min apos chegar ao PO.')
    # amplitude do rele em uso (F <r> [h] [A]) e descarte do trecho com outra amplitude (rele grosso)
    ur = rel['u'].to_numpy()
    if not np.any(ur > 0.5):
        sys.exit('O rele nunca ligou o aquecedor (u = 0 o tempo todo). Confira o comando F.')
    A = float(ur[ur > 0.5][-1])
    # descarta o transitorio: a subida ate o PO e a parte lenta da planta (Tp1) ainda esquentando,
    # e tambem a troca de amplitude (rele grosso -> fino). Conta a partir do mais tardio dos dois.
    tr = rel['t_s'].to_numpy()
    chegou = np.flatnonzero(rel['Tp'].to_numpy() >= a.PO - 0.5)
    t_ini = tr[chegou[0]] if len(chegou) else tr[0]
    outro = np.flatnonzero((ur > 0.5) & (np.abs(ur - A) > 0.5))
    if len(outro):
        t_ini = max(t_ini, tr[min(outro[-1] + 1, len(tr) - 1)])
    rel = rel[rel['t_s'] >= t_ini + a.acomoda]
    if len(rel) < 300:
        sys.exit(f'Menos de 300 s de rele utilizavel (A = {A:.0f}) depois de descartar {a.acomoda:.0f} s de'
                 ' acomodacao. Deixe o rele rodar mais tempo.')
    rel = rel[rel['t_s'] >= rel['t_s'].iloc[-1] - a.janela]
    t = rel['t_s'].to_numpy(); u = rel['u'].to_numpy(); Tp = rel['Tp'].to_numpy(); Ta = rel['Ta'].to_numpy()
    sobe = np.flatnonzero(np.diff((u > A / 2).astype(int)) == 1) + 1
    if len(sobe) >= 3:
        i0, i1 = sobe[0], sobe[-1]           # numero inteiro de ciclos
        ciclos = len(sobe) - 1
        Tu = (t[i1] - t[i0]) / ciclos
    else:
        i0, i1, ciclos, Tu = 0, len(u), 0, np.nan
        if np.mean(Tp) < a.PO - 1.0:
            sys.exit(f'O rele nao oscila: Tp medio {np.mean(Tp):.1f} °C fica abaixo do PO. A amplitude A = {A:.0f}'
                     ' nao basta para chegar ao PO; aumente A (ou use F sem A, que usa U_MAX).')
        print('ATENCAO: menos de 3 ciclos completos na janela; a media de u nao e em ciclos inteiros.'
              ' Deixe o rele rodar mais tempo.')
    u0 = float(np.mean(u[i0:i1])); y0 = float(np.mean(Tp[i0:i1])); ta = float(np.nanmean(Ta[i0:i1]))
    # estabilidade (criterio "Kp estavel" do Caderno): media de u na 1a e na 2a metade dos ciclos
    var_u = np.nan
    if len(sobe) >= 7:
        meio = sobe[len(sobe) // 2]
        var_u = 100 * (np.mean(u[meio:i1]) - np.mean(u[i0:meio])) / u0
    estavel = bool(np.isfinite(var_u) and abs(var_u) < 2.0)   # sem ciclos para verificar = nao aprovado
    Kp_est = (y0 - ta) / u0
    u0_rele = u0
    u0 = u0 + (a.PO - y0) / Kp_est          # corrige para o PO exato (o rele nao fica centrado)
    amp = (np.max(Tp[i0:i1]) - np.min(Tp[i0:i1])) / 2
    du = 6.0 / Kp_est
    du = float(min(du, 0.95 * u0, 0.95 * (a.umax - u0)))
    Ku = 4 * (A / 2) / (np.pi * amp) if amp > 0 else np.nan     # rele de 0 a A: meia amplitude A/2
    cheio = A >= 0.95 * a.umax
    print(f'\nRele de amplitude A = {A:.0f} ({"plena potencia" if cheio else "reduzida"}): {ciclos} ciclos completos '
          f'em {t[-1] - t[0]:.0f} s (periodo ~{Tu:.0f} s, oscilacao de +-{amp:.2f} °C em Tp)')
    print(f'  media de u no rele = {u0_rele:.0f}   (Tp medio {y0:.2f} °C, Ta medio {ta:.2f} °C)')
    print(f'  ganho estatico estimado Kp ~ (Tp - Ta)/u0 = {Kp_est:.4f} °C por contagem')
    print(f'  ganho critico do rele   Ku ~ {Ku:.1f}  (referencia para o PI: KP fica bem abaixo disso)')
    print(f'  u do ponto de operacao (corrigido para {a.PO:g} °C)  u0 = {u0:.0f}')
    print(f'  amplitude PRBS sugerida du = {du:.0f}  (Kp*du ~ {Kp_est*du:.1f} °C)')
    if np.isfinite(var_u):
        print(f'  estabilidade: media de u da 2a metade dos ciclos difere {var_u:+.1f} % da 1a'
              f'  ({"OK, < 2 %" if estavel else "ATENCAO: ainda acomodando, deixe o rele rodar mais e rode de novo"})')
    else:
        print('  estabilidade: poucos ciclos para verificar (precisa de >= 6); deixe o rele rodar mais.')
    if amp <= 3.0:
        print(f'  OK: rele {"a plena potencia" if cheio else "fino"} com oscilacao de +-{amp:.1f} °C (< 3 °C, criterio do Caderno).'
              + ('\n  A oscilacao ja e pequena, entao o rele fino nao e necessario.' if cheio else '')
              + ('\n  Estes sao os valores a anotar.' if estavel else '\n  Ainda NAO anote: espere u0 estabilizar.'))
    else:
        A_fino = max(1.5 * u0, u0 + 150) if cheio else max(1.2 * u0, u0 + 100)
        print(f'  A oscilacao de +-{amp:.1f} °C passa do criterio do Caderno (< 3 °C): a planta passeia longe do PO'
              f' e isso contamina o Kp.')
        if A_fino > a.umax:
            print(f'  Rele fino pedido: A ~ {A_fino:.0f}, mas isso passa do U_MAX atual ({a.umax:.0f}) e o firmware'
                  f'\n  limitaria A a U_MAX (o rele nao ficaria mais fino). Antes suba o limite (maximo 1400):'
                  f'\n      UMAX {min(np.ceil(A_fino / 50) * 50, 1400):.0f}'
                  f'\n  e depois envie o rele fino (rode este script com --umax igual ao novo limite):'
                  f'\n      F {a.PO:g} 0.25 {A_fino:.0f}')
        else:
            print(f'  Faca o rele fino por 15 min e rode este comando de novo:'
                  f'\n      F {a.PO:g} 0.25 {A_fino:.0f}'
                  f'\n  A media de u em ciclos inteiros da o mesmo u0, com oscilacao bem menor.')
    if u0 > 0.6 * a.umax:
        print(f'  ATENCAO: u0 = {u0:.0f} passa de 60 % de U_MAX ({0.6 * a.umax:.0f}, criterio do Caderno): pouca folga no'
              f'\n           PWM para o PRBS e para o controle em malha fechada. Suba o limite (UMAX 1200, ate 1400)'
              f'\n           antes das proximas etapas e confira a potencia por resistor (1/4 W) no Manual.'
              f'\n           O u0 em si nao muda com o limite, entao nao e preciso refazer este rele.')
    if u0 + du > a.umax:
        print('  ATENCAO: u0 + du passa de U_MAX. Reduza du ou aumente UMAX (ate 1400).')
    if du < 0.9 * 6.0 / Kp_est:
        print('  ATENCAO: du teve de ser reduzido por falta de folga no PWM. Com excursao abaixo de'
              '\n          ~5 °C a identificacao piora muito (Tp1 e Tz chegam a errar mais de 50 %).'
              '\n          Aumente a folga com UMAX 1200 e rode o rele de novo.')
    print(f'\nPRBS PROVISORIO (bit de 100 s e LFSR de 9 bits sao da planta de referencia; o comando')
    print(f'definitivo, com Tb e b desta planta, sai do ensaio de degrau: prj1_analise.py degrau):')
    print(f'  P {u0:.0f} {du:.0f} 100 9 31500')
    print(f'\nPara o ensaio de degrau (Medida 3):  u0 = {u0:.0f}   du = {du:.0f}\n')
    fig, ax = plt.subplots(2, 1, sharex=True, figsize=(9, 5))
    ax[0].plot(t, Tp, 'C3', lw=1); ax[0].axhline(a.PO, color='k', ls='--', lw=.8); ax[0].set_ylabel('Tp (°C)')
    ax[1].plot(t, u, 'C1', lw=1); ax[1].axhline(u0_rele, color='k', ls='--', lw=.8, label=f'media = {u0_rele:.0f}')
    ax[1].set_ylabel('u'); ax[1].set_xlabel('t (s)'); ax[1].legend()
    fig.suptitle('Rele em torno do PO: media de u = u do ponto de operacao')
    base = _base_saida(a, 'po', a.log, ('.png', '.json'))
    fig.tight_layout(); fig.savefig(base + '.png', dpi=250)
    nn = lambda v: None if not np.isfinite(v) else float(v)       # NaN -> null no JSON
    L.salva_json({'u0': nn(u0), 'Kp': nn(Kp_est), 'Ku': nn(Ku), 'periodo_s': nn(Tu), 'amplitude_C': nn(amp),
                  'ciclos': int(ciclos), 'A_rele': nn(A), 'U_MAX': nn(a.umax), 'PO': nn(a.PO),
                  'u_medio_rele': nn(u0_rele), 'Tp_medio': nn(y0), 'Ta_medio': nn(ta), 'du_sugerido': nn(du),
                  'janela_s': nn(t[-1] - t[0]), 'variacao_u0_pct': nn(var_u), 'estavel': bool(estavel),
                  'arquivo': os.path.basename(a.log)}, base + '.json')
    print(f'  salvo: {base}.json (constantes) e {base}.png (figura)')


# =============================================================================
# id: identificacao P2DZ
# =============================================================================
def cmd_id(a):
    d = L.carrega_log(a.log)
    eh_mat = a.log.lower().endswith('.mat')
    if not eh_mat and d['df'] is not None and 'modo' in d['df'].columns:
        sel = (d['df']['modo'] == 2).to_numpy()
        segs = _segmentos(sel)
        if not segs:
            sys.exit('Nenhuma linha em modo PRBS (modo=2) no arquivo.')
        i0, i1 = max(segs, key=lambda s: s[1] - s[0])          # maior trecho PRBS
        for k in ('t', 'u', 'y', 'ta', 'w'):
            d[k] = d[k][i0:i1]
    transit = a.transit if a.transit is not None else (2000 if eh_mat else 300)
    dt = np.median(np.diff(d['t']))
    lacunas = int(np.sum(np.diff(d['t']) > 1.5 * dt))
    if lacunas:
        print(f'ATENCAO: {lacunas} lacunas no tempo (linhas perdidas). O PC suspendeu?')
    n0 = int(round(transit / dt))
    u = d['u'][n0:]; y = d['y'][n0:]; ta = d['ta'][n0:]
    uf = L.media_movel_centrada(u, a.ma); yf = L.media_movel_centrada(y, a.ma)
    com_ta = bool(a.ta and np.all(np.isfinite(ta)))
    if com_ta:   # Ta descontada com ganho 1, como o prj1_g4.m e o bloco Processo Termico do Simulink
        taf = L.media_movel_centrada(ta, 301)        # (estimar o ganho de Ta foi descartado: variou de 0,05 a 1,26)
        yf = yf - (taf - taf.mean())
    uid = uf - uf.mean(); yid = yf - yf.mean()
    print(f'Dados: {len(u)} amostras de {dt:.2f} s apos descartar {transit} s; media movel centrada M={a.ma}'
          f'{"; deriva de Ta descontada (ganho 1)" if com_ta else ""}')

    parts = range(1, 20) if a.particao == 'auto' else [int(a.particao)]
    linhas = []; melhor = None
    for i in parts:
        Lid = int(np.ceil((100 - 5 * i) / 100 * len(uid)))
        m = L.identifica_p2dz(uid[:Lid], yid[:Lid], T=dt)
        fv, _ = L.valida_p2dz(m, uid[Lid - 1:], yid[Lid - 1:], T=dt)
        deg = L.degenerado(m)
        linhas.append((i, fv, m))
        print(f'  i={i:2d} (val {5*i:2d} %): fit val {fv:6.2f} %  Kp={m["Kp"]:.5f} Tz={m["Tz"]:7.1f} '
              f'Tp1={m["Tp1"]:7.1f} Tp2={m["Tp2"]:6.2f} Td={m["Td"]:5.2f}'
              + ('  <- degenerado (Tz, Tp1 > 2000 s), ignorado' if deg else ''))
        if not deg and (melhor is None or fv > melhor[1]):
            melhor = (i, fv, m, Lid)
    if melhor is None:
        sys.exit('Todas as particoes deram modelo degenerado (Tz e Tp1 > 2000 s): a deriva lenta domina.'
                 ' Confira o --transit e use --ta.')
    i, fv, m, Lid = melhor
    Am, Bm = L.modal(m)
    Ct = 0.0002; Ks = 1 / (Ct * m['Tp1'])
    fis = dict(Ct=Ct, Ka=Ks * 1 / 14.1657, Kw=Ks * 4 / 14.1657, Kt=Ks * 9.1657 / 14.1657)
    res = dict(Kp=m['Kp'], Tz=m['Tz'], Tp1=m['Tp1'], Tp2=m['Tp2'], Td=m['Td'], Am=Am, Bm=Bm,
               fit_id=m['fit'], fit_val=fv, particao=i, ma=a.ma, transit=transit, Ti=dt,
               u_medio=float(u.mean()), y_medio=float(y.mean()),
               Ta_medio=float(np.nanmean(ta)) if np.any(np.isfinite(ta)) else None,
               ta_descontada=com_ta, **fis)
    print(f'\nMelhor particao: i={i} ({5*i} % para validacao), fit de validacao {fv:.2f} %')
    print('  G(s) = Kp (Tz s + 1) e^(-Td s) / ((Tp1 s + 1)(Tp2 s + 1))')
    for k in ('Kp', 'Tz', 'Tp1', 'Tp2', 'Td', 'Am', 'Bm'):
        print(f'  {k:4s} = {res[k]:.6g}')
    Ts_sug = m['Td'] / 2
    print(f'  Ts sugerido = Td/2 = {Ts_sug:.2f} s')
    if not (3.0 <= Ts_sug <= 4.0):
        print(f'  AVISO: o roteiro da Ts [3-4 s] como faixa tipica (Td [3-8 s]). Com Td = {m["Td"]:.2f} s'
              '\n         a regra Ts = Td/2 sai dessa faixa. A regra do roteiro prevalece: use Td/2.'
              '\n         Justifique no relatorio e confira que Ts << Tp2.')
    faixa = dict(Kp=(0.05, 0.1), Tp1=(200, 400), Tp2=(20, 50), Td=(3, 8))
    for k, (lo, hi) in faixa.items():
        if not lo <= res[k] <= hi:
            print(f'  obs.: {k} fora da faixa tipica do roteiro [{lo}, {hi}]'
                  + (' (normal: a escala de u do firmware v2 e diferente da do professor)' if k == 'Kp' else ''))
    base = _base_saida(a, a.nome, a.log, ('.json', '.mat', '_validacao.png', '_particoes.png'))
    L.salva_json(res, base + '.json')
    import scipy.io as sio
    sio.savemat(base + '.mat', dict(Kp=m['Kp'], Tz=m['Tz'], Tp1=m['Tp1'], Tp2=m['Tp2'], Td=m['Td'],
                                    Am=Am, Bm=Bm, uid=uid, yid=yid, Ti=dt, Ta=res['Ta_medio'] or 28.0,
                                    um=d['u'], ym=d['y'], tm=np.arange(len(d['u'])) * dt, **fis))
    print(f'  salvo: {base}.json e {base}.mat')

    # figuras
    yh_id = L.valida_p2dz(m, uid[:Lid], yid[:Lid], T=dt)[1]
    _, yh_v = L.valida_p2dz(m, uid[Lid - 1:], yid[Lid - 1:], T=dt)
    tt = np.arange(len(uid)) * dt
    fig, ax = plt.subplots(2, 1, figsize=(10, 6), sharex=True)
    ax[0].plot(tt, yid + y.mean(), color='0.5', lw=.8, label=f'medido (MA {a.ma}{", deriva de Ta descontada" if com_ta else ""})')
    ax[0].plot(tt[:Lid], yh_id + y.mean(), 'C0', lw=1.2, label=f'modelo, identificacao ({m["fit"]:.1f} %)')
    ax[0].plot(tt[Lid - 1:], yh_v + y.mean(), 'C3', lw=1.2, label=f'modelo, validacao ({fv:.1f} %)')
    ax[0].axvline(tt[Lid - 1], color='k', ls=':', lw=1); ax[0].set_ylabel('Tp (°C)'); ax[0].legend(fontsize=8)
    ax[1].step(tt, u, 'C1', lw=.8, where='post'); ax[1].set_ylabel('u'); ax[1].set_xlabel('t (s) apos o transitorio')
    fig.suptitle(f'P2DZ: Kp={m["Kp"]:.4g}  Tz={m["Tz"]:.1f}  Tp1={m["Tp1"]:.1f}  Tp2={m["Tp2"]:.1f}  Td={m["Td"]:.2f}')
    fig.tight_layout(); fig.savefig(base + '_validacao.png')
    if len(linhas) > 1:
        fig, ax = plt.subplots(figsize=(7, 3.5))
        ax.plot([5 * x[0] for x in linhas], [x[1] for x in linhas], 'o-')
        ax.set_xlabel('% dos dados para validacao'); ax.set_ylabel('fit de validacao (%)')
        ax.set_title('Escolha da particao (como o laco for i=1:19 do Prj1CDig_m.m)')
        fig.tight_layout(); fig.savefig(base + '_particoes.png')
    print(f'  figuras: {base}_validacao.png' + (f' e {base}_particoes.png' if len(linhas) > 1 else ''))
    print(f'  para projetar o PI:  python prj1_analise.py pi {base}.json ...')


# =============================================================================
# pi: projeto continuo e discreto + simulacoes
# =============================================================================
def cmd_pi(a):
    m0 = L.carrega_json(a.modelo)
    m = {k: m0[k] for k in ('Kp', 'Tz', 'Tp1', 'Tp2', 'Td')}
    if a.Ta is None:                 # Ta medida durante o PRBS desta planta (gravada pelo comando id)
        if m0.get('Ta_medio') is None:
            sys.exit('O modelo nao traz Ta_medio (dado .mat sem Ta). Informe a temperatura ambiente com --Ta.')
        a.Ta = float(m0['Ta_medio'])
        print(f'Ta = {a.Ta:.2f} °C (media medida no ensaio PRBS; use --Ta para outro valor)')
    if a.Wc is None or a.Wtri is None:
        print('AVISO: --Wc/--Wtri nao informados; usando -20/-20 °C, o perfil do Prj1CDig.slx. Depois da'
              '\n       Medida 2 (autoridade do cooler) rode de novo com --Wc <queda medida>.')
        a.Wc = -20.0 if a.Wc is None else a.Wc
        a.Wtri = -20.0 if a.Wtri is None else a.Wtri
    Ts = round(m['Td'] / 2, 2) if a.Ts == 'auto' else float(a.Ts)
    md = dict(m)
    if a.ma > 1:     # media movel causal na realimentacao = atraso extra de (M-1)/2 amostras
        md['Td'] = m['Td'] + (a.ma - 1) / 2 * Ts
        print(f'Media movel causal de {a.ma} amostras: projeto com Td efetivo = {md["Td"]:.2f} s')
    zeta, wn, sd = L.polos_desejados(a.Mp, a.tp)
    print(f'\nEspecificacoes: Mp={a.Mp} %, tp={a.tp} s -> zeta={zeta:.4f}, wn={wn:.4f} rad/s, '
          f's_d = {sd.real:.4f} +- j{sd.imag:.4f}')

    # ---- continuo ----
    zc0, Kc0 = L.pi_continuo_lgr(md, sd)
    t, y, u = L.degrau_malha_fechada(md, L.pi_cont_para_paralelo(zc0, Kc0), 300, dt=0.05)
    Mp0, tp0 = L.mede_degrau(t, y)
    zc, Kc = L.ajusta_pi(md, a.Mp, a.tp, zc0, Kc0)
    cc = L.pi_cont_para_paralelo(zc, Kc)
    t, yc, uc_ = L.degrau_malha_fechada(md, cc, 300, dt=0.05)
    Mpc, tpc = L.mede_degrau(t, yc)
    print('\nPI CONTINUO  C(s) = Kc (s + zc)/s = KP + KI/s')
    print(f'  LGR (condicao de angulo):  zc={zc0:.5f} (Ti={1/zc0:.1f} s)  Kc={Kc0:.3f}  -> Mp={Mp0:.1f} %, tp={tp0:.1f} s')
    print(f'  ajustado (Mp e tp no alvo): zc={zc:.5f} (Ti={1/zc:.1f} s)  Kc={Kc:.3f}  -> Mp={Mpc:.1f} %, tp={tpc:.1f} s')
    print(f'  KP = {cc["KP"]:.4f}   KI = {cc["KI"]:.5f}   (u0+ no degrau de 1 °C = {uc_[0]:.1f})')

    # ---- discreto ----
    zd0, Kd0 = L.pi_discreto_lgr(md, sd, Ts)
    t, y, u = L.degrau_malha_fechada(md, L.pi_disc_para_paralelo(zd0, Kd0, Ts), 300, dt=0.05, discreto=True, Ts=Ts)
    Mpd0, tpd0 = L.mede_degrau(t, y)
    zd, Kd = L.ajusta_pi(md, a.Mp, a.tp, zd0, Kd0, discreto=True, Ts=Ts)
    cd = L.pi_disc_para_paralelo(zd, Kd, Ts)
    t, yd, ud = L.degrau_malha_fechada(md, cd, 300, dt=0.05, discreto=True, Ts=Ts)
    Mpd, tpd = L.mede_degrau(t, yd)
    print(f'\nPI DISCRETO (ZOH, Ts = {Ts} s)  C(z) = Kc (z - zc)/(z - 1) = KPd + KId*Ts*z/(z-1)')
    print(f'  z desejado = e^(s_d Ts) = {np.exp(sd*Ts).real:.4f} +- j{np.exp(sd*Ts).imag:.4f}')
    print(f'  LGR:       zc={zd0:.5f}  Kc={Kd0:.3f}  -> Mp={Mpd0:.1f} %, tp={tpd0:.1f} s')
    print(f'  ajustado:  zc={zd:.5f}  Kc={Kd:.3f}  -> Mp={Mpd:.1f} %, tp={tpd:.1f} s')
    print(f'  KPd = {cd["KP"]:.4f}   KId = {cd["KI"]:.5f} 1/s   (KId*Ts = {cd["KI"]*Ts:.4f})')
    print(f'  Lei de controle: e[k]=r-y[k]; I[k]=I[k-1]+{cd["KI"]*Ts:.4f}*e[k]; u[k]=sat({cd["KP"]:.4f}*e[k]+I[k])')

    # ---- autoridade do atuador: u necessario no pior caso do ensaio ----
    W_pior = a.Wc + min(0.0, -0.96 * a.Wtri)      # triangulo do slx vai de 0 a -0.96: com Wtri < 0 ele so alivia
    u_pior = (a.PO + 5 - a.Ta - W_pior) / m['Kp']
    u_PO = (a.PO - a.Ta) / m['Kp']
    print(f'\nDegrau maximo sem saturar a partir do PO (u_PO ~ {u_PO:.0f}): '
          f'+{(a.sat - u_PO) / cd["KP"]:.1f} °C / -{u_PO / cd["KP"]:.1f} °C  '
          f'-> use um degrau menor que isso para medir Mp e tp no ensaio real')
    print(f'Autoridade: em r = PO+5 com W = {W_pior:.1f} °C o regime pede u = {u_pior:.0f} '
          f'({100*u_pior/a.sat:.0f} % de Sat = {a.sat:g})')
    if u_pior > 0.9 * a.sat:
        Wmax = 0.9 * a.sat * m['Kp'] - (a.PO + 5 - a.Ta)
        print(f'  ATENCAO: sem folga. Use perturbacao total de no maximo {max(Wmax, 0):.1f} °C '
              f'ou aumente Sat/UMAX. Com Sat insuficiente o PI perde o seguimento (ISE explode).')

    # ---- ensaio completo (replica do Prj1CDig.slx), partindo do PO ----
    sims = {}
    for nome, ctrl, disc in (('continuo', cc, False), ('discreto', cd, True)):
        for aw in (True, False):
            r = L.simula_ensaio(md, ctrl, a.PO, Ta=a.Ta, Sat=a.sat, antiwindup=aw, discreto=disc, Ts=Ts,
                                W_c=a.Wc, W_tri=a.Wtri, M_ma=a.ma)
            sims[(nome, aw)] = r
            st = r['t'] < 400
            Mp_e, tp_e = L.mede_degrau(r['t'][st], r['y'][st], yfinal=r['r'][0], y0=a.PO)
            sat = np.mean((r['u'] > a.sat) | (r['u'] < 0)) * 100
            print(f'  ensaio simulado {nome:8s} AW={"sim" if aw else "nao"}: ISE(2100-3000)={r["ISE"]:8.1f}  '
                  f'Mp 1o degrau={Mp_e:5.1f} %  tp={tp_e:5.1f} s  tempo saturado={sat:4.1f} %')

    res = dict(modelo=m, Ts=Ts, ts_ms=int(round(Ts * 1000)), Mp=a.Mp, tp=a.tp, zeta=zeta, wn=wn,
               continuo=dict(zc_lgr=zc0, Kc_lgr=Kc0, zc=zc, Kc=Kc, **cc, Mp=Mpc, tp=tpc),
               discreto=dict(zc_lgr=zd0, Kc_lgr=Kd0, zc=zd, Kc=Kd, **cd, Mp=Mpd, tp=tpd),
               ISE={f'{k[0]}_AW{int(k[1])}': v['ISE'] for k, v in sims.items()}, ma=a.ma, sat=a.sat)
    base = _base_saida(a, 'pi', a.modelo, ('.json', '_degraus.png', '_ensaio_simulado.png', '_lgr.png'))
    L.salva_json(res, base + '.json')
    print(f'\n  ganhos salvos em {base}.json (figuras: {base}_degraus.png, _ensaio_simulado.png, _lgr.png)')
    print('\nComandos para o firmware (copie no logger):')
    print(f'  TS {res["ts_ms"]}\n  K {cd["KP"]:.4f} {cd["KI"]:.5f}\n  MA {a.ma}\n  AW 1\n  R {a.PO:g}')
    print('  E {:g} -5 800 <wc> <wtri>   (amplitude -5: comeca em PO-5, como o Prj1CDig.slx; wc em contagens'
          ' do cooler; wtri NEGATIVO reproduz o slx: o cooler desacelera no triangulo)'.format(a.PO))
    print('\nPara o MATLAB:  KP={:.4f}; KI={:.5f};  % continuo   |   KPd={:.4f}; KId={:.5f}; Ts={};'
          .format(cc['KP'], cc['KI'], cd['KP'], cd['KI'], Ts))

    # ---- figuras ----
    fig, ax = plt.subplots(1, 3, figsize=(12, 3.6))
    tt = np.arange(len(yc)) * 0.05
    ax[0].plot(tt, yc, 'C0', label=f'continuo  Mp={Mpc:.0f}% tp={tpc:.0f}s')
    ax[0].plot(tt, yd, 'C3', label=f'discreto  Mp={Mpd:.0f}% tp={tpd:.0f}s')
    ax[0].axhline(1 + a.Mp / 100, color='k', ls=':', lw=.8); ax[0].axvline(a.tp, color='k', ls=':', lw=.8)
    ax[0].set_title('Degrau de referencia (y/r)'); ax[0].legend(fontsize=7); ax[0].set_xlim(0, 200)
    # perturbacao: degrau de -1 °C equivalente em W
    for ctrl, disc, cor in ((cc, False, 'C0'), (cd, True, 'C3')):
        p = L.PlantaP2DZ(md, 0.05); I = 0; yk = 0; uk = 0; ys = []
        nts = int(round(Ts / 0.05)) if disc else 1
        for k in range(int(400 / 0.05)):
            if k % nts == 0:
                e = -yk; I += ctrl['KI'] * (Ts if disc else 0.05) * e; uk = ctrl['KP'] * e + I
            yk = p.passo(-1.0 + md['Kp'] * uk); ys.append(yk)
        ax[1].plot(np.arange(len(ys)) * 0.05, ys, cor)
    ax[1].set_title('Degrau de perturbacao W = -1 °C'); ax[1].set_xlabel('t (s)')
    ax[2].plot(tt, uc_, 'C0'); ax[2].step(tt, ud, 'C3', where='post')
    ax[2].set_title('Atuacao u/r (por °C de degrau)'); ax[2].set_xlim(0, 200)
    fig.tight_layout(); fig.savefig(base + '_degraus.png')

    fig, axs = plt.subplots(3, 2, figsize=(12, 8), sharex=True)
    for j, nome in enumerate(('continuo', 'discreto')):
        for aw, cor in ((False, 'C1'), (True, 'C0')):
            r = sims[(nome, aw)]
            rot = f'AW {"on" if aw else "off"} (ISE {r["ISE"]:.0f})'
            axs[0, j].plot(r['t'], r['y'], cor, lw=1, label=rot)
            axs[1, j].plot(r['t'], r['u'], cor, lw=.8, alpha=.5)
            axs[1, j].plot(r['t'], r['us'], cor, lw=1)
        axs[0, j].plot(r['t'], r['r'], 'k--', lw=.8); axs[0, j].legend(fontsize=7)
        axs[0, j].set_title(f'PI {nome}: ensaio do Prj1CDig.slx partindo do PO')
        axs[1, j].axhline(a.sat, color='k', ls=':', lw=.8); axs[1, j].axhline(0, color='k', ls=':', lw=.8)
        axs[1, j].set_ylim(-0.3 * a.sat, 1.5 * a.sat)
        axs[2, j].plot(r['t'], r['W'], 'C2'); axs[2, j].set_xlabel('t (s)')
    axs[0, 0].set_ylabel('y, r (°C)'); axs[1, 0].set_ylabel('U (claro) e Us'); axs[2, 0].set_ylabel('W (°C eq.)')
    fig.tight_layout(); fig.savefig(base + '_ensaio_simulado.png')

    # LGR (continuo com Pade de 4a ordem; discreto exato)
    try:
        import control as ct
        num, den, Td = L.tf_continua(md)
        npd, dpd = ct.pade(Td, 4)
        G = ct.tf(num, den) * ct.tf(npd, dpd)
        Cn = ct.tf([1, zc], [1, 0])
        b0, b1, aa = L.zoh_atraso(md['Tp1'], md['Tp2'], md['Td'], Ts)
        nz = md['Kp'] * (b0 + md['Tz'] * b1)
        Gz = ct.tf(nz, aa, Ts)
        Cz = ct.tf([1, -zd], [1, -1], Ts)
        fig, ax = plt.subplots(1, 2, figsize=(11, 4.5))
        kk = np.r_[np.linspace(0, 3 * Kc, 600)]
        rl = ct.root_locus_map(G * Cn, kk)
        ax[0].plot(rl.loci.real, rl.loci.imag, 'C0', lw=.8)
        polos = ct.poles(ct.feedback(Kc * Cn * G))
        ax[0].plot(polos.real, polos.imag, 'r^', ms=6, label='polos em malha fechada (Kc)')
        ax[0].plot([sd.real] * 2, [sd.imag, -sd.imag], 'kx', ms=9, label='polos desejados')
        ax[0].set_xlim(-0.25, 0.05); ax[0].set_ylim(-0.2, 0.2); ax[0].legend(fontsize=7)
        ax[0].set_title(f'LGR continuo (atraso por Pade 4): zero do PI em s=-{zc:.4f}')
        kk = np.r_[np.linspace(0, 3 * Kd, 600)]
        rl = ct.root_locus_map(Gz * Cz, kk)
        ax[1].plot(rl.loci.real, rl.loci.imag, 'C3', lw=.8)
        polos = ct.poles(ct.feedback(Kd * Cz * Gz))
        zdd = np.exp(sd * Ts)
        ax[1].plot(polos.real, polos.imag, 'r^', ms=6); ax[1].plot([zdd.real] * 2, [zdd.imag, -zdd.imag], 'kx', ms=9)
        th = np.linspace(0, 2 * np.pi, 300); ax[1].plot(np.cos(th), np.sin(th), 'k:', lw=.6)
        ax[1].set_xlim(0.4, 1.1); ax[1].set_ylim(-0.4, 0.4); ax[1].set_aspect('equal')
        ax[1].set_title(f'LGR discreto (ZOH, Ts={Ts} s): zero do PI em z={zd:.4f}')
        fig.tight_layout(); fig.savefig(base + '_lgr.png')
    except Exception as e:  # python-control ausente ou versao antiga
        print('(figura do LGR nao gerada:', e, ')')


# =============================================================================
# mf: analise do ensaio em malha fechada
# =============================================================================
def _degraus_R(df, umax):
    """Degraus pequenos dados com o comando R (modo PI): verificacao de Mp e tp sem saturar."""
    pis = [s for s in _segmentos((df['modo'] == 3).to_numpy()) if s[1] - s[0] > 20]
    for (i0, i1) in pis:
        s = df.iloc[i0:i1]; t = s['t_s'].to_numpy(); r_ = s['r'].to_numpy(); y_ = s['Tp'].to_numpy()
        u_ = s['u'].to_numpy()
        for it in np.flatnonzero(np.diff(r_) != 0) + 1:
            fim = it + np.searchsorted(t[it:] - t[it], 240)
            Mp_j, tp_j = L.mede_degrau(t[it:fim] - t[it], y_[it:fim], yfinal=r_[it], y0=r_[it - 1])
            satu = np.any((u_[it:fim] >= umax - 0.5) | (u_[it:fim] <= 0.5))
            print(f'Degrau pequeno (R) de {r_[it-1]:.1f} para {r_[it]:.1f} °C em t={t[it]:.0f} s: '
                  f'Mp={Mp_j:.1f} %  tp={tp_j:.1f} s{"  (SATUROU: diminua o degrau)" if satu else ""}')


def cmd_mf(a):
    df = _df(a.log)
    segs = [s for s in _segmentos((df['modo'] == 4).to_numpy()) if s[1] - s[0] > 50]
    if not segs:                     # sessao so com R (verificacao de Mp e tp antes dos ensaios)
        print('Nenhum ENSAIO (modo=4) no arquivo; analisando so os degraus dados com R.')
        _degraus_R(df, a.umax)
        return
    m = pi = None
    f_modelo = a.modelo or _mais_recente(a.saida, 'modelo_*.json')     # sem argumento: o mais recente
    f_ganhos = a.ganhos or _mais_recente(a.saida, 'pi_*.json')
    if f_modelo and os.path.exists(f_modelo):
        m0 = L.carrega_json(f_modelo); m = {k: m0[k] for k in ('Kp', 'Tz', 'Tp1', 'Tp2', 'Td')}
        print(f'Modelo usado na comparacao: {f_modelo}')
    if f_ganhos and os.path.exists(f_ganhos):
        pi = L.carrega_json(f_ganhos)
        print(f'Ganhos do PI usados na comparacao: {f_ganhos}')
    if m is None or pi is None:
        print('(sem modelo/ganhos: o ensaio sera analisado sem a curva simulada)')
    resumo = []
    fig, axs = plt.subplots(3, 1, figsize=(12, 9.5), sharex=True, gridspec_kw=dict(height_ratios=[3, 2.2, 1.3]))
    for k, (i0, i1) in enumerate(segs):
        s = df.iloc[i0:i1]
        te = s['te'].to_numpy(); r = s['r'].to_numpy(); y = s['Tp'].to_numpy(); u = s['u'].to_numpy()
        uc = s['uc'].to_numpy(); w = s['w'].to_numpy(); ta = s['Ta'].to_numpy(); aw = int(round(s['aw'].mean()))
        PO = float((r.max() + r.min()) / 2); dt = float(np.median(np.diff(te)))
        # degraus de referencia
        trocas = [0] + list(np.flatnonzero(np.diff(r) != 0) + 1)
        degs = []
        for j, it in enumerate(trocas):
            fim = trocas[j + 1] if j + 1 < len(trocas) else len(r)
            y0 = PO if it == 0 else y[it - 1]
            r_ant = PO if it == 0 else r[it - 1]
            amp = r[it] - r_ant
            if abs(amp) < 1e-6 or fim - it < 10:
                continue
            Mp_j, tp_j = L.mede_degrau(te[it:fim] - te[it], y[it:fim], yfinal=r[it], y0=r_ant)
            degs.append(dict(t=te[it], amp=amp, Mp=Mp_j, tp=tp_j, cooler=bool(w[it] > 0)))
        jan = (te >= 2100) & (te < 3000)
        # integra pelo te real: o firmware imprime te com 1 decimal (passos de 0,8 e 0,9 s para Ts = 0,83 s),
        # entao soma*mediana(dt) subestimaria o ISE em ~4 %
        ISE = float(np.trapezoid((r[jan] - y[jan]) ** 2, te[jan])) if jan.sum() > 1 else np.nan
        sat = float(np.mean((u >= a.umax - 0.5) | (u <= 0.5)) * 100)
        # perturbacao equivalente do cooler (mesma referencia, antes e depois de ligar)
        Weq = np.nan
        if m is not None and te[-1] > 1200:
            j0 = (te >= 950) & (te < 1000); j1 = (te >= 1150) & (te < 1200)     # r = 55 C nos dois trechos
            Weq = -m['Kp'] * (np.mean(u[j1]) - np.mean(u[j0])) - (np.mean(ta[j1]) - np.mean(ta[j0]))
        resumo.append(dict(ensaio=k + 1, aw=aw, ISE=ISE, sat=sat, Weq=Weq, degraus=degs, Ta=float(np.mean(ta))))
        print(f'\nEnsaio {k+1}: anti-windup {"LIGADO" if aw else "DESLIGADO"}  ({te[-1]:.0f} s)')
        for g in degs:
            print(f'  degrau em t={g["t"]:6.0f} s de {g["amp"]:+.0f} °C: Mp={g["Mp"]:5.1f} %  tp={g["tp"]:5.1f} s'
                  f'{"  (cooler ligado)" if g["cooler"] else ""}')
        print(f'  ISE(2100-3000) = {ISE:.1f}   tempo saturado = {sat:.1f} %   Ta media = {np.mean(ta):.2f} °C')
        if np.isfinite(Weq):
            print(f'  perturbacao equivalente do cooler em r = {r[(te >= 1000) & (te < 1200)][0]:.0f} °C '
                  f'(te de 950 a 1200 s, -Kp*Delta u - Delta Ta): W ~ {Weq:.1f} °C')
        cor = 'C0' if aw else 'C1'
        axs[0].plot(te, y, cor, lw=1.8, label=f'ensaio {k+1}: anti-windup {"ligado" if aw else "desligado"} (ISE {ISE:.0f})')
        axs[1].plot(te, uc, cor, lw=1.2, alpha=.45, label=f'uc (antes da saturação), AW {"ligado" if aw else "desligado"}' if k else None); axs[1].plot(te, u, cor, lw=1.8)
        axs[2].plot(te, w, cor, lw=1.8)
        if m is not None and pi is not None:
            Wc = Weq if np.isfinite(Weq) else -10.0
            wc = np.median(w[(te > 1100) & (te < 1800)]) if te[-1] > 1800 else 1
            Wtri = 0.0
            if te[-1] > 1800:          # w = wc + wtri*tri01 no firmware; W ~ Wc*w/wc (cooler ~linear)
                wv = w[(te >= 1800) & (te < 3000)]          # e W = Wc + Wtri*tri, tri de 0 a -0.96 no slx
                ext = wv.min() if wv.min() < wc - 0.5 else wv.max()
                Wtri = -Wc * (ext - wc) / (0.96 * max(wc, 1))
            sim = L.simula_ensaio(m, dict(KP=pi['discreto']['KP'], KI=pi['discreto']['KI']), PO, Ta=float(np.mean(ta)),
                                  Sat=a.umax, antiwindup=bool(aw), discreto=True, Ts=pi['Ts'],
                                  Tsim=min(te[-1], 3600), W_c=Wc, W_tri=Wtri, M_ma=pi.get('ma', 1),
                                  amp_r=float(PO - r[0]))   # mesma fase do ensaio: E 60 -5 ... comeca em 55
            if r[0] > PO:
                print('  ATENCAO: este ensaio comeca em PO + amp; o Prj1CDig.slx comeca em PO - amp '
                      '(use E <PO> <-amp> ... para a mesma fase do Simulink)')
            axs[0].plot(sim['t'], sim['y'], cor, ls='--', lw=1.5, alpha=.9, label=f'simulado, anti-windup {"ligado" if aw else "desligado"}')
    _degraus_R(df, a.umax)
    axs[0].plot(te, r, 'k:', lw=1.4, label='referência r')
    axs[0].set_ylabel('Tp (°C)', fontsize=13)
    axs[0].legend(fontsize=11.5, ncol=3, loc='lower center', bbox_to_anchor=(0.5, 1.0), frameon=False, handlelength=2.6)
    axs[1].axhline(a.umax, color='k', ls=':', lw=1.4); axs[1].set_ylabel('u (forte) e uc (claro)', fontsize=13)
    axs[1].text(60, a.umax + 25, 'saturação (1024)', fontsize=11)
    axs[1].set_ylim(-0.4 * a.umax, 1.6 * a.umax)
    axs[2].set_ylabel('w (cooler)', fontsize=13); axs[2].set_xlabel('te (s)', fontsize=13)
    for ax in axs: ax.tick_params(labelsize=12)
    for ax in axs:
        for x in (1000, 1800, 2100, 3000):
            ax.axvline(x, color='0.55', lw=1.0)
    fig.suptitle('Ensaio em malha fechada: PI discreto com e sem anti-windup', fontsize=15, y=0.995)
    base = _base_saida(a, 'mf', a.log, ('.png', '.json'))
    fig.tight_layout(); fig.savefig(base + '.png', dpi=250)
    L.salva_json(resumo, base + '.json')
    print(f'\n  salvo: {base}.png e {base}.json')


# =============================================================================
# cooler: calibracao da perturbacao em malha fechada (PI regulando, comandos R e W)
# =============================================================================
def cmd_cooler(a):
    """Para cada patamar de (r, w) em modo PI, o u de regime (ultimos 3 min). Com o PI segurando r, o
    aumento de u que o cooler provoca mede a perturbacao: W = -Kp*(u com cooler - u sem cooler).
    Medido no r em que o ensaio e mais exigente (PO+5), ja inclui o cooler ser mais forte quanto
    mais quente a planta."""
    df = _df(a.log)
    f_modelo = a.modelo or _mais_recente(a.saida, 'modelo_*.json')
    if not f_modelo:
        sys.exit('Nenhum modelo_*.json em resultados/: informe --modelo.')
    Kp = L.carrega_json(f_modelo)['Kp']
    print(f'Kp = {Kp:.5f} (de {f_modelo})')
    s = df[df['modo'] == 3]
    if s.empty:
        sys.exit('Nenhuma linha em modo PI (modo=3): a calibracao usa R <r> e W <w> com o PI ligado.')
    chave = s['r'].round(2).astype(str) + '|' + s['w'].round().astype(int).astype(str)
    grupo = ((chave != chave.shift()) | (s.index.to_series().diff() != 1)).cumsum()
    pats = []
    for _, p in s.groupby(grupo):
        if p['t_s'].iloc[-1] - p['t_s'].iloc[0] < a.minimo * 60:
            continue
        fim = p[p['t_s'] > p['t_s'].iloc[-1] - 180]
        pats.append(dict(t=float(p['t_s'].iloc[0]), r=float(p['r'].iloc[0]), w=int(round(p['w'].iloc[0])),
                         dur=(p['t_s'].iloc[-1] - p['t_s'].iloc[0]) / 60, u=float(fim['u'].mean()),
                         Tp=float(fim['Tp'].mean()), Ta=float(fim['Ta'].mean()),
                         incl=float(np.polyfit(fim['t_s'], fim['Tp'], 1)[0] * 60)))
    if not pats:
        sys.exit(f'Nenhum patamar de (r, w) com mais de {a.minimo:g} min em modo PI.')
    print(f'\n{"r":>5} {"w":>5} {"min":>5} {"Tp":>7} {"Ta":>6} {"u regime":>9} {"% Sat":>6} {"incl C/min":>10}')
    for p in pats:
        aviso = '  <- ainda nao estabilizou' if abs(p['incl']) > 0.05 else ''
        aviso += '  <- SATURADO' if p['u'] >= 0.98 * a.umax else ''
        print(f'{p["r"]:5.1f} {p["w"]:5d} {p["dur"]:5.1f} {p["Tp"]:7.2f} {p["Ta"]:6.2f} {p["u"]:9.0f} '
              f'{100 * p["u"] / a.umax:6.1f} {p["incl"]:+10.3f}{aviso}')
    print('\nPerturbacao equivalente (patamar com cooler contra o patamar sem cooler mais proximo, no mesmo r):')
    achou = False
    for p in pats:
        if p['w'] == 0:
            continue
        bases = [b for b in pats if b['w'] == 0 and abs(b['r'] - p['r']) < 0.01]
        if not bases:
            print(f'  r={p["r"]:.1f} w={p["w"]}: falta um patamar com W 0 no mesmo r para comparar')
            continue
        b = min(bases, key=lambda b: abs(b['t'] - p['t']))
        achou = True
        # Tp = Ta + Kp*u + W (mesma estrutura do Simulink); com Tp parado em r: W = -Kp*du - dTa
        dTa = p['Ta'] - b['Ta']
        print(f'  r={p["r"]:.1f} w={p["w"]:4d}: u {b["u"]:.0f} -> {p["u"]:.0f}  =>  W = {-Kp * (p["u"] - b["u"]) - dTa:6.1f} °C'
              f'   (Ta mudou {dTa:+.2f} °C entre os patamares, ja descontado; sem descontar: '
              f'{-Kp * (p["u"] - b["u"]):.1f} °C)')
    if not achou:
        return
    r_alto = max(p['r'] for p in pats if p['w'] > 0)
    base = [p for p in pats if p['w'] == 0 and abs(p['r'] - r_alto) < 0.01]
    pts = sorted([(0, base[-1]['u'])] + [(p['w'], p['u']) for p in pats if p['w'] > 0 and abs(p['r'] - r_alto) < 0.01])
    ws, us = np.array(pts, float).T
    alvo = a.alvo * a.umax
    print(f'\nEm r = {r_alto:.1f} °C, alvo de u em regime <= {alvo:.0f} ({100 * a.alvo:.0f} % de Sat):')
    if us.max() <= alvo:
        wc = int(ws.max())
        print(f'  w = {wc} ja cabe ({us.max():.0f}). Use wc = {wc}.')
    elif np.all(np.diff(us) > 0):
        wc = int(np.floor(np.interp(alvo, us, ws)))
        print(f'  interpolando entre os patamares medidos: wc ~ {wc}. Confira com W {wc} antes do ensaio.')
    else:
        wc = None
        print('  u nao cresce com w nos patamares medidos (algum nao estabilizou?): escolha wc pela tabela.')
    if wc:
        print(f'  Ensaio:  E 60 -5 800 {wc} {-(wc - 20)}   (comeca em 55 C e w vai de {wc} a ~20 no triangulo,'
              ' como o slx)')


# =============================================================================
# degrau: pre-modelo rapido e projeto do PRBS sob medida para a SUA planta
# =============================================================================
def cmd_degrau(a):
    """Le o log de um par de degraus em u (modo manual) e devolve um modelo
    aproximado + o comando P do PRBS dimensionado para esta planta."""
    d = L.carrega_log(a.log)
    t, u, y, ta, w = d['t'], d['u'], d['y'], d['ta'], d['w']
    modo = d['df']['modo'].to_numpy() if d['df'] is not None and 'modo' in d['df'].columns else None
    t0 = a.t0
    if t0 is None and modo is not None and np.any(modo != 0):
        k = np.flatnonzero(modo != 0)[-1] + 1          # 1a linha depois do ultimo rele/PRBS/PI
        if k >= len(t):
            sys.exit('O log termina fora do modo manual: o ensaio de degrau (comandos U) ainda nao comecou.')
        t0 = float(t[k])
        print(f't0 automatico = {t0:.0f} s (primeira linha manual depois do rele); use --t0 para outro valor')
    sel = np.ones(len(t), bool)
    if t0 is not None:
        sel &= t >= t0
    if a.t1 is not None:
        sel &= t <= a.t1
    sel &= y > 5.0                                      # LM35 sem alimentacao (12 V desligado) le ~0 C
    if modo is not None and np.any(modo[sel] != 0):
        sys.exit('O trecho escolhido tem linhas fora do modo manual (rele, PRBS ou PI). Ajuste --t0/--t1.')
    t, u, y, ta, w = t[sel], u[sel], y[sel], ta[sel], w[sel]
    if np.any(w > 0):
        print('ATENCAO: o cooler esteve ligado (w > 0) neste trecho e contamina o pre-modelo.'
              '\n         Use --t1 <s> para cortar antes do primeiro W (Medida 2, cooler).')
    dt = float(np.median(np.diff(t)))
    if np.ptp(u) < 1:
        sys.exit('Nenhum degrau em u neste trecho do log. Use --t0 para pular o aquecimento.')
    M = max(1, int(round(a.ma)))
    uf = L.media_movel_centrada(u, M)
    yf = L.media_movel_centrada(y, M)
    if a.ta:
        taf = L.media_movel_centrada(ta, 301)
        yf = yf - (taf - np.nanmean(taf))

    # ganho estatico bruto: media de y nos 2 patamares de u
    niveis = np.unique(np.round(u))
    alto, baixo = niveis.max(), niveis.min()
    def patamar(nivel):
        mk = np.abs(u - nivel) < 1
        seg = max(_segmentos(mk), key=lambda s: s[1] - s[0])
        i0, i1 = seg
        i0 = i1 - max(1, int(0.25 * (i1 - i0)))      # ultimo quarto do patamar
        return float(np.mean(yf[i0:i1])), (i1 - seg[0]) * dt
    yA, durA = patamar(alto)
    yB, durB = patamar(baixo)
    Kp_est = (yA - yB) / (alto - baixo)

    m = L.identifica_p2dz(uf - uf.mean(), yf - yf.mean(), T=dt)
    yhat = L.simula_p2dz(uf - uf.mean(), **{k: m[k] for k in ('Kp', 'Tz', 'Tp1', 'Tp2', 'Td')}, T=dt)
    fit = L.fit_percent(yf - yf.mean(), yhat)

    print(f'\nDegraus de u: {baixo:.0f} -> {alto:.0f} (patamares de {durB:.0f} s e {durA:.0f} s), dt = {dt:.2f} s')
    print(f'  ganho estatico pelos patamares  Kp = {Kp_est:.5f} °C por contagem')
    print(f'\nPre-modelo P2DZ (so para dimensionar o PRBS, fit {fit:.1f} %):')
    for k in ('Kp', 'Tz', 'Tp1', 'Tp2', 'Td'):
        print(f'  {k:4s} = {m[k]:.5g}')
    if durA < 3 * m['Tp1'] or durB < 3 * m['Tp1']:
        print(f'  AVISO: os patamares tem menos de 3*Tp1 = {3*m["Tp1"]:.0f} s. Tp1 e Tz ficam pouco'
              '\n         confiaveis aqui; o PRBS longo e que vai medi-los direito.')

    # ---- linearidade: o modelo P2DZ so vale se o ganho for o mesmo subindo e descendo ----
    meio = [n for n in niveis if baixo + 1 < n < alto - 1]
    if meio:
        nm = float(max(meio, key=lambda n: np.sum(np.abs(u - n) < 1)))
        yM, durM = patamar(nm)
        Kp_sobe = (yA - yM) / (alto - nm)
        Kp_desce = (yM - yB) / (nm - baixo)
        assim = abs(Kp_sobe - Kp_desce) / Kp_est * 100
        print(f'\nLinearidade em torno do PO (patamar intermediario u = {nm:.0f}):')
        print(f'  Kp subindo  = {Kp_sobe:.5f}   Kp descendo = {Kp_desce:.5f}   assimetria = {assim:.1f} %')
        if assim > 15:
            print('  AVISO: mais de 15 % de assimetria. A excursao escolhida sai da regiao linear.'
                  '\n         Reduza o swing (--swing 4) ou revise se o cooler/ambiente mudou entre os patamares.')
        else:
            print('  OK: o modelo linear P2DZ vale nessa excursao.')

    # ---- projeto do PRBS ----
    Kp_use = Kp_est if Kp_est > 0 else m['Kp']
    du = a.swing / Kp_use
    u0 = float(a.u0) if a.u0 is not None else (alto + baixo) / 2
    teto = 0.95 * (a.umax - u0)
    piso = 0.95 * u0
    du_lim = min(du, teto, piso)
    Tb = min(2.5 * m['Tp2'], m['Tp1'] / 3.0)        # excita o polo rapido sem perder o lento
    Tb = max(Tb, 5 * m['Td'], 20.0)
    Tb = float(round(Tb / 10.0) * 10)
    dur = float(a.horas * 3600)
    b = 5
    while b < 10 and (2 ** b - 1) * Tb < dur:
        b += 1
    print(f'\nPRBS dimensionado para esta planta:')
    print(f'  bit  Tb = {Tb:.0f} s        (2.5*Tp2 = {2.5*m["Tp2"]:.0f} s, Tp1/3 = {m["Tp1"]/3:.0f} s, 5*Td = {5*m["Td"]:.0f} s)')
    print(f'  LFSR b  = {b}            (periodo {2**b-1} bits = {(2**b-1)*Tb/3600:.1f} h)')
    print(f'  duracao = {dur/3600:.2f} h = {dur:.0f} s  ({dur/Tb:.0f} bits, {dur/m["Tp1"]:.0f} x Tp1)')
    print(f'  u0      = {u0:.0f}   du = {du_lim:.0f}   -> excursao prevista ~ +-{Kp_use*du_lim:.1f} °C')
    if du_lim < 0.9 * du:
        print(f'  ATENCAO: du cortado por falta de folga no PWM (queria {du:.0f}). Excursao pequena'
              '\n           degrada muito a identificacao: use UMAX 1200 e refaca o rele.')
    if u0 + du_lim > a.umax:
        print('  ATENCAO: u0 + du passa de U_MAX.')
    Tmax = a.PO + Kp_use * du_lim
    print(f'  Tp maxima prevista no PRBS ~ {Tmax:.1f} °C   (corte do firmware: {a.corte:.0f} °C)')
    if Tmax > a.corte - 4:
        print('  PERIGO: a excursao chega perto do T_CORTE. Se o corte disparar, o firmware volta a'
              '\n          MANUAL e voce perde o ensaio inteiro sem aviso. Reduza o swing ou suba'
              '\n          o T_CORTE no firmware antes de rodar as 8 h.')
    print(f'\n  P {u0:.0f} {du_lim:.0f} {Tb:.0f} {b} {dur:.0f}\n')

    fig, ax = plt.subplots(2, 1, sharex=True, figsize=(9, 5))
    ax[0].plot(t, y, '0.7', lw=.8, label='Tp medido')
    ax[0].plot(t, yhat + np.mean(yf), 'C3', lw=1, label=f'pre-modelo ({fit:.0f} %)')
    ax[0].set_ylabel('Tp (°C)'); ax[0].legend()
    ax[1].step(t, u, 'C1', lw=1, where='post'); ax[1].set_ylabel('u'); ax[1].set_xlabel('t (s)')
    fig.suptitle('Ensaio de degrau: pre-modelo e dimensionamento do PRBS')
    base = _base_saida(a, 'degrau', a.log, ('.png', '.json'))
    fig.tight_layout(); fig.savefig(base + '.png', dpi=250)
    L.salva_json({**{k: m[k] for k in ('Kp', 'Tz', 'Tp1', 'Tp2', 'Td')},
                  'Kp_patamares': Kp_est, 'fit': fit, 'u0': u0, 'du': du_lim,
                  'Tb': Tb, 'b': b, 'dur_s': dur}, base + '.json')
    print(f'  salvo: {base}.json e {base}.png')


# =============================================================================
# base: Medida 0 - linha de base (ruido, offset entre sensores, deriva, ambiente)
# =============================================================================
def cmd_base(a):
    df = _df(a.log)
    t = df['t_s'].to_numpy(float)
    if t[-1] - t[0] < 300:
        sys.exit(f'So {t[-1]-t[0]:.0f} s de dados. Deixe pelo menos 10 min (600 s) gravando.')
    if (df['u'] != 0).any() or (df['w'] != 0).any():
        print('AVISO: u ou w diferente de zero em algum instante. A linha de base so vale com a planta desligada;'
              '\n       envie S, espere a planta voltar ao ambiente e refaca.')
    sem_energia = (df['Tp'].to_numpy(float) < 5.0) | (df['Ta'].to_numpy(float) < 5.0)
    if sem_energia.any():
        print(f'AVISO: {sem_energia.sum()} linhas com Tp ou Ta abaixo de 5 C foram ignoradas: os LM35 estavam sem'
              '\n       alimentacao (fonte de 12 V desligada; o regulador de 5 V dos sensores vem dela).')
    sel = (t >= t[0] + a.descarta) & ~sem_energia
    t = t[sel]; Tp = df['Tp'].to_numpy(float)[sel]; Ta = df['Ta'].to_numpy(float)[sel]
    n = df['n'].to_numpy(float)[sel]

    def ruido(x):                       # ruido de amostra a amostra, sem tendencia
        return float(np.std(np.diff(x)) / np.sqrt(2))
    def sigma_sem_tendencia(x):         # desvio padrao depois de tirar a reta ajustada
        p = np.polyfit(t - t[0], x, 1)
        return float(np.std(x - np.polyval(p, t - t[0]))), float(p[0] * (t[-1] - t[0]))
    s_tp, deriva_tp = sigma_sem_tendencia(Tp)
    s_ta, deriva_ta = sigma_sem_tendencia(Ta)
    off = float(np.mean(Tp - Ta))
    off_sd = float(np.std(Tp - Ta))
    dur = t[-1] - t[0]

    def v(ok, aviso=False):
        return 'OK' if ok else ('ATENCAO' if aviso else 'FALHOU')
    print(f'\nLinha de base: {len(t)} amostras, {dur/60:.1f} min (descartados os primeiros {a.descarta:.0f} s)')
    print(f'  Tp medio = {Tp.mean():.3f} C     Ta medio = {Ta.mean():.3f} C')
    print(f'\n  {"grandeza":38s} {"medido":>10s}   criterio            resultado')
    print(f'  {"sigma de Tp (sem tendencia)":38s} {s_tp:8.4f} C   < 0.05 C            {v(s_tp < 0.05)}')
    print(f'  {"sigma de Ta (sem tendencia)":38s} {s_ta:8.4f} C   < 0.05 C            {v(s_ta < 0.05)}')
    print(f'  {"ruido amostra a amostra, Tp":38s} {ruido(Tp):8.4f} C   < 0.03 C            {v(ruido(Tp) < 0.03, True)}')
    print(f'  {"deriva de Tp na janela":38s} {deriva_tp:+8.3f} C   |.| < 0.3 C         {v(abs(deriva_tp) < 0.3)}')
    print(f'  {"deriva de Ta na janela":38s} {deriva_ta:+8.3f} C   |.| < 0.3 C         {v(abs(deriva_ta) < 0.3, True)}')
    print(f'  {"offset Tp - Ta (media)":38s} {off:+8.3f} C   anotar               --')
    print(f'  {"variacao do offset (desvio padrao)":38s} {off_sd:8.4f} C   < 0.05 C            {v(off_sd < 0.05, True)}')
    print(f'  {"conversoes por amostra n (mediana)":38s} {np.median(n):8.0f}     perto de 55         {v(abs(np.median(n)-55) < 12, True)}')
    print(f'  {"resolucao do ADS (1 LSB)":38s} {0.0625e-3*100:8.4f} C   <= 0.1 C             OK')
    print('\n  Interpretacao:')
    if s_tp >= 0.05 or ruido(Tp) >= 0.03:
        print('   - Ruido alto em Tp: suspeite do terra (ponte entre as barras, pino unico J1-22) antes do sensor.')
    if abs(deriva_tp) >= 0.3:
        print('   - Tp derivou: a sala esta mudando. Feche portas e janelas, tire a planta do sol e refaca.')
    if abs(deriva_tp - deriva_ta) > 0.3:
        print('   - Tp e Ta derivam de forma diferente: um dos sensores esta pegando vento ou calor local.')
    print(f'   - Offset de {off:+.2f} C: e a diferenca entre os dois LM35 (tolerancia de +-1.5 C cada). Nao atrapalha a'
          '\n     identificacao, que usa variacoes, mas anote: Ta entra no Simulink como temperatura ambiente.')

    fig, ax = plt.subplots(3, 1, sharex=True, figsize=(9, 6))
    ax[0].plot(t - t[0], Tp, 'C3', lw=.8, label='Tp'); ax[0].plot(t - t[0], Ta, 'C0', lw=.8, label='Ta')
    ax[0].set_ylabel('C'); ax[0].legend()
    ax[1].plot(t - t[0], Tp - Tp.mean(), 'C3', lw=.8); ax[1].plot(t - t[0], Ta - Ta.mean(), 'C0', lw=.8)
    ax[1].set_ylabel('variacao (C)')
    ax[2].plot(t - t[0], Tp - Ta, 'k', lw=.8); ax[2].set_ylabel('Tp - Ta (C)'); ax[2].set_xlabel('t (s)')
    fig.suptitle('Medida 0 - linha de base (planta desligada)')
    base = _base_saida(a, 'base', a.log, ('.png', '.json'))
    fig.tight_layout(); fig.savefig(base + '.png', dpi=250)
    L.salva_json({'sigma_Tp': s_tp, 'sigma_Ta': s_ta, 'ruido_Tp': ruido(Tp), 'deriva_Tp': deriva_tp,
                  'deriva_Ta': deriva_ta, 'offset_Tp_Ta': off, 'Tp_medio': float(Tp.mean()),
                  'Ta_medio': float(Ta.mean()), 'n_mediana': float(np.median(n)), 'duracao_s': dur},
                 base + '.json')
    print(f'\n  salvo: {base}.png e {base}.json')


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--saida', default='resultados')
    sub = ap.add_subparsers(dest='cmd', required=True)
    p = sub.add_parser('base'); p.add_argument('log'); p.add_argument('--descarta', type=float, default=60)
    p = sub.add_parser('po'); p.add_argument('log'); p.add_argument('--PO', type=float, default=60)
    p.add_argument('--janela', type=float, default=900); p.add_argument('--umax', type=float, default=1024)
    p.add_argument('--acomoda', type=float, default=180)
    p = sub.add_parser('degrau'); p.add_argument('log'); p.add_argument('--u0', type=float, default=None)
    p.add_argument('--swing', type=float, default=6.0); p.add_argument('--horas', type=float, default=8.75)
    p.add_argument('--umax', type=float, default=1024); p.add_argument('--ma', type=int, default=5)
    p.add_argument('--ta', action='store_true'); p.add_argument('--t0', type=float, default=None)
    p.add_argument('--PO', type=float, default=60); p.add_argument('--corte', type=float, default=75)
    p.add_argument('--t1', type=float, default=None)
    p = sub.add_parser('id'); p.add_argument('log'); p.add_argument('--transit', type=float, default=None)
    p.add_argument('--ma', type=int, default=5); p.add_argument('--ta', action='store_true')
    p.add_argument('--particao', default='auto'); p.add_argument('--nome', default='modelo')
    p = sub.add_parser('pi'); p.add_argument('modelo'); p.add_argument('--Mp', type=float, default=25)
    p.add_argument('--tp', type=float, default=30); p.add_argument('--Ts', default='auto')
    p.add_argument('--sat', type=float, default=1024); p.add_argument('--ma', type=int, default=1)
    p.add_argument('--PO', type=float, default=60); p.add_argument('--Ta', type=float, default=None)
    p.add_argument('--Wc', type=float, default=None); p.add_argument('--Wtri', type=float, default=None)
    p = sub.add_parser('mf'); p.add_argument('log'); p.add_argument('--modelo', default=None)
    p.add_argument('--ganhos', default=None); p.add_argument('--umax', type=float, default=1024)
    p = sub.add_parser('cooler'); p.add_argument('log'); p.add_argument('--modelo', default=None)
    p.add_argument('--umax', type=float, default=1024); p.add_argument('--minimo', type=float, default=4,
                                                                       help='duracao minima do patamar (min)')
    p.add_argument('--alvo', type=float, default=0.9, help='fracao de Sat aceita em regime')
    a = ap.parse_args()
    os.makedirs(a.saida, exist_ok=True)
    dict(base=cmd_base, po=cmd_po, degrau=cmd_degrau, id=cmd_id, pi=cmd_pi, mf=cmd_mf,
         cooler=cmd_cooler)[a.cmd](a)


if __name__ == '__main__':
    main()
