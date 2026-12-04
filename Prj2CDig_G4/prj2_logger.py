#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
prj2_logger.py - grava, plota ao vivo e envia comandos ao firmware do Prj2CDig (Grupo 4)

Uso:
    python prj2_logger.py COM3
    python prj2_logger.py COM3 --nome ensaio_obs --janela 3600
    python prj2_logger.py --replay ensaios/<arquivo>.csv --velocidade 20   (ensaiar a tela sem a planta)

- Cada linha CSV do firmware vai para <nome>_<data>.csv (um unico cabecalho).
- Linhas que comecam com '#' (respostas e estado) vao para <nome>_<data>_eventos.txt com a hora do
  PC, e aparecem no terminal.
- Digite comandos no terminal e tecle Enter (ex.: R 45, E 45 -5 800 1023 -1003, ?). 'sair' encerra.
  Fechar a janela do grafico nao para a gravacao.
- --arquivo-cmd ARQ: alem do teclado, cada linha nova acrescentada a ARQ e enviada como comando.
- Durante o ENSAIO (comando E) o titulo mostra as metricas do roteiro ao vivo: ISE (2100-3000 s,
  parcial ate o instante atual) e tr, Mp e ts do degrau de referencia de 2800 s.
- Nao feche este programa durante um ensaio: a gravacao para (o controle continua na placa, mas os dados
  e as metricas se perdem; em alguns PCs reabrir a serial tambem reinicia a ESP32).
- --replay CSV: reproduz um CSV gravado no lugar da porta serial (velocidade --velocidade x tempo real),
  com o mesmo grafico e as mesmas metricas; nao grava arquivos e ignora comandos.
- Cursor: passe o mouse sobre o grafico para ver os valores da amostra mais proxima (te, Tp, r, u, w); no
  degrau de 2800 s mostra tambem o tempo desde o degrau, a % do degrau (tr) e se esta na faixa de 2 % (ts).

Dependencias: pip install pyserial matplotlib numpy
"""
import argparse
import collections
import os
import threading
import time

import numpy as np
import serial
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation
from matplotlib.patches import Rectangle
from matplotlib.widgets import CheckButtons

import prj2_metricas as pm

CAB = 't_s,modo,te,r,Tp,Tp_f,Ta,u,ucmd,w,xi,we,ee,aw,obs,n'   # ucmd = uc - We (nos CSV ate 23/11: "uc")
NOMES_MODO = {0: 'manual', 3: 'EE', 4: 'ENSAIO'}


def texto_metricas(te, r, y):
    """Resumo das metricas do roteiro para o titulo (so durante o ENSAIO)."""
    te = np.asarray(te); r = np.asarray(r); y = np.asarray(y)
    if len(te) < 2 or te[-1] < pm.ISE_JANELA[0]:
        return ''
    partes = [f'ISE(2100-3000)={pm.ise(te, r, y, ate=te[-1]):.1f}' + ('' if te[-1] >= pm.ISE_JANELA[1] else ' (parcial)')]
    et = pm.erro_triangulo(te, r, y)
    if et is not None:
        partes.append(f'|e| tri={et:.2f} °C')
    if te[-1] >= pm.T_DEGRAU:
        d = pm.degrau(te, r, y)
        f = lambda v, fmt: ('--' if v is None else fmt % v)
        partes.append(f"degrau 2800 s: tr={f(d['tr'], '%.1f')} s  Mp={f(d['Mp'], '%.1f')} %  "
                      f"ts={f(d['ts'], '%.1f')} s" + ('' if d['completo'] else ' (parcial)'))
    return '\n' + '   '.join(partes)


class SerialReplay:
    """Imita a serial lendo um CSV gravado pelo logger: uma linha a cada Ts/velocidade segundos."""
    def __init__(self, arq, velocidade, Ts=0.83):
        with open(arq, encoding='utf-8') as f:
            self.linhas = [ln.strip() for ln in f if ln.strip() and not ln.startswith('t_s')]
        self.dt = Ts / max(velocidade, 1e-3); self.i = 0

    def readline(self):
        time.sleep(self.dt)
        if self.i >= len(self.linhas):
            if self.i == len(self.linhas):
                self.i += 1
                return b'# replay: fim do arquivo\n'
            return b''
        self.i += 1
        return (self.linhas[self.i - 1] + '\n').encode()

    def write(self, dados):
        print('(replay: comando ignorado)', flush=True)

    def close(self):
        pass


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('porta', nargs='?', default=None)
    ap.add_argument('--baud', type=int, default=115200)
    ap.add_argument('--nome', default='prj2_g4')
    ap.add_argument('--janela', type=float, default=3600, help='segundos mostrados no grafico')
    ap.add_argument('--sem-grafico', action='store_true')
    ap.add_argument('--arquivo-cmd', default=None, help='arquivo de onde ler comandos (linhas novas)')
    ap.add_argument('--replay', default=None, help='CSV gravado para reproduzir no lugar da serial')
    ap.add_argument('--velocidade', type=float, default=20, help='aceleracao do --replay (x tempo real)')
    ap.add_argument('--referencia', default=None, help='CSV de um ensaio anterior: Tp e u dele aparecem em cinza, '
                    'alinhados pelo tempo do ensaio (te), para comparar com o ensaio ao vivo')
    a = ap.parse_args()
    if not a.porta and not a.replay:
        ap.error('informe a porta serial (ex.: COM3) ou --replay CSV')

    if a.replay:
        arq_csv = arq_ev = os.devnull
    else:
        stamp = time.strftime('%Y-%m-%d_%H-%M-%S')
        arq_csv = f'{a.nome}_{stamp}.csv'
        arq_ev = f'{a.nome}_{stamp}_eventos.txt'
    fcsv = open(arq_csv, 'w', encoding='utf-8', newline='')
    fcsv.write(CAB + '\n'); fcsv.flush()
    fev = open(arq_ev, 'w', encoding='utf-8')

    if a.replay:
        ser = SerialReplay(a.replay, a.velocidade)
        print(f'Reproduzindo {a.replay} a {a.velocidade:g}x (nada e gravado)', flush=True)
    else:
        ser = serial.Serial(a.porta, a.baud, timeout=1)
        time.sleep(2)
        print(f'Gravando em {arq_csv}  (eventos em {arq_ev})', flush=True)
    print('Digite comandos e Enter. Ex.: ?  |  R 45  |  E 45 -5 800 1023 -1003  |  sair', flush=True)

    N = 20000
    cols = CAB.split(',')
    dados = {k: collections.deque(maxlen=N) for k in cols}
    ens = {k: [] for k in ('te', 'r', 'y')}          # ensaio inteiro (para as metricas)
    trava = threading.Lock()
    rodando = threading.Event(); rodando.set()
    ultimo = {'linha': '', 'quando': time.time()}

    def envia(cmd, origem=''):
        ser.write((cmd.strip() + '\n').encode())
        fev.write(time.strftime('%H:%M:%S ') + '> ' + cmd.strip() + origem + '\n'); fev.flush()

    def leitor():
        while rodando.is_set():
            try:
                linha = ser.readline().decode('utf-8', errors='replace').strip()
            except serial.SerialException as e:
                print('Erro de serial:', e, '\nA GRAVACAO PAROU (cabo USB solto ou ESP32 desligada). A ESP32 pode'
                      ' continuar no ultimo modo sem registro: feche esta janela e mande S ao reconectar.', flush=True)
                rodando.clear(); break
            if not linha:
                continue
            if linha.startswith('#'):
                msg = time.strftime('%H:%M:%S ') + linha
                fev.write(msg + '\n'); fev.flush()
                print(msg, flush=True)
                continue
            if linha.startswith('t_s'):
                fev.write(time.strftime('%H:%M:%S ') + '# (cabecalho recebido: ESP32 reiniciou?)\n'); fev.flush()
                continue
            partes = linha.split(',')
            if len(partes) != len(cols):
                continue
            try:
                vals = [float(p) for p in partes]
            except ValueError:
                continue
            fcsv.write(linha + '\n'); fcsv.flush()
            ultimo['linha'] = linha; ultimo['quando'] = time.time()
            v = dict(zip(cols, vals))
            with trava:
                for k in cols:
                    dados[k].append(v[k])
                if v['modo'] == 4 and v['te'] >= 0:
                    if ens['te'] and v['te'] < ens['te'][-1]:      # novo ensaio
                        for k in ens:
                            ens[k].clear()
                    ens['te'].append(v['te']); ens['r'].append(v['r']); ens['y'].append(v['Tp_f'])

    def teclado():
        while rodando.is_set():
            try:
                cmd = input()
            except EOFError:
                break
            if cmd.strip().lower() == 'sair':
                rodando.clear(); break
            if cmd.strip():
                envia(cmd)

    def vigia_arquivo():
        pos = os.path.getsize(a.arquivo_cmd) if os.path.exists(a.arquivo_cmd) else 0
        while rodando.is_set():
            time.sleep(0.5)
            if not os.path.exists(a.arquivo_cmd):
                continue
            tam = os.path.getsize(a.arquivo_cmd)
            if tam < pos:
                pos = 0
            if tam > pos:
                with open(a.arquivo_cmd, encoding='utf-8') as f:
                    f.seek(pos); novo = f.read(); pos = f.tell()
                for cmd in novo.splitlines():
                    if cmd.strip().lower() == 'sair':
                        rodando.clear(); break
                    if cmd.strip():
                        envia(cmd, ' (arquivo)')

    threading.Thread(target=leitor, daemon=True).start()
    threading.Thread(target=teclado, daemon=True).start()
    if a.arquivo_cmd:
        threading.Thread(target=vigia_arquivo, daemon=True).start()

    def espera_sair():
        try:
            while rodando.is_set():
                time.sleep(10)
                with trava:
                    met = texto_metricas(ens['te'], ens['r'], ens['y']).strip()
                print('  ultima:', ultimo['linha'], ('| ' + met) if met else '', flush=True)
        except KeyboardInterrupt:
            pass

    if a.sem_grafico:
        espera_sair()
    else:
        fig, (ax1, ax2, ax3) = plt.subplots(3, 1, sharex=True, figsize=(11, 7.5),
                                            gridspec_kw=dict(height_ratios=[3, 2, 1]))
        # ensaio de referencia (cinza), desenhado so ate o te atual para nao mexer na escala
        ref = None
        if a.referencia:
            import pandas as pd
            dr = pd.read_csv(a.referencia); dr = dr[(dr.modo == 4) & (dr.te >= 0)]
            ref = dict(te=dr.te.values, Tp=dr.Tp_f.values, u=dr.u.values,
                       nome=os.path.splitext(os.path.basename(a.referencia))[0])
        lref, = ax1.plot([], [], color='0.6', lw=1.3, zorder=1,
                         label='ensaio de referencia' + (f" ({ref['nome'][-19:-9]})" if ref else ''))
        lrefu, = ax2.plot([], [], color='0.6', lw=1.0, zorder=1)
        lTp, = ax1.plot([], [], color='C3', lw=1.5, label='Tp (planta)')
        lr, = ax1.plot([], [], 'k--', lw=1, label='r')
        ax1.set_ylabel('Tp (°C)'); ax1.legend(loc='upper left', fontsize=8); ax1.grid(alpha=.3)
        ax1b = ax1.twinx(); lTa, = ax1b.plot([], [], color='C0', lw=1, label='Ta')
        ax1b.set_ylabel('Ta (°C)', color='C0')
        lu, = ax2.plot([], [], color='C1', lw=1.2, label='u: aplicado ao aquecedor (limitado entre 0 e Umax)')
        lucmd, = ax2.plot([], [], color='C1', lw=0.8, alpha=.4, label='ucmd = uc − We: pedido, sem limite (= u enquanto estiver entre 0 e Umax)')
        lwe, = ax2.plot([], [], color='C4', lw=1, label='We: perturbação estimada')
        ax2.set_ylabel('u'); ax2.legend(loc='upper left', fontsize=8, framealpha=0.6); ax2.grid(alpha=.3)
        lw_, = ax3.plot([], [], color='C2', lw=1.2); ax3.set_ylabel('w (cooler)'); ax3.grid(alpha=.3)
        ax3.set_xlabel('t (s, relogio da placa desde que ela foi ligada; o tempo do ensaio te aparece no titulo)')
        tit = fig.suptitle('', fontsize=10)
        # Marcacoes do degrau de 2800 s (aparecem quando o ensaio passa de 2800 s): linha do degrau, pontos
        # de 10 % e 90 % (tr), pico (Mp), faixa de +-2 % do valor final ate 3000 s e o instante do ts.
        # O eixo x e o tempo da placa (t_s); te = 2800 s vira t_s = 2800 + (t_s - te) do ensaio.
        mk_deg = ax1.axvline(0, color='0.4', ls=':', lw=1, visible=False)
        mk_ts = ax1.axvline(0, color='g', ls='--', lw=1, visible=False)
        mk_faixa = ax1.add_patch(Rectangle((0, 0), 0, 0, color='g', alpha=0.18, lw=0, visible=False))
        mk_1090, = ax1.plot([], [], 'o', color='C0', ms=5)
        mk_pico, = ax1.plot([], [], '^', color='k', ms=6)
        mk_txt = {k: ax1.text(0, 0, '', fontsize=8, visible=False) for k in ('deg', 't10', 't90', 'pico', 'ts')}

        def marca_degrau(d, off):
            if d is None or d['rf'] is None:
                for m in (mk_deg, mk_ts, mk_faixa): m.set_visible(False)
                for m in (mk_1090, mk_pico): m.set_data([], [])
                for m in mk_txt.values(): m.set_visible(False)
                return
            x0 = pm.T_DEGRAU + off; r0, rf = d['r0'], d['rf']; dy = rf - r0; b = 0.02 * abs(dy)
            mk_deg.set_xdata([x0, x0]); mk_deg.set_visible(True)
            mk_txt['deg'].set_position((x0, r0 + 0.3 * dy)); mk_txt['deg'].set_text('degrau 2800 s ')
            mk_txt['deg'].set_ha('right')
            mk_txt['deg'].set_visible(True)
            xf = pm.T_FIM_TS + off
            mk_faixa.set_bounds(x0, rf - b, xf - x0, 2 * b); mk_faixa.set_visible(True)
            if d['t10'] is not None:
                xs = [x0 + d['t10'], x0 + d['t90']]; ys = [r0 + 0.1 * dy, r0 + 0.9 * dy]
                mk_1090.set_data(xs, ys)
                mk_txt['t10'].set_position((xs[0], ys[0])); mk_txt['t10'].set_text('  10 %')
                mk_txt['t90'].set_position((xs[1], ys[1])); mk_txt['t90'].set_text(f"  90 %  (tr = {d['tr']:.1f} s)")
                mk_txt['t10'].set_visible(True); mk_txt['t90'].set_visible(True)
            if d['tpico'] is not None:
                mk_pico.set_data([x0 + d['tpico']], [d['pico']])
                mk_txt['pico'].set_position((x0 + d['tpico'], d['pico']))
                mk_txt['pico'].set_text(f"  pico {d['pico']:.2f} °C (Mp = {d['Mp']:.1f} %)")
                mk_txt['pico'].set_visible(True)
            if d['ts'] is not None and d['ts'] > 0:
                xts = x0 + d['ts']
                mk_ts.set_xdata([xts, xts]); mk_ts.set_visible(True)
                mk_txt['ts'].set_position((xts, rf - 3 * b))
                mk_txt['ts'].set_text(f" ts = {d['ts']:.1f} s" + ('' if d['completo'] else ' (parcial)'))
                mk_txt['ts'].set_visible(True)
        # Cursor: com o mouse sobre qualquer um dos graficos, marca a amostra mais proxima e mostra os valores
        # dela (te, Tp, r, erro, u, w). Depois do degrau de 2800 s mostra tambem o tempo desde o degrau, a
        # porcentagem do degrau (10 % e 90 % definem o tr) e se Tp esta dentro da faixa de 2 % (define o ts).
        cursor = {'snap': None}
        cur_v = [ax.axvline(0, color='0.25', lw=0.8, alpha=.7, visible=False, zorder=6) for ax in (ax1, ax2, ax3)]
        cur_p, = ax1.plot([], [], 'o', ms=7, mfc='none', mec='k', mew=1.5, zorder=7)
        cur_txt = ax1b.text(0.99, 0.97, '', transform=ax1b.transAxes, ha='right', va='top', fontsize=8,   # no ax1b: fica por cima do Ta
                            multialignment='left', family='monospace', zorder=8, visible=False,
                           bbox=dict(boxstyle='round', fc='lightyellow', ec='0.5', alpha=.95))

        def esconde_cursor():
            if cur_txt.get_visible():
                cur_txt.set_visible(False); cur_p.set_data([], [])
                for v in cur_v:
                    v.set_visible(False)
                fig.canvas.draw_idle()

        def no_mouse(ev):
            s = cursor['snap']
            if ev.inaxes not in (ax1, ax1b, ax2, ax3) or ev.xdata is None or s is None or not s['t']:
                esconde_cursor(); return
            i = int(np.argmin(np.abs(np.asarray(s['t']) - ev.xdata)))   # amostra mais proxima do mouse
            x = s['t'][i]; Tp_i = s['Tp'][i]; r_i = s['r'][i]; te_i = s['te'][i]
            linhas = [f"t_s = {x:8.2f} s" + (f"   te = {te_i:7.1f} s" if te_i >= 0 else ''),
                      f"Tp  = {Tp_i:7.3f} °C   r = {r_i:6.2f} °C   r - Tp = {r_i - Tp_i:+.3f} °C",
                      f"Ta  = {s['Ta'][i]:7.3f} °C   u = {s['u'][i]:6.1f}   w = {s['w'][i]:5.0f}"]
            d = s['deg']
            if d is not None and d['rf'] is not None and pm.T_DEGRAU <= te_i < pm.T_FIM_TS:
                r0, rf = d['r0'], d['rf']; dy = rf - r0; b = 0.02 * abs(dy)
                dentro = abs(Tp_i - rf) <= b
                linhas += [f"degrau 2800 s: +{te_i - pm.T_DEGRAU:6.1f} s   {100 * (Tp_i - r0) / dy:6.1f} % do degrau",
                           f"faixa de 2 %: {rf - b:.2f} a {rf + b:.2f} °C -> " + ('DENTRO' if dentro else 'FORA')]
            cur_txt.set_text('\n'.join(linhas)); cur_txt.set_visible(True)
            cur_p.set_data([x], [Tp_i])
            for v in cur_v:
                v.set_xdata([x, x]); v.set_visible(True)
            fig.canvas.draw_idle()

        fig.canvas.mpl_connect('motion_notify_event', no_mouse)
        fig.canvas.mpl_connect('axes_leave_event', lambda ev: esconde_cursor())
        # 'auto': acompanha o tempo real (janela de a.janela s) e ajusta a escala vertical. Arrastar ou dar
        # zoom com a barra de ferramentas desliga o 'auto' (o grafico para de pular e mostra todos os dados);
        # marcar de novo a caixa volta a acompanhar.
        escala = {'auto': True, 'lims': None, 'xlim': None, 'caixa': None}

        def atualiza(_):
            with trava:
                if not dados['t_s']:
                    return []
                t = list(dados['t_s']); Tp = list(dados['Tp'])
                r = list(dados['r']); Ta = list(dados['Ta']); u = list(dados['u'])
                ucmd = list(dados['ucmd']); we = list(dados['we']); w = list(dados['w'])
                modo = int(dados['modo'][-1]); aw = int(dados['aw'][-1]); obs = int(dados['obs'][-1])
                te = dados['te'][-1]; te_todos = list(dados['te'])
                met = texto_metricas(ens['te'], ens['r'], ens['y']) if modo == 4 or ens['te'] else ''
                d_deg = None; off = 0.0; ens_te_atual = None
                if ens['te']:
                    tes = list(dados['te'])
                    k = next((i for i in range(len(tes) - 1, -1, -1) if tes[i] >= 0), None)
                    if k is not None:                    # off: t_s = te + off (relogio da placa x tempo do ensaio)
                        off = t[k] - tes[k]; ens_te_atual = tes[k]
                    if ens['te'][-1] >= pm.T_DEGRAU and k is not None:
                        d_deg = pm.degrau(ens['te'], ens['r'], ens['y'])
            marca_degrau(d_deg, off)
            cursor['snap'] = dict(t=t, Tp=Tp, r=r, Ta=Ta, u=u, w=w, te=te_todos, deg=d_deg)
            if ref is not None:
                if ens_te_atual is not None:
                    j = ref['te'] <= ens_te_atual
                    lref.set_data(ref['te'][j] + off, ref['Tp'][j]); lrefu.set_data(ref['te'][j] + off, ref['u'][j])
                else:
                    lref.set_data([], []); lrefu.set_data([], [])
            t1 = t[-1]; t0 = t1 - a.janela
            i0 = next((i for i, x in enumerate(t) if x >= t0), 0)
            eixos = (ax1, ax1b, ax2, ax3)
            if escala['auto'] and escala['lims'] and (escala['lims'] != [ax.get_ylim() for ax in eixos]
                                                      or escala['xlim'] != ax3.get_xlim()):
                escala['auto'] = False
                if escala['caixa'] is not None and escala['caixa'].get_status()[0]:
                    escala['caixa'].set_active(0)
            sl = slice(i0, None) if escala['auto'] else slice(None)   # parado: todos os dados, para arrastar
            for ln, y in ((lTp, Tp), (lr, r), (lTa, Ta), (lu, u), (lucmd, ucmd), (lwe, we), (lw_, w)):
                ln.set_data(t[sl], y[sl])
            if escala['auto']:
                for ax in eixos:
                    ax.set_autoscaley_on(True); ax.relim(); ax.autoscale_view(scalex=False)
                for ax, y, faixa in ((ax1, Tp[sl] + r[sl], 2.0), (ax1b, Ta[sl], 1.0)):
                    lo, hi = min(y), max(y)
                    if hi - lo < faixa:
                        c = (hi + lo) / 2
                        ax.set_ylim(c - faixa / 2, c + faixa / 2)
            if escala['auto']:
                ax3.set_xlim(t[sl][0], t1 + 5)
                escala['lims'] = [ax.get_ylim() for ax in eixos]
                escala['xlim'] = ax3.get_xlim()
            extra = f'  te={te:.0f} s' if modo == 4 else ''
            parado = time.time() - ultimo['quando']
            if a.replay:
                alerta = ''
                tit_replay = 'REPLAY ' + ('(fim do arquivo)  ' if ser.i > len(ser.linhas) else f'{a.velocidade:g}x  ')
            elif not rodando.is_set():
                alerta = 'CONEXAO SERIAL PERDIDA - NADA ESTA SENDO GRAVADO\n'
            elif parado > 5:
                alerta = f'SEM DADOS HA {parado:.0f} s - confira o cabo USB\n'
            else:
                alerta = ''
            tit.set_text(alerta + (tit_replay if a.replay else '') + f'modo={NOMES_MODO.get(modo, modo)}  AW={aw}  OBS={obs}  Tp={Tp[-1]:.2f} °C  '
                         f'Ta={Ta[-1]:.2f} °C  u={u[-1]:.0f}  w={w[-1]:.0f}{extra}' + met)
            tit.set_color('red' if alerta else 'black')
            return []

        ani = FuncAnimation(fig, atualiza, interval=1000, cache_frame_data=False)  # noqa: F841
        plt.tight_layout(rect=(0, 0, 1, 0.93))
        caixa = CheckButtons(fig.add_axes((0.84, 0.955, 0.15, 0.04), frameon=False),
                             ['ao vivo (auto)'], [True])

        def troca_escala(_):
            escala['auto'] = caixa.get_status()[0]
            escala['lims'] = None

        caixa.on_clicked(troca_escala)
        escala['caixa'] = caixa
        plt.show()
        if rodando.is_set():
            print('Janela do grafico fechada; a gravacao CONTINUA. Digite sair (ou Ctrl+C) para encerrar.')
            espera_sair()
        rodando.clear()

    time.sleep(0.5)
    ser.close(); fcsv.close(); fev.close()
    print('Arquivos fechados:', arq_csv, arq_ev)


if __name__ == '__main__':
    main()
