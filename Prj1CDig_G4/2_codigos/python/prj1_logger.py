#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
prj1_logger.py - grava, plota ao vivo e envia comandos ao firmware v2 do Prj1CDig (Grupo 4)

Uso:
    python prj1_logger.py COM5                 (Windows)
    python prj1_logger.py /dev/ttyUSB0         (Linux)
    python prj1_logger.py COM5 --nome dia1 --janela 1800

- Cada linha CSV do firmware vai para <nome>_<data>.csv (um unico cabecalho).
- Linhas que comecam com '#' (respostas e estado) vao para <nome>_<data>_eventos.txt
  com a hora do PC, e aparecem no terminal.
- Digite comandos no terminal e tecle Enter (ex.: F 60, P 700 150 100 9 31500, ?).
  'sair' encerra. Fechar a janela do grafico nao para a gravacao.
- Nao feche este programa durante um ensaio: reabrir a porta serial reinicia a ESP32
  e aborta o PRBS ou o ENSAIO em andamento.
- A leitura da serial roda numa thread propria: o grafico pode travar sem perder dados.

Dependencias: pip install pyserial matplotlib
"""
import argparse
import collections
import sys
import threading
import time

import serial
import matplotlib.pyplot as plt
from matplotlib.animation import FuncAnimation
from matplotlib.widgets import CheckButtons

CAB = 't_s,modo,te,r,Tp,Tp_f,Ta,u,uc,w,I,aw,n'
NOMES_MODO = {0: 'manual', 1: 'rele', 2: 'PRBS', 3: 'PI', 4: 'ENSAIO'}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('porta')
    ap.add_argument('--baud', type=int, default=115200)
    ap.add_argument('--nome', default='prj1_g4')
    ap.add_argument('--janela', type=float, default=1800, help='segundos mostrados no grafico')
    ap.add_argument('--sem-grafico', action='store_true')
    a = ap.parse_args()

    stamp = time.strftime('%Y-%m-%d_%H-%M-%S')
    arq_csv = f'{a.nome}_{stamp}.csv'
    arq_ev = f'{a.nome}_{stamp}_eventos.txt'
    fcsv = open(arq_csv, 'w', encoding='utf-8', newline='')
    fcsv.write(CAB + '\n'); fcsv.flush()
    fev = open(arq_ev, 'w', encoding='utf-8')

    ser = serial.Serial(a.porta, a.baud, timeout=1)
    time.sleep(2)
    print(f'Gravando em {arq_csv}  (eventos em {arq_ev})')
    print('Digite comandos e Enter. Ex.: ?  |  F 60  |  P 700 150 100 9 31500  |  sair')

    N = 20000
    dados = {k: collections.deque(maxlen=N) for k in CAB.split(',')}
    trava = threading.Lock()
    rodando = threading.Event(); rodando.set()
    ultimo = {'linha': '', 'quando': time.time()}

    def leitor():
        while rodando.is_set():
            try:
                linha = ser.readline().decode('utf-8', errors='replace').strip()
            except serial.SerialException as e:
                print('Erro de serial:', e, '\nA GRAVACAO PAROU (cabo USB solto ou ESP32 desligada). A ESP32 pode'
                      ' continuar no ultimo modo (rele/PRBS) sem registro: feche esta janela e mande S ao reconectar.')
                rodando.clear(); break
            if not linha:
                continue
            if linha.startswith('#'):
                msg = time.strftime('%H:%M:%S ') + linha
                fev.write(msg + '\n'); fev.flush()
                print(msg)
                continue
            if linha.startswith('t_s'):
                fev.write(time.strftime('%H:%M:%S ') + '# (cabecalho recebido: ESP32 reiniciou?)\n'); fev.flush()
                continue
            partes = linha.split(',')
            if len(partes) != len(CAB.split(',')):
                continue
            try:
                vals = [float(p) for p in partes]
            except ValueError:
                continue
            fcsv.write(linha + '\n'); fcsv.flush()
            ultimo['linha'] = linha; ultimo['quando'] = time.time()
            with trava:
                for k, v in zip(CAB.split(','), vals):
                    dados[k].append(v)

    def teclado():
        while rodando.is_set():
            try:
                cmd = input()
            except EOFError:
                break
            if cmd.strip().lower() == 'sair':
                rodando.clear(); break
            if cmd.strip():
                ser.write((cmd.strip() + '\n').encode())
                fev.write(time.strftime('%H:%M:%S ') + '> ' + cmd.strip() + '\n'); fev.flush()

    threading.Thread(target=leitor, daemon=True).start()
    threading.Thread(target=teclado, daemon=True).start()

    def espera_sair():
        try:
            while rodando.is_set():
                time.sleep(10)
                print('  ultima:', ultimo['linha'])
        except KeyboardInterrupt:
            pass

    if a.sem_grafico:
        espera_sair()
    else:
        fig, (ax1, ax2, ax3) = plt.subplots(3, 1, sharex=True, figsize=(11, 7),
                                            gridspec_kw=dict(height_ratios=[3, 2, 1]))
        # Tp = media das conversoes do ultimo 1 s; Tp_f = media movel de MA_N periodos, que o PI usa.
        # Com MA 1 as duas sao iguais: Tp_f so aparece quando difere de Tp.
        lTp, = ax1.plot([], [], color='C3', lw=1.5, label='Tp (planta)')
        lTf, = ax1.plot([], [], color='0.4', lw=1, ls='--', label='_Tp_f')
        lr, = ax1.plot([], [], 'k--', lw=1, label='r')
        ax1.set_ylabel('Tp (°C)'); ax1.legend(loc='upper left', fontsize=8); ax1.grid(alpha=.3)
        ax1b = ax1.twinx(); lTa, = ax1b.plot([], [], color='C0', lw=1, label='Ta')
        ax1b.set_ylabel('Ta (°C)', color='C0')
        lu, = ax2.plot([], [], color='C1', lw=1.2, label='u aplicado')
        luc, = ax2.plot([], [], color='C1', lw=0.8, alpha=.4, label='uc (antes da saturacao)')
        ax2.set_ylabel('u'); ax2.legend(loc='upper left', fontsize=8); ax2.grid(alpha=.3)
        lw_, = ax3.plot([], [], color='C2', lw=1.2); ax3.set_ylabel('w (cooler)'); ax3.grid(alpha=.3)
        ax3.set_xlabel('t (s)')
        tit = fig.suptitle('')
        # escala automatica (padrao) ou manual: mexer nos eixos desmarca a caixa; marcar volta ao automatico
        escala = {'auto': True, 'lims': None, 'caixa': None}

        def atualiza(_):
            with trava:
                if not dados['t_s']:
                    return []
                t = list(dados['t_s']); Tp = list(dados['Tp']); Tf = list(dados['Tp_f'])
                r = list(dados['r']); Ta = list(dados['Ta']); u = list(dados['u'])
                uc = list(dados['uc']); w = list(dados['w']); modo = int(dados['modo'][-1])
                aw = int(dados['aw'][-1]); te = dados['te'][-1]
            t1 = t[-1]; t0 = t1 - a.janela
            i0 = next((i for i, x in enumerate(t) if x >= t0), 0)
            sl = slice(i0, None)
            for ln, y in ((lTp, Tp), (lTf, Tf), (lr, r), (lTa, Ta), (lu, u), (luc, uc), (lw_, w)):
                ln.set_data(t[sl], y[sl])
            com_ma = max(abs(x - y) for x, y in zip(Tp[sl], Tf[sl])) > 1e-3
            if com_ma != lTf.get_visible() or not hasattr(atualiza, 'leg'):
                lTf.set_visible(com_ma)
                lTf.set_label('Tp_f (media movel MA, usada pelo PI)' if com_ma else '_Tp_f')
                ax1.legend(loc='upper left', fontsize=8); atualiza.leg = True
            ax1.legend(loc='upper left', fontsize=8); ax2.legend(loc='upper left', fontsize=8)
            eixos = (ax1, ax1b, ax2, ax3)
            # limites de Y mudados fora daqui (zoom, Figure options): passa o Y para escala manual
            if escala['auto'] and escala['lims'] and escala['lims'] != [ax.get_ylim() for ax in eixos]:
                escala['auto'] = False
                if escala['caixa'] is not None and escala['caixa'].get_status()[0]:
                    escala['caixa'].set_active(0)
            if escala['auto']:
                for ax in eixos:
                    ax.set_autoscaley_on(True); ax.relim(); ax.autoscale_view(scalex=False)
                # faixa minima nos eixos de temperatura: o ruido de +-0,05 C nao parece oscilacao
                for ax, y, faixa in ((ax1, Tp[sl] + r[sl], 2.0), (ax1b, Ta[sl], 1.0)):
                    lo, hi = min(y), max(y)
                    if hi - lo < faixa:
                        c = (hi + lo) / 2
                        ax.set_ylim(c - faixa / 2, c + faixa / 2)
            # o eixo do tempo rola sempre (ultimos --janela s), em escala automatica ou manual
            ax3.set_xlim(t[sl][0], t1 + 5)
            if escala['auto']:
                escala['lims'] = [ax.get_ylim() for ax in eixos]
            extra = f'  te={te:.0f} s' if modo == 4 else ''
            parado = time.time() - ultimo['quando']
            if not rodando.is_set():
                alerta = 'CONEXAO SERIAL PERDIDA - NADA ESTA SENDO GRAVADO\n'
            elif parado > 5:
                alerta = f'SEM DADOS HA {parado:.0f} s - confira o cabo USB\n'
            else:
                alerta = ''
            tit.set_text(alerta + f'modo={NOMES_MODO.get(modo, modo)}  AW={aw}  Tp={Tp[-1]:.2f} °C  '
                         f'Ta={Ta[-1]:.2f} °C  u={u[-1]:.0f}  w={w[-1]:.0f}{extra}')
            tit.set_color('red' if alerta else 'black')
            return []

        ani = FuncAnimation(fig, atualiza, interval=1000, cache_frame_data=False)  # noqa: F841
        plt.tight_layout(rect=(0, 0, 1, 0.96))
        caixa = CheckButtons(fig.add_axes((0.84, 0.955, 0.15, 0.04), frameon=False),
                             ['escala automatica'], [True])

        def troca_escala(_):
            escala['auto'] = caixa.get_status()[0]
            escala['lims'] = None

        caixa.on_clicked(troca_escala)
        escala['caixa'] = caixa
        plt.show()
        # fechar a janela NAO encerra a gravacao: reabrir a porta reiniciaria a ESP32 e mataria o ensaio
        if rodando.is_set():
            print('Janela do grafico fechada; a gravacao CONTINUA. Digite sair (ou Ctrl+C) para encerrar.')
            espera_sair()
        rodando.clear()

    time.sleep(0.5)
    ser.close(); fcsv.close(); fev.close()
    print('Arquivos fechados:', arq_csv, arq_ev)


if __name__ == '__main__':
    main()
