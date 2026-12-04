import compara_caminhos as cc
from compara2 import ensaio_po
for fW in (0.54, 0.65, 0.8, 1.0):
    m, _ = cc.identifica_com_ventilador(fW * cc.WC)
    for Mp, tr in ((15, 20), (12, 20), (15, 18), (10, 18)):
        try:
            g, z, w = cc.ganhos(m, Mp, tr_alvo=tr)
        except Exception as ex:
            print(fW, Mp, tr, 'falhou', ex); continue
        d, et, *_ = ensaio_po(g, 45)
        print(f'C W={fW:.2f}Wc Kp={m["Kp"]:.4f} | projeto Mp {Mp} tr {tr} -> Mp {d["Mp"]:5.1f} tr {d["tr"]:5.1f} ts {d["ts"]:6.1f} etri {et:.3f}', flush=True)
