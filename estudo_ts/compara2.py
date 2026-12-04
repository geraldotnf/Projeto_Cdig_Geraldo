import numpy as np, compara_caminhos as cc, prj2_lib as pl, prj2_metricas as pm
def ensaio_po(g, po, tri=True, dt=0.02):
    R = lambda t: float(pl.perfil_slx(t, po, 5.0, Wc=cc.WC)[0])
    def W(t):
        w = float(pl.perfil_slx(t, po, 5.0, Wc=cc.WC)[1])
        return w if tri or t < 1800 or t >= 3000 else (cc.WC if t >= 1000 else 0.0)
    y0 = R(0.0); u0 = (y0 - cc.TA) / cc.M0['Kp']
    P = pl.Planta(cc.M0, dt, y0); c = pl.Controle(g, 1, 1, 1024.0); c.inicia(y0, u0, y0)
    nsub = int(round(cc.TS / dt)); nk = int(3600 / cc.TS); y = y0; tt = 0.0
    T = np.zeros(nk); Rr = np.zeros(nk); Y = np.zeros(nk)
    for k in range(nk):
        r = R(tt); c.passo(r, y); T[k], Rr[k], Y[k] = tt, r, y
        for _ in range(nsub):
            y = P.passo(cc.TA + W(tt) * (1 + cc.KW * (y - 45.0)) + cc.M0['Kp'] * c.u); tt += dt
    d = pm.degrau(T, Rr, Y); e = np.abs(Y - Rr)
    j = (T >= 2150) & (T < 2400)
    return d, pm.etri if False else pm.erro_triangulo(T, Rr, Y), e[j].max(), T, Rr, Y
if __name__ == "__main__":
    gA, _, _ = cc.ganhos(cc.M0, 15, wn=0.085)
    mC, _ = cc.identifica_com_ventilador(0.54 * cc.WC); gC, _, _ = cc.ganhos(mC, 15)
    for nome, g in (('A atual', gA), ('C ventilador medio', gC)):
        d, et, e50, T, R, Y = ensaio_po(g, 45, tri=False)
        print(f'{nome:20s} PO 45 SEM triangulo (cooler cte no degrau de 2800): Mp {d["Mp"]:.1f} tr {d["tr"]:.1f} ts {d["ts"]:.1f}')
        for po in (45, 42, 40, 38):
            d, et, e50, T, R, Y = ensaio_po(g, po)
            k = (T >= 2800) & (T < 3000); t = T[k] - 2800; e = np.abs(Y[k] - R[k])
            fora = [f'{a}-{b}s:{e[(t>=a)&(t<b)].max():.2f}' for a, b in ((60, 90), (90, 120), (120, 150), (150, 200))]
            print(f'{nome:20s} PO {po}: Mp {d["Mp"]:.1f} tr {d["tr"]:.1f} ts {d["ts"]:.1f} etri {et:.3f} (pico regime alto {e50:.3f}) | max|e| apos degrau ' + ' '.join(fora), flush=True)
