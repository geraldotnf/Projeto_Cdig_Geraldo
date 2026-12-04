// =============================================================================
// prj2_controle.h - Prj2CDig, Grupo 4: controlador no espaco de estados com canal I (integral do erro),
// observador aumentado com gerador de senoide em w0 e anti-windup. C puro (sem Arduino), em double:
// o mesmo arquivo roda na ESP32 e no PC (teste contra o Simulink, prj2_teste_controle.c).
//
// As equacoes sao as do Prj2CDig.slx do professor, bloco por bloco (nomes dos blocos entre colchetes):
//   Ee   = y - x4e                                              [Sum3]
//   u_c  = Nb*r + Ki*xi - (K1*x1e + K2*x2e + K3*x3e + K4*x4e)   [Sum7, Sum2, Sum6]
//   ucmd = u_c - We,  We = x6 (observador ligado) ou 0          [ObsW, Sum9 -> ZOH]
//   u    = sat(ucmd, 0, Umax)                                   [Sat.]
//   xi[k+1]  = xi + (r - y)  se ucmd == u (ou sem anti-windup)  [~, Switch, Sum4, xi]
//   x1e[k+1] = x1e - Ts/Tp1*x1e + Kp*u_c + L1*Ee                 [x3, Sum11]
//   x2e[k+1] = x2e - Ts/Tp2*x2e + Kp*u_c + L2*Ee                 [x1, Sum5]
//   x3e[k+1] = Am*Ts/Tp1*x1e + Bm*Ts/Tp2*x2e + L3*Ee             [Unit Delay, Sum13]
//   x4e[k+1] = x3e + L4*Ee                                       [Unit Delay1, Sum15]
//   x6[k+1]  = 2cos(w0 Ts)*x6 - x5 + Lo1*Ee                       [x6, Sum14]
//   x5[k+1]  = x6 + Lo2*Ee                                       [x5, Sum12]
// O modelo do observador recebe Kp*u_c (N5 = Kp*Sum6), como no diagrama.
//
// Os estados do modelo modal ficam na escala do diagrama (x1e ~ Tp1/Ts * T, da ordem de 10^4) e o
// integrador xi chega a ~10^5: em float (24 bits de mantissa) um incremento de 0,01 em xi se perderia.
// Por isso tudo e double.
// =============================================================================
#ifndef PRJ2_CONTROLE_H
#define PRJ2_CONTROLE_H

#include <math.h>
#include "prj2_ganhos.h"

typedef struct {
  double x1e, x2e, x3e, x4e;   // observador do processo (forma modal + 2 atrasos)
  double x5, x6;               // gerador de senoide: x6 = s1 = We (perturbacao estimada, unidades de u); x5 = s2 = s1 atrasado (nomes do slx)
  double xi;                   // integral do erro (canal I)
  int    aw;                   // 1 = com anti-windup
  int    obs;                  // 1 = estimativa We subtraida do controle (ObsW)
  double umax;                 // saturacao do atuador (Sat)
  // saidas do ultimo passo
  double uc;                   // u_c: canal I + realimentacao de estados (antes de subtrair We)
  double ucmd;                 // u_c - We: comando antes da saturacao (saida do ZOH)
  double u;                    // comando aplicado (saturado)
  double we;                   // We subtraido (x6 ou 0)
  double ee;                   // erro de estimacao Ee = y - x4e
} Prj2Ctrl;

static inline double prj2_sat(double v, double lo, double hi) { return v < lo ? lo : (v > hi ? hi : v); }

// Um periodo de amostragem: recebe r e y no instante k, devolve u[k] e atualiza os estados para k+1.
static inline double prj2_passo(Prj2Ctrl *c, double r, double y) {   // [CONTROLADOR] [OBSERVADOR] [ANTI-WINDUP]
  const double Ee = y - c->x4e;                                         // [OBSERVADOR] erro de estimacao Ee = y - x4e (Sum3)
  c->ee   = Ee;
  c->uc   = P2_NB * r + P2_KI * c->xi - (P2_K1 * c->x1e + P2_K2 * c->x2e + P2_K3 * c->x3e + P2_K4 * c->x4e);   // [CONTROLADOR] u_c = Nb*r + Ki*xi - K*xe (Sum7, Sum2, Sum6)
  c->we   = c->obs ? c->x6 : 0.0;                                       // [OBSERVADOR] We = x6, perturbacao estimada (ObsW)
  c->ucmd = c->uc - c->we;                                              // [CONTROLADOR] ucmd = uc - We (Sum9)
  c->u    = prj2_sat(c->ucmd, 0.0, c->umax);                            // [CONTROLADOR] saturacao do atuador (Sat.)
  const int integra = !c->aw || (c->u == c->ucmd);                      // [ANTI-WINDUP] so integra se nao saturou (u == ucmd)
  const double n5 = P2_KP * c->uc;                                      // [OBSERVADOR] entrada do modelo: Kp*u_c (N5)
  const double x1n = c->x1e - (P2_TS / P2_TP1) * c->x1e + n5 + P2_L1 * Ee;   // [OBSERVADOR] modelo: modo de Tp1 + L1*Ee
  const double x2n = c->x2e - (P2_TS / P2_TP2) * c->x2e + n5 + P2_L2 * Ee;   // [OBSERVADOR] modelo: modo de Tp2 + L2*Ee
  const double x3n = P2_AM * (P2_TS / P2_TP1) * c->x1e + P2_BM * (P2_TS / P2_TP2) * c->x2e + P2_L3 * Ee;   // [OBSERVADOR] modelo: 1o atraso + L3*Ee
  const double x4n = c->x3e + P2_L4 * Ee;                                     // [OBSERVADOR] modelo: 2o atraso (y estimado) + L4*Ee
  const double x6n = P2_C2 * c->x6 - c->x5 + P2_LO1 * Ee;   // [OBSERVADOR] gerador de senoide em w0 + Lo1*Ee (P2_C2 = 2cos(w0 Ts))
  const double x5n = c->x6 + P2_LO2 * Ee;                   // [OBSERVADOR] gerador de senoide + Lo2*Ee
  if (integra) c->xi += r - y;                              // [CONTROLADOR] [ANTI-WINDUP] integrador xi += r - y (canal I)
  c->x1e = x1n; c->x2e = x2n; c->x3e = x3n; c->x4e = x4n; c->x5 = x5n; c->x6 = x6n;   // [OBSERVADOR] estados para k+1
  return c->u;
}

// Entrada sem solavanco: estados de regime com a planta parada em y0 e o atuador em u0, referencia r.
// Mesmas contas do prj2_g4_equilibrio.m. O modelo nao tem Ta, entao em regime Ee != 0 (o "DC" que
// sobra fica no observador e no integrador). No primeiro passo o controle devolve exatamente u0.
static inline void prj2_inicia(Prj2Ctrl *c, double y0, double u0, double r) {   // [CONTROLADOR] [OBSERVADOR] partida sem solavanco
  const double S  = P2_AM * P2_L1 + P2_BM * P2_L2 + P2_L3 + P2_L4;
  const double g  = c->obs ? (P2_LO1 - P2_LO2) / (2.0 - P2_C2) : 0.0;
  const double Ee = (y0 - P2_KP * u0) / (1.0 + S + P2_KP * g);
  const double uc = u0 + g * Ee;
  c->x1e = (P2_TP1 / P2_TS) * (P2_KP * uc + P2_L1 * Ee);
  c->x2e = (P2_TP2 / P2_TS) * (P2_KP * uc + P2_L2 * Ee);
  c->x3e = P2_AM * (P2_TS / P2_TP1) * c->x1e + P2_BM * (P2_TS / P2_TP2) * c->x2e + P2_L3 * Ee;
  c->x4e = c->x3e + P2_L4 * Ee;
  c->x6  = (P2_LO1 - P2_LO2) * Ee / (2.0 - P2_C2);
  c->x5  = c->x6 + P2_LO2 * Ee;
  c->xi  = (uc - P2_NB * r + P2_K1 * c->x1e + P2_K2 * c->x2e + P2_K3 * c->x3e + P2_K4 * c->x4e) / P2_KI;
  c->uc = uc; c->we = c->obs ? c->x6 : 0.0; c->ucmd = u0; c->u = u0; c->ee = Ee;
}

// Liga/desliga a subtracao de We sem solavanco: o integrador absorve o degrau de x6 no controle.
static inline void prj2_troca_obs(Prj2Ctrl *c, int obs) {   // [OBSERVADOR] comando OBS 0/1
  obs = obs ? 1 : 0;
  if (obs == c->obs) return;
  c->xi += (obs ? c->x6 : -c->x6) / P2_KI;
  c->obs = obs;
}

#endif
