// =============================================================================
// Prj2CDig - Grupo 4 - controle no espaco de estados com canal I, observador de perturbacoes
// senoidais (w0 = 0,0654 rad/s, periodo 96 s) e anti-windup.
// ESP32-S3 N16R8 + ADS1115 | Arduino-ESP32 core 3.x + biblioteca "Adafruit ADS1X15"
// Mesmo hardware, pinagem e medicao do firmware do Prj1CDig.
//
//  - Lei de controle e observador em prj2_controle.h (double), com as equacoes do Prj2CDig.slx;
//    ganhos em prj2_ganhos.h, gerado pela secao 7 do prj2_g4.m. O mesmo prj2_controle.h e testado
//    no PC contra o Simulink (pasta teste_controle).
//  - Medicao: cada amostra e a media de todas as conversoes do ADS (128 SPS) no periodo (integra e
//    descarta), como no Prj1CDig, onde o modelo foi identificado.
//  - Aquecedor com PWM de 14 bits a 1 kHz (o maximo do LEDC do ESP32-S3: SOC_LEDC_TIMER_BIT_WIDTH = 14;
//    16 bits nao configura o canal e o aquecedor fica desligado). O u continua na escala do Prj1CDig
//    (0..4095 = 0..100 % de duty, a escala em que Kp foi identificado); o PWM recebe u*4.
//  - Entrada sem solavanco: ao sair do modo manual, observador e integrador assumem o regime da
//    planta em (Tp, u) atuais.
//
// Comandos (115200 baud, terminar com Enter; maiusculas ou minusculas):
//   U <u>                 manual: aquecedor = u (0..U_MAX)
//   W <w>                 cooler = w (0..1023)
//   R <r>                 controle EE regulando em r (entra sem solavanco; se ja estiver no EE, degrau em r)
//   E <PO> <amp> <per> <wc> <wtri>   ENSAIO de 3600 s (mesmo perfil do Prj2CDig.slx):
//                         r = PO + amp*quadrada(per) -> use amp NEGATIVO (-5) para comecar em PO - 5,
//                         como o Signal Generator do Simulink; cooler: 0 ate 1000 s, wc depois,
//                         wc + wtri*triangulo(0..1, periodo 96 s) entre 1800 e 3000 s, wc ate 3600 s.
//                         Ao fim: EE em PO, w = 0.
//   TRI <0|1>             forma do triangulo do cooler no ENSAIO: 0 = triangulo no PWM (w = wc + wtri*tri,
//                         como no Prj1CDig); 1 = triangulo na PERTURBACAO W em graus C, como no Prj2CDig.slx
//                         (W/W(wc) = 1,02 - 0,96*tri, limitado a 1), invertendo a curva estatica do cooler
//                         (tabela COOLER_W/COOLER_F); wtri e ignorado. O cooler quase nao resfria com PWM
//                         baixo, entao o triangulo no PWM vira uma perturbacao achatada, com 2a harmonica forte.
//   AW <0|1>              anti-windup desligado / ligado (padrao 1)
//   OBS <0|1>             subtracao da perturbacao estimada We (ObsW) desligada / ligada (padrao 1).
//                         O observador roda sempre; a troca e sem solavanco (o integrador absorve We).
//   MA <N>                media movel causal de N amostras na realimentacao (padrao 1 = sem)
//   UMAX <u>              saturacao do atuador (padrao 1024 = Sat do Simulink; ate U_MAX_HARD)
//   S                     para tudo (u = 0, w = 0, modo manual)
//   ?                     imprime estado e ganhos
// O periodo de amostragem e fixo em Ts = P2_TS (0,83 s = Td/2): os ganhos foram calculados para ele.
//
// Saida: uma linha CSV por amostra:
//   t_s,modo,te,r,Tp,Tp_f,Ta,u,ucmd,w,xi,we,ee,aw,obs,n
//   modo: 0 manual, 3 EE (regulando), 4 ENSAIO | te: tempo do ensaio (-1 fora dele)
//   Tp: media do periodo | Tp_f: apos a media movel MA_N (o que o controle usa)
//   u: comando aplicado (saturado) | ucmd = uc - We: antes da saturacao (nos CSV ate 23/11: coluna "uc")
//   xi: integral do erro | we: perturbacao estimada subtraida (x6, unidades de u) | ee: y - x4e
// =============================================================================
#include <Wire.h>
#include <Adafruit_ADS1X15.h>
#include "prj2_controle.h"   // [CONTROLADOR] [OBSERVADOR] [ANTI-WINDUP] estao neste arquivo (prj2_passo)

// ---------------- Pinagem (igual ao Prj1CDig) ----------------
#define PIN_I2C_SCL   4
#define PIN_I2C_SDA   5
#define PIN_HEATER   21
#define PIN_COOLER   47

// ---------------- PWM ---------------- [PWM]
#define CH_HEATER     0
#define CH_COOLER     2
#define HEATER_FREQ   1000
#define HEATER_BITS   14          // 0..16383 (maximo do ESP32-S3); u (escala 0..4095) vai multiplicado por 4
#define U_ESCALA      4.0
#define COOLER_FREQ   25000
#define COOLER_BITS   10          // w: 0..1023
#define W_MAX         1023

// ---------------- Seguranca ----------------
#define U_MAX_HARD    1400        // nunca passar disso (~34 % de duty)
#define T_CORTE       75.0f       // o ensaio vai ate ~52 C
#define T_MIN_VALIDA  -5.0f

// ---------------- Amostragem ----------------
#define MA_MAX        32
#define JANELA_MS     1000

Adafruit_ADS1115 ads;

enum Modo { MANUAL = 0, EE = 3, ENSAIO = 4 };
Modo modo = MANUAL;

const uint32_t ts_ms = (uint32_t)(P2_TS * 1000.0 + 0.5);   // 830 ms
double   U_MAX   = 1024;          // saturacao do atuador = Sat do Simulink
double   u       = 0;             // comando aplicado ao aquecedor
double   ucmd    = 0;             // comando antes da saturacao: ucmd = uc - We (ctrl.ucmd)
float    w       = 0;             // comando do cooler
uint32_t proxima = 0;
uint32_t t0_ensaio = 0;
float    r       = 45;

// medicao (integra e descarta)
double   somaTp = 0, somaTa = 0;
uint32_t nConv = 0;
float    Tp = 0, Ta = 0, Tp_f = 0;
float    histMA[MA_MAX];
int      MA_N = 1, iMA = 0, nMA = 0;

// controlador
Prj2Ctrl ctrl;

// ENSAIO
float e_PO = 45, e_amp = -5, e_per = 800, e_wc = 0, e_wtri = 0;
int   tri_lin = 0;                // 1 = triangulo linear em W (graus C), pela curva do cooler
// Curva estatica do cooler em 45 C (controle regulando, 20/11/2026, prj2_analise.py curva): efeito
// relativo W(w)/W(1023), com W(1023) = -11,1 C. Zona morta ate ~400 (W(200) e W(400) ~ 0).
const float COOLER_W[] = {0, 400, 600, 800, 1023};   // [TRIANGULO] curva medida do ventilador (PWM)
const float COOLER_F[] = {0, 0, 0.417f, 0.710f, 1.0f};
const int   COOLER_N = sizeof(COOLER_W) / sizeof(COOLER_W[0]);
const float E_TW = 1000, E_TTRI0 = 1800, E_TTRI1 = 3000, E_FIM = 3600;   // [ENSAIO] tempos do perfil (s)
const float E_PER_TRI = 96.0f;    // [TRIANGULO] Grupo 4: w0 = 0,0654 rad/s -> 96 s

// ----------------------------------------------------------------------------
void aplica() {                   // [PWM] aplica u e w nos PWM
  if (Tp > T_CORTE || Tp < T_MIN_VALIDA) { u = 0; modo = MANUAL; }   // [PWM] corte de seguranca
  if (u < 0) u = 0;
  if (u > U_MAX) u = U_MAX;
  w = constrain(w, 0, W_MAX);
  ledcWrite(PIN_HEATER, (uint32_t)lround(u * U_ESCALA));   // [PWM] aquecedor: duty = 4u (14 bits)
  ledcWrite(PIN_COOLER, (uint32_t)lroundf(w));             // [PWM] [TRIANGULO] ventilador (10 bits)
}

void mede_continuo() {            // [AQUISICAO] ADS1115 diferencial; chamada sempre que sobra tempo no loop()
  int16_t a = ads.readADC_Differential_0_1();
  int16_t b = ads.readADC_Differential_2_3();
  somaTp += ads.computeVolts(a) * 100.0;   // 10 mV/grau C
  somaTa += ads.computeVolts(b) * 100.0;
  nConv++;
}

float cooler_f(float wp) {        // [TRIANGULO] efeito relativo do cooler para o PWM wp (interpolacao linear)
  if (wp <= COOLER_W[0]) return COOLER_F[0];
  for (int i = 1; i < COOLER_N; i++)
    if (wp <= COOLER_W[i])
      return COOLER_F[i-1] + (COOLER_F[i] - COOLER_F[i-1]) * (wp - COOLER_W[i-1]) / (COOLER_W[i] - COOLER_W[i-1]);
  return COOLER_F[COOLER_N - 1];
}

float cooler_w(float f) {         // [TRIANGULO] inversa: PWM que da o efeito relativo f (tabela crescente)
  if (f <= COOLER_F[0]) return COOLER_W[0];
  for (int i = 1; i < COOLER_N; i++)
    if (f <= COOLER_F[i])
      return COOLER_W[i-1] + (COOLER_W[i] - COOLER_W[i-1]) * (f - COOLER_F[i-1]) / (COOLER_F[i] - COOLER_F[i-1]);
  return COOLER_W[COOLER_N - 1];
}

float tri01(float te) {           // [TRIANGULO] triangulo 0..1..0, periodo E_PER_TRI, fase global (igual ao Simulink)
  float f = fmodf(te, E_PER_TRI) / E_PER_TRI;
  return f < 0.5f ? 2 * f : 2 - 2 * f;
}

float ref_ensaio(float te) {      // [ENSAIO] quadrada: primeira metade do periodo em PO + amp
  return e_PO + ((fmodf(te, e_per) < e_per / 2) ? e_amp : -e_amp);
}

void entra_EE(float ref) {        // [CONTROLADOR] sem solavanco: regime em (Tp_f, u) atuais
  ctrl.umax = U_MAX;
  prj2_inicia(&ctrl, Tp_f, u, ref);
}

void imprime_estado() {
  Serial.printf("# modo=%d U_MAX=%.0f ts_ms=%lu AW=%d OBS=%d TRI=%d MA_N=%d r=%.2f u=%.2f xi=%.4f we=%.3f ee=%.5f\n",
                (int)modo, U_MAX, (unsigned long)ts_ms, ctrl.aw, ctrl.obs, tri_lin, MA_N, r, u, ctrl.xi, ctrl.we, ctrl.ee);
  Serial.printf("# K=[%.6g %.6g %.6g %.6g] Ki=%.6g Nb=%.6g L=[%.6g %.6g %.6g %.6g] Lo=[%.6g %.6g] Ts=%.3f\n",
                P2_K1, P2_K2, P2_K3, P2_K4, P2_KI, P2_NB, P2_L1, P2_L2, P2_L3, P2_L4, P2_LO1, P2_LO2, P2_TS);
}

void comando(String s) {
  s.trim(); s.toUpperCase();
  if (s.length() == 0) return;
  char cmd[8] = {0};
  float a = 0, b = 0, c = 0, d = 0, e = 0;
  int n = sscanf(s.c_str(), "%7s %f %f %f %f %f", cmd, &a, &b, &c, &d, &e);
  String C = String(cmd);
  bool controlando = (modo == EE || modo == ENSAIO);
  if (C == "U" && n >= 2)        { modo = MANUAL; u = a; }
  else if (C == "W" && n >= 2)   { w = a; }
  else if (C == "R" && n >= 2)   {
    if (!controlando) entra_EE(a);
    r = a; modo = EE;
  }
  else if (C == "E" && n >= 6)   {   // [ENSAIO] comando E <PO> <amp> <per> <wc> <wtri>
    e_PO = a; e_amp = b; e_per = c; e_wc = d; e_wtri = e;
    r = ref_ensaio(0);
    if (!controlando) entra_EE(r);
    t0_ensaio = millis(); modo = ENSAIO;
  }
  else if (C == "AW" && n >= 2)  { ctrl.aw = (a != 0); }               // [ANTI-WINDUP] comando AW 0/1
  else if (C == "TRI" && n >= 2) { tri_lin = (a != 0); }               // [TRIANGULO] comando TRI 0/1
  else if (C == "OBS" && n >= 2) { prj2_troca_obs(&ctrl, a != 0); }    // [OBSERVADOR] comando OBS 0/1
  else if (C == "MA" && n >= 2)  { MA_N = constrain((int)a, 1, MA_MAX); nMA = 0; iMA = 0; }
  else if (C == "UMAX" && n >= 2) { U_MAX = constrain(a, 0, U_MAX_HARD); ctrl.umax = U_MAX; }   // [ANTI-WINDUP] comando UMAX (limite da saturacao)
  else if (C == "S")             { modo = MANUAL; u = 0; w = 0; }
  else if (C == "?")             { imprime_estado(); return; }
  else { Serial.printf("# comando invalido: %s\n", s.c_str()); return; }
  Serial.printf("# ok: %s\n", s.c_str());
  imprime_estado();
}

void le_serial() {
  static String buf;
  while (Serial.available()) {
    char ch = Serial.read();
    if (ch == '\n' || ch == '\r') { if (buf.length()) comando(buf); buf = ""; }
    else if (buf.length() < 60) buf += ch;
  }
}

// ----------------------------------------------------------------------------
void setup() {
  // 1) cargas desligadas antes de tudo
  bool okH = ledcAttachChannel(PIN_HEATER, HEATER_FREQ, HEATER_BITS, CH_HEATER);
  bool okC = ledcAttachChannel(PIN_COOLER, COOLER_FREQ, COOLER_BITS, CH_COOLER);
  ledcWrite(PIN_HEATER, 0);
  ledcWrite(PIN_COOLER, 0);

  Serial.begin(115200);
  if (!okH) Serial.println("# ERRO: PWM do aquecedor nao configurado (frequencia/bits)");
  if (!okC) Serial.println("# ERRO: PWM do cooler nao configurado (frequencia/bits)");
  Wire.begin(PIN_I2C_SDA, PIN_I2C_SCL);
  Wire.setClock(400000);
  while (!ads.begin(0x48, &Wire)) {
    Serial.println("# ADS1115 nao encontrado em 0x48");
    delay(1000);
  }
  ads.setGain(GAIN_TWO);                    // [AQUISICAO] +-2,048 V -> 62,5 uV = 0,006 grau C
  ads.setDataRate(RATE_ADS1115_128SPS);     // [AQUISICAO] 128 conversoes por segundo

  for (int i = 0; i < 16; i++) mede_continuo();
  Tp = somaTp / nConv; Ta = somaTa / nConv; Tp_f = Tp;
  somaTp = somaTa = 0; nConv = 0;

  memset(&ctrl, 0, sizeof(ctrl));
  ctrl.aw = 1; ctrl.obs = 1; ctrl.umax = U_MAX;   // [ANTI-WINDUP] [OBSERVADOR] ligados por padrao

  Serial.println("t_s,modo,te,r,Tp,Tp_f,Ta,u,ucmd,w,xi,we,ee,aw,obs,n");
  proxima = millis() + ts_ms;
}

void loop() {
  le_serial();
  if ((int32_t)(millis() - proxima) < 0) {   // [AQUISICAO] amostragem fixa em Ts = 830 ms; enquanto espera, mede
    if ((int32_t)(proxima - millis()) <= JANELA_MS) mede_continuo();
    return;
  }
  proxima += ts_ms;

  // ---- fecha o periodo: media de todas as conversoes ---- [AQUISICAO] [FILTRO]
  uint32_t n = nConv;
  if (n > 0) { Tp = somaTp / n; Ta = somaTa / n; }
  somaTp = somaTa = 0; nConv = 0;

  // ---- media movel causal de MA_N amostras (realimentacao) ---- [FILTRO] MA = 1: nao usada
  histMA[iMA] = Tp; iMA = (iMA + 1) % MA_N; if (nMA < MA_N) nMA++;
  float s = 0; for (int i = 0; i < nMA; i++) s += histMA[i];
  Tp_f = s / nMA;

  float te = -1;
  ucmd = u;
  switch (modo) {
    case MANUAL: break;
    case EE:
      u = prj2_passo(&ctrl, r, Tp_f); ucmd = ctrl.ucmd;   // [CONTROLADOR] [OBSERVADOR] uma amostra (prj2_controle.h)
      break;
    case ENSAIO: {                // [ENSAIO] perfil do Prj2CDig.slx
      te = (millis() - t0_ensaio) / 1000.0f;   // [ENSAIO] tempo do ensaio
      r = ref_ensaio(te);                      // [ENSAIO] referencia quadrada 40/50 C
      if (te < E_TW) w = 0;                    // [ENSAIO] ventilador desligado ate 1000 s
      else if (te >= E_TTRI0 && te < E_TTRI1) {   // [TRIANGULO] de 1800 a 3000 s
        if (tri_lin) {            // [TRIANGULO] TRI 1: W = Wc*(1 + tri), tri = 0,02 - 0,96*tri01 (integral da quadrada do slx)
          float f = 1.02f - 0.96f * tri01(te);
          if (f > 1) f = 1;
          w = cooler_w(f * cooler_f(e_wc));
        } else w = e_wc + e_wtri * tri01(te);   // [TRIANGULO] TRI 0: triangulo direto no PWM
      }
      else w = e_wc;                           // [ENSAIO] ventilador constante (1000-1800 s e 3000-3600 s)
      u = prj2_passo(&ctrl, r, Tp_f); ucmd = ctrl.ucmd;   // [CONTROLADOR] [OBSERVADOR] uma amostra (prj2_controle.h)
      if (te >= E_FIM) { modo = EE; r = e_PO; w = 0; }   // [ENSAIO] fim: volta para R = PO, w = 0
      break;
    }
  }
  aplica();

  Serial.printf("%.2f,%d,%.1f,%.2f,%.4f,%.4f,%.4f,%.2f,%.2f,%.0f,%.4f,%.3f,%.5f,%d,%d,%lu\n",   // [CSV] uma linha por amostra para o logger
                millis() / 1000.0, (int)modo, te, r, Tp, Tp_f, Ta, u, ucmd, w,
                ctrl.xi, ctrl.we, ctrl.ee, ctrl.aw, ctrl.obs, (unsigned long)n);
}
