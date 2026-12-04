// =============================================================================
// Prj1CDig - Grupo 4 - firmware v2: identificacao (PRBS) + PI anti-windup discreto
// ESP32-S3 N16R8 + ADS1115 | Arduino-ESP32 core 3.x + biblioteca "Adafruit ADS1X15"
// Mesmo hardware e pinagem do Manual de montagem (firmware v1).
//
// Novidades em relacao ao v1:
//  - Medicao continua no ADS (128 SPS): cada amostra e a media de todas as
//    conversoes do ULTIMO 1 s antes do instante de amostragem (~55 conversoes).
//    Media movel "integra e descarta": rejeita ruido e 50/60 Hz, e o atraso
//    (0,5 s) e o mesmo na identificacao (Ti = 1 s) e no controle (Ts = Td/2),
//    entao o Td identificado ja vale para o projeto.
//  - Media movel causal opcional de MA_N amostras para o controle (comando MA).
//  - Modos: manual, rele (acha u do ponto de operacao), PRBS embarcado,
//    PI regulando em r fixo e ENSAIO (mesmo perfil do Prj1CDig.slx).
//  - PI discreto com anti-windup por integracao condicional (igual ao Simulink),
//    liga/desliga por comando, partida sem solavanco (bumpless).
//
// Comandos (115200 baud, terminar com Enter; maiusculas ou minusculas):
//   U <u>                  manual: aquecedor = u (0..U_MAX)
//   W <w>                  cooler = w (0..1023)
//   F <r> [h] [A]          rele em torno de r graus C (histerese h, padrao 0.25; amplitude A
//                          do degrau, padrao U_MAX). A media de u em ciclos inteiros e o u0 do PO,
//                          qualquer que seja A, mas A menor da oscilacao menor e Kp mais confiavel.
//   P <u0> <du> <Tb> <b> [dur_s]   PRBS: u0 +- du, bit de Tb s, LFSR de b bits (5..10);
//                          ao fim de dur_s volta a manual com u = u0. A recorrencia do LFSR
//                          e a mesma do prbs.m do professor (a menos da semente), entao a
//                          sequencia aplicada pode ser reproduzida no MATLAB com prbs(N,b,Tb).
//   TS <ms>                periodo de amostragem do controle (padrao 1000)
//   K <KP> <KI>            ganhos do PI discreto: u = KP e + I, I += KI*Ts*e
//   AW <0|1>               anti-windup desligado / ligado
//   MA <N>                 media movel causal de N amostras na realimentacao (1 = sem)
//   R <r>                  PI regulando em r (cooler mantem o ultimo W)
//   E <PO> <amp> <per> <wc> <wtri>  ENSAIO de 3600 s: r = PO + amp*quadrada(per);
//                          cooler: 0 ate 1000 s, wc depois, wc + wtri*triangulo
//                          (periodo 96 s) entre 1800 e 3000 s. Ao fim: PI em PO, w = 0.
//   UMAX <u>               limite do atuador (ate U_MAX_HARD)
//   S                      para tudo (u = 0, w = 0)
//   ?                      imprime o estado
// Saida: uma linha CSV por amostra:
//   t_s,modo,te,r,Tp,Tp_f,Ta,u,uc,w,I,aw,n
//   modo: 0 manual, 1 rele, 2 PRBS, 3 PI, 4 ENSAIO | te: tempo do ensaio (-1 fora dele)
//   Tp: media do periodo | Tp_f: Tp apos a media movel MA_N (o que o PI usa)
//   u: comando aplicado (saturado) | uc: saida do PI antes da saturacao | n: conversoes
// =============================================================================
#include <Wire.h>
#include <Adafruit_ADS1X15.h>

// ---------------- Pinagem (igual ao v1) ----------------
#define PIN_I2C_SCL   4
#define PIN_I2C_SDA   5
#define PIN_HEATER   21
#define PIN_COOLER   47

// ---------------- PWM ----------------
#define CH_HEATER     0
#define CH_COOLER     2
#define HEATER_FREQ   1000
#define HEATER_BITS   12          // u: 0..4095
#define COOLER_FREQ   25000
#define COOLER_BITS   10          // w: 0..1023
#define W_MAX         1023

// ---------------- Seguranca ----------------
#define U_MAX_HARD    1400        // nunca passar disso (~34 % de duty, ~0,33 W por resistor)
#define T_CORTE       75.0f        // ensaio vai ate 65 C; 10 C de folga
#define T_MIN_VALIDA  -5.0f

// ---------------- Amostragem ----------------
#define MA_MAX        32
#define JANELA_MS     1000        // media das conversoes no ultimo 1 s de cada periodo

Adafruit_ADS1115 ads;

enum Modo { MANUAL = 0, RELE = 1, PRBS = 2, PI_FIXO = 3, ENSAIO = 4 };
Modo modo = MANUAL;

float    U_MAX   = 1024;          // saturacao do atuador = Sat do Simulink
float    u       = 0;             // comando aplicado ao aquecedor
float    uc      = 0;             // saida do PI antes da saturacao
float    w       = 0;             // comando do cooler
uint32_t ts_ms   = 1000;          // periodo de amostragem
uint32_t proxima = 0;
uint32_t t0_ensaio = 0;

// medicao (integra e descarta)
double  somaTp = 0, somaTa = 0;
uint32_t nConv = 0;
float   Tp = 0, Ta = 0, Tp_f = 0;
float   histMA[MA_MAX];
int     MA_N = 1, iMA = 0, nMA = 0;

// rele
float r = 60, histerese = 0.25f, u_med = 0;
float u_rele = 0;              // amplitude do rele; 0 = usa U_MAX

// PRBS
float    p_u0 = 0, p_du = 0;
uint32_t p_tb = 60, p_dur = 0, p_t = 0;
int      p_b = 7;
uint16_t lfsr = 1;
int      p_bit = 1;

// PI
float KP = 0, KI = 0, I = 0;
bool  antiwindup = true;

// ENSAIO
float e_PO = 60, e_amp = 5, e_per = 800, e_wc = 0, e_wtri = 0;
const float E_TW = 1000, E_TTRI0 = 1800, E_TTRI1 = 3000, E_FIM = 3600;
const float E_PER_TRI = 96.0f;    // Grupo 4: w0 = 0.0654 rad/s -> 96 s

// ----------------------------------------------------------------------------
void aplica() {
  if (Tp > T_CORTE || Tp < T_MIN_VALIDA) { u = 0; modo = MANUAL; }
  u = constrain(u, 0, U_MAX);
  w = constrain(w, 0, W_MAX);
  ledcWrite(PIN_HEATER, (uint32_t)lroundf(u));
  ledcWrite(PIN_COOLER, (uint32_t)lroundf(w));
}

void mede_continuo() {           // chamada sempre que sobra tempo no loop()
  int16_t a = ads.readADC_Differential_0_1();
  int16_t b = ads.readADC_Differential_2_3();
  somaTp += ads.computeVolts(a) * 100.0;   // 10 mV/grau C
  somaTa += ads.computeVolts(b) * 100.0;
  nConv++;
}

int lfsr_bit() {                 // mesma recorrencia do prbs.m (Aguirre) fornecido pelo professor:
  uint16_t fb;                   // x_novo = [xor(x(b), x(b-j))  x(1..b-1)], saida = x(b)
  switch (p_b) {                 // j: 2 (b=5), 1 (b=6), 3 (b=7), 4 (b=9), 3 (b=10)
    case 5:  fb = ((lfsr >> 4) ^ (lfsr >> 2)) & 1; break;                       // x5 ^ x3
    case 6:  fb = ((lfsr >> 5) ^ (lfsr >> 4)) & 1; break;                       // x6 ^ x5
    case 8:  fb = ((lfsr >> 7) ^ (lfsr >> 5) ^ (lfsr >> 4) ^ (lfsr >> 3)) & 1; break;
             // b=8: o prbs.m avisa que nao e sequencia-m; aqui ficam os taps 8,6,5,4 (comprimento maximo)
    case 9:  fb = ((lfsr >> 8) ^ (lfsr >> 4)) & 1; break;                       // x9 ^ x5
    case 10: fb = ((lfsr >> 9) ^ (lfsr >> 6)) & 1; break;                       // x10 ^ x7
    default: fb = ((lfsr >> 6) ^ (lfsr >> 3)) & 1; break;                       // b=7: x7 ^ x4
  }
  int saida = (lfsr >> (p_b - 1)) & 1;
  lfsr = ((lfsr << 1) | fb) & ((1u << p_b) - 1);
  return saida;
}

float tri01(float te) {          // triangulo 0..1..0, periodo E_PER_TRI, fase global (igual ao Simulink)
  float f = fmodf(te, E_PER_TRI) / E_PER_TRI;
  return f < 0.5f ? 2 * f : 2 - 2 * f;
}

void passo_PI(float ref) {
  float Ts = ts_ms / 1000.0f;
  float e = ref - Tp_f;
  float u_atual = KP * e + I;                   // saida com o integrador atual
  bool satura = (u_atual > U_MAX) || (u_atual < 0);
  if (!(antiwindup && satura)) I += KI * Ts * e; // integracao condicional
  uc = KP * e + I;
  u = constrain(uc, 0, U_MAX);
}

void entra_PI(float ref) {       // bumpless: integrador assume o u atual
  I = (modo == RELE) ? u_med : u;
  I -= KP * (ref - Tp_f);
}

void imprime_estado() {
  Serial.printf("# modo=%d U_MAX=%.0f ts_ms=%lu KP=%.4f KI=%.5f AW=%d MA_N=%d r=%.2f u_med=%.1f I=%.1f\n",
                (int)modo, U_MAX, (unsigned long)ts_ms, KP, KI, (int)antiwindup, MA_N, r, u_med, I);
}

void comando(String s) {
  s.trim(); s.toUpperCase();
  if (s.length() == 0) return;
  char cmd[8] = {0};
  float a = 0, b = 0, c = 0, d = 0, e = 0;
  int n = sscanf(s.c_str(), "%7s %f %f %f %f %f", cmd, &a, &b, &c, &d, &e);
  String C = String(cmd);
  if (C == "U" && n >= 2)      { modo = MANUAL; u = a; }
  else if (C == "W" && n >= 2) { w = a; }
  else if (C == "F" && n >= 2) { modo = RELE; r = a; if (n >= 3) histerese = b;
                                 u_rele = (n >= 4) ? constrain(c, 0.0f, (float)U_MAX) : 0.0f; u_med = u; }
  else if (C == "P" && n >= 5) {
    p_u0 = a; p_du = b; p_tb = (uint32_t)c; p_b = constrain((int)d, 5, 10);
    p_dur = (n >= 6) ? (uint32_t)e : 0; p_t = 0; lfsr = 1; ts_ms = 1000; modo = PRBS;
  }
  else if (C == "TS" && n >= 2) { ts_ms = constrain((uint32_t)a, 200, 20000); }
  else if (C == "K" && n >= 3)  { KP = a; KI = b; }
  else if (C == "AW" && n >= 2) { antiwindup = (a != 0); }
  else if (C == "MA" && n >= 2) { MA_N = constrain((int)a, 1, MA_MAX); nMA = 0; iMA = 0; }
  else if (C == "R" && n >= 2)  {             // degrau de referencia se ja estiver em PI
    if (modo != PI_FIXO && modo != ENSAIO) entra_PI(a);
    r = a; modo = PI_FIXO;
  }
  else if (C == "E" && n >= 6)  {
    e_PO = a; e_amp = b; e_per = c; e_wc = d; e_wtri = e;
    if (modo != PI_FIXO && modo != ENSAIO) entra_PI(e_PO);
    r = e_PO; t0_ensaio = millis(); modo = ENSAIO;
  }
  else if (C == "UMAX" && n >= 2) { U_MAX = constrain(a, 0, U_MAX_HARD); }
  else if (C == "S") { modo = MANUAL; u = 0; w = 0; }
  else if (C == "?") { imprime_estado(); return; }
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
  ledcAttachChannel(PIN_HEATER, HEATER_FREQ, HEATER_BITS, CH_HEATER);
  ledcAttachChannel(PIN_COOLER, COOLER_FREQ, COOLER_BITS, CH_COOLER);
  ledcWrite(PIN_HEATER, 0);
  ledcWrite(PIN_COOLER, 0);

  Serial.begin(115200);
  Wire.begin(PIN_I2C_SDA, PIN_I2C_SCL);
  Wire.setClock(400000);
  while (!ads.begin(0x48, &Wire)) {
    Serial.println("# ADS1115 nao encontrado em 0x48");
    delay(1000);
  }
  ads.setGain(GAIN_TWO);                    // +-2,048 V -> 62,5 uV = 0,006 grau C
  ads.setDataRate(RATE_ADS1115_128SPS);     // ~55 pares Tp/Ta por segundo

  // primeira leitura para iniciar os filtros
  for (int i = 0; i < 16; i++) mede_continuo();
  Tp = somaTp / nConv; Ta = somaTa / nConv; Tp_f = Tp;
  somaTp = somaTa = 0; nConv = 0;

  Serial.println("t_s,modo,te,r,Tp,Tp_f,Ta,u,uc,w,I,aw,n");
  proxima = millis() + ts_ms;
}

void loop() {
  le_serial();
  if ((int32_t)(millis() - proxima) < 0) {
    if ((int32_t)(proxima - millis()) <= JANELA_MS) mede_continuo();
    return;
  }
  proxima += ts_ms;

  // ---- fecha o periodo: media de todas as conversoes ----
  uint32_t n = nConv;
  if (n > 0) { Tp = somaTp / n; Ta = somaTa / n; }
  somaTp = somaTa = 0; nConv = 0;

  // ---- media movel causal de MA_N amostras (realimentacao) ----
  histMA[iMA] = Tp; iMA = (iMA + 1) % MA_N; if (nMA < MA_N) nMA++;
  float s = 0; for (int i = 0; i < nMA; i++) s += histMA[i];
  Tp_f = s / nMA;

  float te = -1;
  uc = u;
  switch (modo) {
    case MANUAL: break;
    case RELE:
      if (Tp_f < r - histerese) u = (u_rele > 0) ? u_rele : U_MAX;
      else if (Tp_f > r + histerese) u = 0;
      u_med += (u - u_med) * (ts_ms / 1000.0f) / 300.0f;   // media exponencial ~5 min
      uc = u;
      break;
    case PRBS:
      if (p_t % p_tb == 0) p_bit = lfsr_bit();
      u = p_u0 + (p_bit ? p_du : -p_du);
      uc = u;
      p_t++;
      if (p_dur && p_t >= p_dur) { modo = MANUAL; u = p_u0; }
      break;
    case PI_FIXO:
      passo_PI(r);
      break;
    case ENSAIO: {
      te = (millis() - t0_ensaio) / 1000.0f;
      r = e_PO + ((fmodf(te, e_per) < e_per / 2) ? e_amp : -e_amp);
      if (te < E_TW) w = 0;
      else if (te >= E_TTRI0 && te < E_TTRI1) w = e_wc + e_wtri * tri01(te);
      else w = e_wc;
      passo_PI(r);
      if (te >= E_FIM) { modo = PI_FIXO; r = e_PO; w = 0; }
      break;
    }
  }
  aplica();

  Serial.printf("%.2f,%d,%.1f,%.2f,%.4f,%.4f,%.4f,%.1f,%.1f,%.0f,%.1f,%d,%lu\n",
                millis() / 1000.0, (int)modo, te, r, Tp, Tp_f, Ta, u, uc, w, I, (int)antiwindup, (unsigned long)n);
}
