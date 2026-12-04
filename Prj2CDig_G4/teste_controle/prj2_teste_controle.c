// prj2_teste_controle.c - roda o prj2_controle.h (o mesmo codigo do firmware) no PC com o r e o y
// amostrados do Simulink (prj2_exporta_amostras.m) e compara u, xi, x6 e x4e amostra por amostra.
// Compilar:  gcc -O2 -I../prj2_g4_firmware prj2_teste_controle.c -o prj2_teste_controle -lm
// Rodar:     prj2_teste_controle amostras.txt
#include <stdio.h>
#include <math.h>
#include "prj2_controle.h"

int main(int argc, char **argv) {
  if (argc < 2) { printf("uso: %s amostras.txt\n", argv[0]); return 1; }
  FILE *f = fopen(argv[1], "r");
  if (!f) { printf("nao abriu %s\n", argv[1]); return 1; }
  int aw, obs; double umax, y0, u0, r0;
  if (fscanf(f, "%d %d %lf %lf %lf %lf", &aw, &obs, &umax, &y0, &u0, &r0) != 6) return 1;
  Prj2Ctrl c = {0};
  c.aw = aw; c.obs = obs; c.umax = umax;
  prj2_inicia(&c, y0, u0, r0);
  int k, n = 0, ksat = 0, kmax = 0; double t, r, y, us, xis, x6s, x4s;
  double du = 0, dxi = 0, dx6 = 0, dx4 = 0, umx = 0;
  while (fscanf(f, "%d %lf %lf %lf %lf %lf %lf %lf", &k, &t, &r, &y, &us, &xis, &x6s, &x4s) == 8) {
    // estados ANTES do passo = saidas dos Unit Delay no instante k*Ts
    if (fabs(c.xi - xis) > dxi) dxi = fabs(c.xi - xis);
    if (fabs(c.x6 - x6s) > dx6) dx6 = fabs(c.x6 - x6s);
    if (fabs(c.x4e - x4s) > dx4) dx4 = fabs(c.x4e - x4s);
    prj2_passo(&c, r, y);
    double e = fabs(c.ucmd - us);
    if (e > du) { du = e; kmax = k; }
    if (fabs(us) > umx) umx = fabs(us);
    if (c.u != c.ucmd) ksat++;
    n++;
  }
  fclose(f);
  printf("aw=%d obs=%d Sat=%.0f | %d amostras | amostras saturadas: %d\n", aw, obs, umax, n, ksat);
  printf("  max |u_C - u_Simulink| = %.3g (em k=%d; |u| max = %.0f)\n", du, kmax, umx);
  printf("  max |xi_C - xi_Simulink| = %.3g | |x6| %.3g | |x4e| %.3g\n", dxi, dx6, dx4);
  return 0;
}
