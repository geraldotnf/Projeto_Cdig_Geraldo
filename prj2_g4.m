% prj2_g4.m - Prj2CDig, Grupo 4: PI no espaco de estados com observador de perturbacoes senoidais
% Controle PI Anti-WindUp de Processo Termico com atenuacao de perturbacoes triangulares
% Baseado no Prj2CDig_m.m (Prof. Adolfo Bauchspiess, ENE/UnB), com o modelo P2DZ identificado no Prj1CDig.
%
% Rode SECAO POR SECAO (Ctrl+Enter). Precisa dos modelos do professor (Prj2CDig.slx, Prj2CDig_EEPI.slx,
% Prj2CDig_Obs.slx) no caminho: pasta Prj2_arquivos_professor_projeto2. Os modelos sao alterados so na
% memoria (perturbacao do cooler, triangulo) e NAO devem ser salvos.

%% 0) Configuracao: especificacoes do Grupo 4 e modelo do Prj1CDig
addpath(fullfile(fileparts(pwd), 'Prj2_arquivos_professor_projeto2'));
PO  = 45;            % ponto de operacao (C)  - Grupo 4 no Prj2CDig
Mp  = 15;            % sobrepasso (%)
Tr  = 20;            % tempo de subida 10-90 % (s)
w0  = 0.06544984694979;   % rad/s, periodo de 96 s (Grupo 4)
AmpW0 = 0.02;        % amplitude da quadrada que gera o triangulo (sem o fator .981/.654, que e dos grupos de 0.098)
Sat = 1024;          % saturacao do atuador = U_MAX do firmware
Ta  = 28.0;          % Ta efetivo (C) = Tp - Kp*u medido em regime (20/11: 28,0; o Ta medido era 25,7)
Wc  = -11.1;         % efeito do cooler em 1023 (C), medido no ensaio de 20/11: -8,8 em 40 C e -13,5 em 50 C

% Modelo P2DZ oficial do Prj1CDig (procest, particao i=12, fit 95,02 %)
Kp  = 0.0517343;  Tz = 108.275;  Tp1 = 131.113;  Tp2 = 25.084;  Td = 1.666;
Am  = (Tz-Tp1)/(Tp2-Tp1);   Bm = 1 - Am;          % forma modal: G = Kp*[Am/(Tp1 s+1) + Bm/(Tp2 s+1)] e^-Td s

Ts  = round(Td/2, 2);        % 0,83 s = Td/2 (o atraso vira 2 amostras); o firmware usa ts_ms = 830
Tid = 1;                     % amostragem da identificacao

% Condicoes iniciais dos modelos do professor
xs1i=0; xii=AmpW0; xs2i=0; x1i=0; x2i=0; x1ei=0; x2ei=0;

%% 1) Modelo discreto: forma modal (Euler) + 2 atrasos de Ts  (o mesmo do Prj2CDig_m.m)
ssE = ss([1-Ts/Tp1 0 0 0; 0 1-Ts/Tp2 0 0; Am*Ts/Tp1 Bm*Ts/Tp2 0 0; 0 0 1 0], [Kp;Kp;0;0], [0 0 0 1], 0, Ts);
zp  = tzero(ssE);            % zero do processo discreto: 1 - Ts/Tz (Euler leva s -> (z-1)/Ts)
fprintf('Ts = %.2f s | zero discreto do processo: %.6f (1-Ts/Tz = %.6f)\n', Ts, zp, 1-Ts/Tz);

%% 1b) Projeto continuo, sem atraso (passo 1 do roteiro)
% Modelo modal continuo (o mesmo do bloco 'Processo Termico'): x' = -x/Tp + Kp u, y = Am/Tp1 x1 + Bm/Tp2 x2,
% aumentado com a integral do erro, xi' = r - y. Polos: um sobre o zero do processo (-1/Tz) e o par de
% 2a ordem das especificacoes. Com Nb = 0 a malha fechada r -> y e exatamente de 2a ordem
% (o zero do processo cancela o polo em -1/Tz).
zeta = -log(Mp/100)/sqrt(pi^2 + log(Mp/100)^2);
Acont = [-1/Tp1 0; 0 -1/Tp2];  Bcont = [Kp; Kp];  Ccont = [Am/Tp1 Bm/Tp2];
Aac = [Acont zeros(2,1); -Ccont 0];  Bac = [Bcont; 0];
wnc = fzero(@(w) getfield(stepinfo(tf(w^2, [1 2*zeta*w w^2]), 'RiseTimeLimits', [0.1 0.9]), 'RiseTime') - Tr, 0.08);
sdc = -zeta*wnc + 1j*wnc*sqrt(1-zeta^2);
Kac = acker(Aac, Bac, [-1/Tz, sdc, conj(sdc)]);
Kc  = Kac(1:2);  Kic = -Kac(3);  Nbc = 0;
mfc = ss([Acont - Bcont*Kc, Bcont*Kic; -Ccont 0], [Bcont*Nbc; 1], [Ccont 0], 0);
Sc  = stepinfo(mfc, 'RiseTimeLimits', [0.1 0.9]);
fprintf('Continuo: wn=%.4f rad/s -> Mp=%.1f %%, Tr=%.1f s, ts(2%%)=%.1f s | Kc=[%.4g %.4g], Ki=%.4g\n', ...
        wnc, Sc.Overshoot, Sc.RiseTime, Sc.SettlingTime, Kc, Kic);

%% 2) Controlador aumentado (canal I) por alocacao de polos
% Estados aumentados: [x1 x2 x3 x4 xi], com xi[k+1] = xi[k] + r[k] - y[k].
Aa = [ssE.A zeros(4,1); -ssE.C 1];
Ba = [ssE.B; 0];
% Polos (como no Prj2CDig_m.m): 1o cancelado pelo zero de Nb, 2o sobre o zero do processo,
% par complexo das especificacoes (2a ordem), e o ultimo na origem.
zeta = -log(Mp/100)/sqrt(pi^2 + log(Mp/100)^2);          % 0,517 para Mp = 15 %
wn   = 0.085;                % rad/s: ajustado para Tr = 20 s no discreto com atraso (no continuo, secao 1b, wnc = 0,0836)
sd   = -zeta*wn + 1j*wn*sqrt(1-zeta^2);
p    = [-1/Tp2, -1/Tz, sd, conj(sd)];   % como no Prj2CDig_m.m: p = [-1/Tp2, -1/Tz, pv]; p = exp(Ts*p)
p    = exp(Ts*p);
p(5) = 0;                    % polo na origem; consequencia: K4 = Ki (o controle usa Ki*(xi - x4))
Ka   = acker(Aa, Ba, p);
Ki   = -Ka(5);   K = Ka(1:4);   % acker da u = -Ka*[x; xi], entao o ganho de xi e Ki = -Ka(5)
Nb   = -Ki/(p(1)-1);         % (Nb(z-1) + Ki)/(z-1): zero em z = 1 - Ki/Nb = p(1), que cancela o polo p(1)
% Malha fechada r -> y com os estados verdadeiros (equivale ao Prj2CDig_EEPI.slx)
Acl  = [ssE.A - ssE.B*K, ssE.B*Ki; -ssE.C 1];  Bcl = [ssE.B*Nb; 1];  Ccl = [ssE.C 0];
mf   = ss(Acl, Bcl, Ccl, 0, Ts);
Sk   = stepinfo(mf, 'RiseTimeLimits', [0.1 0.9]);
fprintf('Controlador: zeta=%.3f wn=%.3f -> Mp=%.1f %%, Tr=%.1f s, ts(2%%)=%.1f s\n', zeta, wn, Sk.Overshoot, Sk.RiseTime, Sk.SettlingTime);
fprintf('  K = [%.6g %.6g %.6g %.6g], Ki = %.6g, Nb = %.6g\n', K, Ki, Nb);

%% 3) Observador aumentado com o gerador de senoide em w0
% Gerador discreto: s1[k+1] = 2cos(w0 Ts) s1 - s2, s2[k+1] = s1 (autovalores e^{+-j w0 Ts})
Phi = [2*cos(w0*Ts) -1; 1 0];
Cd  = [1 0];                 % a perturbacao estimada s1 entra somada a u (perturbacao na entrada)
Pha = [ssE.A ssE.B*Cd; zeros(2,4) Phi];
Ca  = [ssE.C 0 0];
% Polos do observador: a mesma receita do Prj2CDig_m.m (polinomio de Vyshnegradsky em -25/Tp1, 6x).
% Um observador mais lento (por exemplo 6x os polos sd do controlador) deixa a dinamica interna do
% controlador instavel (|z| > 1) e a malha perde a estabilidade com a planta continua (ver secao 3b).
ov  = -25/Tp1*[1+1i, 1-1i, 1];
fo  = 6;                     % fator de velocidade do observador (o do professor)
o   = fo*[-1/Tp2, -1/Tz, -1/Tp1, ov];
o   = exp(Ts*o);
L   = place(Pha', Ca', o)';
Lo  = L(5:6);
fprintf('Observador (fo=%g): L = [%s], Lo = [%s]\n', fo, sprintf('%.6g ', L(1:4)), sprintf('%.6g ', Lo));

%% 3b) Robustez: controlador + observador (projetados no modelo de Euler) contra a planta continua
% A planta "verdadeira" e o P2DZ continuo com atraso, discretizado exatamente (ZOH). Varia-se o ganho e
% o atraso para ver a folga do projeto em relacao aos erros de identificacao.
s   = tf('s');
Gc  = @(g, dTd) Kp*g*(Tz*s+1)/((Tp1*s+1)*(Tp2*s+1))*exp(-(Td+dTd)*s);
Rb  = prj2_g4_robustez(ssE, K, Ki, Nb, L, w0, Ts, Gc(1, 0), 1);
Ac  = [ssE.A-ssE.B*K-L(1:4)*ssE.C, zeros(4,2); -Lo*ssE.C, Phi];
fprintf('Robustez: maior |polo| em malha fechada com a planta continua = %.4f (< 1: estavel)\n', Rb.pmax);
fprintf('  dinamica interna do controlador (A-BK-LC com o gerador): max|z| = %.3f\n', max(abs(eig(Ac))));
for g = [0.5 0.8 1.25 2], fprintf('  ganho x%.2f: %.4f\n', g, prj2_g4_robustez(ssE, K, Ki, Nb, L, w0, Ts, Gc(g, 0), 1).pmax); end
for d = [0.83 1.66], fprintf('  atraso +%.2f s: %.4f\n', d, prj2_g4_robustez(ssE, K, Ki, Nb, L, w0, Ts, Gc(1, d), 1).pmax); end

%% 3c) Refinamento (passo 9): observador com 2o gerador em 3w0 (o Ph3 comentado no Prj2CDig_m.m)
% O triangulo tem harmonicas impares; a 3a (1/9 da fundamental) passa pela malha com ganho ~0,26 e deixa
% ~0,17 C de erro, quase toda a faixa de 2 % do degrau de 10 C (0,2 C), e por isso o ts fica no limite.
% Com o 2o gerador a malha tem modelo interno em w0 e 3w0. We = s1 + s3 (as duas saidas somadas a u).
% Polos: os 6 do professor + 2 na faixa de -1/Tp2 (0,8 e 0,9 x fo/Tp2), como no vetor de 8 polos que ele
% deixou comentado; com eles a margem de disco fica igual ou melhor que a do observador so com w0.
% Resultado: na simulacao com o efeito do cooler proporcional a Tp (como na planta) o ts nao melhora e o
% erro no triangulo piora (0,34 C); por isso o firmware usa so o gerador em w0 do slx (estudo descartado).
Pht = [2*cos(3*w0*Ts) -1; 1 0];
Ph3 = [Pha [ssE.B; 0; 0]*Cd; zeros(2,6) Pht];
C3  = [Ca 0 0];
o3  = exp(Ts*[fo*[-1/Tp2, -1/Tz, -1/Tp1, ov], fo*[-0.8/Tp2, -0.9/Tp2]]);
L3w = place(Ph3', C3', o3)';    % 8 ganhos do observador com 3w0 (nao confundir com L(3) = P2_L3)
fprintf('Observador com 3w0: L3w = [%s]\n', sprintf('%.6g ', L3w));
Rb3 = prj2_g4_robustez(ssE, K, Ki, Nb, L3w, w0, Ts, Gc(1, 0), 1);
fprintf('  maior |polo| em malha fechada com a planta continua = %.4f; PM %.1f, GM %.1f dB\n', Rb3.pmax, Rb3.Pm, Rb3.Gm);
for g = [0.5 2], fprintf('  ganho x%.2f: %.4f\n', g, prj2_g4_robustez(ssE, K, Ki, Nb, L3w, w0, Ts, Gc(g, 0), 1).pmax); end
fprintf('  atraso +1.66 s: %.4f\n', prj2_g4_robustez(ssE, K, Ki, Nb, L3w, w0, Ts, Gc(1, 1.66), 1).pmax);

%% 4) Simulacao do controlador com estados verdadeiros (Prj2CDig_EEPI.slx)
open_system('Prj2CDig_EEPI'); sim('Prj2CDig_EEPI');

%% 5) Observador sozinho (Prj2CDig_Obs.slx) e espectro da perturbacao (show_fft_W.m)
N = 1024 + 48;
open_system('Prj2CDig_Obs'); sim('Prj2CDig_Obs');

%% 6) Simulacao completa (Prj2CDig.slx): canal I + realimentacao de estados + observador senoidal + anti-windup
% O modelo do professor e alterado so na memoria (NAO salve ao fechar): perturbacao do cooler Wc no lugar
% de -20, triangulo no lugar da senoide e partida em regime em R = PO - 5, como no ensaio, que comeca com a
% planta regulada (o prj2_g4_sim faz isso). Metricas do roteiro: tr, Mp e ts a partir da transicao de
% 2800 s (ts dentro de 2800-3000 s, antes do fim do triangulo) e ISE de 2100 a 3000 s.
open_system('Prj2CDig');
texto = {'com Anti-WindUp, com ObsW', 'com Anti-WindUp, sem ObsW', 'sem Anti-WindUp, com ObsW', 'sem Anti-WindUp, sem ObsW'};
scopeConfig2 = get_param('Prj2CDig/Prj2CDig', 'ScopeConfiguration');
scopeConfig2.ActiveDisplay = 2;  scopeConfig2.YLimits = [PO-10 PO+10];
Rsim = cell(2, 2);
for i = 0:1          % i: 0 = com anti-windup
    for j = 0:1      % j: 0 = com observador senoidal
        scopeConfig2.Title = texto{2*i+j+1};
        Rsim{i+1, j+1} = prj2_g4_sim(1-i, 1-j, 1, true, 'Prj2CDig');
        disp(['Simulado: ', texto{2*i+j+1}, ' (veja o scope). Enter para continuar.']); pause
    end
end
% Perturbacao senoidal (Ref3) no lugar do triangulo, com AW e ObsW
Rsen = prj2_g4_sim(1, 1, 0, true, 'Prj2CDig');

%% 6b) Saturacao forcada: com Sat = 1024 o projeto nao satura e o anti-windup nao chega a agir.
% Para ver o efeito dele, repete com Sat = 700 (satura so nos transitorios).
Sat = 700;
for i = 0:1, for j = 0:1, prj2_g4_sim(1-i, 1-j, 1, true, 'Prj2CDig'); end, end
Sat = 1024;
close_system('Prj2CDig', 0);     % descarta as alteracoes feitas na memoria

%% 7) Ganhos para o firmware (gera prj2_g4_firmware/prj2_ganhos.h)
f = fopen(fullfile('prj2_g4_firmware', 'prj2_ganhos.h'), 'w');
fprintf(f, '// Gerado pelo prj2_g4.m (Prj2CDig, Grupo 4). Nao edite a mao: rode a secao 7 de novo.\n');
fprintf(f, '// Modelo: Kp=%.7g Tz=%.7g Tp1=%.7g Tp2=%.7g Td=%.7g | Ts=%.4g s\n', Kp, Tz, Tp1, Tp2, Td, Ts);
fprintf(f, '// Controlador: zeta=%.4f wn=%.4f rad/s | Observador: fo=%g\n', zeta, wn, fo);
nomes = {'P2_TS', Ts; 'P2_KP', Kp; 'P2_TP1', Tp1; 'P2_TP2', Tp2; 'P2_AM', Am; 'P2_BM', Bm; ...
         'P2_K1', K(1); 'P2_K2', K(2); 'P2_K3', K(3); 'P2_K4', K(4); 'P2_KI', Ki; 'P2_NB', Nb; ...
         'P2_L1', L(1); 'P2_L2', L(2); 'P2_L3', L(3); 'P2_L4', L(4); 'P2_LO1', Lo(1); 'P2_LO2', Lo(2); ...
         'P2_C2', 2*cos(w0*Ts)};
for k = 1:size(nomes, 1)
    fprintf(f, '#define %-7s %.17g\n', nomes{k,1}, nomes{k,2});
end
fclose(f);
fprintf('Gravado prj2_g4_firmware/prj2_ganhos.h\n');
