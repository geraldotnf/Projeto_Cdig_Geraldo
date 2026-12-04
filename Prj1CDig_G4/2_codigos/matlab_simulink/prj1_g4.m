% prj1_g4.m - Prj1CDig, Grupo 4 (PO = 60 C, Mp = 25 %, tp = 30 s, w0 = 0.065 rad/s)
% Controle PI Anti-WindUp de Processo Termico - ENE0167 Controle Digital
% Baseado no Prj1CDig_m.m (Prof. Adolfo Bauchspiess, ENE/UnB).
%
% Rode SECAO POR SECAO (Ctrl+Enter em cada %%). Precisa de:
%   System Identification Toolbox (procest), Control System Toolbox (sisotool),
%   Simulink, e os arquivos Prj1CDig.slx, Termico_FP.slx e Prj1CDig_d.slx
%   (o _d e a copia discreta montada conforme o tutorial).
%
% Para ensaiar o roteiro antes de ter os seus dados: arquivo = 'ma31500.mat'.

%% 0) Configuracao
clear; close all; clc
arquivo = 'prbs_g4_2026-10-26_16-12-27.csv';   % PRBS de 6 h do G4 (ou 'ma31500.mat')
PO  = 60;  Mp = 25;  tp = 30; % especificacoes do Grupo 4
Sat = 1024;                   % saturacao do atuador = U_MAX do firmware
Ti  = 1;                      % amostragem da identificacao (s)
M   = 5;                      % janela da media movel CENTRADA (amostras)
usaTa = true;                 % desconta a deriva da temperatura ambiente medida
Tb = 80;  bR = 9;             % bit (s) e registrador do comando P 531 119 80 9 21600 do G4
transitCSV = 600;             % s descartados no inicio do PRBS: so 12 min de U 531 antes do P,
                              % e Tp ainda subia 0,05 C/min
Tlento_max = 2000;            % particoes com Tz ou Tp1 acima disso sao o minimo degenerado (ver secao 3)
W   = 0;                      % perturbacao (nome usado no Prj1CDig_m.m)
Wc  = -16.4;                  % degrau de perturbacao do cooler (C), com o PWM do ensaio (W 1023): medido em 28/10
                              % em malha fechada, PI em 60 C (prj1_analise.py cooler): u 570 -> 876, Ta +0,55 C,
                              % W = -Kp*du - dTa = -16,4 C. Em 55 e 65 C os ensaios dao -12,8 e -16,9 C.
                              % Entra nos blocos Step2 (After) e Step1 (Before) dos dois modelos Simulink.
w0    = 0.06544984694979;     % Grupo 4: 0.065 rad/s -> periodo de 96 s
AmpW0 = 0.02;                 % NAO aplicar o fator .981/.654 do Prj1CDig_m.m: ele e dos
                              % grupos com w0 = 0.098. Com w0 = 0.065 e AmpW0 = 0.02, o
                              % triangulo (integral da quadrada) vai de 0 a -AmpW0*pi/w0 =
                              % -0.96 (a quadrada do Signal Generator comeca negativa); vezes
                              % -20 da +19.2, entao W varia entre -20 e -0.8 C entre 1800 e 3000 s.

%% 1) Leitura dos dados do ensaio PRBS (malha aberta)
if endsWith(arquivo, '.mat')
    load(arquivo);                                 % estrutura ma do professor
    um  = double(ma.signals(2).values(:));
    ym  = double(ma.signals(1).values(:));
    Tam = 28*ones(size(ym));  transit = 2000;  usaTa = false;
else
    T = readtable(arquivo);                        % colunas t_s,modo,te,r,Tp,Tp_f,Ta,u,uc,w,I,aw,n
    k = find(T.modo == 2);                         % so o MAIOR trecho continuo de PRBS (o ensaio
    ini = [1; find(diff(k) > 1) + 1];              % seco de 600 s pode estar no mesmo arquivo)
    fim = [ini(2:end) - 1; numel(k)];
    [~, j] = max(fim - ini);
    T = T(k(ini(j)):k(fim(j)), :);
    um = T.u;  ym = T.Tp;  Tam = T.Ta;  transit = transitCSV;
end
Ta = mean(Tam);                                    % Ta usada nos modelos Simulink
N  = length(um);  tm = (0:N-1)'*Ti;

%% 1b) Conferencia do PRBS aplicado (opcional, para o relatorio)
% O PRBS embarcado no firmware usa a MESMA recorrencia do prbs.m fornecido:
%   x_novo = [xor(x(b), x(b-j))  x(1:b-1)],  saida = x(b),  j = 3 para b = 7.
% Com b = 7 a sequencia tem periodo 127 bits; cada bit e mantido Tb segundos
% (comando P do firmware). A diferenca para o prbs.m e so a semente: o firmware
% parte de um estado fixo, e o prbs.m sorteia (rand). O trecho abaixo gera uma
% sequencia equivalente e compara o espectro com o u realmente aplicado.
if ~endsWith(arquivo, '.mat')
    yb = prbs(ceil(N/Tb)*Tb, bR, Tb);          % prbs.m do professor
    uref = mean(um) + (yb(1:N)'*2 - 1)*(max(um) - min(um))/2;
    figure('Name', 'PRBS: espectro');
    pwelch([um - mean(um), uref - mean(uref)], [], [], [], 1/Ti); legend('u aplicado', 'prbs.m');
    title(sprintf('PRBS b=%d, Tb=%d s - periodo %d bits (%.1f h), ensaio de %.1f h', ...
                  bR, Tb, 2^bR-1, (2^bR-1)*Tb/3600, N*Ti/3600));
end

%% 2) Media movel centrada nos DOIS sinais (nao cria atraso e nao distorce o modelo)
uf = movmean(um, M);
yf = movmean(ym, M);
if usaTa
    Taf = movmean(Tam, 301);                       % Ta muda devagar
    yf  = yf - (Taf - mean(Taf));                  % Ta entra em T com ganho 1
end
figure('Name', 'Dados PRBS');
subplot(2,1,1); plot(tm, ym, 'Color', [.7 .7 .7]); hold on; plot(tm, yf, 'r'); grid on
ylabel('Tp (C)'); legend('medido', sprintf('media movel M=%d', M));
subplot(2,1,2); stairs(tm, um); grid on; ylabel('u'); xlabel('t (s)');

%% 3) Identificacao P2DZ (procest) com escolha da melhor particao
ui = uf(transit:end);  yi = yf(transit:end);
uid = ui - mean(ui);   yid = yi - mean(yi);
melhor = -inf;
for i = 1:19
    len_id = ceil((100 - 5*i)/100*length(uid));
    data   = iddata(yid(1:len_id),   uid(1:len_id),   Ti);
    datav  = iddata(yid(len_id:end), uid(len_id:end), Ti);
    gi = procest(data, 'P2DZ');
    [~, fit] = compare(datav, gi);
    if iscell(fit), fit = fit{1}; end
    % Minimo degenerado: Tz e Tp1 enormes e quase iguais. O modo lento vira um "integrador" que absorve a
    % deriva da sala; no PRBS do G4 sem tratar Ta isso deu Td = 0,39 s (Ts = 0,2 s). Nao entra na escolha.
    deg = max([gi.Tp1 gi.Tp2]) > Tlento_max || abs(gi.Tz) > Tlento_max;
    fprintf('i=%2d (val %2d%%): fit %6.2f %%  Kp=%.5f Tz=%7.1f Tp1=%7.1f Tp2=%6.2f Td=%5.2f%s\n', ...
            i, 5*i, fit, gi.Kp, gi.Tz, gi.Tp1, gi.Tp2, gi.Td, repmat('  <- degenerado, ignorado', 1, deg));
    if ~deg && fit > melhor
        melhor = fit;  ge = gi;  ibest = i;  Lbest = len_id;
    end
end
data  = iddata(yid(1:Lbest),   uid(1:Lbest),   Ti);
datav = iddata(yid(Lbest:end), uid(Lbest:end), Ti);
figure('Name', 'Validacao');     compare(datav, ge);
title(sprintf('Validacao: %d %% dos dados, fit %.2f %%', 5*ibest, melhor));
figure('Name', 'Identificacao'); compare(data, ge);
Kp = ge.Kp;  Tz = ge.Tz;  Tp1 = ge.Tp1;  Tp2 = ge.Tp2;  Td = ge.Td;
fprintf('\nModelo P2DZ (particao i=%d):\n  Kp=%.6g  Tz=%.6g  Tp1=%.6g  Tp2=%.6g  Td=%.6g\n', ...
        ibest, Kp, Tz, Tp1, Tp2, Td);
% Se preferir os valores do prj1_analise.py id, sobrescreva aqui:
% Kp = ...; Tz = ...; Tp1 = ...; Tp2 = ...; Td = ...;

%% 4) Forma modal e parametros do modelo de principios fundamentais
Am = (Tz - Tp1)/(Tp2 - Tp1);   Bm = 1 - Am;
Ct = 0.0002;                       % capacitancia termica (mesmo valor do professor)
Ksoma = 1/(Ct*Tp1);                % (Ka+Kt+Kw)*Ct = 1/Tp1
Ka = Ksoma*1/14.1657;  Kw = Ksoma*4/14.1657;  Kt = Ksoma*9.1657/14.1657;  % mesma proporcao
Kp2 = 1/(Kt*Ct*Tp1);
Ts = Ti;                           % o Termico_FP usa Ts = amostragem dos dados
% Opcional: compara o modelo de principios fundamentais com o medido
% open_system('Termico_FP'); sim('Termico_FP');

%% 5) PI continuo pelo LGR (roteiro, item 4)
s = tf('s');
G = Kp*(Tz*s + 1)/((Tp1*s + 1)*(Tp2*s + 1));   G.InputDelay = Td;
zeta = -log(Mp/100)/sqrt(pi^2 + log(Mp/100)^2);
wn   = pi/(tp*sqrt(1 - zeta^2));
sd   = -zeta*wn + 1j*wn*sqrt(1 - zeta^2);          % polo dominante desejado
Gsd  = Kp*(Tz*sd + 1)/((Tp1*sd + 1)*(Tp2*sd + 1))*exp(-Td*sd);
phi  = -pi - angle(Gsd) + angle(sd);               % fase que o zero do PI precisa fornecer
phi  = mod(phi + pi, 2*pi) - pi;
zc   = -real(sd) + imag(sd)/tan(phi);              % zero do PI em s = -zc
Kc   = 1/abs((sd + zc)/sd*Gsd);                    % condicao de modulo
C    = Kc*(s + zc)/s;
Si   = stepinfo(feedback(C*G, 1));
fprintf('\nLGR continuo: zeta=%.4f wn=%.4f  zc=%.5f (Ti=%.1f s)  Kc=%.3f  ->  Mp=%.1f %%, tp=%.1f s\n', ...
        zeta, wn, zc, 1/zc, Kc, Si.Overshoot, Si.PeakTime);
% Item 4b: abra o sisotool, arraste o zero e o ganho ate Mp e tp ficarem no alvo
% olhando degrau de referencia, degrau de perturbacao e U/R. Depois anote zc e Kc.
controlSystemDesigner('rlocus', G, C);

%% 5b) Valores ajustados do PI continuo (do sisotool ou do prj1_analise.py pi)
% zc = ...; Kc = ...;   % <<< valores da SUA planta (sisotool ou prj1_analise.py pi)
% Referencia G4 (modelo i=12, ajuste fino do prj1_analise.py pi): zc = 0.14015; Kc = 35.469 -> Mp 24.7 %, tp 30.1 s
% (com o modelo do professor, ma31500, saia zc = 0.0565 e Kc = 55.83)
C  = Kc*(s + zc)/s;
Si = stepinfo(feedback(C*G, 1));
fprintf('PI continuo ajustado: Mp=%.1f %%, tp=%.1f s\n', Si.Overshoot, Si.PeakTime);
KP = Kc;  KI = Kc*zc;                             % forma paralela do Prj1CDig.slx

%% 6) Simulink: PI continuo com e sem anti-windup (roteiro, item 5)
open_system('Prj1CDig');
% O modelo do professor tem -20 fixo na perturbacao: troca por Wc SO NA MEMORIA. NAO salve (Ctrl+S) este
% modelo, para nao alterar o arquivo original; ao fechar, responda "No" se o MATLAB perguntar.
set_param('Prj1CDig/Step2', 'After', 'Wc');
set_param('Prj1CDig/Step1', 'Before', 'Wc');
% Solver de passo fixo, tambem so na memoria. Com o ode23s (tolerancia 1e-8) do modelo, o caso COM anti-windup
% trava: a saturacao e a chave do anti-windup ficam ligando e desligando (chattering, 1000 cruzamentos por zero
% em 0,2 us). Com ode4 e passo de 0,05 s o caso sem anti-windup da o mesmo ISE do solver original (2568 x 2567).
set_param('Prj1CDig', 'SolverType', 'Fixed-step', 'Solver', 'ode4', 'FixedStep', '0.05');
set_param('Prj1CDig/Anti-WindUp', 'sw', '1');     % 1 = SEM anti-windup
sim('Prj1CDig');
scopeConfig1 = get_param('Prj1CDig/Prj1_Ta_W', 'ScopeConfiguration');
scopeConfig1.YLimits = [Wc-5 Ta+5];
scopeConfig2 = get_param('Prj1CDig/Prj1CDig', 'ScopeConfiguration');
scopeConfig2.ActiveDisplay = 1;  scopeConfig2.YLimits = [-200 1400];
scopeConfig2.ActiveDisplay = 2;  scopeConfig2.YLimits = [PO-15 PO+15];
scopeConfig2.YLabel = 'R, Y /C  sem Anti-WindUp';
disp('Anote o ISE (display) e salve o scope. Tecle Enter para rodar COM anti-windup.'); pause
set_param('Prj1CDig/Anti-WindUp', 'sw', '0');     % 0 = COM anti-windup
scopeConfig2.YLabel = 'R, Y /C  Anti-WindUp';
sim('Prj1CDig');

%% 7) PI discreto pelo LGR em z (roteiro, item 6)
Ts  = round(Td/2, 2);                             % Ts = Td/2
Gz  = c2d(G, Ts, 'zoh');                          % ZOH com atraso (fracionario tratado exatamente)
z   = tf('z', Ts);
zd  = exp(sd*Ts);                                 % polo desejado no plano z
Gzd = evalfr(absorbDelay(Gz), zd);
phi = -pi - angle(Gzd) + angle(zd - 1);   phi = mod(phi + pi, 2*pi) - pi;
zcd = real(zd) - imag(zd)/tan(phi);               % zero do PI em z = zcd
Kcd = 1/abs((zd - zcd)/(zd - 1)*Gzd);
Cz  = Kcd*(z - zcd)/(z - 1);
Si  = stepinfo(feedback(Cz*Gz, 1));
fprintf('\nLGR discreto (Ts=%.2f s): zd=%.4f%+.4fj  zcd=%.5f  Kcd=%.3f  ->  Mp=%.1f %%, tp=%.1f s\n', ...
        Ts, real(zd), imag(zd), zcd, Kcd, Si.Overshoot, Si.PeakTime);
controlSystemDesigner('rlocus', Gz, Cz);          % item 6b/6c: ajuste fino

%% 7b) Valores ajustados do PI discreto
% zcd = ...; Kcd = ...;   % <<< valores da SUA planta (sisotool ou prj1_analise.py pi)
% Referencia G4 (Ts = 0.83 s): zcd = 0.90085; Kcd = 39.733 -> KPd 35.794, KId 4.7463, Mp 23.2 %, tp 30.5 s
% (com o modelo do professor, ma31500, saia zcd = 0.8917 e Kcd = 56.60)
Cz  = Kcd*(z - zcd)/(z - 1);
Si  = stepinfo(feedback(Cz*Gz, 1));
KPd = Kcd*zcd;  KId = Kcd*(1 - zcd)/Ts;           % u[k] = KPd e[k] + I[k];  I[k] = I[k-1] + KId*Ts*e[k]
fprintf('PI discreto ajustado: Mp=%.1f %%, tp=%.1f s  |  KPd=%.4f  KId=%.5f\n', Si.Overshoot, Si.PeakTime, KPd, KId);
fprintf('Comandos para o firmware:  TS %d   |   K %.4f %.5f\n', round(Ts*1000), KPd, KId);

%% 8) Simulink: PI discreto com e sem anti-windup (roteiro, item 7)
KP = KPd;  KI = KId;          % o Prj1CDig_d.slx usa os mesmos nomes de variaveis
% ATENCAO ao montar o Prj1CDig_d.slx: o bloco Discrete-Time Integrator do canal I tem que estar
% em "Integrator method: Backward Euler" (KI*Ts*z/(z-1)), a mesma forma do firmware e das
% formulas KPd/KId acima. O padrao do bloco (Forward Euler, KI*Ts/(z-1)) da outro controlador.
% Sample time do bloco = Ts; o ZOH/saturacao tambem em Ts.
open_system('Prj1CDig_d');
set_param('Prj1CDig_d/Anti-WindUp', 'sw', '1');   % SEM anti-windup
sim('Prj1CDig_d');
disp('Anote o ISE e salve o scope. Tecle Enter para rodar COM anti-windup.'); pause
set_param('Prj1CDig_d/Anti-WindUp', 'sw', '0');   % COM anti-windup
sim('Prj1CDig_d');

%% 9) Ensaio real na ESP32 (roteiro, item 8): mesmos graficos e mesmo ISE do Simulink
% O CSV do logger (prj1_logger.py) tem os dois ensaios E (modo 4): o primeiro com AW=1 e o segundo
% com AW=0. O perfil e o do Prj1CDig.slx: r = 55/65 C (quadrada de 800 s), cooler a partir de 1000 s,
% triangulo de 96 s entre 1800 e 3000 s; o PI e o discreto da secao 7b (TS 830, K KPd KId).
arqE = 'ensaio_awu_g4_2026-10-27_21-15-35.csv';   % <<< troque pelo CSV dos ensaios
E = readtable(arqE);
ini = find(diff([0; E.modo == 4]) == 1);  fim = find(diff([E.modo == 4; 0]) == -1);
for k = 1:numel(ini)
    s  = E(ini(k):fim(k), :);
    aw = s.aw(1);  txt9 = {'sem', 'com'};
    j  = s.te >= 2100 & s.te <= 3000;
    ISEr = trapz(s.te(j), (s.r(j) - s.Tp(j)).^2);   % mesma integral do display ISE do Simulink
    figure('Name', sprintf('Ensaio real %d, AW=%d', k, aw));
    subplot(3,1,1); plot(s.te, s.r, 'k--', s.te, s.Tp, 'r'); grid on; ylim([PO-15 PO+15]);
    ylabel('R, Y (C)'); title(sprintf('ESP32, PI discreto, %s anti-windup: ISE(2100-3000) = %.0f', ...
          txt9{aw+1}, ISEr));
    subplot(3,1,2); plot(s.te, s.u, s.te, s.uc, ':'); grid on; ylim([-200 1400]); ylabel('u (PWM)');
    legend('u aplicado', 'uc (antes da saturacao)');
    subplot(3,1,3); plot(s.te, s.w, 'g'); grid on; ylim([-50 1100]); ylabel('w (PWM cooler)'); xlabel('t (s)');
    fprintf('Ensaio %d (AW=%d, %.0f s): ISE(2100-3000) = %.1f  | saturado %.1f %% do tempo | Ta media %.2f C\n', ...
            k, aw, s.te(end), ISEr, 100*mean(s.u >= 1023.9 | s.u <= 0), mean(s.Ta));
    if s.te(end) < 3000, fprintf('   ATENCAO: ensaio incompleto (parou em %.0f s), o ISE nao vale\n', s.te(end)); end
end
