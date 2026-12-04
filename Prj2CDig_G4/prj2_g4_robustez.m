function Rb = prj2_g4_robustez(ssE, K, Ki, Nb, L, w0, Ts, Gc, obs)
% prj2_g4_robustez - fecha a malha do controlador do Prj2CDig (observador + realimentacao + canal I,
% construidos sobre o modelo de Euler ssE) com a planta "verdadeira" Gc (continua, com atraso),
% discretizada exatamente por ZOH. Devolve o maior |polo| em malha fechada, as margens no ponto de
% aplicacao do controle e a resposta ao degrau de referencia.
if nargin < 9, obs = 1; end
A = ssE.A; B = ssE.B; C = ssE.C;
% L com 6 elementos: gerador em w0 (Lo = L(5:6)); com 8: tambem o gerador em 3w0 (L(7:8)), We = s1 + s3
Phi = [2*cos(w0*Ts) -1; 1 0];
if numel(L) == 8, Phi = blkdiag(Phi, [2*cos(3*w0*Ts) -1; 1 0]); end
ng = size(Phi,1);
Lp = L(1:4); Lo = L(5:end); Lo = Lo(:);
Cw = repmat([1 0], 1, ng/2);              % We = soma das saidas dos geradores
% Controlador: estados [xe(4); s(2); xi], entradas [y; r], saida u (aplicada, sem saturacao)
%   uc = Nb r + Ki xi - K xe ;  u = uc - obs*s1
%   xe+ = A xe + B uc + Lp (y - C xe) ;  s+ = Phi s + Lo (y - C xe) ;  xi+ = xi + r - y
Ac = [A - B*K - Lp*C, zeros(4,ng), B*Ki;
      -Lo*C,          Phi,         zeros(ng,1);
      zeros(1,4),     zeros(1,ng), 1];
Bc = [Lp, B*Nb; Lo, zeros(ng,1); -1, 1];
Cc = [-K, -obs*Cw, Ki];
Dc = [0, Nb];
ctrl = ss(Ac, Bc, Cc, Dc, Ts);
if Gc.Ts > 0
    Gd = ss(Gc);                             % planta ja discreta (ex.: o proprio ssE, para auto-teste)
else
    Gd = c2d(ss(Gc), Ts, 'zoh');             % planta exata (o atraso fracionario vira estados extras)
end
Gd = absorbDelay(Gd);
% malha fechada: u = ctrl*[y; r], y = Gd*u. Fecha-se a entrada 1 (y) do conjunto Gd*ctrl com
% realimentacao positiva (o sinal da realimentacao ja esta no controlador); os estados sao compartilhados.
mf  = feedback(Gd*ctrl, 1, 1, 1, +1);         % entradas [y_ext; r], saida y
Tr_ = mf(1, 2);                               % r -> y
Kfb = ctrl(1, 1);
Lloop = -Kfb*Gd;                              % ganho de malha no atuador, convencao de realimentacao negativa
[Gm, Pm] = margin(Lloop);
Rb.pmax = max(abs(eig(Tr_)));
Rb.mf = Tr_;
Rb.Gm = 20*log10(Gm); Rb.Pm = Pm;
S = stepinfo(Tr_, 'RiseTimeLimits', [0.1 0.9]);
Rb.Mp = S.Overshoot; Rb.tr = S.RiseTime; Rb.ts = S.SettlingTime;
end
