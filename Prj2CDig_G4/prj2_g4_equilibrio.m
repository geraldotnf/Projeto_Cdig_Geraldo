function E = prj2_g4_equilibrio(y0, u0, r, obs, Kp, Tp1, Tp2, Am, Bm, Ts, K, Ki, Nb, L, Lo, w0)
% prj2_g4_equilibrio - estados do controlador e do observador em regime, com a planta parada em y0 e o
% atuador em u0 (aplicado), referencia r. Serve para comecar a simulacao e o firmware sem solavanco.
%
% Equacoes do Prj2CDig (regime, x[k+1] = x[k]), com Ee = y0 - x4e e o modelo do processo recebendo u_c:
%   (Ts/Tp1) x1e = Kp u_c + L1 Ee          (Ts/Tp2) x2e = Kp u_c + L2 Ee
%   x3e = Am (Ts/Tp1) x1e + Bm (Ts/Tp2) x2e + L3 Ee        x4e = x3e + L4 Ee
%   x6 = 2cos(w0 Ts) x6 - x5 + Lo1 Ee      x5 = x6 + Lo2 Ee   =>  x6 = (Lo1 - Lo2) Ee / (2 - 2cos(w0 Ts))
%   u0 = u_c - x6 (com o observador senoidal; sem ele, u0 = u_c)
%   u_c = Nb r + Ki xi - K*[x1e x2e x3e x4e]'   =>  xi
% O modelo nao tem Ta, entao em regime Ee ~= 0: a diferenca y0 - Kp u0 vira o "DC" do observador.
S = Am*L(1) + Bm*L(2) + L(3) + L(4);
g = 0;
if obs, g = (Lo(1) - Lo(2))/(2 - 2*cos(w0*Ts)); end
Ee  = (y0 - Kp*u0)/(1 + S + Kp*g);
uc  = u0 + g*Ee;
x1e = (Tp1/Ts)*(Kp*uc + L(1)*Ee);
x2e = (Tp2/Ts)*(Kp*uc + L(2)*Ee);
x3e = Am*(Ts/Tp1)*x1e + Bm*(Ts/Tp2)*x2e + L(3)*Ee;
x4e = x3e + L(4)*Ee;
x6  = (Lo(1) - Lo(2))*Ee/(2 - 2*cos(w0*Ts));
x5  = x6 + Lo(2)*Ee;
xi  = (uc - Nb*r + K*[x1e; x2e; x3e; x4e])/Ki;
E = struct('Ee', Ee, 'uc', uc, 'x1e', x1e, 'x2e', x2e, 'x3e', x3e, 'x4e', x4e, 'x5', x5, 'x6', x6, 'xi', xi);
end
