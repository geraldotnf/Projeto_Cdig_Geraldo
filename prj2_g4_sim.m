function R = prj2_g4_sim(aw, obs, tri, mostrar, m)
% prj2_g4_sim - simula o Prj2CDig.slx com as variaveis do workspace base (rode antes as secoes 0 a 3
% do prj2_g4.m) e devolve os sinais e as metricas do roteiro.
%   m   = modelo (padrao Prj2CDig, o do professor; alterado so na memoria - nao salve)
%   aw  = 1 com anti-windup, 0 sem;  obs = 1 com observador senoidal, 0 sem;  tri = 1 triangulo, 0 senoide
% Metricas: tr (10-90 %), Mp e ts (2 %) do degrau de referencia em t = 2800 s; ISE de 2100 a 3000 s;
% erro maximo |r - y| com a perturbacao triangular, longe das trocas de referencia.
if nargin < 4, mostrar = false; end
if nargin < 5, m = 'Prj2CDig'; end
load_system(m);
set_param([m '/Step2'], 'After', 'Wc');  set_param([m '/Step1'], 'Before', 'Wc');
set_param([m '/Manual Switch1'], 'sw', int2str(1 - tri));
set_param([m '/Anti-WindUp'], 'sw', int2str(1 - aw));
set_param([m '/ObsW'], 'sw', int2str(1 - obs));
proc = find_system(m, 'SearchDepth', 1, 'RegExp', 'on', 'Name', '^Processo');
% Partida em regime em R = PO - 5 (a quadrada da referencia comeca negativa), como no ensaio real, que
% comeca com a planta regulada: planta, atraso, observador e integrador nos valores de equilibrio.
v = @(n) evalin('base', n);
y0 = v('PO') - 5;  u0 = (y0 - v('Ta'))/v('Kp');
E = prj2_g4_equilibrio(y0, u0, y0, obs, v('Kp'), v('Tp1'), v('Tp2'), v('Am'), v('Bm'), v('Ts'), ...
                       v('K'), v('Ki'), v('Nb'), v('L'), v('Lo'), v('w0'));
assignin('base', 'x1i', v('Tp1')*y0);  assignin('base', 'x2i', v('Tp2')*y0);   % integradores do processo guardam Tp*T
set_param([proc{1} '/Transport Delay'], 'InitialOutput', num2str(y0, 17));
ic = {'x3', E.x1e; 'x1', E.x2e; 'Unit Delay', E.x3e; 'Unit Delay1', E.x4e; 'x5', E.x5; 'x6', E.x6; 'xi', E.xi};
for i = 1:size(ic, 1)
    set_param([m '/' ic{i,1}], 'InitialCondition', num2str(ic{i,2}, 17));
end
sinais = {[m '/Manual Switch4'], 'R'; proc{1}, 'Y'; [m '/Sat.'], 'Us'; [m '/ZOH'], 'U'; ...
          [m '/x6'], 'We'; [m '/Manual Switch5'], 'W'; [m '/ISE.'], 'ISE'};
for i = 1:size(sinais, 1)
    ph = get_param(sinais{i,1}, 'PortHandles');
    set_param(ph.Outport(1), 'DataLogging', 'on', 'DataLoggingNameMode', 'Custom', 'DataLoggingName', sinais{i,2});
end
out = sim(m, 'ReturnWorkspaceOutputs', 'on');
t = (0:0.1:3600)';
R.t = t;
for i = 1:size(sinais, 1)
    v = out.logsout.get(sinais{i,2}).Values;
    R.(sinais{i,2}) = interp1(v.Time, double(squeeze(v.Data)), t, 'previous', 'extrap');
end
R.ISEv = R.ISE(end);
% degrau de referencia em 2800 s
j = t >= 2800 & t < 3200;  tj = t(j) - 2800;  yj = R.Y(j);
y0 = R.R(find(t < 2799, 1, 'last'));  yf = R.R(find(t >= 2801, 1));  dy = yf - y0;   % R logado em 2800,0 ainda e o anterior
R.Mp = 100*(max(yj) - yf)/dy;
R.tr = tj(find(yj >= y0 + 0.9*dy, 1)) - tj(find(yj >= y0 + 0.1*dy, 1));
jj = tj < 200;                    % ts dentro de 2800-3000 s: em 3000 s o triangulo acaba e W da um degrau
fora = find(abs(yj(jj) - yf) > 0.02*abs(dy), 1, 'last');  R.ts = tj(fora);
% atenuacao do triangulo
jt = (t >= 2150 & t < 2400) | (t >= 2550 & t < 2800);
R.etri = max(abs(R.R(jt) - R.Y(jt)));
Sat = evalin('base', 'Sat');
R.sat = 100*mean(R.Us(t >= 300) >= Sat - 1e-6 | R.Us(t >= 300) <= 1e-6);
R.usmax = max(R.Us(t >= 300));  R.usmin = min(R.Us(t >= 300));
if mostrar
    fprintf('%s AW=%d Obs=%d tri=%d: Mp=%.1f %% tr=%.1f s ts=%.1f s | ISE=%.1f | erro triangulo=%.3f C | sat=%.1f %%\n', ...
            m, aw, obs, tri, R.Mp, R.tr, R.ts, R.ISEv, R.etri, R.sat);
end
end
