function prj2_exporta_amostras(aw, obs, arq)
% prj2_exporta_amostras - simula o Prj2CDig.slx (variaveis do workspace base, secoes 0 a 3 do prj2_g4.m)
% e grava r, y, u e estados nos instantes k*Ts, para o teste do prj2_controle.h (prj2_teste_controle.c).
m = 'Prj2CDig';
R = prj2_g4_sim(aw, obs, 1, true, m);            %#ok<NASGU> ajusta o modelo e as condicoes iniciais
blocos = {[m '/ZOH'], 'u'; [m '/xi'], 'xi'; [m '/x6'], 'x6'; [m '/Unit Delay1'], 'x4e'; ...
          [m '/Manual Switch4'], 'r'; [m '/Sum3'], 'Ee'};
for i = 1:size(blocos, 1)
    ph = get_param(blocos{i,1}, 'PortHandles');
    set_param(ph.Outport(1), 'DataLogging', 'on', 'DataLoggingNameMode', 'Custom', 'DataLoggingName', blocos{i,2});
end
proc = find_system(m, 'SearchDepth', 1, 'RegExp', 'on', 'Name', '^Processo');
ph = get_param(proc{1}, 'PortHandles');
set_param(ph.Outport(1), 'DataLogging', 'on', 'DataLoggingNameMode', 'Custom', 'DataLoggingName', 'y');
out = sim(m, 'ReturnWorkspaceOutputs', 'on');
Ts = evalin('base', 'Ts');
k = (0:floor(3600/Ts))';  tk = k*Ts;
pega = @(n, metodo) amostra(out.logsout.get(n).Values, tk, metodo);
D = [k, tk, pega('r', 'previous'), pega('y', 'linear'), pega('u', 'previous'), pega('xi', 'previous'), ...
     pega('x6', 'previous'), pega('x4e', 'previous')];
f = fopen(arq, 'w');
v = @(n) evalin('base', n);
y0 = v('PO') - 5;  u0 = (y0 - v('Ta'))/v('Kp');
fprintf(f, '%d %d %.17g %.17g %.17g %.17g\n', aw, obs, v('Sat'), y0, u0, y0);
fprintf(f, '%d %.6f %.17g %.17g %.17g %.17g %.17g %.17g\n', D');
fclose(f);
fprintf('Gravado %s (%d amostras)\n', arq, numel(k));
end

function x = amostra(ts, tk, metodo)
t = ts.Time;  d = double(squeeze(ts.Data));
[t, iu] = unique(t, 'last');  d = d(iu);
% valor no instante k*Ts (com tolerancia: o solver para exatamente nas amostras)
x = interp1(t, d, tk + 1e-9, metodo, 'extrap');
end
