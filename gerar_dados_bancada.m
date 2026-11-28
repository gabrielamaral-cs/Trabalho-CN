% Definicao das temperaturas e da resistencia de referencia
tC = (-40:5:125)';
T = tC + 273.15;
R25 = 10000;

% Calculo da resistencia nominal do sensor
Rnom = R25 * exp(-14.6337 + 4791.842./T - 115334./T.^2 - 3.730535e6./T.^3);

% Simulacao do ruido com semente fixa
randn("state", 2026);

R_med = Rnom .* (1 + 0.002*randn(size(Rnom)));
tC_ref = tC + 0.05*randn(size(tC));

% Exportacao dos dados para CSV
dlmwrite('dados/dados_bancada.csv', [tC_ref, R_med], 'precision', '%.4f');