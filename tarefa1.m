graphics_toolkit('qt');

if ~exist('figuras/tarefa1', 'dir')
    mkdir('figuras/tarefa1');
end

% Calculo das resistencias nominais
R25 = 10000;

tC = [0; 25; 100];
T = tC + 273.15;

Rnom = R25 * exp(-14.6337 + 4791.842./T ...
       - 115334./T.^2 - 3.730535e6./T.^3);

for i = 1:length(tC)
    fprintf('Temperatura: %d C | Resistencia: %.2f ohms\n', ...
            tC(i), Rnom(i));
end

% Leitura dos dados da bancada
dados = dlmread('dados/dados_bancada.csv', ',');

tC_ref = dados(:, 1);
R_med = dados(:, 2);
T_ref = tC_ref + 273.15;

% Grafico da resistencia em escala logaritmica
figure;
semilogy(tC_ref, R_med, 'o-');
title('Resistencia x temperatura');
xlabel('Temperatura (C)');
ylabel('Resistencia (ohms)');
legend('Dados da bancada', 'location', 'southwest');
grid on;

print('figuras/tarefa1/resistencia_temperatura.png', '-dpng');

% Calculo da variacao em ordens de grandeza
ordens = log10(max(R_med) / min(R_med));

fprintf('Ordens de grandeza: %.2f\n', ordens);

% Analise da relacao entre ln(R) e 1/T
figure;
plot(log(R_med), 1./T_ref, 'o');
title('1/T x ln(R)');
xlabel('ln(R/1 ohm)');
ylabel('1/T (K^{-1})');
legend('Dados da bancada', 'location', 'northwest');
grid on;

print('figuras/tarefa1/inverso_temperatura.png', '-dpng');