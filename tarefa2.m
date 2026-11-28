graphics_toolkit('qt');

if ~exist('figuras/tarefa2', 'dir')
    mkdir('figuras/tarefa2');
end

dados = dlmread('dados/dados_bancada.csv', ',');

tC_ref = dados(:, 1);
R_med = dados(:, 2);
T_ref = tC_ref + 273.15;
R25 = 10000;

% Linearizacao do modelo Beta
x = log(R_med./R25);
y = 1./T_ref;

% Selecao dos pontos entre 25 e 85 C
tC_nom = (-40:5:125)';
indices = tC_nom >= 25 & tC_nom <= 85;

x1 = x(indices);
y1 = y(indices);

% Montagem e resolucao das equacoes normais
n = length(x1);
Sx = sum(x1);
Sx2 = sum(x1.^2);
Sy = sum(y1);
Sxy = sum(x1.*y1);

M = [n, Sx; Sx, Sx2];
b = [Sy; Sxy];

c = M\b;

% Verificacao da solucao pelo sistema original
A = [ones(n, 1), x1];
c_verificacao = A\y1;

fprintf('\nAjuste entre 25 e 85 C\n');

fprintf('\nMatriz das equacoes normais:\n');
disp(M);

fprintf('Vetor das equacoes normais:\n');
disp(b);

fprintf('Coeficientes pelas equacoes normais:\n');
disp(c);

fprintf('Coeficientes por A\\y:\n');
disp(c_verificacao);

% Calculo dos parametros do modelo Beta
beta = 1/c(2);
T25 = 1/c(1) - 273.15;

fprintf('Beta calculado: %.4f K\n', beta);
fprintf('Beta nominal: 3977 K\n');
fprintf('Diferenca percentual: %.4f %%\n', ...
        abs(beta - 3977)/3977*100);
fprintf('T25 implicito: %.4f C\n', T25);

% Avaliacao do erro nos 34 pontos
tC_modelo = 1./(c(1) + c(2)*x) - 273.15;
erro = tC_modelo - tC_ref;

erro_max = max(abs(erro));

fprintf('Erro maximo: %.4f C\n', erro_max);

figure;
plot(tC_ref, erro, 'o-');
hold on;
plot([-50, 150], [0, 0], 'k--');

title('Erro do modelo Beta - Ajuste de 25 a 85 C');
xlabel('Temperatura (C)');
ylabel('Erro (C)');

xlim([-50, 150]);
ylim([-2, 4]);

legend('Modelo Beta - 25 a 85 C', 'Erro zero', ...
       'location', 'north');

grid on;
hold off;

print('figuras/tarefa2/erro_beta_25_85.png', '-dpng');

% Novo ajuste utilizando todos os pontos
n2 = length(x);
Sx = sum(x);
Sx2 = sum(x.^2);
Sy = sum(y);
Sxy = sum(x.*y);

M2 = [n2, Sx; Sx, Sx2];
b2 = [Sy; Sxy];

c2 = M2\b2;

A2 = [ones(n2, 1), x];
c2_verificacao = A2\y;

fprintf('\nAjuste com todos os 34 pontos\n');

fprintf('\nMatriz das equacoes normais:\n');
disp(M2);

fprintf('Vetor das equacoes normais:\n');
disp(b2);

fprintf('Coeficientes pelas equacoes normais:\n');
disp(c2);

fprintf('Coeficientes por A\\y:\n');
disp(c2_verificacao);

beta2 = 1/c2(2);
T25_2 = 1/c2(1) - 273.15;

tC_modelo2 = 1./(c2(1) + c2(2)*x) - 273.15;
erro2 = tC_modelo2 - tC_ref;

erro_max2 = max(abs(erro2));

fprintf('Beta calculado: %.4f K\n', beta2);
fprintf('Beta nominal: 3977 K\n');
fprintf('Diferenca percentual: %.4f %%\n', ...
        abs(beta2 - 3977)/3977*100);
fprintf('T25 implicito: %.4f C\n', T25_2);
fprintf('Erro maximo: %.4f C\n', erro_max2);

figure;
plot(tC_ref, erro2, 'o-');
hold on;
plot([-50, 150], [0, 0], 'k--');

title('Erro do modelo Beta - Ajuste com 34 pontos');
xlabel('Temperatura (C)');
ylabel('Erro (C)');

xlim([-50, 150]);
ylim([-2, 4]);

legend('Modelo Beta - 34 pontos', 'Erro zero', ...
       'location', 'north');

grid on;
hold off;

print('figuras/tarefa2/erro_beta_34_pontos.png', '-dpng');

% Comparacao dos resultados obtidos
fprintf('\nComparacao dos ajustes\n');
fprintf('Beta de 25 a 85 C: %.4f K\n', beta);
fprintf('Beta com 34 pontos: %.4f K\n', beta2);
fprintf('Erro maximo de 25 a 85 C: %.4f C\n', erro_max);
fprintf('Erro maximo com 34 pontos: %.4f C\n', erro_max2);