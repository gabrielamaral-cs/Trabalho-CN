graphics_toolkit('qt');

if ~exist('figuras/aprofundamento2', 'dir')
    mkdir('figuras/aprofundamento2');
end

dados = dlmread('dados/dados_bancada.csv', ',');

tC_ref = dados(:, 1);
R_med = dados(:, 2);
T_ref = tC_ref + 273.15;

tC_nom = (-40:5:125)';

R25 = 10000;
n = length(tC_ref);

x = log(R_med./R25);
L = log(R_med);
y = 1./T_ref;

% Ajuste dos modelos Beta e Steinhart-Hart convencional
A_beta = [ones(n, 1), x];
c_beta = (A_beta'*A_beta)\(A_beta'*y);

A_sh = [ones(n, 1), L, L.^3];
c_sh = (A_sh'*A_sh)\(A_sh'*y);

% Ajuste do modelo completo com termo quadratico
A_completo = [ones(n, 1), L, L.^2, L.^3];

M = A_completo'*A_completo;
b = A_completo'*y;

c_completo = M\b;

fprintf('\nModelo Beta\n');

for i = 1:length(c_beta)
    fprintf('c%d = %.4g\n', i, c_beta(i));
end

fprintf('Numero de coeficientes: %d\n', length(c_beta));

fprintf('\nModelo Steinhart-Hart\n');

for i = 1:length(c_sh)
    fprintf('c%d = %.4g\n', i, c_sh(i));
end

fprintf('Numero de coeficientes: %d\n', length(c_sh));

fprintf('\nModelo Steinhart-Hart completo\n');

fprintf('\nMatriz das equacoes normais:\n');
disp(M);

fprintf('Vetor das equacoes normais:\n');
disp(b);

fprintf('Coeficientes:\n');

for i = 1:length(c_completo)
    fprintf('c%d = %.4g\n', i, c_completo(i));
end

fprintf('Numero de coeficientes: %d\n', length(c_completo));

% Calculo das temperaturas estimadas e dos residuos
tC_beta = 1./(A_beta*c_beta) - 273.15;
tC_sh = 1./(A_sh*c_sh) - 273.15;
tC_completo = 1./(A_completo*c_completo) - 273.15;

erro_beta = tC_beta - tC_ref;
erro_sh = tC_sh - tC_ref;
erro_completo = tC_completo - tC_ref;

erros = [erro_beta, erro_sh, erro_completo];

faixas = {
    true(n, 1);
    tC_nom >= -40 & tC_nom < 0;
    tC_nom >= 0 & tC_nom < 50;
    tC_nom >= 50 & tC_nom <= 125
};

nomes_faixas = {
    'Faixa completa';
    '[-40, 0)';
    '[0, 50)';
    '[50, 125]'
};

modelos = {
    'Beta';
    'Steinhart-Hart';
    'SH completo'
};

% Comparacao das metricas de erro por faixa
for i = 1:length(faixas)

    indices = faixas{i};

    t_faixa = tC_ref(indices);
    St = sum((t_faixa - mean(t_faixa)).^2);

    fprintf('\nFaixa: %s C\n', nomes_faixas{i});

    fprintf('%-20s %15s %15s %15s %15s\n', ...
            'Modelo', 'Erro maximo', 'RMSE', 'Sr', 'R2');

    for j = 1:length(modelos)

        e = erros(indices, j);

        erro_max = max(abs(e));
        Sr = sum(e.^2);
        rmse = sqrt(Sr/length(e));
        R2 = 1 - Sr/St;

        fprintf('%-20s %15.4f %15.4f %15.6f %15.8f\n', ...
                modelos{j}, erro_max, rmse, Sr, R2);

    end

end

% Avaliacao do ganho de precisao do quarto coeficiente
erro_max_sh = max(abs(erro_sh));
erro_max_completo = max(abs(erro_completo));

rmse_sh = sqrt(mean(erro_sh.^2));
rmse_completo = sqrt(mean(erro_completo.^2));

fprintf('\nComparacao entre Steinhart-Hart e SH completo\n');

fprintf('Reducao do erro maximo: %.4f %%\n', ...
        (erro_max_sh - erro_max_completo)/erro_max_sh*100);

fprintf('Reducao do RMSE: %.4f %%\n', ...
        (rmse_sh - rmse_completo)/rmse_sh*100);

% Grafico dos residuos do modelo Beta
figure;

plot(tC_ref, erro_beta, 'bo');
hold on;
plot([-50, 150], [0, 0], 'k--');

title('Residuos do modelo Beta');
xlabel('Temperatura (C)');
ylabel('Residuo (C)');

xlim([-50, 150]);
ylim([-2, 4]);

legend('Residuos', 'Erro zero', 'location', 'north');

grid on;
hold off;

print('figuras/aprofundamento2/residuos_beta.png', '-dpng');

% Escala comum para comparar os modelos Steinhart-Hart
limite = 1.2*max(abs([erro_sh; erro_completo]));

% Grafico dos residuos de Steinhart-Hart convencional
figure;

plot(tC_ref, erro_sh, 'rs');
hold on;
plot([-50, 150], [0, 0], 'k--');

title('Residuos de Steinhart-Hart');
xlabel('Temperatura (C)');
ylabel('Residuo (C)');

xlim([-50, 150]);
ylim([-limite, limite]);

legend('Residuos', 'Erro zero', 'location', 'northoutside');

grid on;
hold off;

print('figuras/aprofundamento2/residuos_steinhart_hart.png', '-dpng');

% Grafico dos residuos de Steinhart-Hart completo
figure;

plot(tC_ref, erro_completo, 'm^');
hold on;
plot([-50, 150], [0, 0], 'k--');

title('Residuos de Steinhart-Hart completo');
xlabel('Temperatura (C)');
ylabel('Residuo (C)');

xlim([-50, 150]);
ylim([-limite, limite]);

legend('Residuos', 'Erro zero', 'location', 'northoutside');

grid on;
hold off;

print('figuras/aprofundamento2/residuos_sh_completo.png', '-dpng');