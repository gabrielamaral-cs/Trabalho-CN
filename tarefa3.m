graphics_toolkit('qt');

if ~exist('figuras/tarefa3', 'dir')
    mkdir('figuras/tarefa3');
end

dados = dlmread('dados/dados_bancada.csv', ',');

tC_ref = dados(:, 1);
R_med = dados(:, 2);
T_ref = tC_ref + 273.15;

R25 = 10000;
n = length(tC_ref);

x = log(R_med./R25);
L = log(R_med);
y = 1./T_ref;

% Ajuste dos tres modelos pelas equacoes normais
A_beta = [ones(n, 1), x];
c_beta = (A_beta'*A_beta)\(A_beta'*y);

A_sh = [ones(n, 1), L, L.^3];
c_sh = (A_sh'*A_sh)\(A_sh'*y);

A_poli = [ones(n, 1), L, L.^2, L.^3];
c_poli = (A_poli'*A_poli)\(A_poli'*tC_ref);

% Calculo das temperaturas estimadas em Celsius
tC_beta = 1./(A_beta*c_beta) - 273.15;
tC_sh = 1./(A_sh*c_sh) - 273.15;
tC_poli = A_poli*c_poli;

% Calculo dos residuos dos modelos
erro_beta = tC_beta - tC_ref;
erro_sh = tC_sh - tC_ref;
erro_poli = tC_poli - tC_ref;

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

fprintf('\nModelo Polinomial de grau 3\n');

for i = 1:length(c_poli)
    fprintf('c%d = %.4g\n', i, c_poli(i));
end

fprintf('Numero de coeficientes: %d\n', length(c_poli));

% Separacao das subfaixas pelas temperaturas nominais
tC_nom = (-40:5:125)';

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

erros = [erro_beta, erro_sh, erro_poli];

modelos = {
    'Beta';
    'Steinhart-Hart';
    'Polinomial'
};

% Calculo das metricas de erro por faixa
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

% Comparacao grafica dos tres modelos
figure;

plot(tC_ref, erro_beta, 'o-');
hold on;

plot(tC_ref, erro_sh, 's-');
plot(tC_ref, erro_poli, '^-');
plot([-50, 150], [0, 0], 'k--');

title('Comparacao dos erros dos tres modelos');
xlabel('Temperatura (C)');
ylabel('Erro (C)');

xlim([-50, 150]);
ylim([-2, 4]);

legend('Beta', 'Steinhart-Hart', 'Polinomial', ...
       'Erro zero', 'location', 'north');

grid on;
hold off;

print('figuras/tarefa3/comparacao_erros.png', '-dpng');