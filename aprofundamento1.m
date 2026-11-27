dados = dlmread('dados/dados_bancada.csv', ',');

tC_ref = dados(:, 1);
R_med = dados(:, 2);
T_ref = tC_ref + 273.15;

tC_nom = (-40:5:125)';

n = length(tC_ref);

L = log(R_med);
y = 1./T_ref;

% Ajuste convencional de Steinhart-Hart
A = [ones(n, 1), L, L.^3];

c_mmq = (A'*A)\(A'*y);

% Definicao dos pesos utilizando temperaturas em Kelvin
w = T_ref.^4;
W = diag(w);

% Montagem e resolucao das equacoes normais ponderadas
M = A'*W*A;
b = A'*W*y;

c_ponderado = M\b;

fprintf('\nMMQ convencional\n');

for i = 1:length(c_mmq)
    fprintf('c%d = %.4g\n', i, c_mmq(i));
end

fprintf('\nMMQ ponderado\n');

fprintf('\nMatriz das equacoes normais ponderadas:\n');
disp(M);

fprintf('Vetor das equacoes normais ponderadas:\n');
disp(b);

fprintf('Coeficientes:\n');

for i = 1:length(c_ponderado)
    fprintf('c%d = %.4g\n', i, c_ponderado(i));
end

% Calculo das temperaturas estimadas e dos residuos
tC_mmq = 1./(A*c_mmq) - 273.15;
tC_ponderado = 1./(A*c_ponderado) - 273.15;

erro_mmq = tC_mmq - tC_ref;
erro_ponderado = tC_ponderado - tC_ref;

erros = [erro_mmq, erro_ponderado];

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
    'MMQ convencional';
    'MMQ ponderado'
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

    % Calculo da variacao percentual do RMSE
    rmse_mmq = sqrt(mean(erro_mmq(indices).^2));
    rmse_ponderado = sqrt(mean(erro_ponderado(indices).^2));

    fprintf('Variacao do RMSE: %.4f %%\n', ...
            (rmse_ponderado - rmse_mmq)/rmse_mmq*100);

end