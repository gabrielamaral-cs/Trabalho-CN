graphics_toolkit('qt');

if ~exist('figuras/tarefa5', 'dir')
    mkdir('figuras/tarefa5');
end

dados = dlmread('dados/dados_bancada.csv', ',');

tC_ref = dados(:, 1);
R_med = dados(:, 2);
T_ref = tC_ref + 273.15;

tC_nom = (-40:5:125)';

L = log(R_med);
y = 1./T_ref;

n = length(tC_ref);

fprintf('\nCalibracao de 3 pontos\n');

idx3 = find(ismember(tC_nom, [-20, 25, 80]));

L3 = L(idx3);
y3 = y(idx3);

A3 = [ones(3, 1), L3, L3.^3];

c3 = A3\y3;

fprintf('\nMatriz do sistema 3x3:\n');
disp(A3);

fprintf('Vetor do sistema:\n');
disp(y3);

fprintf('Coeficientes da interpolacao:\n');

for i = 1:length(c3)
    fprintf('c%d = %.4g\n', i, c3(i));
end

A_sh = [ones(n, 1), L, L.^3];

tC_interp = 1./(A_sh*c3) - 273.15;

erro_interp = tC_interp - tC_ref;

erro_max_interp = max(abs(erro_interp));

c_mmq = (A_sh'*A_sh)\(A_sh'*y);

tC_mmq = 1./(A_sh*c_mmq) - 273.15;

erro_mmq = tC_mmq - tC_ref;

erro_max_mmq = max(abs(erro_mmq));

fprintf('\nComparacao entre interpolacao e MMQ\n');

fprintf('%-25s %15s\n', 'Metodo', 'Erro maximo (C)');

fprintf('%-25s %15.4f\n', ...
        'Interpolacao (3 pontos)', erro_max_interp);

fprintf('%-25s %15.4f\n', ...
        'MMQ (34 pontos)', erro_max_mmq);

fprintf('\nInterpolacao de Newton de grau 11\n');

idx = round(linspace(1, 34, 12));

L12 = L(idx);
t12 = tC_ref(idx);

fprintf('\nPontos selecionados:\n');

fprintf('%8s %15s %15s\n', ...
        'Indice', 'L', 'Temp (C)');

for i = 1:length(idx)

    fprintf('%8d %15.6f %15.4f\n', ...
            idx(i), L12(i), t12(i));

end

m = length(idx);

D = zeros(m, m);
D(:, 1) = t12;

for j = 2:m

    for i = 1:m-j+1

        D(i, j) = (D(i+1, j-1) - D(i, j-1)) / ...
                  (L12(i+j-1) - L12(i));

    end

end

coef = D(1, :);

fprintf('\nCoeficientes do polinomio de Newton:\n');

for i = 1:m

    fprintf('a%d = %.4g\n', i-1, coef(i));

end

idx_teste = setdiff(1:n, idx);

L_teste = L(idx_teste);
t_teste = tC_ref(idx_teste);

p_teste = coef(m)*ones(size(L_teste));

for i = m-1:-1:1

    p_teste = coef(i) + ...
              (L_teste - L12(i)).*p_teste;

end

erro_teste = p_teste - t_teste;

fprintf('\nErros nos 22 pontos nao utilizados:\n');

fprintf('%8s %15s %15s %15s\n', ...
        'Indice', 'Real (C)', 'Modelo (C)', 'Erro (C)');

for i = 1:length(idx_teste)

    fprintf('%8d %15.4f %15.4f %15.4f\n', ...
            idx_teste(i), t_teste(i), ...
            p_teste(i), erro_teste(i));

end

fprintf('\nErro maximo nos 22 pontos: %.4f C\n', ...
        max(abs(erro_teste)));

amplitude = max(L) - min(L);

L_fino = linspace(min(L) - 0.05*amplitude, ...
                  max(L) + 0.05*amplitude, 1000);

p_fino = coef(m)*ones(size(L_fino));

for i = m-1:-1:1

    p_fino = coef(i) + ...
             (L_fino - L12(i)).*p_fino;

end

figure;

plot(L_fino, p_fino, 'b-');
hold on;

plot(L12, t12, 'ro');
plot(L_teste, t_teste, 'kx');

title('Interpolacao de Newton de grau 11');

xlabel('ln(R/1 ohm)');
ylabel('Temperatura (C)');

legend('Polinomio interpolador', ...
       'Pontos utilizados', ...
       'Pontos de teste', ...
       'location', 'northeast');

grid on;
hold off;

print('figuras/tarefa5/interpolacao_newton.png', '-dpng');