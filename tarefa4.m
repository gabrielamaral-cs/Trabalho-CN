dados = dlmread('dados/dados_bancada.csv', ',');

tC_ref = dados(:, 1);
R_med = dados(:, 2);
T_ref = tC_ref + 273.15;

R25 = 10000;
Rs = 10000;

n = length(tC_ref);

L = log(R_med);
x = log(R_med./R25);
y = 1./T_ref;

% Ajuste dos modelos Beta e Steinhart-Hart
A_beta = [ones(n, 1), x];
c_beta = (A_beta'*A_beta)\(A_beta'*y);

A_sh = [ones(n, 1), L, L.^3];
c_sh = (A_sh'*A_sh)\(A_sh'*y);

c1 = c_sh(1);
c2 = c_sh(2);
c3 = c_sh(3);

% Parametros de convergencia dos metodos numericos
tol = 1e-8;
max_iter = 100;

alarmes = [-18, 121];

for i = 1:length(alarmes)

    ta = alarmes(i);
    Ta = ta + 273.15;

    % Equacao do alarme e sua derivada
    f = @(L) c3*L.^3 + c2*L + c1 - 1/Ta;
    df = @(L) 3*c3*L.^2 + c2;

    fprintf('\n========================================\n');
    fprintf('Alarme: %.1f C\n', ta);
    fprintf('========================================\n');

    fprintf('\nEquacao:\n');
    fprintf('f(L) = %.10e*L^3 + %.10e*L + %.10e\n', ...
            c3, c2, c1 - 1/Ta);

    fprintf('Derivada:\n');
    fprintf('f''(L) = %.10e*L^2 + %.10e\n', ...
            3*c3, c2);

    % Estimativa inicial pelo modelo Beta
    L0 = log(R25) + (1/Ta - c_beta(1))/c_beta(2);

    fprintf('\nMetodo de Newton\n');
    fprintf('Chute inicial: %.10f\n', L0);

    fprintf('%5s %16s %16s %16s\n', ...
            'Iter', 'L', 'f(L)', 'Erro');

    % Implementacao do metodo de Newton
    Ln = L0;

    for k = 1:max_iter

        Lnovo = Ln - f(Ln)/df(Ln);
        erro = abs(Lnovo - Ln);

        fprintf('%5d %16.10f %16.8e %16.8e\n', ...
                k, Lnovo, f(Lnovo), erro);

        Ln = Lnovo;

        if erro <= tol*(1 + abs(Lnovo))
            break;
        end

    end

    iter_newton = k;

    % Definicao do intervalo e verificacao da troca de sinal
    a = log(100);
    b = log(1e6);

    fprintf('\nMetodo da Bisseccao\n');
    fprintf('Intervalo inicial: [%.10f, %.10f]\n', a, b);
    fprintf('f(a) = %.10e\n', f(a));
    fprintf('f(b) = %.10e\n', f(b));

    if f(a)*f(b) >= 0
        error('O intervalo nao apresenta troca de sinal.');
    end

    fprintf('%5s %14s %14s %14s %14s %14s\n', ...
            'Iter', 'a', 'b', 'L', 'f(L)', 'Erro');

    % Implementacao do metodo da bisseccao
    anterior = NaN;

    for k = 1:max_iter

        Lb = (a + b)/2;
        erro = abs(Lb - anterior);

        fprintf('%5d %14.8f %14.8f %14.8f %14.6e %14.6e\n', ...
                k, a, b, Lb, f(Lb), erro);

        if f(Lb) == 0
            break;
        end

        if k > 1 && erro <= tol*(1 + abs(Lb))
            break;
        end

        if f(a)*f(Lb) < 0
            b = Lb;
        else
            a = Lb;
        end

        anterior = Lb;

    end

    iter_bisseccao = k;

    % Conversao das raizes em resistencia e ADC
    R_newton = exp(Ln);
    R_bisseccao = exp(Lb);

    ADC_newton = round(1023*R_newton/(R_newton + Rs));
    ADC_bisseccao = round(1023*R_bisseccao/(R_bisseccao + Rs));

    fprintf('\nComparacao dos metodos\n');

    fprintf('%-15s %15s %15s %8s %10s\n', ...
            'Metodo', 'L', 'R (ohms)', 'ADC', 'Iteracoes');

    fprintf('%-15s %15.10f %15.4f %8d %10d\n', ...
            'Newton', Ln, R_newton, ADC_newton, iter_newton);

    fprintf('%-15s %15.10f %15.4f %8d %10d\n', ...
            'Bisseccao', Lb, R_bisseccao, ADC_bisseccao, ...
            iter_bisseccao);

    % Analise da sensibilidade do ADC
    temperaturas = [ta - 0.5, ta + 0.5];

    valores_adc = zeros(1, 2);
    valores_adc_cont = zeros(1, 2);

    fprintf('\nAnalise de sensibilidade\n');

    fprintf('%15s %15s %15s %10s\n', ...
            'Temp (C)', 'R (ohms)', 'ADC continuo', 'ADC');

    for j = 1:length(temperaturas)

        temp = temperaturas(j);
        T = temp + 273.15;

        f_temp = @(L) c3*L.^3 + c2*L + c1 - 1/T;

        Ls = log(R25) + (1/T - c_beta(1))/c_beta(2);

        for k = 1:max_iter

            Lnovo = Ls - f_temp(Ls)/df(Ls);
            erro = abs(Lnovo - Ls);

            Ls = Lnovo;

            if erro <= tol*(1 + abs(Lnovo))
                break;
            end

        end

        R = exp(Ls);

        valores_adc_cont(j) = 1023*R/(R + Rs);
        valores_adc(j) = round(valores_adc_cont(j));

        fprintf('%15.1f %15.4f %15.4f %10d\n', ...
                temp, R, valores_adc_cont(j), valores_adc(j));

    end

    sensibilidade = abs(valores_adc_cont(2) - valores_adc_cont(1));

    diferenca_adc = abs(valores_adc(2) - valores_adc(1));

    fprintf('\nSensibilidade: %.4f unidades ADC/C\n', ...
            sensibilidade);

    fprintf('Diferenca entre leituras inteiras: %d\n', ...
            diferenca_adc);

end