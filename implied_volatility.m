%% Implied Volatility Root-Finding Comparison Project
% Comparison of 6 root-finding methods (Bisection, Regula Falsi, Fixed-Point,
% Secant, Muller, Newton-Raphson) under Normal (ATM) and Deep OTM scenarios.

clear; clc; close all;

%% 1. Scenario Definitions
% Scenario 1: Normal (At-the-Money) Option
S0 = 100;          % Current stock price
K1 = 100;          % Strike price (ATM)
r  = 0.05;         % Risk-free interest rate
T  = 1.0;          % Time to maturity (years)
sigma_true = 0.25; % True volatility (for error tracking)
C_mkt1 = bs_call(S0, K1, r, T, sigma_true);

% Scenario 2: Challenging (Deep Out-of-the-Money) Option (Vega -> 0)
K2 = 200;          % High strike price (Deep OTM)
C_mkt2 = bs_call(S0, K2, r, T, sigma_true);

tol = 1e-8;        % Target tolerance
max_iter = 400;    % Maximum number of iterations

%% 2. Run Experiments
fprintf('=== SCENARIO 1: NORMAL (ATM, K = %d) ===\n', K1);
run_experiment(S0, K1, r, T, C_mkt1, sigma_true, tol, max_iter, 'Normal (ATM) Option - Convergence Plot');

fprintf('\n=== SCENARIO 2: CHALLENGING (DEEP OTM, K = %d) ===\n', K2);
run_experiment(S0, K2, r, T, C_mkt2, sigma_true, tol, max_iter, 'Deep OTM Option - Convergence Plot');


%% ================= HELPER FUNCTIONS =================

function run_experiment(S, K, r, T, C_mkt, sigma_true, tol, max_iter, plot_title)
    % Root-finding objective function and its derivative (Vega)
    f  = @(sig) bs_call(S, K, r, T, sig) - C_mkt;
    df = @(sig) bs_vega(S, K, r, T, sig);

    % Initial bracket (Bracketing methods) and guesses (Open methods)
    a = 0.01; b = 1.5;
    x0 = 0.5; x1 = 0.6; x2 = 0.7;

    % Execute all methods
    [r_bis, it_bis, err_bis] = bisection_method(f, a, b, tol, max_iter, sigma_true);
    [r_reg, it_reg, err_reg] = regula_falsi_method(f, a, b, tol, max_iter, sigma_true);
    
    % Relaxation parameter for Fixed-Point Iteration
    lambda = 0.02; 
    [r_fix, it_fix, err_fix] = fixed_point_method(f, x0, lambda, tol, max_iter, sigma_true);
    
    [r_sec, it_sec, err_sec] = secant_method(f, x0, x1, tol, max_iter, sigma_true);
    [r_mul, it_mul, err_mul] = muller_method(f, x0, x1, x2, tol, max_iter, sigma_true);
    [r_new, it_new, err_new] = newton_raphson_method(f, df, x0, tol, max_iter, sigma_true);

    % Display Results in a Table
    Methods = {'Bisection'; 'Regula Falsi'; 'Fixed-Point'; 'Secant'; 'Muller'; 'Newton-Raphson'};
    Roots   = [r_bis; r_reg; r_fix; r_sec; r_mul; r_new];
    Iters   = [it_bis; it_reg; it_fix; it_sec; it_mul; it_new];
    Errors  = [err_bis(end); err_reg(end); err_fix(end); err_sec(end); err_mul(end); err_new(end)];
    
    T_res = table(Methods, Roots, Iters, Errors, ...
        'VariableNames', {'Method', 'Estimated_Sigma', 'Iterations', 'Final_Error'});
    disp(T_res);

    % Logarithmic Error Plot
    figure('Name', plot_title);
    semilogy(1:length(err_bis), err_bis, 'LineWidth', 1.5); hold on;
    semilogy(1:length(err_reg), err_reg, 'LineWidth', 1.5);
    semilogy(1:length(err_fix), err_fix, 'LineWidth', 1.5);
    semilogy(1:length(err_sec), err_sec, 'LineWidth', 1.5);
    semilogy(1:length(err_mul), err_mul, 'LineWidth', 1.5);
    semilogy(1:length(err_new), err_new, 'LineWidth', 2.0);
    grid on;
    xlabel('Iteration Number');
    ylabel('Absolute Error |\sigma_k - \sigma_{true}| (Log Scale)');
    title(plot_title);
    legend(Methods, 'Location', 'best');
end

%% Black-Scholes Call Price & Vega (No Toolbox Required)
function C = bs_call(S, K, r, T, sigma)
    if sigma <= 0
        C = max(S - K*exp(-r*T), 0);
        return;
    end
    d1 = (log(S/K) + (r + 0.5*sigma^2)*T) / (sigma*sqrt(T));
    d2 = d1 - sigma*sqrt(T);
    N_d1 = 0.5 * erfc(-d1 / sqrt(2));
    N_d2 = 0.5 * erfc(-d2 / sqrt(2));
    C = S * N_d1 - K * exp(-r*T) * N_d2;
end

function v = bs_vega(S, K, r, T, sigma)
    if sigma <= 0
        v = 0;
        return;
    end
    d1 = (log(S/K) + (r + 0.5*sigma^2)*T) / (sigma*sqrt(T));
    n_d1 = exp(-0.5*d1^2) / sqrt(2*pi);
    v = S * sqrt(T) * n_d1;
end

%% 1. Bisection Method
function [c, iter, errs] = bisection_method(f, a, b, tol, max_iter, sig_true)
    errs = [];
    for iter = 1:max_iter
        c = (a + b) / 2;
        errs(end+1) = abs(c - sig_true); %#ok<AGROW>
        if abs(f(c)) < tol || (b - a)/2 < tol
            return;
        end
        if f(a) * f(c) < 0
            b = c;
        else
            a = c;
        end
    end
end

%% 2. Regula Falsi (False Position) Method
function [c, iter, errs] = regula_falsi_method(f, a, b, tol, max_iter, sig_true)
    errs = [];
    fa = f(a); fb = f(b);
    for iter = 1:max_iter
        c = (a*fb - b*fa) / (fb - fa);
        fc = f(c);
        errs(end+1) = abs(c - sig_true); %#ok<AGROW>
        if abs(fc) < tol
            return;
        end
        if fa * fc < 0
            b = c; fb = fc;
        else
            a = c; fa = fc;
        end
    end
end

%% 3. Fixed-Point Iteration (x_{k+1} = x_k - lambda * f(x_k))
function [x, iter, errs] = fixed_point_method(f, x0, lambda, tol, max_iter, sig_true)
    x = x0;
    errs = [];
    for iter = 1:max_iter
        x_new = x - lambda * f(x);
        if x_new <= 0 || isnan(x_new) || isinf(x_new)
            x = NaN; errs(end+1) = NaN; return; %#ok<AGROW>
        end
        errs(end+1) = abs(x_new - sig_true); %#ok<AGROW>
        if abs(x_new - x) < tol && abs(f(x_new)) < tol
            x = x_new;
            return;
        end
        x = x_new;
    end
end

%% 4. Secant Method
function [x2, iter, errs] = secant_method(f, x0, x1, tol, max_iter, sig_true)
    errs = [];
    for iter = 1:max_iter
        f0 = f(x0); f1 = f(x1);
        if abs(f1 - f0) < 1e-14
            x2 = NaN; errs(end+1) = NaN; return; %#ok<AGROW>
        end
        x2 = x1 - f1 * (x1 - x0) / (f1 - f0);
        errs(end+1) = abs(x2 - sig_true); %#ok<AGROW>
        if abs(x2 - x1) < tol && abs(f(x2)) < tol
            return;
        end
        x0 = x1; x1 = x2;
    end
end

%% 5. Muller's Method
function [x3, iter, errs] = muller_method(f, x0, x1, x2, tol, max_iter, sig_true)
    errs = [];
    for iter = 1:max_iter
        h1 = x1 - x0; h2 = x2 - x1;
        d1 = (f(x1) - f(x0)) / h1;
        d2 = (f(x2) - f(x1)) / h2;
        
        a = (d2 - d1) / (h2 + h1);
        b = a*h2 + d2;
        c = f(x2);
        
        disc = sqrt(b^2 - 4*a*c);
        % Choose larger denominator for numerical stability
        if abs(b + disc) > abs(b - disc)
            denom = b + disc;
        else
            denom = b - disc;
        end
        
        if abs(denom) < 1e-14
            x3 = NaN; errs(end+1) = NaN; return; %#ok<AGROW>
        end
        
        dx = -2*c / denom;
        x3 = real(x2 + dx); % Keep volatility real
        errs(end+1) = abs(x3 - sig_true); %#ok<AGROW>
        
        if abs(dx) < tol && abs(f(x3)) < tol
            return;
        end
        x0 = x1; x1 = x2; x2 = x3;
    end
end

%% 6. Newton-Raphson Method (Derivative = Vega)
function [x, iter, errs] = newton_raphson_method(f, df, x0, tol, max_iter, sig_true)
    x = x0;
    errs = [];
    for iter = 1:max_iter
        v = df(x);
        if abs(v) < 1e-12 % Stop if Vega approaches zero (Deep OTM issue)
            x = NaN; errs(end+1) = NaN; return; %#ok<AGROW>
        end
        x_new = x - f(x) / v;
        errs(end+1) = abs(x_new - sig_true); %#ok<AGROW>
        if abs(x_new - x) < tol && abs(f(x_new)) < tol
            x = x_new;
            return;
        end
        x = x_new;
    end
end
