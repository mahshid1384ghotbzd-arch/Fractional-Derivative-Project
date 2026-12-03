clear; clc;

h = 5.0;
N = 10;

% Test cases
run_caputo(0.5, 0.0, h, N);   % Left end (x = 0) -> Right Caputo, n = 1
run_caputo(0.5, 5.0, h, N);   % Right end (x = h) -> Left Caputo, n = 1
run_caputo(0.5, 2.5, h, N);   % Middle (0 < x < h) -> Weighted Caputo, n = 1

run_caputo(1.5, 0.0, h, N);   % Left end (x = 0) -> Right Caputo, n = 2
run_caputo(1.5, 5.0, h, N);   % Right end (x = h) -> Left Caputo, n = 2
run_caputo(1.5, 2.5, h, N);   % Middle (0 < x < h) -> Weighted Caputo, n = 2


%% Main function
function [ans_val, err_abs] = run_caputo(mu, x, h, N)
    tol = 1e-12;

    if mu <= 0 || mu >= 2 || mu == 1
        error('mu must be between 0 and 1, or between 1 and 2.');
    end
    if x < 0 || x > h
        error('x must be inside [0, h].');
    end

    n = ceil(mu);

    % Compute up to N and N+1 terms to estimate truncation error
    val_N  = eval_case(mu, x, h, n, N, tol);
    val_N1 = eval_case(mu, x, h, n, N + 1, tol);

    ans_val = val_N;
    err_abs = abs(val_N1 - val_N);
    err_rel = err_abs / max(abs(val_N1), eps);

    fprintf('==============================================================\n');
     fprintf('  Function      : u(x) = sin(x)\n');
    fprintf('  mu = %.2f | x = %.2f | h = %.2f | n = %d | N = %d\n', mu, x, h, n, N);
    fprintf('  Case          : ');
    if abs(x) < tol
        fprintf('Left endpoint (x = 0): Right Caputo derivative\n');
    elseif abs(x - h) < tol
        fprintf('Right endpoint (x = h): Left Caputo derivative\n');
    else
        fprintf('Interior point (0 < x < h): Weighted Caputo derivative\n');
    end
    fprintf('--------------------------------------------------------------\n');
    fprintf('  Series value  : %.15f\n', ans_val);
    fprintf('  Abs error     : %.2e\n', err_abs);
    fprintf('  Rel error     : %.2e\n', err_rel);
    fprintf('==============================================================\n\n');
end


%% Evaluate formula for n = 1 or n = 2
function out = eval_case(mu, x, h, n, M, tol)
    if n == 1
        if abs(x) < tol
            [Sc_hx, Ss_hx] = series_S(h - x, mu, M);
            out = (-1 / gamma(1 - mu)) * (cos(x)*Sc_hx - sin(x)*Ss_hx);

        elseif abs(x - h) < tol
            [Sc_x, Ss_x] = series_S(x, mu, M);
            out = (1 / gamma(1 - mu)) * (cos(x)*Sc_x + sin(x)*Ss_x);

        else
            [Sc_x, Ss_x]   = series_S(x, mu, M);
            [Sc_hx, Ss_hx] = series_S(h - x, mu, M);
            w = -(gamma(mu) * sin(pi * mu / 2)) / pi;
            out = w * (cos(x)*(Sc_x + Sc_hx) + sin(x)*(Ss_x - Ss_hx));
        end

    elseif n == 2
        if abs(x) < tol
            [Tc_hx, Ts_hx] = series_T(h - x, mu, M);
            out = (-1 / gamma(2 - mu)) * (sin(x)*Tc_hx + cos(x)*Ts_hx);

        elseif abs(x - h) < tol
            [Tc_x, Ts_x] = series_T(x, mu, M);
            out = (-1 / gamma(2 - mu)) * (sin(x)*Tc_x - cos(x)*Ts_x);

        else
            [Tc_x, Ts_x]   = series_T(x, mu, M);
            [Tc_hx, Ts_hx] = series_T(h - x, mu, M);
            w = (gamma(mu - 1) * sin(pi * mu / 2)) / pi;
            out = w * (sin(x)*(Tc_x + Tc_hx) + cos(x)*(Ts_hx - Ts_x));
        end
    end
end


%% Series Sc and Ss for n = 1
function [Sc, Ss] = series_S(z, mu, M)
    Sc = 0;
    Ss = 0;

    for k = 0:M
        Sc = Sc + ((-1)^k) * (z^(2*k + 1 - mu)) / (gamma(2*k + 1) * (2*k + 1 - mu));
        Ss = Ss + ((-1)^k) * (z^(2*k + 2 - mu)) / (gamma(2*k + 2) * (2*k + 2 - mu));
    end
end


%% Series Tc and Ts for n = 2
function [Tc, Ts] = series_T(z, mu, M)
    Tc = 0;
    Ts = 0;

    for k = 0:M
        Tc = Tc + ((-1)^k) * (z^(2*k + 2 - mu)) / (gamma(2*k + 1) * (2*k + 2 - mu));
        Ts = Ts + ((-1)^k) * (z^(2*k + 3 - mu)) / (gamma(2*k + 2) * (2*k + 3 - mu));
    end
end