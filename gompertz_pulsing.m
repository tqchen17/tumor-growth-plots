% Analytical solution of Gompertz growth with Norton-Simon kill, PULSED dose
%   dV/dt = a*V*ln(K/V)*(1 - d(t)),   d(t) = epsilon*c(t), piecewise constant
%
% With u = ln(K/V) the ODE is linear, so for ANY schedule
%   V(t) = K * (V0/K)^( exp(-a*(t - D(t))) ),   D(t) = integral_0^t d(s) ds
% For on/off pulses D(t) is piecewise linear, computed exactly below.

clear; clc; close all;

%% ---- model parameters ----
a  = 0.0719;
K  = 2410;
V0 = 200;
T  = 84;

%% ---- dosing schedules ----
sched(1) = struct('name', 'Standard (P = 21 days)', ...
    'd_on', 16.8, 't_on', 1.5, ...
    'P', 21, 't_start', 0, 'nCycles', Inf);

sched(2) = struct('name', 'Dose-dense (P = 14 days)', ...
    'd_on', 16.8, 't_on', 1, ...
    'P', 14, 't_start', 0, 'nCycles', Inf);

sched(3) = struct('name', 'Higher density (P = 10 days)', ...
    'd_on', 16.8, 't_on', 5/7, ...
    'P', 10, 't_start', 0, 'nCycles', Inf);

showAverage = true;
runEuler    = false;
dtEuler     = 0.005;
logScale    = false;

%% ---- computation ----
t = linspace(0, T, 4000);

V = @(t, D) K .* (V0./K).^( exp(-a.*(t - D)) );

figure('Position', [100 100 1000 750]);
cmap = lines(numel(sched));

ax1 = subplot(3,1,[1 2]); hold on;
ax2 = subplot(3,1,3);     hold on;

% Track the largest and smallest plotted tumor volumes
maxVolume = V0;
minVolume = V0;

for j = 1:numel(sched)
    s = sched(j);
    Dt = cumulativeDose(t, s);
    Vt = V(t, Dt);

    maxVolume = max(maxVolume, max(Vt));
    minVolume = min(minVolume, min(Vt));

    plot(ax1, t, Vt, 'LineWidth', 2, ...
         'Color', cmap(j,:), ...
         'DisplayName', s.name);

    dbar = s.d_on * s.t_on / s.P;

    fprintf('%-35s  d_bar = %.3f  ->  %s\n', ...
            s.name, dbar, ...
            ternary(dbar > 1, 'shrinks (d_bar > 1)', ...
            ternary(dbar < 1, 'grows to K (d_bar < 1)', ...
            'neutral (d_bar = 1)')));

    if showAverage && isinf(s.nCycles) && s.t_start == 0
        Vavg = V(t, dbar.*t);

        maxVolume = max(maxVolume, max(Vavg));
        minVolume = min(minVolume, min(Vavg));

        plot(ax1, t, Vavg, '--', ...
             'LineWidth', 1.2, ...
             'Color', cmap(j,:), ...
             'DisplayName', sprintf('%s: average d = %.2f', ...
             s.name, dbar));
    end

    if runEuler
        te = 0:dtEuler:T;
        Ve = zeros(size(te));
        Ve(1) = V0;

        for k = 1:numel(te)-1
            d = doseAt(te(k), s);

            Ve(k+1) = Ve(k) + dtEuler * ...
                a*Ve(k)*log(K/Ve(k))*(1 - d);

            if Ve(k+1) <= 0
                warning('%s: Euler went negative at t = %.3f; reduce dtEuler.', ...
                        s.name, te(k+1));
                Ve(k+1:end) = NaN;
                break;
            end
        end

        plot(ax1, te(1:40:end), Ve(1:40:end), 'o', ...
             'MarkerSize', 4, ...
             'Color', cmap(j,:), ...
             'HandleVisibility', 'off');

        fprintf('   max |analytic - Euler| = %.2e\n', ...
                max(abs(V(te, cumulativeDose(te, s)) - Ve)));
    end

    stairs(ax2, t, doseAt(t, s), ...
           'LineWidth', 1.5, ...
           'Color', cmap(j,:));
end

%% ---- tumor volume plot ----
ylabel(ax1, 'Tumor Volume (mm^3)');
title(ax1, 'Gompertz + Norton-Simon, Pulsed Dose (Breast Tumor)');
grid(ax1, 'on');
box(ax1, 'on');
legend(ax1, 'Location', 'best');

% Scale the y-axis to the observed tumor volumes
if logScale
    set(ax1, 'YScale', 'log');
    ylim(ax1, [max(realmin, 0.5*minVolume), 1.2*maxVolume]);
else
    ylim(ax1, [0, 1.1*maxVolume]);
end

% Show initial tumor volume instead of carrying capacity
yline(ax1, V0, 'k:', 'V_0', ...
      'HandleVisibility', 'off');

%% ---- dosing schedule plot ----
xlabel(ax2, 'Time (days)');
ylabel(ax2, 'd(t) = \epsilon c(t)');

grid(ax2, 'on');
box(ax2, 'on');

ylim(ax2, [0, 1.15*max([sched.d_on])]);

linkaxes([ax1 ax2], 'x');
xlim(ax1, [0 T]);

%% ---- schedule helpers ----
function d = doseAt(t, s)
    % epsilon*c(t): d_on during each pulse, 0 otherwise
    tau = t - s.t_start;
    n   = floor(tau ./ s.P);

    d = s.d_on * (tau >= 0 & ...
                  n < s.nCycles & ...
                  (tau - n.*s.P) < s.t_on);
end

function D = cumulativeDose(t, s)
    % D(t) = integral_0^t epsilon*c(s) ds
    % Exact for on/off pulses
    tau     = max(t - s.t_start, 0);
    n       = floor(tau ./ s.P);
    full    = min(n, s.nCycles);

    partial = (n < s.nCycles) .* ...
              min(tau - n.*s.P, s.t_on);

    D = s.d_on .* (full .* s.t_on + partial);
end

function out = ternary(cond, a, b)
    if cond
        out = a;
    else
        out = b;
    end
end