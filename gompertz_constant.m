% Analytical solution of Gompertz growth with Norton-Simon kill, constant dose
%   dV/dt = a*V*ln(K/V)*(1 - d),   d = epsilon*c (constant)
%   V(t)  = K * (V0/K)^( exp(-a*(1-d)*t) )

clear; clc; close all;

% ---- parameters ----
% Benzekry et al. (2014) breast tumor parameters
a  = 0.0719;       % 1/day (their beta)
K  = 2410;         % carrying capacity (mm^3)
V0 = 200;          % initial tumor volume (mm^3)
T  = 100;          % final time (days)

dVals = [0, 0.5, 1, 1.5, 3];   % values of d = epsilon*c to compare
t = linspace(0, T, 1000);

V = @(t, d) K .* (V0./K).^( exp(-a.*(1 - d).*t) );

figure('Position', [100 100 750 480]); hold on;
cmap = lines(numel(dVals));

for j = 1:numel(dVals)
    d = dVals(j);
    plot(t, V(t, d), 'LineWidth', 2, 'Color', cmap(j,:), ...
        'DisplayName', sprintf('d = %.1f', d));
end

yline(K, 'k--', 'K', 'HandleVisibility', 'off');   % carrying capacity
yline(0, 'k:', 'HandleVisibility', 'off');        % V = 0 equilibrium

xlabel('Time (days)');
ylabel('Tumor Volume (mm^3)');
title('Gompertz + Norton-Simon, constant dose: V(t) = K (V_0/K)^{e^{-a(1-d)t}}');

legend('Location', 'east');
ylim([-0.05*K, 1.1*K]);
box on; grid on;