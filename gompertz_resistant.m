clear; clc; close all;

a = 0.0719;
K = 2410;
S0 = 198;
R0 = 2;

h = 0.01;
T = 80;
t = 0:h:T;

dVals = [0, 1.5, 2, 3];

figure; hold on;

for d = dVals
    S = zeros(size(t));
    R = zeros(size(t));

    S(1) = S0;
    R(1) = R0;

    for k = 1:length(t)-1
        N = S(k) + R(k);

        S(k+1) = S(k) + h*a*S(k)*log(K/N)*(1-d);
        R(k+1) = R(k) + h*a*R(k)*log(K/N);
    end

    plot(t, S+R, 'LineWidth', 2, ...
        'DisplayName', sprintf('d = %g', d));
end

yline(K, 'k--', 'K', 'HandleVisibility', 'off');

xlabel('Time (days)');
ylabel('Total tumor volume (mm^3)');
title('Sensitive-Resistant Tumor Model: Euler Method');

legend('Location', 'best');
grid on;
box on;