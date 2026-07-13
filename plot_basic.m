% plot_basic.m : 重力と遠心加速度の比較(第3章)
clear; close all;
mu = 3.986004418e14;  omega = 7.2921159e-5;
r  = linspace(6378e3, 100000e3, 500);   % 地心距離 [m]

g_grav = mu ./ r.^2;              % 重力加速度
a_cf   = omega^2 .* r;            % 遠心加速度

figure;
plot(r/1e6, g_grav, 'b-',  'LineWidth', 1.5); hold on
plot(r/1e6, a_cf,   'r--', 'LineWidth', 1.5);
xlabel('地心距離 r [10^3 km]');
ylabel('加速度 [m/s^2]');
legend('重力 \mu/r^2', '遠心 \omega^2 r');
grid on
title('2本の曲線の交点が静止軌道');
