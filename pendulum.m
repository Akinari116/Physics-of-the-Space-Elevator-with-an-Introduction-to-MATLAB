% pendulum.m : 単振り子を ode45 で解く(第5章)
clear; close all;
g = 9.81;  L = 1.0;                       % [m/s^2], [m]

odefun = @(t, s) [ s(2);                  % dθ/dt = ω
                  -(g/L)*sin(s(1)) ];     % dω/dt = -(g/L)sinθ

s0    = [pi/3; 0];                        % 初期条件:60度から静かに放す
tspan = [0 10];
[t, s] = ode45(odefun, tspan, s0);

plot(t, rad2deg(s(:,1)), 'LineWidth', 1.5);
xlabel('時間 [s]'); ylabel('振れ角 [deg]'); grid on
