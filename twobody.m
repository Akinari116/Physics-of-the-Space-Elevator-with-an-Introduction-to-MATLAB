% twobody.m : 2体問題の軌道伝播(第5章)
clear; close all;
mu = 3.986004418e14;                          % [m^3/s^2]

odefun = @(t, s) [ s(4:6);                    % dr/dt = v
                  -mu * s(1:3) / norm(s(1:3))^3 ];

r0 = [7000e3; 0; 0];                          % 高度622 kmを出発
v0 = [0; 8.0e3; 0];                           % 東向き 8.0 km/s(楕円軌道)
opts = odeset('RelTol', 1e-10, 'AbsTol', 1e-6);
[t, s] = ode45(odefun, [0, 4*3600], [r0; v0], opts);

plot(s(:,1)/1e6, s(:,2)/1e6, 'LineWidth', 1.2); hold on
plot(0, 0, 'ko', 'MarkerFaceColor', 'k');     % 地球
axis equal; grid on
xlabel('x [10^3 km]'); ylabel('y [10^3 km]');
