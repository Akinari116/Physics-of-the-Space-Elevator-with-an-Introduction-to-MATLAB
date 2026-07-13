% geo_radius.m : 静止軌道半径を計算して表示する(第1章)
clear;
mu    = 3.986004418e14;    % 地球重力定数 [m^3/s^2]
omega = 7.2921159e-5;      % 自転角速度 [rad/s]

r_geo = (mu/omega^2)^(1/3);            % 静止軌道半径 [m]
fprintf('静止軌道半径 = %.1f km\n', r_geo/1e3);
