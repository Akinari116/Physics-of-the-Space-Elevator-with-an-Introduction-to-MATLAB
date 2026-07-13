% ex1_geff.m : 演習1 実効重力プロファイル
mu = 3.986004418e14; om = 7.2921159e-5; RE = 6378.137e3;

r    = linspace(RE, 1.0e8, 2000);      % 地表から100,000 km
geff = mu./r.^2 - om^2*r;              % 要素ごとの演算!

rgeo = (mu/om^2)^(1/3);                % 解析解
rnum = fzero(@(r) mu./r.^2 - om^2*r, 4e7);   % 数値解(初期推定 4e7 m)
fprintf('解析解 rgeo = %.3f km\n', rgeo/1e3);
fprintf('数値解 rnum = %.3f km\n', rnum/1e3);

figure
plot((r-RE)/1e3, geff, 'LineWidth', 1.5); hold on
yline(0, 'k--');
xline((rgeo-RE)/1e3, 'r--', 'GEO');
xlabel('高度 [km]'); ylabel('g_{eff} [m/s^2]'); grid on
title('回転系で感じる実効重力')
