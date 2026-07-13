% ex2_tension.m : 演習2 張力分布の数値積分と解析解の比較
mu = 3.986004418e14; om = 7.2921159e-5; RE = 6378.137e3;
lam = 1.0;                              % 線密度 [kg/m]

r    = linspace(RE, 1.0e8, 5000);
geff = mu./r.^2 - om^2*r;

T_num = lam * cumtrapz(r, geff);        % 数値積分
Peff  = @(r) -mu./r - 0.5*om^2*r.^2;    % 実効ポテンシャル
T_ana = lam * (Peff(r) - Peff(RE));     % 解析解(第8章)

[Tmax, imax] = max(T_num);
fprintf('最大張力 %.4e N (高度 %.0f km)\n', Tmax, (r(imax)-RE)/1e3);

figure
subplot(2,1,1)
plot((r-RE)/1e3, T_num/1e6, 'LineWidth',1.5); hold on
plot((r-RE)/1e3, T_ana/1e6, '--', 'LineWidth',1.5);
legend('数値積分 (cumtrapz)','解析解','Location','south')
ylabel('張力 T [MN]'); grid on
subplot(2,1,2)
semilogy((r-RE)/1e3, abs(T_num-T_ana)./max(abs(T_ana),eps), 'LineWidth',1.2)
xlabel('高度 [km]'); ylabel('相対誤差'); grid on
