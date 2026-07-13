% ex3_taper.m : 演習3 材料別テーパープロファイル
mu = 3.986004418e14; om = 7.2921159e-5; RE = 6378.137e3;

name  = {'高強度鋼','ケブラー','ザイロン','CNT(理論値)'};
sigma = [5, 3.6, 5.8, 130]*1e9;        % 引張強度 [Pa]
rho   = [7900, 1440, 1560, 1300];      % 密度 [kg/m^3]

r    = linspace(RE, 1.0e8, 2000);
Peff = @(r) -mu./r - 0.5*om^2*r.^2;
dPhi = Peff(r) - Peff(RE);             % 全材料で共通の「物理」

figure
for k = 1:numel(name)
    A = exp(rho(k)/sigma(k) * dPhi);   % 材料ごとの「工学」
    semilogy((r-RE)/1e3, A, 'LineWidth', 1.5); hold on
    taper = exp(rho(k)/sigma(k) * 4.842e7);
    fprintf('%-12s テーパー比 = %.3g\n', name{k}, taper);
end
xlabel('高度 [km]'); ylabel('断面積比 A(r)/A_{anchor}');
legend(name, 'Location','northeast'); grid on
title('等応力テーパー:材料ですべてが決まる')
