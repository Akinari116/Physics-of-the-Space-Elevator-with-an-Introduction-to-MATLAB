% ex4_release.m : 演習4 リリース軌道マップと数値検証
mu = 3.986004418e14; om = 7.2921159e-5; RE = 6378.137e3;
rgeo = (mu/om^2)^(1/3);

%---- (a) 解析マップ ----
r  = linspace(RE, 1.0e8, 4000);
x  = r/rgeo;
e  = abs(1 - x.^3);                    % 離心率
p  = r .* x.^3;                        % 半通径
rp = p ./ (1 + e);                     % 近地点
ra = p ./ (1 - e);  ra(e >= 1) = NaN;  % 遠地点(双曲線ではNaN)

figure
semilogy((r-RE)/1e3, rp/1e3, 'LineWidth',1.5); hold on
semilogy((r-RE)/1e3, ra/1e3, 'LineWidth',1.5);
yline(384400, 'k:', '月の距離');
yline(RE/1e3, 'k--', '地表');
xline((2^(1/3)*rgeo-RE)/1e3, 'r--', '脱出');
xlabel('リリース高度 [km]'); ylabel('距離 [km]');
legend('近地点 r_p','遠地点 r_a','Location','northwest'); grid on

%---- (b) ode45で1本の軌道を検証 ----
r0 = RE + 40000e3;                     % 高度40,000 kmでリリース
s0 = [r0; 0; 0; om*r0];                % [x; y; vx; vy] 慣性系
rhs = @(t,s) [s(3); s(4); -mu*s(1:2)/norm(s(1:2))^3];

xr    = r0/rgeo;                       % 無次元リリース半径
rp_th = r0*xr^3/(1+abs(1-xr^3));       % 解析近地点
ra_th = r0*xr^3/(1-abs(1-xr^3));       % 解析遠地点
a_th  = (rp_th + ra_th)/2;             % 軌道長半径
Torb  = 2*pi*sqrt(a_th^3/mu);          % 軌道周期(ケプラー第3法則)

opts = odeset('RelTol',1e-10,'AbsTol',1e-6);
[t,s] = ode45(rhs, [0 2*Torb], s0, opts);

rr = sqrt(s(:,1).^2 + s(:,2).^2);
fprintf('数値: r_min=%.0f km, r_max=%.0f km\n', min(rr)/1e3, max(rr)/1e3);
fprintf('解析: r_p =%.0f km, r_a =%.0f km\n', rp_th/1e3, ra_th/1e3);

figure
plot(s(:,1)/1e3, s(:,2)/1e3, 'LineWidth',1.2); hold on
plot(0,0,'ko','MarkerFaceColor','k'); axis equal; grid on
xlabel('x [km]'); ylabel('y [km]'); title('リリース後の慣性系軌道')
