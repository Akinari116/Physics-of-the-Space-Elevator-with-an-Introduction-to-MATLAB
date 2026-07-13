% ex5_lumped.m : 演習5 集中質量モデルによるテザー振動
clear; close all
mu = 3.986004418e14; om = 7.2921159e-5; RE = 6378.137e3;

r_top = 1.0e8;                 % 先端半径 100,000 km
lam   = 1.0;                   % 線密度 [kg/m]
N     = 6;                     % 内部節点数(可動質点は N+1 個)
L     = (r_top - RE)/(N+1);    % 区間長

% --- カウンターウェイト質量(第9章:アンカー張力 5 MN を目標に) ---
segInt = @(a,b) lam*( om^2*(b.^2-a.^2)/2 - mu*(1./a - 1./b) );
fcw    = om^2*r_top - mu/r_top^2;     % 先端の単位質量あたり正味外向き力
mcw    = (0.5e7 - segInt(RE, r_top)) / fcw;
fprintf('m_cw = %.3e kg\n', mcw);

% --- 節点の初期半径・質量・各ばねの静的張力 ---
r0   = RE + (1:N+1)'*L;
mass = lam*L*ones(N+1,1);  mass(end) = mcw + lam*L/2;
Tj   = zeros(N+1,1);
for k = 1:N+1
    smid  = RE + (k-1)*L + L/2;       % 各区間の中点より上を積分
    Tj(k) = segInt(smid, r_top) + mcw*fcw;
end
fprintf('静的張力 [MN]: '); fprintf('%.1f ', Tj/1e6); fprintf('\n');

EA = max(Tj)/0.02;             % 最大張力でひずみ2%になる剛性
L0 = L*EA ./ (EA + Tj);        % 初期にちょうど静的張力となる自然長

% --- 初期条件:全体を 0.05° 傾ける ---
th   = deg2rad(0.05);
pos0 = [r0*cos(th), r0*sin(th)];             % (N+1)行2列
vel0 = zeros(N+1, 2);
s0   = [reshape(pos0',[],1); reshape(vel0',[],1)];
% 状態ベクトル: [x1;y1;...;x7;y7; vx1;vy1;...;vx7;vy7]

% --- 積分(硬い系なので ode15s) ---
opts  = odeset('RelTol',1e-8, 'AbsTol',1e-4, 'MaxStep',600);
tend  = 6*86400;                             % 6日間
[t,s] = ode15s(@(t,s) rhs(t,s,mu,om,RE,mass,EA,L0,N), [0 tend], s0, opts);

ytip = s(:, 2*(N+1));                        % 先端節点の y 座標
figure
plot(t/86400, ytip/1e3, 'LineWidth', 1.4); grid on
xlabel('時間 [日]'); ylabel('先端の横変位 [km]')
title('テザー先端のライブレーション(初期傾き0.05°)')

% --- 右辺関数(スクリプト末尾のローカル関数) ---
function dsdt = rhs(~, s, mu, om, RE, mass, EA, L0, N)
    n = N + 1;
    p = reshape(s(1:2*n),     2, n)';   % n行2列:位置
    v = reshape(s(2*n+1:end), 2, n)';   % n行2列:速度

    rr = sqrt(sum(p.^2, 2));
    F  = -mu*(mass./rr.^3).*p;          % 重力
    F  = F + (mass*om^2).*p;            % 遠心力
    F(:,1) = F(:,1) + 2*mass*om.*v(:,2);   % コリオリ力 x成分
    F(:,2) = F(:,2) - 2*mass*om.*v(:,1);   % コリオリ力 y成分

    nodes = [RE 0; p];                  % 先頭にアンカーを追加
    for k = 1:n                         % ばね(押しは伝えない)
        d = nodes(k+1,:) - nodes(k,:);
        l = norm(d);
        T = max(EA*(l - L0(k))/L0(k), 0);   % 伸びたときだけ張力
        u = d / l;
        F(k,:) = F(k,:) - T*u;              % 上側の節点は下向きに引かれる
        if k > 1
            F(k-1,:) = F(k-1,:) + T*u;      % 下側の節点は上向きに引かれる
        end
    end
    dsdt = [reshape(v',[],1); reshape((F./mass)',[],1)];
end
