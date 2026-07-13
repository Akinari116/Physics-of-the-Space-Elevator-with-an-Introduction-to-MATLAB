function g = eff_gravity(r)
% EFF_GRAVITY 実効重力加速度 [m/s^2] を返す(第4章)
%   rは地心距離 [m],配列可。下向きを正とする。ゼロになるのが静止軌道。
mu    = 3.986004418e14;
omega = 7.2921159e-5;
g = mu./r.^2 - omega^2.*r;
end
