function ref = crawling_reference(x)
%CRAWLING_REFERENCE Recompute the one-leg crawling.m benchmarks.
%   crawling_reference() uses the original geometry and writes reference.json.
%   crawling_reference([l2 l3 Lb Wb h1 h2 h3 h4]) uses the first five values
%   in metres and writes crawling_updated.json. The last three heights are
%   kept as metadata. The 1 s period, Hermite polynomials, masses, impact
%   and contact parameters of crawling.m are fixed in both runs.
%   Source SHA-256: 9BA81D686A3CF51A4ABC19300205D1568DA9DE9848E9125C35093B6B1909EB3B
folder = fileparts(mfilename('fullpath'));
if nargin == 0
    ref = evaluateCrawling(0.30,0.30,1,0.40,0.50);
    writeReference(fullfile(folder,'reference.json'),ref)
    return
end
path = fullfile(folder,'crawling_updated.json');
try
    validateattributes(x,{'numeric'},{'real','finite','positive','vector','numel',8});
    x = double(x(:).');
    assert(x(4) < x(3),'Trunk width must be less than trunk length.')
    ref = evaluateCrawling(x(1),x(2),x(3),x(4),x(5));
    ref.valid = true;
    ref.geometry = x;
catch problem
    failed = struct('valid',false,'error',problem.message);
    if isnumeric(x) && isreal(x), failed.geometry = x; end
    writeReference(path,failed)
    rethrow(problem)
end
writeReference(path,ref)
end

function ref = evaluateCrawling(l2,l3,length_b,width_b,height_t)

%% Inputs

N_s = 1000; % fps
t_p = [0, 0.037890179, 0.075780358, 0.197592485, 0.223796243, 0.25, 1];

a_x = [0, -0.019863015, 0.324921884, -6.858964925, -2.811440914, 0.75];
b_x = [-0.75, 0.822677848, -12.82669949, 96.24455593, 41.98729097, -0.75];
c_x = [0, -41.50621331, 138.611402, -413.3896281, -170.9491639, 0];
d_x = [84.95832981, 450.1031995, -342.1760514, 589.0351893, 227.9322185, 0];

a_y = [0, 0.029384439, -0.11048263, -5.199932299, 7.670240608, 0];
b_y = [0, -2.32654791, 3.210522889, 80.48243425, -92.04288729, 0];
c_y = [0, 61.4023999, -11.66496172, -402.732017, 368.1715492, 0];
d_y = [216.3860701, -323.7926049, -2.392866033, 657.3269857, -490.8953989, 0];

length_t = 0.5625; % m

e = 0.05; % m
th1 = 0;
th6 = pi;

m = 55; % kg
mass = 0.5; % kg
g = 9.80665; % m/s^2
mu = 0.8;

R_s = 0.025; % m
E_s = 60e6; % Pa
nu_s = 0.47;
E_g = 31.5e9; % Pa
nu_g = 0.20;

%% Trajectory

x_i = [];
y_i = [];
t_i = [];

for i = 1:(length(t_p) - 1)
    t = linspace(t_p(i), t_p(i + 1), N_s * (t_p(i + 1) - t_p(i)));

    x_i = cat(2, x_i, a_x(i) + b_x(i) * t + c_x(i) * t.^2 + d_x(i) * t.^3);
    y_i = cat(2, y_i, a_y(i) + b_y(i) * t + c_y(i) * t.^2 + d_y(i) * t.^3);
    t_i = cat(2, t_i, t);
end

N = length(t_i);

%% Kinematics

omega = 2*pi/t_i(N);

y_t = e * sin(omega * t_i);
vy_t = e * omega * cos(omega * t_i);
ay_t = - e * omega^2 * sin(omega * t_i);

r1 = x_i;
r2 = y_i;
r3 = l3; % Shank, foot to knee
r4 = l2; % Thigh, knee to hip

r5 = height_t;
r6 = length_t/2;

bx = - r1 * cos(th1) - r6 * cos(th6);
by = hypot(r5 - r2, y_t);

phi_l = atan2(-y_t, r5 - r2);

b = hypot(bx, by);

cosa = bx./b;
sina = by./b;

alpha = atan2(sina, cosa);

[th3,th4] = legAngles(alpha,b,r3,r4);

%% Velocities

x_id = [];
y_id = [];

for i = 1:(length(t_p) - 1)
    t = linspace(t_p(i), t_p(i + 1), N_s * (t_p(i + 1) - t_p(i)));

    x_id = cat(2, x_id, b_x(i) + 2 * c_x(i) * t + 3 * d_x(i) * t.^2);
    y_id = cat(2, y_id, b_y(i) + 2 * c_y(i) * t + 3 * d_y(i) * t.^2);
end

r1_d = x_id;
r2_d = y_id;

u = r5 - r2;
v = -y_t;
u_d = -r2_d;
v_d = -vy_t;

bx_d = - r1_d * cos(th1);
by_d = (u.*u_d + v.*v_d)./by;

phi_d = (u.*v_d - v.*u_d)./by.^2;

omega3 = (bx_d .* cos(th4) + by_d .* sin(th4))./(r3 * sin(th4 - th3));
omega4 = (bx_d .* cos(th3) + by_d .* sin(th3))./(r4 * sin(th3 - th4));

omegak = omega3 - omega4;

%% Accelerations

x_idd = [];
y_idd = [];

for i = 1:(length(t_p) - 1)
    t = linspace(t_p(i), t_p(i + 1), N_s * (t_p(i + 1) - t_p(i)));

    x_idd = cat(2, x_idd, 2 * c_x(i) + 6 * d_x(i) * t);
    y_idd = cat(2, y_idd, 2 * c_y(i) + 6 * d_y(i) * t);
end

r1_dd = x_idd;
r2_dd = y_idd;

u_dd = -r2_dd;
v_dd = -ay_t;

bx_dd = - r1_dd * cos(th1);
by_dd = (u_d.^2 + u.*u_dd + v_d.^2 + v.*v_dd - by_d.^2)./by;

phi_dd = (u.*v_dd - v.*u_dd)./by.^2 ...
    - 2 * (u.*u_d + v.*v_d).*(u.*v_d - v.*u_d)./by.^4;

a3 = (bx_dd .* cos(th4) + by_dd .* sin(th4) ...
    + omega4 .* (by_d .* cos(th4) - bx_d .* sin(th4)) ...
    - r3 * omega3 .* (omega4 - omega3) .* cos(th4 - th3)) ...
    ./(r3 * sin(th4 - th3));

a4 = (bx_dd .* cos(th3) + by_dd .* sin(th3) ...
    + omega3 .* (by_d .* cos(th3) - bx_d .* sin(th3)) ...
    - r4 * omega4 .* (omega3 - omega4) .* cos(th3 - th4)) ...
    ./(r4 * sin(th3 - th4));

%% Dynamic Kinetics

com3 = r3/2;
com4 = r4/2;
I3 = (1/12) * mass * r3^2;
I4 = (1/12) * mass * r4^2;
inertias = [I3*ones(4,1); I4*ones(4,1)];

mass_t = m - 8 * mass;

i1 = 1:N;
i2 = 1 + mod(round((1:N) + N/2 - 1), N);
i3 = 1 + mod(round((1:N) + 3*N/4 - 1), N);
i4 = 1 + mod(round((1:N) + N/4 - 1), N);

i2(N) = i2(1);
i3(N) = i3(1);
i4(N) = i4(1);

x1 = x_i(i1) - length_t/2 + length_b/2;
x2 = x_i(i2) - length_t/2 + length_b/2;
x3 = x_i(i3) - length_t/2 - length_b/2;
x4 = x_i(i4) - length_t/2 - length_b/2;

r1_all = [r1(i1); r1(i2); r1(i3); r1(i4)];
r2_all = [r2(i1); r2(i2); r2(i3); r2(i4)];
r1_d_all = [r1_d(i1); r1_d(i2); r1_d(i3); r1_d(i4)];
r2_d_all = [r2_d(i1); r2_d(i2); r2_d(i3); r2_d(i4)];
r1_dd_all = [r1_dd(i1); r1_dd(i2); r1_dd(i3); r1_dd(i4)];
r2_dd_all = [r2_dd(i1); r2_dd(i2); r2_dd(i3); r2_dd(i4)];

u_all = r5 - r2_all;
v_all = repmat(-y_t, 4, 1);
u_d_all = -r2_d_all;
v_d_all = repmat(-vy_t, 4, 1);
u_dd_all = -r2_dd_all;
v_dd_all = repmat(-ay_t, 4, 1);

bx_all = -r1_all * cos(th1) - r6 * cos(th6);
by_all = hypot(u_all, v_all);
b_all = hypot(bx_all, by_all);

alpha_all = atan2(by_all, bx_all);
[th3_all,th4_all] = legAngles(alpha_all,b_all,r3,r4);

phi_all = atan2(v_all, u_all);

bx_d_all = -r1_d_all * cos(th1);
by_d_all = (u_all.*u_d_all + v_all.*v_d_all)./by_all;

phi_d_all = (u_all.*v_d_all - v_all.*u_d_all)./by_all.^2;

omega3_all = (bx_d_all .* cos(th4_all) + by_d_all .* sin(th4_all))./(r3 * sin(th4_all - th3_all));
omega4_all = (bx_d_all .* cos(th3_all) + by_d_all .* sin(th3_all))./(r4 * sin(th3_all - th4_all));

bx_dd_all = -r1_dd_all * cos(th1);
by_dd_all = (u_d_all.^2 + u_all.*u_dd_all + v_d_all.^2 + v_all.*v_dd_all - by_d_all.^2)./by_all;

phi_dd_all = (u_all.*v_dd_all - v_all.*u_dd_all)./by_all.^2 ...
    - 2 * (u_all.*u_d_all + v_all.*v_d_all).*(u_all.*v_d_all - v_all.*u_d_all)./by_all.^4;

a3_all = (bx_dd_all .* cos(th4_all) + by_dd_all .* sin(th4_all) ...
    + omega4_all .* (by_d_all .* cos(th4_all) - bx_d_all .* sin(th4_all)) ...
    - r3 * omega3_all .* (omega4_all - omega3_all) .* cos(th4_all - th3_all)) ...
    ./(r3 * sin(th4_all - th3_all));

a4_all = (bx_dd_all .* cos(th3_all) + by_dd_all .* sin(th3_all) ...
    + omega3_all .* (by_d_all .* cos(th3_all) - bx_d_all .* sin(th3_all)) ...
    - r4 * omega4_all .* (omega3_all - omega4_all) .* cos(th3_all - th4_all)) ...
    ./(r4 * sin(th3_all - th4_all));

xh = [length_b/2 * ones(1,N); length_b/2 * ones(1,N); ...
    -length_b/2 * ones(1,N); -length_b/2 * ones(1,N)];

yh = [-width_b/2 + y_t; width_b/2 + y_t; ...
    -width_b/2 + y_t; width_b/2 + y_t];

U3 = r4*sin(th4_all) + com3*sin(th3_all);
U4 = com4*sin(th4_all);

U3_d = r4*cos(th4_all).*omega4_all + com3*cos(th3_all).*omega3_all;
U4_d = com4*cos(th4_all).*omega4_all;

U3_dd = r4*(cos(th4_all).*a4_all - sin(th4_all).*omega4_all.^2) ...
    + com3*(cos(th3_all).*a3_all - sin(th3_all).*omega3_all.^2);
U4_dd = com4*(cos(th4_all).*a4_all - sin(th4_all).*omega4_all.^2);

xg3 = xh - r4*cos(th4_all) - com3*cos(th3_all);
xg4 = xh - com4*cos(th4_all);

yg3 = yh + U3.*sin(phi_all);
yg4 = yh + U4.*sin(phi_all);

zg3 = height_t - U3.*cos(phi_all);
zg4 = height_t - U4.*cos(phi_all);

axg3 = r4*(omega4_all.^2.*cos(th4_all) + a4_all.*sin(th4_all)) ...
    + com3*(omega3_all.^2.*cos(th3_all) + a3_all.*sin(th3_all));
axg4 = com4*(omega4_all.^2.*cos(th4_all) + a4_all.*sin(th4_all));

ayg3 = ay_t + U3_dd.*sin(phi_all) + 2*U3_d.*cos(phi_all).*phi_d_all ...
    + U3.*(cos(phi_all).*phi_dd_all - sin(phi_all).*phi_d_all.^2);
ayg4 = ay_t + U4_dd.*sin(phi_all) + 2*U4_d.*cos(phi_all).*phi_d_all ...
    + U4.*(cos(phi_all).*phi_dd_all - sin(phi_all).*phi_d_all.^2);

azg3 = -U3_dd.*cos(phi_all) + 2*U3_d.*sin(phi_all).*phi_d_all ...
    + U3.*(cos(phi_all).*phi_d_all.^2 + sin(phi_all).*phi_dd_all);
azg4 = -U4_dd.*cos(phi_all) + 2*U4_d.*sin(phi_all).*phi_d_all ...
    + U4.*(cos(phi_all).*phi_d_all.^2 + sin(phi_all).*phi_dd_all);

n3x = cos(th3_all);
n3y = -sin(th3_all).*sin(phi_all);
n3z = sin(th3_all).*cos(phi_all);

n4x = cos(th4_all);
n4y = -sin(th4_all).*sin(phi_all);
n4z = sin(th4_all).*cos(phi_all);

n3x_d = -sin(th3_all).*omega3_all;
n3y_d = -cos(th3_all).*omega3_all.*sin(phi_all) - sin(th3_all).*cos(phi_all).*phi_d_all;
n3z_d = cos(th3_all).*omega3_all.*cos(phi_all) - sin(th3_all).*sin(phi_all).*phi_d_all;

n4x_d = -sin(th4_all).*omega4_all;
n4y_d = -cos(th4_all).*omega4_all.*sin(phi_all) - sin(th4_all).*cos(phi_all).*phi_d_all;
n4z_d = cos(th4_all).*omega4_all.*cos(phi_all) - sin(th4_all).*sin(phi_all).*phi_d_all;

spin3 = phi_d_all.*cos(th3_all);
spin4 = phi_d_all.*cos(th4_all);

spin3_d = phi_dd_all.*cos(th3_all) - phi_d_all.*sin(th3_all).*omega3_all;
spin4_d = phi_dd_all.*cos(th4_all) - phi_d_all.*sin(th4_all).*omega4_all;

H3dx = I3*(phi_dd_all - spin3_d.*n3x - spin3.*n3x_d);
H3dy = I3*(-a3_all.*cos(phi_all) + omega3_all.*sin(phi_all).*phi_d_all ...
    - spin3_d.*n3y - spin3.*n3y_d);
H3dz = I3*(-a3_all.*sin(phi_all) - omega3_all.*cos(phi_all).*phi_d_all ...
    - spin3_d.*n3z - spin3.*n3z_d);

H4dx = I4*(phi_dd_all - spin4_d.*n4x - spin4.*n4x_d);
H4dy = I4*(-a4_all.*cos(phi_all) + omega4_all.*sin(phi_all).*phi_d_all ...
    - spin4_d.*n4y - spin4.*n4y_d);
H4dz = I4*(-a4_all.*sin(phi_all) - omega4_all.*cos(phi_all).*phi_d_all ...
    - spin4_d.*n4z - spin4.*n4z_d);

Fz = m*g + mass*sum(azg3 + azg4, 1);

X = mass*sum(xg3.*(g + azg3) - zg3.*axg3 ...
    + xg4.*(g + azg4) - zg4.*axg4, 1) ...
    - sum(H3dy + H4dy, 1);

Y = mass_t*(y_t*g - height_t*ay_t) ...
    + mass*sum(yg3.*(g + azg3) - zg3.*ayg3 ...
    + yg4.*(g + azg4) - zg4.*ayg4, 1) ...
    + sum(H3dx + H4dx, 1);

Fx_t = mass*sum(axg3 + axg4, 1);
Fy_t = mass_t*ay_t + mass*sum(ayg3 + ayg4, 1);

Mz = mass*sum(xg3.*ayg3 - yg3.*axg3 ...
    + xg4.*ayg4 - yg4.*axg4, 1) ...
    + sum(H3dz + H4dz, 1);

V = Fz/2 + Y/width_b;

V14 = ((x3 - x2)./(x1 - x3)).*V - (x3./(x1 - x3)).*Fz + X./(x1 - x3);

%% Impact

T = t_i(N);
order = [1 3 2 4];
legs = [2 3 4; 1 2 4; 1 3 4; 1 2 3];
quarter = 1 + mod(floor(4*t_i/T), 4);

xfeet = [x1; x2; x3; x4];
yfeet = [-width_b/2 * ones(1,N); width_b/2 * ones(1,N); ...
    -width_b/2 * ones(1,N); width_b/2 * ones(1,N)];

V_0 = zeros(4,N);

for i = 1:N
    support = legs(quarter(i),:);
    Bv = [ones(1,3); xfeet(support,i)'; yfeet(support,i)'];
    V_0(support,i) = Bv\[Fz(i); X(i); Y(i)];
end

V_feet = max(V_0, 0);
P_feet = zeros(4,N);
flight = false(4,N);
impact = false(4,N);

i = find(t_i(1:N-1) >= 3*T/4 & V14(1:N-1) >= 0 & V14(2:N) < 0, 1, 'last');

if ~isempty(i)
    t_0 = t_i(i) + (t_i(i+1) - t_i(i)) * V14(i)/(V14(i) - V14(i+1));

    a0 = (t_0 - t_i(i))/(t_i(i+1) - t_i(i));

    at0 = @(q) (1 - a0)*q(:,i) + a0*q(:,i+1);

    P1 = [at0(x1), -width_b/2, 0];
    P2 = [at0(x2),  width_b/2, 0];
    P3 = [at0(x3), -width_b/2, 0];
    P4 = [at0(x4),  width_b/2, 0];

    u23 = (P3 - P2)/norm(P3 - P2);

    d1 = norm(cross(u23, P1 - P2));
    d4 = norm(cross(u23, P4 - P2));

    G_t = [0, at0(y_t), height_t];

    I_Gt = mass_t/12 * (width_b^2*u23(1)^2 ...
        + length_b^2*u23(2)^2);

    I_t = I_Gt + mass_t * norm(cross(u23, G_t - P2))^2;

    G = [at0([xg3; xg4]), at0([yg3; yg4]), at0([zg3; zg4])];

    n = [at0([n3x; n4x]), at0([n3y; n4y]), at0([n3z; n4z])];
    n = n ./ vecnorm(n, 2, 2);

    r = G - P2;

    d_sq = sum(r.^2, 2) - (r*u23').^2;

    I_legs = sum(mass*d_sq + inertias.*(1 - (n*u23').^2));

    I_23 = I_t + I_legs;

    m_eff = I_23/d4^2;

    t_rot = [t_0, t_i(i+1:end)];
    a_rot = -d1 * [0, V14(i+1:end)]/I_23;
    dt = diff(t_rot);
    a = a_rot(1:end-1);
    b = a_rot(2:end);

    w_rot = [0, cumsum((a + b).*dt/2)];
    th_rot = [0, cumsum(w_rot(1:end-1).*dt + (2*a + b).*dt.^2/6)];

    th = mkpp(t_rot, [((b-a)./(6*dt))', a'/2, w_rot(1:end-1)', th_rot(1:end-1)']);
    w = mkpp(t_rot, [((b-a)./(2*dt))', a', w_rot(1:end-1)']);

    segment = @(s) find(t_p <= s, 1, 'last');
    h = @(s) a_y(segment(s)) + b_y(segment(s))*s ...
        + c_y(segment(s))*s^2 + d_y(segment(s))*s^3;
    gap = @(t) h(t - 3*T/4) - d4 * ppval(th,t);

    t_hit = fzero(gap, [t_0, T]);
    dt_rot = t_hit - t_0;
    t_4 = t_hit - 3*T/4;
    j = segment(t_4);

    omega_hit = ppval(w,t_hit);
    v_rot = d4 * omega_hit;

    E_eff = 1/((1 - nu_s^2)/E_s + (1 - nu_g^2)/E_g);
    k = (4/3) * E_eff * sqrt(R_s);

    dt_kin = T - t_hit;
    v_kin = -b_y(j) - 2*c_y(j)*t_4 - 3*d_y(j)*t_4^2;
    a_kin = @(t) -2*c_y(j) - 6*d_y(j)*(t_4 + t);
    v_0 = v_rot + v_kin;
    F_tip = griddedInterpolant(t_rot - t_hit, m_eff*d4*a_rot, 'linear');
    a_free = @(t) F_tip(t)/m_eff + a_kin(t);

    N_H = @(z) k * max(z,0).^(3/2);
    f = @(t,z) [z(2); a_free(t) - N_H(z(1))/m_eff];
    opt = odeset('RelTol',1e-10,'AbsTol',[1e-15 1e-13],'MaxStep',dt_kin/50);
    start = ode45(f, [0 dt_kin], [0; v_0], opt);
    z_0 = start.y(:,end);

    t_loss = t_0 - (3:-1:0)*T/4;
    t_touch = t_loss + dt_rot;
    Q_b = zeros(1,4);

    W = [mass_t; mass*ones(8,1)];
    J_t = mass_t/12 * diag([width_b^2, length_b^2, width_b^2 + length_b^2]);

    for q = 1:4
        p = order(q);
        r = order(mod(q,4) + 1);
        pair = intersect(legs(q,:), legs(mod(q,4) + 1,:));

        age = mod(t_i - t_loss(q), T);
        flight(p,:) = age < dt_rot;

        t_s = mod(q*T/4, T);
        j = find(t_i >= t_s & t_i < t_s + T/4);
        [ts, is] = unique(t_i(j), 'last');
        V_s = max(0,V_0(p,j(is)));
        B = griddedInterpolant(ts - t_s, V_s, 'pchip', 'nearest');

        t_end = T/4 - dt_rot - dt_kin;
        [Q_b(p), comp, back] = solve_transfer(B, N_H, m_eff, z_0, t_end);

        tc = comp.x(end);
        tf = back.x(end);
        impact(p,:) = age >= dt_rot & age <= dt_rot + dt_kin + tf;
        times = age(impact(p,:)) - dt_rot;
        t = unique([times, linspace(0,dt_kin,N_s), ...
            dt_kin + linspace(0,tc,N_s), dt_kin + linspace(tc,tf,N_s)]);

        s = t - dt_kin;
        a = s < 0;
        b = s >= 0 & s <= tc;
        c = s > tc;
        z = zeros(2,length(t));
        z(:,a) = deval(start,t(a));
        z(:,b) = deval(comp,s(b));
        z(:,c) = deval(back,min(s(c),tf));

        F = N_H(z(1,:));
        P = zeros(size(t));
        braking = s >= 0 & s < tf;
        Q = max(-B(s(braking)),-Q_b(p)*sign(z(2,braking)));
        P(braking) = Q.*z(2,braking);
        P(end) = 0;

        hit(p).t = t;
        hit(p).delta = z(1,:);
        hit(p).v = z(2,:);
        hit(p).N = F;
        hit(p).P = P;
        hit(p).tc = dt_kin + tc;
        hit(p).tf = dt_kin + tf;
        hit(p).B = B;

        [~, j] = ismember(times,t);
        V_feet(r,flight(p,:) | impact(p,:)) = 0;
        V_feet(p,flight(p,:)) = 0;
        V_feet(p,impact(p,:)) = F(j);
        P_feet(p,impact(p,:)) = P(j);
        quarter(impact(p,:)) = mod(q,4) + 1;

        for i = find(flight(p,:) | impact(p,:))
            A = [xfeet(pair(1),i), yfeet(pair(1),i), 0];
            C = [xfeet(pair(2),i), yfeet(pair(2),i), 0];
            axis_p = (C - A)/norm(C - A);

            G = [0, y_t(i), height_t; xg3(:,i), yg3(:,i), zg3(:,i); ...
                xg4(:,i), yg4(:,i), zg4(:,i)];
            n = [n3x(:,i), n3y(:,i), n3z(:,i); n4x(:,i), n4y(:,i), n4z(:,i)];

            a = cross(repmat(axis_p,9,1), G - A, 2);
            H = inertias .* (axis_p - (n*axis_p').*n);
            dF = W' * a;
            dM = W' * cross(G,a,2) + axis_p*J_t + sum(H,1);

            R = [Fz(i); X(i); Y(i)] - V_feet(p,i) * [1; xfeet(p,i); yfeet(p,i)];
            L = [1 1 -dF(3); A(1) C(1) dM(2); A(2) C(2) -dM(1)];
            sol = L\R;

            V_feet(pair,i) = sol(1:2);

            Fz(i) = Fz(i) + sol(3)*dF(3);
            X(i) = X(i) - sol(3)*dM(2);
            Y(i) = Y(i) + sol(3)*dM(1);
            Fx_t(i) = Fx_t(i) + sol(3)*dF(1);
            Fy_t(i) = Fy_t(i) + sol(3)*dF(2);
            Mz(i) = Mz(i) + sol(3)*dM(3);

            axg3(:,i) = axg3(:,i) + sol(3)*a(2:5,1);
            ayg3(:,i) = ayg3(:,i) + sol(3)*a(2:5,2);
            azg3(:,i) = azg3(:,i) + sol(3)*a(2:5,3);
            axg4(:,i) = axg4(:,i) + sol(3)*a(6:9,1);
            ayg4(:,i) = ayg4(:,i) + sol(3)*a(6:9,2);
            azg4(:,i) = azg4(:,i) + sol(3)*a(6:9,3);

            H3dx(:,i) = H3dx(:,i) + sol(3)*H(1:4,1);
            H3dy(:,i) = H3dy(:,i) + sol(3)*H(1:4,2);
            H3dz(:,i) = H3dz(:,i) + sol(3)*H(1:4,3);
            H4dx(:,i) = H4dx(:,i) + sol(3)*H(5:8,1);
            H4dy(:,i) = H4dy(:,i) + sol(3)*H(5:8,2);
            H4dz(:,i) = H4dz(:,i) + sol(3)*H(5:8,3);
        end
    end

end

V_1d = V_feet(1,:);
P_1 = P_feet(1,:);

%% Friction

Fx_feet = zeros(4,N);
Fy_feet = zeros(4,N);

for i = 1:N
    support = legs(quarter(i),:);
    Vz = V_feet(support,i);

    capacity = mu * max(Vz,0);
    wrench = [Fx_t(i); Fy_t(i); Mz(i)];
    [fx,fy] = friction_kkt(xfeet(support,i),yfeet(support,i), ...
        wrench,capacity);

    Fx_feet(support,i) = fx;
    Fy_feet(support,i) = fy;
end

Fx = Fx_feet(1,:);
Fy = Fy_feet(1,:);

%% Analytical Mechanics

U3_1 = U3(1,:);
U4_1 = U4(1,:);

J13 = r3 * sin(th3);
J14 = r4 * sin(th4);

J23 = r3 * cos(th3).*sin(phi_l);
J24 = r4 * cos(th4).*sin(phi_l);

J33 = -r3 * cos(th3).*cos(phi_l);
J34 = -r4 * cos(th4).*cos(phi_l);

Q3 = J13 .* Fx + J23 .* Fy + J33 .* V_1d;
Q4 = J14 .* Fx + J24 .* Fy + J34 .* V_1d;

Jg33x = com3*sin(th3);
Jg33y = com3*cos(th3).*sin(phi_l);
Jg33z = -com3*cos(th3).*cos(phi_l);

Jg44x = com4*sin(th4);
Jg44y = com4*cos(th4).*sin(phi_l);
Jg44z = -com4*cos(th4).*cos(phi_l);

Qd3 = mass*(Jg33x.*axg3(1,:) + Jg33y.*ayg3(1,:) ...
    + Jg33z.*(g + azg3(1,:))) ...
    - cos(phi_l).*H3dy(1,:) - sin(phi_l).*H3dz(1,:);

Qd4 = mass*(J14.*axg3(1,:) + J24.*ayg3(1,:) ...
    + J34.*(g + azg3(1,:)) ...
    + Jg44x.*axg4(1,:) + Jg44y.*ayg4(1,:) ...
    + Jg44z.*(g + azg4(1,:))) ...
    - cos(phi_l).*H4dy(1,:) - sin(phi_l).*H4dz(1,:);

tauk = Qd3 - Q3;
tauh = Qd4 - Q4 + tauk;

Qr = U3_1.*(cos(phi_l).*ayg3(1,:) + sin(phi_l).*(g + azg3(1,:))) * mass ...
    + U4_1.*(cos(phi_l).*ayg4(1,:) + sin(phi_l).*(g + azg4(1,:))) * mass ...
    + H3dx(1,:) + H4dx(1,:);

Qfr = (J13 + J14).*(cos(phi_l).*Fy + sin(phi_l).*V_1d);

taur = Qr - Qfr;

omega_sq = omegak.^2 + omega4.^2 + phi_d.^2;
i = P_1 ~= 0;

b_ctrl = zeros(1,N);
b_ctrl(i) = -P_1(i)./omega_sq(i);

tauk_c = -b_ctrl .* omegak;
tauh_c = -b_ctrl .* omega4;
taur_c = -b_ctrl .* phi_d;

tauk = tauk + tauk_c;
tauh = tauh + tauh_c;
taur = taur + taur_c;

%% Power

Pk = tauk .* omegak;
Ph = tauh .* omega4;
Pr = taur .* phi_d;

%% Peak and time RMS at the joint outputs
tau = [taur; tauh; tauk];
speed = [phi_d; omega4; omegak];
power = [Pr; Ph; Pk];
data = [tau; speed; power];
assert(isreal(data) && all(isfinite(data),'all'), 'Invalid crawling reference.')
ref.source = 'crawling.m';
ref.source_sha256 = '9BA81D686A3CF51A4ABC19300205D1568DA9DE9848E9125C35093B6B1909EB3B';
ref.joints = {'roll','pitch','knee'};
ref.power = max(abs(power),[],2).';
ref.rpm = max(abs(speed),[],2).' * (30/pi);
ref.torque = max(abs(tau),[],2).';
rms_t = @(z) sqrt(trapz(t_i,z.^2,2)/T).';
ref.power_rms = rms_t(power);
ref.rpm_rms = rms_t(speed)*(30/pi);
ref.torque_rms = rms_t(tau);
ref.units = struct('power','W','rpm','rpm','torque','N m', ...
    'power_rms','W','rpm_rms','rpm','torque_rms','N m');
ref.period = T;
ref.samples = N;
end

function [th3,th4] = legAngles(alpha,b,r3,r4)
assert(all(b > abs(r3-r4) + 1e-8 & b < r3+r4 - 1e-8,'all'), ...
    'Unreachable or singular posture in the crawling.m trajectory.')
A = (b.^2 - r3^2 + r4^2)./(2 * b * r4);
C = - (r4/r3) * sqrt(1 - A.^2);
if r3 == r4
    th3 = alpha - asin(C);
else
    % Use both components to retain the obtuse-angle branch when needed.
    cos3 = (b.^2 + r3^2 - r4^2)./(2 * b * r3);
    th3 = alpha + atan2(-C,cos3);
end
th4 = alpha - acos(A);
assert(all(abs(sin(th3-th4))>1e-5,'all'),'Singular crawling Jacobian.')
assert(all(abs(r3*cos(th3-alpha)+r4*cos(th4-alpha)-b)<1e-9,'all') && ...
    all(abs(r3*sin(th3-alpha)+r4*sin(th4-alpha))<1e-9,'all'),'Invalid leg closure.')
end

function writeReference(path,ref)
fid = fopen(path, 'wt', 'n', 'UTF-8');
assert(fid >= 0, 'Unable to open reference output for writing.')
finish = onCleanup(@() fclose(fid));
fprintf(fid, '%s\n', jsonencode(ref,'PrettyPrint',true));
end

%% Functions

function [Q_b, comp, back] = solve_transfer(B, N_H, M, z_0, t_end)
    settle = @(Q) contact(Q, B, N_H, M, z_0, t_end);
    lo = 0;
    hi = max(B.Values);
    gap_N = NaN;
    while hi - lo > 1e-8
        trial = (lo + hi)/2;
        gap_N = settle(trial);
        if isnan(gap_N)
            hi = trial;
        elseif gap_N < 0
            lo = trial;
        else
            break
        end
    end
    assert(isfinite(gap_N) && gap_N >= 0, 'No admissible braking interval.')
    Q_b = fzero(settle, [lo trial], optimset('TolX',1e-8));
    [err, comp, back] = settle(Q_b);
    assert(~isempty(back) && ~isempty(back.xe) && back.ie(end) == 1 ...
        && abs(err) < 1e-4 && back.y(1,end) > 0)
end

function [err, comp, back] = contact(Q, B, N_H, M, z_0, t_end)
    opt = odeset('RelTol',1e-9,'AbsTol',[1e-13 1e-11], ...
        'MaxStep',t_end/400,'Events',@(t,z) turning(t,z,-1));

    back = [];
    err = NaN;
    f = @(t,z) [z(2); (max(0,B(t) - Q) - N_H(z(1)))/M];
    comp = ode45(f, [0 t_end], z_0, opt);
    tc = comp.x(end);
    D = comp.y(1,end);

    if isempty(comp.xe) || comp.ie(end) ~= 1 || N_H(D) <= B(tc) + Q
        return
    end

    opt = odeset(opt,'Events',@(t,z) turning(t,z,1));
    f = @(t,z) [z(2); (B(t) + Q - N_H(z(1)))/M];
    back = ode45(f, [tc t_end], [D;0], opt);
    tf = back.x(end);
    if ~isempty(back.xe)
        err = N_H(back.y(1,end)) - B(tf);
    end
end

function [value,stop,direction] = turning(~,z,sign_v)
    value = [z(2); z(1)];
    stop = [1; 1];
    direction = [sign_v; -1];
end

function [fx,fy] = friction_kkt(x,y,wrench,capacity)
    fx = zeros(size(x));
    fy = zeros(size(y));

    loaded = capacity > 0;
    n = nnz(loaded);
    cap = capacity(loaded);

    A = [ones(1,n),zeros(1,n); zeros(1,n),ones(1,n); -y(loaded)',x(loaded)'];
    F = pinv(A)*wrench;
    gamma = zeros(n,1);

    for j = 1:200
        gap = hypot(F(1:n),F(n+1:end)) - cap;
        gap(gamma == 0) = max(gap(gamma == 0),0);

        [err,k] = max(abs(gap));

        if isempty(err) || err < 1e-10
            assert(norm(A*F - wrench,inf) < 1e-8, 'Contact forces do not balance the applied load.')
            fx(loaded) = F(1:n);
            fy(loaded) = F(n+1:end);
            return
        end

        assert(n >= 2 && hypot(wrench(1),wrench(2)) <= sum(cap) + 1e-10, ...
            'Insufficient friction at the loaded feet.')

        [gamma,F] = bisect_gamma(A,wrench,cap,gamma,k);
    end

    error('The friction multipliers did not converge.')
end

function [gamma,F] = bisect_gamma(A,wrench,cap,gamma,k)
    n = length(cap);
    gamma(k) = 0;
    F = weighted_forces(A,wrench,gamma);

    if hypot(F(k),F(k+n)) <= cap(k)
        return
    end

    lo = 0;
    hi = 1;

    while true
        gamma(k) = hi;
        F = weighted_forces(A,wrench,gamma);

        if hypot(F(k),F(k+n)) <= cap(k)
            break
        end

        lo = hi;
        hi = 2*hi;
        assert(hi < 1e12, 'Could not bracket the friction multiplier.')
    end

    while hi - lo > 1e-13 * (1 + hi)
        gamma(k) = (lo + hi)/2;
        F = weighted_forces(A,wrench,gamma);

        if hypot(F(k),F(k+n)) > cap(k)
            lo = gamma(k);
        else
            hi = gamma(k);
        end
    end

    gamma(k) = hi;
    F = weighted_forces(A,wrench,gamma);
end

function F = weighted_forces(A,wrench,gamma)
    w = 1./(1 + gamma);
    B = [w;w].*A';
    F = B*((A*B)\wrench);
end
