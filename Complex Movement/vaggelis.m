%% Setup

clear
close all
clc

l_knimis = 0.323;
l_miros = 0.323;

%% TROXIA

T = 1.224;
t = linspace(0,T,ceil(T*4000)+1);

tau = t/T; % κλασμα πραγματικου χρονου προς διαρκεια ανυψωσης
xs = 0.0;
ys = 0.08;
xf = 0.0; % bale 0.28125 gia tou tasou
yf = 0.559;
% Quintic time scaling for smooth motion
s = 10*tau.^3 - 15*tau.^4 + 6*tau.^5;
xTrajectory = xs + (xf - xs).*s;
yTrajectory = (yf - ys).*s;

figure(1)
plot(xTrajectory, yTrajectory, 'b-', 'LineWidth', 2)
xlabel('x [m]')
ylabel('y [m]')
axis equal
grid on

%% Kinematics
r1 = hypot(xTrajectory,yTrajectory);
th1 = atan2(yTrajectory, xTrajectory);
r2 = l_miros;
r3 = l_knimis;
r4 = ys; % αποσταση που ξεκιναει το ισχιο απο το εδαφος
th4 = pi/2;

bx = - r1.* cos(th1) - r4 * cos(th4);
by = - r1.* sin(th1) - r4 * sin(th4);

b = hypot(bx, by);

cosa = bx./b;
sina = by./b;

alpha = atan2(sina, cosa);

assert(all(b > abs(r2-r3) & b < r2+r3),'Unreachable or singular posture.')
A = (b.^2 - r2^2 + r3^2)./(2 * b * r3);
D = (b.^2 + r2^2 - r3^2)./(2 * b * r2);
S = sqrt(max(0,1 - A.^2));

th2 = alpha - atan2((r3/r2)*S,D);
th3 = alpha + atan2(S,A);

figure(2)
theme('light')
plot(100*tau, th2 * 180/pi, 'r-')
hold on
plot(100*tau, th3 * 180/pi, 'b-')
legend('\theta_2', '\theta_3')

xlabel('t/Τ 100[%]')
ylabel('\theta [deg]')
grid on


%% Animation
N = 100;
figure(3)

for i = round(linspace(1,numel(t),N))
    clf

    x0 = 0;
    y0 = 0;

    x1 = x0;
    y1 = y0 + r4*sin(th4);

    x2 = x1 +xTrajectory(i);
    y2 = y1 +yTrajectory(i);

    x3 = x2 +r2.*cos(th2(i));
    y3 = y2 +r2.*sin(th2(i));

    x4 = x3+r3.*cos(th3(i));
    y4 = y3+r3.*sin(th3(i));
    
   
    plot([x0 x1],[y0 y1],'b-','LineWidth',2)
    hold on
    plot([x1 x2],[y1 y2],'r-','LineWidth',2)
    hold on
    plot([x2 x3],[y2 y3],'b-','LineWidth',2)
    hold on
    plot([x3 x4],[y3 y4],'b-','LineWidth',2)
    hold on
    plot([x4 x0],[y4 y0],'b-','LineWidth',2)
    
    
    
    xlim([-0.80 0.60])
    ylim([-0.30 max(0.60, yf+0.05)])
   
    grid on
    drawnow
end



%% Γωνιακες ταχυτητες/επιταχυνσεις

% Ταχυτητες

s_dot = (30*tau.^2 - 60*tau.^3 + 30*tau.^4)/T;

xTrajectory_dot = (xf - xs).*s_dot;
yTrajectory_dot = (yf - ys).*s_dot;
x = xTrajectory;
y = yTrajectory;
xd = xTrajectory_dot;
yd = yTrajectory_dot;

bx_dot = -xd;
by_dot = -yd;

omega2 = (bx_dot .* cos(th3) + by_dot .* sin(th3))./(r2 * sin(th3 - th2));
omega3 = (bx_dot .* cos(th2) + by_dot .* sin(th2))./(r3 * sin(th2 - th3));

figure(4)
theme('light')
plot(100 * tau, omega2, 'r-')
hold on
plot(100 * tau, omega3, 'b-')
hold off
xlim([0, 100])
xlabel('t/T [%]')
ylabel('\omega [rad/s]')
legend('\omega_2', '\omega_3')
grid on

% Επιταχυνσεις

s_ddot = (60*tau - 180*tau.^2 + 120*tau.^3)/T^2;

xdd = (xf - xs) .* s_ddot;
ydd = (yf - ys) .* s_ddot;


bx_ddot = -xdd;
by_ddot = -ydd;

a1 = hypot(xdd , ydd);

a2 = (bx_ddot .* cos(th3) + by_ddot .* sin(th3) ...
    + omega3 .* (by_dot .* cos(th3) - bx_dot .* sin(th3)) ...
    - r2 * omega2 .* (omega3 - omega2) .* cos(th3 - th2)) ...
    ./(r2 * sin(th3 - th2));

a3 = (bx_ddot .* cos(th2) + by_ddot .* sin(th2) ...
    + omega2 .* (by_dot .* cos(th2) - bx_dot .* sin(th2)) ...
    - r3 * omega3 .* (omega2 - omega3) .* cos(th2 - th3)) ...
    ./(r3 * sin(th2 - th3));


figure(5)
theme('light')
plot(100 * tau, a2, 'r-')
hold on
plot(100 * tau, a3, 'b-')
hold off
xlim([0, 100])
xlabel('t/T [%]')
ylabel('a [rad/s^2]')
legend('a2', 'a3')
grid on


%% Δυναμική
m = 55; m1 = 0.5; g = 9.81;
L2 = r2; L3 = r3;
V_1d = m*(g+ydd)/4;          % έλεγξε το /4
I2 = m1*L2^2/3;  I3 = m1*L3^2/3;   % ράβδος ως προς το άκρο

% Επιτάχυνση γονάτου (B) και ΚΜ κνήμης
aBx = xdd - L2*cos(th2).*omega2.^2 - L2*sin(th2).*a2;
aBy = ydd - L2*sin(th2).*omega2.^2 + L2*cos(th2).*a2;
aG3x = aBx - (L3/2)*cos(th3).*omega3.^2 - (L3/2)*sin(th3).*a3;
aG3y = aBy - (L3/2)*sin(th3).*omega3.^2 + (L3/2)*cos(th3).*a3;

% Κνήμη: ροπές ως προς το γόνατο
Fc  = m1*(L3/2)*(cos(th3).*aBy - sin(th3).*aBx);
G3  = -m1*g*(L3/2)*cos(th3);
MV3 = V_1d*L3.*cos(th3);
MB  = I3*a3 + Fc - G3 - MV3;

% Μηρός: ροπές ως προς το ισχίο
Fc2 = m1*(L2/2)*(cos(th2).*ydd - sin(th2).*xdd);
G2  = -m1*g*(L2/2)*cos(th2);
FKx = -m1*aG3x;                        % δύναμη κνήμης στον μηρό
FKy = V_1d - m1*g - m1*aG3y;
MFK = L2*(cos(th2).*FKy - sin(th2).*FKx);
MA  = I2*a2 + Fc2 + MB - MFK - G2;

figure(6)
plot(100*tau, MB, 'k-', 'LineWidth', 1.2)
hold on
plot(100*tau, MA, 'b-', 'LineWidth', 1.2)
legend('M (γονατο)','M (ισχιο)')
xlabel('t/T [%]')
ylabel('M [Nm]')
title('Ροπη')
grid on  


figure(7)
plot(100*tau, V_1d)
grid on

%% Μέγιστες και ενεργές τιμές στις αρθρώσεις

nA = omega2*30/pi;
nB = (omega3 - omega2)*30/pi;
PA = MA.*omega2;
PB = MB.*(omega3 - omega2);

fprintf('\n%-12s %12s %12s %12s\n','Άρθρωση','|M| [Nm]','|n| [rpm]','|P| [W]')
fprintf('%-12s %12.4f %12.4f %12.4f\n','Ισχίο',max(abs(MA)),max(abs(nA)),max(abs(PA)))
fprintf('%-12s %12.4f %12.4f %12.4f\n','Γόνατο',max(abs(MB)),max(abs(nB)),max(abs(PB)))
rms_t = @(v) sqrt(trapz(t,v.^2)/T);
fprintf('\n%-12s %12s %12s %12s\n','Άρθρωση','M_rms [Nm]','n_rms [rpm]','P_rms [W]')
fprintf('%-12s %12.4f %12.4f %12.4f\n','Ισχίο',rms_t(MA),rms_t(nA),rms_t(PA))
fprintf('%-12s %12.4f %12.4f %12.4f\n','Γόνατο',rms_t(MB),rms_t(nB),rms_t(PB))
fprintf('\nT = %.4f s, Vmin = %.4f N, Vmax = %.4f N\n',T,min(V_1d),max(V_1d))
