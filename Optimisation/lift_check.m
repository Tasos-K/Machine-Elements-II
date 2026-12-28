function result = lift_check(l2,l3,h0,hf,T)
%LIFT_CHECK Independent computation of the vertical lift from vaggelis.m.
%   All lengths in metres, duration in seconds. Each foot carries a quarter
%   of the vertical load. Joint order is roll, pitch, knee.
arguments
    l2 (1,1) double {mustBeFinite,mustBePositive}
    l3 (1,1) double {mustBeFinite,mustBePositive}
    h0 (1,1) double {mustBeFinite,mustBePositive}
    hf (1,1) double {mustBeFinite,mustBePositive}
    T  (1,1) double {mustBeFinite,mustBePositive}
end
assert(h0<hf && h0>abs(l2-l3) && hf<l2+l3,'Unreachable or singular lift.')

t = linspace(0,T,ceil(T*4000)+1);
u = t/T;
h = h0 + (hf-h0)*(10*u.^3 - 15*u.^4 + 6*u.^5);
dh = (hf-h0)*(30*u.^2 - 60*u.^3 + 30*u.^4)/T;
ddh = (hf-h0)*(60*u - 180*u.^2 + 120*u.^3)/T^2;

% The foot remains fixed, directly below the hip.
A = (h.^2 - l2^2 + l3^2)./(2*h*l3);
D = (h.^2 + l2^2 - l3^2)./(2*h*l2);
S = sqrt(max(0,1-A.^2));
th2 = -pi/2 - atan2(l3/l2*S,D);
th3 = -pi/2 + atan2(S,A);
c2 = cos(th2);
s2 = sin(th2);
c3 = cos(th3);
s3 = sin(th3);
assert(max(hypot(l2*c2 + l3*c3,h + l2*s2 + l3*s3))<1e-10,'Leg closure failed.')
d = sin(th3-th2);
assert(all(abs(d)>1e-8),'Singular lift Jacobian.')

% Differentiate the two components of the loop closure twice.
omega2 = -dh.*s3./(l2*d);
omega3 =  dh.*s2./(l3*d);
rx = l2*c2.*omega2.^2 + l3*c3.*omega3.^2;
ry = l2*s2.*omega2.^2 + l3*s3.*omega3.^2 - ddh;
a2 =  (rx.*c3 + ry.*s3)./(l2*d);
a3 = -(rx.*c2 + ry.*s2)./(l3*d);

m = 55;
m1 = 0.5;
g = 9.81;
V = m*(g+ddh)/4;
I2 = m1*l2^2/3;
I3 = m1*l3^2/3;
aBx = -l2*c2.*omega2.^2 - l2*s2.*a2;
aBy = ddh - l2*s2.*omega2.^2 + l2*c2.*a2;
aG3x = aBx - (l3/2)*(c3.*omega3.^2 + s3.*a3);
aG3y = aBy - (l3/2)*(s3.*omega3.^2 - c3.*a3);

Fc = m1*(l3/2)*(c3.*aBy - s3.*aBx);
G3 = -m1*g*(l3/2)*c3;
MV3 = V*l3.*c3;
MB = I3*a3 + Fc - G3 - MV3;
Fc2 = m1*(l2/2)*c2.*ddh;
G2 = -m1*g*(l2/2)*c2;
FKx = -m1*aG3x;
FKy = V - m1*g - m1*aG3y;
MFK = l2*(c2.*FKy - s2.*FKx);
MA = I2*a2 + Fc2 + MB - MFK - G2;

tau = [MA;MB];
dq = [omega2;omega3-omega2];
peak = @(z) [0, max(abs(z),[],2).'];
rms_t = @(v) [0, sqrt(trapz(t,v.^2,2)/T).'];
result = struct('geometry',[l2 l3 h0 hf], 'period',T, 'dt',t(2), ...
    'samples',numel(t), 'torque',peak(tau), 'rpm',peak(dq*30/pi), ...
    'torque_rms',rms_t(tau),'rpm_rms',rms_t(dq*30/pi),'power_rms',rms_t(tau.*dq), ...
    'power',peak(tau.*dq),'minFz',min(V),'maxFz',max(V));
out = fullfile(fileparts(mfilename('fullpath')),'lift_check.json');
[fid,msg] = fopen(out,'wt','n','UTF-8');
if fid<0
    error('lift_check:open','%s',msg)
end
closer = onCleanup(@() fclose(fid));
fprintf(fid,'%s\n',jsonencode(result,PrettyPrint=true));
end
