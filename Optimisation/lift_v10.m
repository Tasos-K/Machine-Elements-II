function [checks, r] = lift_v10(T, showPlots, h0)
%LIFT_V10 Ανύψωση με ακίνητα πέλματα και δυναμική τεσσάρων ποδιών.
%   lift_v10              Χρόνος και γεωμετρία από τη βελτιστοποίηση.
%   lift_v10(1.223)       Έλεγχος διαφορετικής διάρκειας.
%   lift_v10(1.200,1,.10) Έλεγχος από αρχικό ύψος 100 mm.
folder = fileparts(mfilename('fullpath'));
d = jsondecode(fileread(fullfile(folder,'result.json')));
if nargin < 1 || isempty(T), T = d.T(5); end
if nargin < 2, showPlots = true; end
if nargin < 3, h0 = d.liftPlanarOnly.h0; end
x = d.x(:).';
[checks,r] = verify_v10(x,reshape(d.T(1:4),1,4),.00025,d.trims(:).', ...
    "lift_v10_check.json",[h0 T]);
disp(table(["Roll";"Pitch";"Knee"], checks.torque(:), checks.rpm(:), checks.power(:), ...
    checks.torque_rms(:),checks.rpm_rms(:),checks.power_rms(:), ...
    'VariableNames',{'Joint','Torque_Nm','Speed_rpm','Power_W','TorqueRMS_Nm','SpeedRMS_rpm','PowerRMS_W'}))
fprintf('T = %.3f s, h = %.0f - %.0f mm\n', T, 1000*h0, 1000*x(5))
fprintf('Pmax = %.4f W, limit = %.4f W\n',max(checks.power),d.limits.power)
fprintf('Prms = %.6f W, limit = %.6f W\n',max(checks.power_rms),d.limits.power_rms)
fprintf('nrms = %.6f rpm, limit = %.6f rpm\n',max(checks.rpm_rms),d.limits.rpm_rms)
if ~showPlots, return, end

figure('Name','Ανύψωση κορμού | V10','Color','w')
tiledlayout(2,2,'TileSpacing','compact','Padding','compact')
t = r.t;
nexttile
plot(t,squeeze(r.F_grf(3,:,:)).','LineWidth',1.25)
xlabel('t [s]'), ylabel('N [N]'), grid on
legend('RL','RR','FL','FR','Location','best')
Y = {r.tau, r.dq*30/pi, r.tau.*r.dq};
units = {'|\tau| [N m]','|n| [rpm]','|P| [W]'};
limits = [d.limits.torque d.limits.rpm d.limits.power];
for k = 1:3
    nexttile
    plot(t,squeeze(max(abs(Y{k}),[],2)).','LineWidth',1.25)
    yline(limits(k),'--','HandleVisibility','off')
    xlabel('t [s]'), ylabel(units{k}), grid on
    legend('Roll','Pitch','Knee','Location','best')
end
end
