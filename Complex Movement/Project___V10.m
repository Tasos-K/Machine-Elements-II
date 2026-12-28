%% ========================================================================
%  PROJECT  - Κινηματική & Δυναμική Ανάλυση Τετράποδου Ρομπότ
%  ========================================================================
clear; clc; close all;
set(groot, 'DefaultFigureWindowStyle', 'docked');

fprintf('===================================================    PROJECT     ===================================================\n\n');




% 1. ΡΥΘΜΙΣΕΙΣ, ΓΕΩΜΕΤΡΙΑ, ΜΑΖΕΣ & ACTUATORS
fprintf('Βήμα 1: Γεωμετρία, μάζες, αδράνειες                         ...');
tic;

% 1.1 Ρυθμίσεις εκτέλεσης
cfg.run_cases         = [1 2 3 4];   % 0°, 15°, 1 σκαλοπάτι, 4 σκαλοπάτια
cfg.plot_trajectories = true;
cfg.plot_cases        = [1 2 3 4];
cfg.animate_cases     = [1 2 3 4];
cfg.playback_speed    = 1.0;
cfg.save_videos       = false;       % true: αποθήκευση animations ως .mp4, false: μόνο προβολή
cfg.video_fps         = 60;          % Καρέ/sec για εξαγωγή βίντεο
cfg.use_multibody_grf = true;        % true: πολυσωματική GRF, false: SRB
cfg.use_kkt_friction  = true;        % true: ενεργός κώνος τριβής Coulomb (KKT)
cfg.mu_friction       = 0.80;        % Συντελεστής τριβής μ - Εξ. (70)

% 1.2 Γεωμετρία κορμού και συνδέσμων [m]
robot.Lb = 0.746;
robot.Wb = 0.427;
robot.Tb = 0.16;

robot.l1 = 0.10;   % Hip Roll offset (ΟΑ)
robot.l2 = 0.323;   % Μηρός (ΑΚ)
robot.l3 = 0.323;   % Κνήμη (ΚΓ)

% Θέσεις ισχίων h_i{B} - Εξ. (9) | Πόδια: 1:RL, 2:RR, 3:FL, 4:FR
robot.leg_names = {'RL', 'RR', 'FL', 'FR'};
robot.h = [ -robot.Lb/2, -robot.Lb/2,  robot.Lb/2,  robot.Lb/2 ;
             robot.Wb/2, -robot.Wb/2,  robot.Wb/2, -robot.Wb/2 ;
                      0,           0,           0,           0 ];

robot.leg_side  = [+1, -1, +1, -1];          % +1: αριστερά, -1: δεξιά
robot.leg_phase = [0.00, 0.50, 0.25, 0.75];  % Σειρά ανύψωσης: RL -> FL -> RR -> FR

% 1.3 Μάζες [kg] και τανυστές αδράνειας [kg*m^2]
robot.g      = 9.80665;
robot.m_body = 49.4;
robot.m1     = 0.45;
robot.m2     = 0.60;
robot.m3     = 0.35;
robot.M_tot  = robot.m_body + 4*(robot.m1 + robot.m2 + robot.m3);

% Τανυστής αδράνειας κορμού I_b{B} - Εξ. (67)
robot.I_body = (robot.m_body/12) * diag([ ...
    robot.Wb^2 + robot.Tb^2, ...
    robot.Lb^2 + robot.Tb^2, ...
    robot.Lb^2 + robot.Wb^2 ]);

% Τοπικοί τανυστές αδράνειας συνδέσμων - Εξ. (40)
robot.I1 = diag([robot.m1*robot.l1^2/12,  0.0005,                  robot.m1*robot.l1^2/12]);
robot.I2 = diag([robot.m2*robot.l2^2/12,  robot.m2*robot.l2^2/12,  0.0015]);
robot.I3 = diag([robot.m3*robot.l3^2/12,  robot.m3*robot.l3^2/12,  0.0012]);

% Θέσεις Κ.Μ. συνδέσμων ως ποσοστό μήκους - Εξ. (43)-(45)
robot.c1_frac = 0.5;
robot.c2_frac = 0.5;
robot.c3_frac = 0.5;

% 1.4 Παράμετροι κινητήρων & μειωτήρων [Hip Roll; Hip Pitch; Knee Pitch]
act.N_gear     = [10;      10;      10     ];
act.eta        = [0.88;    0.88;    0.88   ];
act.J_motor    = [4.86e-4; 4.86e-4; 4.86e-4];   % [kg*m^2]
act.J_gear_in  = [1e-5;    1e-5;    1e-5   ];   % [kg*m^2]
act.J_gear_out = [0;       0;       0      ];   % [kg*m^2]

fprintf('  (%.2f s)\n\n', toc);




% 2. ΚΙΝΗΜΑΤΙΚΗ ΚΟΡΜΟΥ (Rb, dRb, ddRb, ω{B}, ω̇{B})
fprintf('Βήμα 2: Πίνακας περιστροφής Rb + ω{B}                       ...');
tic;

syms phi_s psi_s gam_s dphi_s dpsi_s dgam_s ddphi_s ddpsi_s ddgam_s real

% Πίνακας περιστροφής {B} -> {W} - Εξ. (1)
Rz_s = [ cos(gam_s), -sin(gam_s),  0 ;
         sin(gam_s),  cos(gam_s),  0 ;
                  0,           0,  1 ];

Ry_s = [ cos(psi_s),  0, -sin(psi_s) ;
                  0,  1,           0 ;
         sin(psi_s),  0,  cos(psi_s) ];

Rx_s = [ 1,           0,           0 ;
         0,  cos(phi_s), -sin(phi_s) ;
         0,  sin(phi_s),  cos(phi_s) ];

Rb_s = Rz_s * Ry_s * Rx_s;

% Χρονικές παράγωγοι Rb - Εξ. (2)-(3)
d_dt_body = @(E) diff(E, phi_s)*dphi_s   + diff(E, psi_s)*dpsi_s   + diff(E, gam_s)*dgam_s + ...
                 diff(E, dphi_s)*ddphi_s + diff(E, dpsi_s)*ddpsi_s + diff(E, dgam_s)*ddgam_s;
dRb_s  = d_dt_body(Rb_s);
ddRb_s = d_dt_body(dRb_s);

% Γωνιακή ταχύτητα και επιτάχυνση στο {B} - Εξ. (51)-(53)
wB_s  = simplify([dphi_s; 0; 0] + Rx_s.' * [0; -dpsi_s; 0] + Rx_s.' * Ry_s.' * [0; 0; dgam_s]);
dwB_s = simplify(d_dt_body(wB_s));

robot.body_kin = matlabFunction(Rb_s, dRb_s, ddRb_s, wB_s, dwB_s, ...
    'Vars', {phi_s, psi_s, gam_s, dphi_s, dpsi_s, dgam_s, ddphi_s, ddpsi_s, ddgam_s});

fprintf('  (%.2f s)\n\n', toc);




% 3. ΚΙΝΗΜΑΤΙΚΗ ΠΟΔΙΟΥ (FK, J, dJ)
fprintf('Βήμα 3: Κινηματική ποδιού (FK, J, dJ)                       ...');
tic;

syms th1_s th2_s th3_s dth1_s dth2_s dth3_s l1_s real
q_s  = [th1_s;  th2_s;  th3_s];
dq_s = [dth1_s; dth2_s; dth3_s];

% Περιστροφές συνδέσμων στο {H_i} - Εξ. (14), (15), (54)
R1_s  = [ 1, 0, 0;  0, cos(th1_s), sin(th1_s);  0, -sin(th1_s), cos(th1_s) ];
Ry2_s = [ cos(th2_s), 0, sin(th2_s);  0, 1, 0;  -sin(th2_s), 0, cos(th2_s) ];
Ry3_s = [ cos(th3_s), 0, sin(th3_s);  0, 1, 0;  -sin(th3_s), 0, cos(th3_s) ];
R2_s  = R1_s * Ry2_s;
R3_s  = R2_s * Ry3_s;

% Ευθεία κινηματική (FK) αρθρώσεων A, K και πέλματος Γ - Εξ. (13)-(20)
rA_s   = R1_s * [0; l1_s; 0];
rK_s   = rA_s + R2_s * [0; 0; -robot.l2];
rGam_s = simplify(rK_s + R3_s * [0; 0; -robot.l3]);

% Ιακωβιανός J και παράγωγος dJ - Εξ. (32), (33), (37)
J_s  = simplify(jacobian(rGam_s, q_s));
dJ_s = simplify(diff(J_s, th1_s)*dth1_s + diff(J_s, th2_s)*dth2_s + diff(J_s, th3_s)*dth3_s);

robot.fk = matlabFunction(rA_s, rK_s, rGam_s, 'Vars', {th1_s, th2_s, th3_s, l1_s});
robot.J  = matlabFunction(J_s,                'Vars', {th1_s, th2_s, th3_s, l1_s});
robot.dJ = matlabFunction(dJ_s,               'Vars', {th1_s, th2_s, th3_s, dth1_s, dth2_s, dth3_s, l1_s});

fprintf('  (%.2f s)\n\n', toc);




% 4. ΑΝΑΛΥΤΙΚΗ ΔΥΝΑΜΙΚΗ LAGRANGE & ΠΟΛΥΣΩΜΑΤΙΚΗ ΣΥΝΕΙΣΦΟΡΑ ΠΟΔΙΟΥ
fprintf('Βήμα 4: Εξισώσεις Lagrange + δυναμική ποδιών                ...');
tic;

syms ddth1_s ddth2_s ddth3_s hx_s hy_s hz_s real
syms dxb_s dyb_s dzb_s ddxb_s ddyb_s ddzb_s real
syms wbx_s wby_s wbz_s dwbx_s dwby_s dwbz_s real
Rb_m   = sym('Rb',   [3 3], 'real');
dRb_m  = sym('dRb',  [3 3], 'real');
ddRb_m = sym('ddRb', [3 3], 'real');

ddq_s  = [ddth1_s; ddth2_s; ddth3_s];
h_s    = [hx_s;    hy_s;    hz_s];
dCb_s  = [dxb_s;   dyb_s;   dzb_s];
ddCb_s = [ddxb_s;  ddyb_s;  ddzb_s];
wB_v   = [wbx_s;   wby_s;   wbz_s];
dwB_v  = [dwbx_s;  dwby_s;  dwbz_s];

% Θέσεις και σχετικές ταχύτητες Κ.Μ. συνδέσμων στο {H_i} - Εξ. (43)-(49)
rG1_s  = R1_s * [0; robot.c1_frac * l1_s; 0];
rG2_s  = rA_s + R2_s * [0; 0; -robot.c2_frac * robot.l2];
rG3_s  = rK_s + R3_s * [0; 0; -robot.c3_frac * robot.l3];
drG1_s = jacobian(rG1_s, q_s) * dq_s;
drG2_s = jacobian(rG2_s, q_s) * dq_s;
drG3_s = jacobian(rG3_s, q_s) * dq_s;

% Μεταφορική κινητική ενέργεια T_met στο {W} - Εξ. (40), (42), (50)
dPG1_s  = dCb_s + dRb_m * (h_s + rG1_s) + Rb_m * drG1_s;
dPG2_s  = dCb_s + dRb_m * (h_s + rG2_s) + Rb_m * drG2_s;
dPG3_s  = dCb_s + dRb_m * (h_s + rG3_s) + Rb_m * drG3_s;
T_met_s = 0.5 * ( robot.m1*(dPG1_s.'*dPG1_s) + ...
                  robot.m2*(dPG2_s.'*dPG2_s) + ...
                  robot.m3*(dPG3_s.'*dPG3_s) );

% Περιστροφική κινητική ενέργεια T_rot - Εξ. (40), (55)-(57)
w1_loc_s = R1_s.'  * wB_v + [-dth1_s; 0; 0];
w2_loc_s = simplify(Ry2_s.' * w1_loc_s + [0; dth2_s; 0]);
w3_loc_s = simplify(Ry3_s.' * w2_loc_s + [0; dth3_s; 0]);
T_rot_s  = 0.5 * ( w1_loc_s.'*robot.I1*w1_loc_s + ...
                   w2_loc_s.'*robot.I2*w2_loc_s + ...
                   w3_loc_s.'*robot.I3*w3_loc_s );

% Δυναμική ενέργεια V και Λαγκρανζιανή L - Εξ. (58)-(59)
V_s = robot.g * ( robot.m1*(Rb_m(3,:)*rG1_s) + ...
                  robot.m2*(Rb_m(3,:)*rG2_s) + ...
                  robot.m3*(Rb_m(3,:)*rG3_s) );
L_s = (T_met_s + T_rot_s) - V_s;

% Αριστερό μέλος Euler-Lagrange - Εξ. (39), (64), (66)
all_vars = [q_s;  dq_s;  dCb_s;  Rb_m(:);  dRb_m(:);  wB_v];
all_dots = [dq_s; ddq_s; ddCb_s; dRb_m(:); ddRb_m(:); dwB_v];

LHS_s = sym(zeros(3, 1));
for j = 1:3
    LHS_s(j) = jacobian(diff(L_s, dq_s(j)), all_vars) * all_dots - diff(L_s, q_s(j));
end

robot.lagrange_lhs = matlabFunction(LHS_s, T_met_s, T_rot_s, V_s, ...
    'Vars', {q_s, dq_s, ddq_s, l1_s, h_s, dCb_s, ddCb_s, Rb_m, dRb_m, ddRb_m, wB_v, dwB_v});

% Αδρανειακή συνεισφορά συνδέσμων ποδιού στο {W}
ddPG1_s = jacobian(dPG1_s, all_vars) * all_dots;
ddPG2_s = jacobian(dPG2_s, all_vars) * all_dots;
ddPG3_s = jacobian(dPG3_s, all_vars) * all_dots;

HG1_s   = (Rb_m * R1_s) * robot.I1 * w1_loc_s;
HG2_s   = (Rb_m * R2_s) * robot.I2 * w2_loc_s;
HG3_s   = (Rb_m * R3_s) * robot.I3 * w3_loc_s;
dHG1_s  = jacobian(HG1_s, all_vars) * all_dots;
dHG2_s  = jacobian(HG2_s, all_vars) * all_dots;
dHG3_s  = jacobian(HG3_s, all_vars) * all_dots;

rG1_rel_s = Rb_m * (h_s + rG1_s);
rG2_rel_s = Rb_m * (h_s + rG2_s);
rG3_rel_s = Rb_m * (h_s + rG3_s);

F_leg_s  = robot.m1*ddPG1_s + robot.m2*ddPG2_s + robot.m3*ddPG3_s;
mr_leg_s = robot.m1*rG1_rel_s + robot.m2*rG2_rel_s + robot.m3*rG3_rel_s;
M_leg_s  = cross(rG1_rel_s, robot.m1*ddPG1_s) + dHG1_s + ...
           cross(rG2_rel_s, robot.m2*ddPG2_s) + dHG2_s + ...
           cross(rG3_rel_s, robot.m3*ddPG3_s) + dHG3_s;

robot.leg_dyn = matlabFunction(F_leg_s, M_leg_s, mr_leg_s, ...
    'Vars', {q_s, dq_s, ddq_s, l1_s, h_s, dCb_s, ddCb_s, Rb_m, dRb_m, ddRb_m, wB_v, dwB_v});

fprintf('  (%.2f s)\n', toc);




% 5. ΤΡΟΧΙΕΣ ΠΕΛΜΑΤΩΝ & ΕΚΤΕΛΕΣΗ ΚΑΤΑΣΤΑΣΕΩΝ
fprintf('\nΒήμα 5: Τροχιές πελμάτων + εκτέλεση καταστάσεων:\n\n');

% Πολυώνυμα Hermite σε φάση u ∈ [0, 1] (0..0.25: Swing, 0.25..1: Stance, S = 0.75 m)
syms u_s real
t_p = [0, 0.037890179, 0.075780358, 0.197592485, 0.223796243, 0.25, 1.0];
a_x = [0, -0.019863015, 0.324921884, -6.858964925, -2.811440914,  0.75];
b_x = [-0.75, 0.822677848, -12.82669949, 96.24455593, 41.98729097, -0.75];
c_x = [0, -41.50621331, 138.611402, -413.3896281, -170.9491639, 0];
d_x = [84.95832981, 450.1031995, -342.1760514, 589.0351893, 227.9322185, 0];
a_z = [0, 0.029384439, -0.11048263, -5.199932299, 7.670240608, 0];
b_z = [0, -2.32654791, 3.210522889, 80.48243425, -92.04288729, 0];
c_z = [0, 61.4023999, -11.66496172, -402.732017, 368.1715492, 0];
d_z = [216.3860701, -323.7926049, -2.392866033, 657.3269857, -490.8953989, 0];

n_seg    = length(t_p) - 1;
crawl_fn = cell(n_seg, 6);
for s = 1:n_seg
    xp_s = a_x(s) + b_x(s)*u_s + c_x(s)*u_s^2 + d_x(s)*u_s^3;
    zp_s = a_z(s) + b_z(s)*u_s + c_z(s)*u_s^2 + d_z(s)*u_s^3;

    crawl_fn{s,1} = matlabFunction(xp_s,              'Vars', {u_s});
    crawl_fn{s,2} = matlabFunction(diff(xp_s, u_s),   'Vars', {u_s});
    crawl_fn{s,3} = matlabFunction(diff(xp_s, u_s, 2),'Vars', {u_s});
    crawl_fn{s,4} = matlabFunction(zp_s,              'Vars', {u_s});
    crawl_fn{s,5} = matlabFunction(diff(zp_s, u_s),   'Vars', {u_s});
    crawl_fn{s,6} = matlabFunction(diff(zp_s, u_s, 2),'Vars', {u_s});
end
robot.crawl_tp = t_p;
robot.crawl_fn = crawl_fn;

% 5ου βαθμού Bezier σε σκαλοπάτια - Εξ. (91)
syms s_s real
Bx_s  = sym('bx', [1 6], 'real');
Bz_s  = sym('bz', [1 6], 'real');
sig_s = 10*s_s^3 - 15*s_s^4 + 6*s_s^5;
w_b   = [(1-sig_s)^5, 5*(1-sig_s)^4*sig_s, 10*(1-sig_s)^3*sig_s^2, ...
         10*(1-sig_s)^2*sig_s^3, 5*(1-sig_s)*sig_s^4, sig_s^5];
Pbez_s = [w_b * Bx_s.'; w_b * Bz_s.'];

robot.bez = matlabFunction(Pbez_s, diff(Pbez_s, s_s), diff(Pbez_s, s_s, 2), ...
    'Vars', {s_s, Bx_s, Bz_s});


%% Εκτέλεση επιλεγμένων καταστάσεων
results = cell(1, max(cfg.run_cases));

for c = cfg.run_cases
    switch c


        case 1
            % Κατάσταση 1: Επίπεδο Crawling 0° - Εξ. (71)-(73)
            tic;
            fprintf('\n  -> Κατάσταση 1: Επίπεδο Crawling 0°                       ...');
            p1 = struct( ...
                'slope_deg', 0,      'n_cycles', 10,    'dt',      0.001, ...
                'T_c',       1.0,    'h_c',      0.559,  'S_len',   0.75, ...
                'A_y',       0.05,   'z_scale',  1.0,   'dx_trim', -0.0009038770861761302, ...
                'auto_trim', false );
            if p1.auto_trim
                p_tmp = p1;  p_tmp.n_cycles = 1;
                p1.dx_trim = fminbnd(@(dx) -min(run_crawling_case(setfield(p_tmp,'dx_trim',dx), robot, cfg).min_Fz), ...
                                     -0.03, 0.03, optimset('TolX', 1e-5));
            end
            results{1} = run_crawling_case(p1, robot, cfg);
            results{1}.title = 'Επίπεδο 0° (0.75 m/s)';
            results{1}.short = 'Κ1_Επίπεδο_0deg';
            fprintf('  (%.2f s | dx_offset = %+.2f mm)\n', toc, - 1000*p1.dx_trim);


        case 2
            % Κατάσταση 2: Ανηφόρα Crawling 15° - Εξ. (74)-(76)
            tic;
            fprintf('  -> Κατάσταση 2: Ανηφόρα Crawling 15°                      ...');
            p2 = struct( ...
                'slope_deg', 15,     'n_cycles', 10,    'dt',      0.001, ...
                'T_c',       1.183,    'h_c',      0.536,  'S_len',   0.48, ...
                'A_y',       0.05,   'z_scale',  0.65,   'dx_trim', -0.004576187043770357, ...
                'auto_trim', false );
            if p2.auto_trim
                p_tmp = p2;  p_tmp.n_cycles = 1;
                p2.dx_trim = fminbnd(@(dx) -min(run_crawling_case(setfield(p_tmp,'dx_trim',dx), robot, cfg).min_Fz), ...
                                     -0.04, 0.04, optimset('TolX', 1e-5));
            end
            results{2} = run_crawling_case(p2, robot, cfg);
            results{2}.title = 'Ράμπα 15°';
            results{2}.short = 'Κ2_Ράμπα_15deg';
            fprintf('  (%.2f s | dx_offset = %+.2f mm)\n', toc, -1000*p2.dx_trim);


        case 3
            % Κατάσταση 3: Σκαλοπάτι 200 mm - Εξ. (77)-(91)
            tic;
            fprintf('  -> Κατάσταση 3: Σκαλοπάτι 200 mm                          ...');
            p3 = struct( ...
                'x_edges',   [-1.50, 1.00, 2.80, 6.40], ...
                'z_levels',  [ 0.00, 0.20, 0.00], ...
                'n_cycles',  10,    'dt',        0.001, ...
                'T_stair',   2.206,   'h_stair',   0.467,  'S_step', 0.40, ...
                'A_y',       0.080, 'k_sway',    2.3,   'A_phi_deg', 1.5, ...
                'x_c',      -0.04,  'w_sm',      0.22,  'u_pad',  0.03, ...
                'h_boost',   0.025 );
            results{3} = run_stair_case(p3, robot, cfg);
            results{3}.title = 'Σκαλοπάτι 200 mm';
            results{3}.short = 'Κ3_Σκαλοπάτι_200mm';

            
        case 4
            % Κατάσταση 4: Σκάλα 4 x 200 mm - Εξ. (77)-(91)
            tic;
            fprintf('  -> Κατάσταση 4: Σκάλα 4 x 200 mm                          ...');
            p4 = struct( ...
                'x_edges',   [-1.50, 1.00, 1.40, 1.80, 2.20, 3.60, 4.00, 4.40, 4.80, 9.00], ...
                'z_levels',  [ 0.00, 0.20, 0.40, 0.60, 0.80, 0.60, 0.40, 0.20, 0.00], ...
                'n_cycles',  15,    'dt',        0.001, ...
                'T_stair',   2.4,   'h_stair',   0.46,  'S_step', 0.40, ...
                'A_y',       0.080, 'k_sway',    2.3,   'A_phi_deg', 1.5, ...
                'x_c',      -0.04,  'w_sm',      0.22,  'u_pad',  0.03, ...
                'h_boost',   0.025 );
            results{4} = run_stair_case(p4, robot, cfg);
            results{4}.title = 'Σκάλα 4 x 200 mm';
            results{4}.short = 'Κ4_Σκάλα_4x200mm';
    end
end




% 6. ΠΙΝΑΚΕΣ ΑΠΟΤΕΛΕΣΜΑΤΩΝ
valid_c = cfg.run_cases(cfg.run_cases <= length(results));
valid_c = valid_c(~cellfun(@isempty, results(valid_c)));
n_act   = length(valid_c);

cstr = @(s, w) [repmat(' ', 1, floor(max(0, w - length(s))/2)), s, ...
                repmat(' ', 1, ceil(max(0, w - length(s))/2))];

all_peak_tau = zeros(3, n_act);  all_rms_tau = zeros(3, n_act);
all_max_rpm  = zeros(3, n_act);  all_pk_p    = zeros(1, n_act);
all_min_fz   = zeros(1, n_act);  all_ymin    = zeros(1, n_act);
all_ymax     = zeros(1, n_act);  all_cos3    = zeros(1, n_act);
all_calf     = [];               all_knee    = [];
names_c      = cell(1, n_act);

for idx = 1:n_act
    r = results{valid_c(idx)};
    names_c{idx} = r.short;

    all_peak_tau(:, idx) = squeeze(max(max(abs(r.tau), [], 3), [], 2));
    all_rms_tau(:, idx)  = max(sqrt(trapz(r.t,r.tau.^2,3)/(r.t(end)-r.t(1))),[],2);
    all_max_rpm(:, idx)  = squeeze(max(max(abs(r.dq),  [], 3), [], 2)) * 60 / (2*pi);
    all_pk_p(idx)        = max(abs(r.tau .* r.dq), [], 'all');
    all_min_fz(idx)      = min(r.min_Fz);
    all_ymin(idx)        = 100 * min(r.CoM_w(2, :));
    all_ymax(idx)        = 100 * max(r.CoM_w(2, :));
    if isfield(r, 'max_cos3'), all_cos3(idx) = r.max_cos3;
    else, all_cos3(idx) = max(abs(cos(r.q(3, :, :))), [], 'all'); end
    if isfield(r, 'min_calf_clr'), all_calf(end+1) = r.min_calf_clr; end
    if isfield(r, 'min_knee_clr'), all_knee(end+1) = r.min_knee_clr; end
end

W = 107;  sep_eq = repmat('=', 1, W);  sep_ln = repmat('-', 1, W);
hdr1 = sprintf('ΠΙΝΑΚΑΣ 1: ΦΟΡΤΙΑ & ΤΑΧΥΤΗΤΕΣ ΑΡΘΡΩΣΕΩΝ (M_tot = %.1f kg | l1=%.2f, l2=%.2f, l3=%.2f m)', ...
               robot.M_tot, robot.l1, robot.l2, robot.l3);

fprintf('\n%s\n%s\n%s\n', sep_eq, cstr(hdr1, W), sep_eq);
fprintf('%-20s | %s | %s | %s | %s\n%s\n', 'Κατάσταση', ...
        cstr('Peak τ1/τ2/τ3 [Nm]', 21), cstr('RMS τ1/τ2/τ3 [Nm]', 21), ...
        cstr('Max RPM (1/2/3)', 21),    cstr('Peak P [W]', 12), sep_ln);

for idx = 1:n_act
    s_pk  = sprintf('%5.1f / %5.1f / %5.1f', all_peak_tau(:, idx));
    s_rms = sprintf('%5.1f / %5.1f / %5.1f', all_rms_tau(:, idx));
    s_rpm = sprintf('%5.0f / %5.0f / %5.0f', all_max_rpm(:, idx));
    s_p   = sprintf('%.0f', all_pk_p(idx));
    fprintf('%-20s | %s | %s | %s | %s\n', names_c{idx}, ...
            cstr(s_pk, 21), cstr(s_rms, 21), cstr(s_rpm, 21), cstr(s_p, 12));
end
if n_act > 0
    fprintf('%s\n%-20s | %s | %s | %s | %s\n%s\n', sep_ln, 'Ολικό (Max)', ...
            cstr(sprintf('%5.1f / %5.1f / %5.1f', max(all_peak_tau, [], 2)), 21), ...
            cstr(sprintf('%5.1f / %5.1f / %5.1f', max(all_rms_tau,  [], 2)), 21), ...
            cstr(sprintf('%5.0f / %5.0f / %5.0f', max(all_max_rpm,  [], 2)), 21), ...
            cstr(sprintf('%.0f', max(all_pk_p)), 12), sep_eq);
end


for idx = 1:n_act
    r = results{valid_c(idx)};
    rms_t = @(v) max(sqrt(trapz(r.t,v.^2,3)/(r.t(end)-r.t(1))),[],2);
    all_rms_rpm(:,idx) = rms_t(r.dq)*30/pi;
    all_rms_power(:,idx) = rms_t(r.tau.*r.dq);
    fprintf('%s   RMS    %.3f Nm    %.3f rpm    %.3f W\n', names_c{idx}, ...
        max(all_rms_tau(:,idx)),max(all_rms_rpm(:,idx)),max(all_rms_power(:,idx)))
end

hdr2 = 'ΠΙΝΑΚΑΣ 2: ΕΥΣΤΑΘΕΙΑ, ΓΕΩΜΕΤΡΙΑ & ΔΙΑΚΕΝΑ';
fprintf('\n%s\n%s\n%s\n', sep_eq, cstr(hdr2, W), sep_eq);
fprintf('%-20s | %s | %s | %s | %s | %s\n%s\n', 'Κατάσταση', ...
        cstr('min Fz [N]', 14), cstr('Sway Y [cm]', 17), cstr('max |cos(θ3)|', 15), ...
        cstr('Κνήμη [cm]', 13), cstr('Γόνατο [cm]', 13), sep_ln);

for idx = 1:n_act
    r = results{valid_c(idx)};
    s_fz   = sprintf('%+.1f', all_min_fz(idx));
    s_sw   = sprintf('[%+.1f, %+.1f]', all_ymin(idx), all_ymax(idx));
    s_c3   = sprintf('%.3f', all_cos3(idx));
    if isfield(r, 'min_calf_clr'), s_calf = sprintf('%+.1f', 100*r.min_calf_clr); else, s_calf = '-'; end
    if isfield(r, 'min_knee_clr'), s_knee = sprintf('%+.1f', 100*r.min_knee_clr); else, s_knee = '-'; end
    fprintf('%-20s | %s | %s | %s | %s | %s\n', names_c{idx}, ...
            cstr(s_fz, 14), cstr(s_sw, 17), cstr(s_c3, 15), cstr(s_calf, 13), cstr(s_knee, 13));
end
if n_act > 0
    if ~isempty(all_calf), s_ca = sprintf('%+.1f', 100*min(all_calf)); else, s_ca = '-'; end
    if ~isempty(all_knee), s_kn = sprintf('%+.1f', 100*min(all_knee)); else, s_kn = '-'; end
    fprintf('%s\n%-20s | %s | %s | %s | %s | %s\n%s\n\n', sep_ln, 'Ολικό (Max/Min)', ...
            cstr(sprintf('%+.1f', min(all_min_fz)), 14), ...
            cstr(sprintf('[%+.1f, %+.1f]', min(all_ymin), max(all_ymax)), 17), ...
            cstr(sprintf('%.3f', max(all_cos3)), 15), ...
            cstr(s_ca, 13), cstr(s_kn, 13), sep_eq);
end


% Αναγωγή στον άξονα κινητήρα (αδράνεια ρότορα/εισόδου μειωτήρα & απόδοση η)
fprintf('>> ΑΠΑΙΤΗΣΕΙΣ ΣΤΟΝ ΑΞΟΝΑ ΚΙΝΗΤΗΡΑ (με J_motor, J_gear_in και απόδοση η):\n');
J_in = act.J_motor + act.J_gear_in;
all_tm_pk = [];  all_tm_rms = [];  all_nm_pk = [];  all_pm_pk = [];

for c = cfg.run_cases
    if c > length(results) || isempty(results{c}), continue; end
    r = results{c};

    tau_load = r.tau + act.J_gear_out .* r.ddq;
    is_mot   = (tau_load .* r.dq) >= 0;
    tau_ge   = (tau_load ./ (act.N_gear .* act.eta)) .* is_mot + ...
               (tau_load .* act.eta ./ act.N_gear)   .* (~is_mot);
    tau_m    = tau_ge + (J_in .* act.N_gear) .* r.ddq;
    w_m      = act.N_gear .* r.dq;

    all_tm_pk(:,end+1)  = squeeze(max(max(abs(tau_m), [], 3), [], 2));          
    all_tm_rms(:,end+1) = max(sqrt(trapz(r.t,tau_m.^2,3)/(r.t(end)-r.t(1))),[],2);         
    all_nm_pk(:,end+1)  = squeeze(max(max(abs(w_m),   [], 3), [], 2)) * 30/pi;  
    all_pm_pk(:,end+1)  = squeeze(max(max(abs(tau_m .* w_m), [], 3), [], 2));   
end

names_j = {'Hip Roll  (θ1)', 'Hip Pitch (θ2)', 'Knee Pitch(θ3)'};
for j = 1:3
    fprintf('   %s (N=%2d): Peak τ_m = %5.2f Nm | RMS τ_m = %4.2f Nm | Max = %6.0f RPM | Peak P_m = %5.0f W\n', ...
            names_j{j}, act.N_gear(j), max(all_tm_pk(j,:)), ...
            max(all_tm_rms(j,:)), max(all_nm_pk(j,:)), max(all_pm_pk(j,:)));
end
fprintf('\n');

%% 7. ΔΙΑΓΡΑΜΜΑΤΑ

if cfg.plot_trajectories || ~isempty(cfg.plot_cases)
    fig_all = figure('Name', 'Project - Διαγράμματα Κινηματικής + Δυναμικής', ...
                     'Color', 'w', 'Position', [80 60 1100 640]);
    tg_main = uitabgroup(fig_all);

    if cfg.plot_trajectories
        tab_tr = uitab(tg_main, 'Title', 'Τροχιές');
        plot_all_foot_trajectories(results, tab_tr);
    end

    for c = cfg.plot_cases
        if c > length(results) || isempty(results{c}), continue; end
        tab_c = uitab(tg_main, 'Title', results{c}.short);
        plot_case_individual_figures(results{c}, tab_c, robot);
    end
end



%% 8. 3D ANIMATIONS

for c = cfg.animate_cases
    if c > length(results) || isempty(results{c}), continue; end
    r = results{c};
    switch r.anim_type
        case 'plane',  animate_plane(r, cfg);
        case 'stairs', animate_stairs(r, cfg);
        otherwise,     animate_plane(r, cfg);
    end
end



%% ========================================================================
%  ΤΟΠΙΚΕΣ ΣΥΝΑΡΤΗΣΕΙΣ - ΚΙΝΗΜΑΤΙΚΗ & ΔΥΝΑΜΙΚΗ
%  ========================================================================

function [q, dq, ddq, pA, pK, pGam, detJ] = solve_leg_kinematics(r_gam, dr_gam, ddr_gam, l1_eff, robot)
% Αντίστροφη κινηματική - Εξ. (21)-(31) και διαφορική κινηματική - Εξ. (33)-(38)
    X = r_gam(1);  Y = r_gam(2);  Z = r_gam(3);

    L   = sqrt(max(1e-9, Y^2 + Z^2 - l1_eff^2));                                % Εξ. (21)
    th1 = atan2(-L*Y - l1_eff*Z,  l1_eff*Y - L*Z);                              % Εξ. (24)

    % Αρνητική ρίζα sin(θ3) < 0 (γόνατο προς τα πίσω) - Εξ. (25)
    cos3 = max(-0.9999, min(0.9999, (X^2 + L^2 - robot.l2^2 - robot.l3^2) / (2*robot.l2*robot.l3)));
    sin3 = -sqrt(1 - cos3^2);
    th3  = atan2(sin3, cos3);

    A   = robot.l2 + robot.l3 * cos3;
    B   = robot.l3 * sin3;
    th2 = atan2(-X*A - L*B,  -X*B + L*A);                                       % Εξ. (30)

    q    = [th1; th2; th3];                                                     % Εξ. (31)
    J    = robot.J(th1, th2, th3, l1_eff);                                      % Εξ. (33)
    detJ = det(J);                                                              % Εξ. (34)
    dq   = J \ dr_gam;                                                          % Εξ. (36)
    dJ   = robot.dJ(th1, th2, th3, dq(1), dq(2), dq(3), l1_eff);                % Εξ. (37)
    ddq  = J \ (ddr_gam - dJ * dq);                                             % Εξ. (38)

    [pA, pK, pGam] = robot.fk(th1, th2, th3, l1_eff);                           % Εξ. (20)
end

function [F_grf, mu_req, min_Fz, rho_f] = solve_grf(r_all, is_stance, F_req, M_req, cfg)
% Υπολογισμός GRF με Moore-Penrose - Εξ. (68) και περιορισμό τριβής KKT - Εξ. (69)-(70)
    st_ids = find(is_stance);
    n_st   = length(st_ids);

    F_grf  = zeros(3, 4);
    mu_req = zeros(1, 4);
    rho_f  = zeros(1, 4);
    min_Fz = 0;
    if n_st == 0, return; end

    b6   = [F_req; M_req];
    r_st = r_all(:, st_ids);
    A6   = zeros(6, 3*n_st);
    for k = 1:n_st
        rx = r_st(1,k);  ry = r_st(2,k);  rz = r_st(3,k);
        cols = (3*k - 2) : (3*k);
        A6(1:3, cols) = eye(3);
        A6(4:6, cols) = [  0, -rz,  ry ;
                          rz,   0, -rx ;
                         -ry,  rx,   0 ];
    end

    % Λύση ελάχιστης νόρμας Moore-Penrose - Εξ. (68)
    F_st = reshape(A6' * ((A6 * A6') \ b6), 3, n_st);

    % Επιβολή κώνου τριβής Coulomb (KKT) αν κάποιο πέλμα υπερβαίνει το μ*Fz
    if cfg.use_kkt_friction
        mu  = cfg.mu_friction;
        cap = mu * max(F_st(3, :), 0);
        ft  = hypot(F_st(1, :), F_st(2, :));

        if any(ft > cap + 1e-6)
            is_coplanar = (max(r_st(3, :)) - min(r_st(3, :))) < 1e-4;

            if is_coplanar
                % Συνεπίπεδες στηρίξεις (0° / 15°): KKT στο επίπεδο επαφής
                loaded = cap > 1e-6;
                n_l    = nnz(loaded);
                w_xy   = [b6(1); b6(2); b6(6)];

                if n_l >= 2 && hypot(w_xy(1), w_xy(2)) <= sum(cap(loaded)) + 1e-9
                    rx_l  = r_st(1, loaded);   ry_l = r_st(2, loaded);
                    A_xy  = [ones(1, n_l), zeros(1, n_l);
                             zeros(1, n_l), ones(1, n_l);
                             -ry_l,         rx_l];
                    cap_l = cap(loaded);
                    gam   = zeros(n_l, 1);

                    Fxy = kkt_weighted_2d(A_xy, w_xy, gam);
                    for iter = 1:150
                        gap = hypot(Fxy(1:n_l), Fxy(n_l+1:end)) - cap_l(:);
                        gap(gam == 0) = max(gap(gam == 0), 0);
                        [max_err, idx] = max(abs(gap));
                        if isempty(max_err) || max_err < 1e-9, break; end

                        gam(idx) = 0;
                        Fxy = kkt_weighted_2d(A_xy, w_xy, gam);
                        if hypot(Fxy(idx), Fxy(idx+n_l)) <= cap_l(idx), continue; end

                        lo = 0;  hi = 1;
                        while hi < 1e12
                            gam(idx) = hi;
                            Fxy = kkt_weighted_2d(A_xy, w_xy, gam);
                            if hypot(Fxy(idx), Fxy(idx+n_l)) <= cap_l(idx), break; end
                            lo = hi;  hi = 2*hi;
                        end
                        for b_it = 1:50
                            mid = 0.5*(lo + hi);  gam(idx) = mid;
                            Fxy = kkt_weighted_2d(A_xy, w_xy, gam);
                            if hypot(Fxy(idx), Fxy(idx+n_l)) > cap_l(idx), lo = mid; else, hi = mid; end
                        end
                        gam(idx) = hi;
                        Fxy = kkt_weighted_2d(A_xy, w_xy, gam);
                    end

                    F_st(1, :) = 0;  F_st(2, :) = 0;
                    F_st(1, loaded) = Fxy(1:n_l)';
                    F_st(2, loaded) = Fxy(n_l+1:end)';
                end
            else
                % 3D μη συνεπίπεδες στηρίξεις (σκαλοπάτια): ζυγισμένο 6 x 3*n_st KKT
                gam   = zeros(n_st, 1);
                F_cur = kkt_weighted_3d(A6, b6, gam);
                for iter = 1:80
                    cap_c = mu * max(F_cur(3, :), 0);
                    gap   = hypot(F_cur(1, :), F_cur(2, :)) - cap_c;
                    gap(gam == 0) = max(gap(gam == 0), 0);
                    gap(F_cur(3, :) <= 1e-3) = 0;
                    [max_err, idx] = max(abs(gap));
                    if isempty(max_err) || max_err < 1e-5, break; end

                    gam(idx) = 0;
                    F_cur = kkt_weighted_3d(A6, b6, gam);
                    if hypot(F_cur(1,idx), F_cur(2,idx)) <= mu*max(F_cur(3,idx), 0), continue; end

                    lo = 0;  hi = 1;  ok = false;
                    while hi < 1e8
                        gam(idx) = hi;
                        F_cur = kkt_weighted_3d(A6, b6, gam);
                        if hypot(F_cur(1,idx), F_cur(2,idx)) <= mu*max(F_cur(3,idx), 0) + 1e-5
                            ok = true;  break;
                        end
                        lo = hi;  hi = 2*hi;
                    end
                    if ~ok, break; end
                    for b_it = 1:35
                        mid = 0.5*(lo + hi);  gam(idx) = mid;
                        F_cur = kkt_weighted_3d(A6, b6, gam);
                        if hypot(F_cur(1,idx), F_cur(2,idx)) > mu*max(F_cur(3,idx), 0), lo = mid; else, hi = mid; end
                    end
                    gam(idx) = hi;
                    F_cur = kkt_weighted_3d(A6, b6, gam);
                end
                F_st = F_cur;
            end
        end
    end

    F_grf(:, st_ids) = F_st;

    % Έλεγχος συνθηκών επαφής & τριβής - Εξ. (69)-(70)
    min_Fz = min(F_st(3, :));
    for k = 1:n_st
        i  = st_ids(k);
        ft = hypot(F_grf(1,i), F_grf(2,i));
        if F_grf(3,i) > 1e-3
            mu_req(i) = ft / F_grf(3,i);
            rho_f(i)  = mu_req(i) / cfg.mu_friction;
        elseif ft <= 1e-3
            mu_req(i) = 0;   rho_f(i) = 0;
        else
            mu_req(i) = Inf; rho_f(i) = Inf;
        end
    end
end

function Fxy = kkt_weighted_2d(A_xy, w_xy, gam)
    w   = 1 ./ (1 + gam);
    B   = [w; w] .* A_xy';
    Fxy = B * ((A_xy * B) \ w_xy);
end

function F_st = kkt_weighted_3d(A6, b6, gam)
    n_st  = length(gam);
    w_vec = ones(3*n_st, 1);
    for j = 1:n_st
        w_vec(3*j - 2) = 1 / (1 + gam(j));
        w_vec(3*j - 1) = 1 / (1 + gam(j));
    end
    B    = w_vec .* A6';
    F_st = reshape(B * ((A6 * B) \ b6), 3, n_st);
end

function [tau, LHS, Jt_Floc, T_met, T_rot, V] = solve_leg_torques( ...
    q, dq, ddq, leg_id, dCb, ddCb, Rb, dRb, ddRb, wB, dwB, F_grf_i, robot)
% Ροπές αρθρώσεων ποδιού i από Lagrange - Εξ. (65)-(66)
    l1_eff = robot.leg_side(leg_id) * robot.l1;
    h_i    = robot.h(:, leg_id);

    [LHS, T_met, T_rot, V] = robot.lagrange_lhs( ...
        q, dq, ddq, l1_eff, h_i, dCb, ddCb, Rb, dRb, ddRb, wB, dwB);

    F_loc   = Rb' * F_grf_i;                       % Εξ. (65)
    J_i     = robot.J(q(1), q(2), q(3), l1_eff);
    Jt_Floc = J_i' * F_loc;
    tau     = LHS - Jt_Floc;                       % Εξ. (66)
end


%% ========================================================================
%  ΤΟΠΙΚΕΣ ΣΥΝΑΡΤΗΣΕΙΣ - ΠΡΟΣΟΜΟΙΩΣΗ ΚΑΤΑΣΤΑΣΕΩΝ
%  ========================================================================
%  ========================================================================

function res = run_crawling_case(prm, robot, cfg)
% Προσομοίωση Crawling σε επίπεδο 0° - Εξ. (71)-(73) ή ράμπα 15° - Εξ. (74)-(76)
    alpha    = deg2rad(prm.slope_deg);
    T_c      = prm.T_c;
    h_c      = prm.h_c;
    A_y      = prm.A_y;
    w_s      = 2*pi / T_c;
    S_len    = prm.S_len;
    s_scale  = S_len / 0.75;
    z_scale  = prm.z_scale;
    v_x      = S_len / T_c;

    if isfield(prm, 'dx_trim'), dx_trim = prm.dx_trim; else, dx_trim = 0; end
    x_offset = -0.375 * S_len + dx_trim; % Κεντράρισμα ως προς ZMP
    x_c_ramp = -h_c * tan(alpha);        % Μετατόπιση Κ.Μ. στη ράμπα - Εξ. (76)

    [R_ramp, ~, ~, ~, ~] = robot.body_kin(0, alpha, 0,  0,0,0,  0,0,0);   % Εξ. (1)
    g_R = R_ramp' * [0; 0; -robot.g];

    t_sim = gait_times(T_c,prm.dt,prm.n_cycles,robot.crawl_tp(1:end-1));
    N     = length(t_sim);

    q_all   = zeros(3, 4, N);   dq_all  = zeros(3, 4, N);   ddq_all = zeros(3, 4, N);
    tau_all = zeros(3, 4, N);   F_grf_R = zeros(3, 4, N);   mu_all  = zeros(4, N);
    rho_all = zeros(4, N);      min_Fz_t= zeros(1, N);      r_gam_a = zeros(3, 4, N);
    Pw_all  = zeros(3, 4, 4, N);CoM_w   = zeros(3, N);      CoM_g   = zeros(3, N);        ZMP_w = zeros(3, N);
    is_st   = false(4, N);

    t_p   = robot.crawl_tp;
    n_seg = length(t_p) - 1;

    for k = 1:N
        tn = t_sim(k);

        % Κίνηση Κ.Μ. κορμού στο {R} - Εξ. (71)
        yb     = -A_y * sin(w_s * tn);
        dyb    = -A_y * w_s * cos(w_s * tn);
        ddyb   =  A_y * w_s^2 * sin(w_s * tn);
        Cb_R   = [v_x * tn; yb;   h_c];
        dCb_R  = [v_x;      dyb;  0  ];
        ddCb_R = [0;        ddyb; 0  ];

        Cb_W   = R_ramp * Cb_R;
        dCb_W  = R_ramp * dCb_R;
        ddCb_W = R_ramp * ddCb_R;

        CoM_w(:, k) = Cb_W;
        CoM_g(:, k) = R_ramp * [Cb_R(1) + x_c_ramp; Cb_R(2); 0];



        % Κινηματική 4 ποδιών - Εξ. (4)-(12), (21)-(38), (72)
        r_R_all = zeros(3, 4);
        for i = 1:4
            l1_eff = robot.leg_side(i) * robot.l1;

            u = mod(tn / T_c - robot.leg_phase(i) + 1e-12, 1.0);
            seg = find(u >= t_p(1:end-1) & u < t_p(2:end), 1, 'first');
            if isempty(seg), seg = n_seg; end

            xp   = s_scale * robot.crawl_fn{seg, 1}(u);
            dxp  = s_scale * robot.crawl_fn{seg, 2}(u) / T_c;
            ddxp = s_scale * robot.crawl_fn{seg, 3}(u) / (T_c^2);
            zp   = z_scale * robot.crawl_fn{seg, 4}(u);
            dzp  = z_scale * robot.crawl_fn{seg, 5}(u) / T_c;
            ddzp = z_scale * robot.crawl_fn{seg, 6}(u) / (T_c^2);

            P_R   = [v_x*tn + robot.h(1,i) + x_offset + x_c_ramp + xp;  robot.h(2,i) + l1_eff;  zp];
            dP_R  = [v_x + dxp; 0; dzp];
            ddP_R = [ddxp;      0; ddzp];

            is_st(i, k)   = (u >= 0.25);
            r_R           = P_R - Cb_R;                                % Εξ. (5), (72)
            r_R_all(:, i) = r_R;

            % Επειδή Rb = R_ramp = σταθ., dRb = ddRb = 0 - Εξ. (10)-(12)
            r_gam            = r_R - robot.h(:, i);
            dr_gam           = dP_R - dCb_R;
            ddr_gam          = ddP_R - ddCb_R;
            r_gam_a(:, i, k) = r_gam;

            [q_i, dq_i, ddq_i, pA, pK, pGam] = solve_leg_kinematics(r_gam, dr_gam, ddr_gam, l1_eff, robot);
            q_all(:, i, k)   = q_i;
            dq_all(:, i, k)  = dq_i;
            ddq_all(:, i, k) = ddq_i;

            % Κόμβοι ποδιού στο {W} - Εξ. (4)
            hip_W              = Cb_W + R_ramp * robot.h(:, i);
            Pw_all(:, 1, i, k) = hip_W;
            Pw_all(:, 2, i, k) = hip_W + R_ramp * pA;
            Pw_all(:, 3, i, k) = hip_W + R_ramp * pK;
            Pw_all(:, 4, i, k) = hip_W + R_ramp * pGam;
        end

        % Επίλυση GRF στο {R} - Εξ. (68)-(70), (73), (74)
        if cfg.use_multibody_grf
            g_W = [0; 0; -robot.g];
            F_legs_W = [0;0;0];  M_legs_W = [0;0;0];  mr_legs_W = [0;0;0];
            for i = 1:4
                [Fl, Ml, mrl] = robot.leg_dyn( ...
                    q_all(:,i,k), dq_all(:,i,k), ddq_all(:,i,k), ...
                    robot.leg_side(i)*robot.l1, robot.h(:,i), ...
                    dCb_W, ddCb_W, R_ramp, zeros(3), zeros(3), [0;0;0], [0;0;0]);
                F_legs_W  = F_legs_W  + Fl;
                M_legs_W  = M_legs_W  + Ml;
                mr_legs_W = mr_legs_W + mrl;
            end
            m_legs_tot = 4 * (robot.m1 + robot.m2 + robot.m3);
            F_req_W = robot.m_body*(ddCb_W - g_W) + F_legs_W - m_legs_tot*g_W;
            M_req_W = M_legs_W - cross(mr_legs_W, g_W);
            F_req_R = R_ramp' * F_req_W;
            M_req_R = R_ramp' * M_req_W;
        else
            F_req_R = robot.M_tot * (ddCb_R - g_R);
            M_req_R = [0; 0; 0];
        end

        x_zmp_R = Cb_R(1) - (h_c * F_req_R(1) + M_req_R(2)) / F_req_R(3);
        y_zmp_R = Cb_R(2) + (M_req_R(1) - h_c * F_req_R(2)) / F_req_R(3);
        ZMP_w(:, k) = R_ramp * [x_zmp_R; y_zmp_R; 0];

        [F_R, mu_k, minFz_k, rho_k] = solve_grf(r_R_all, is_st(:,k), F_req_R, M_req_R, cfg);
        F_grf_R(:, :, k) = F_R;
        mu_all(:, k)     = mu_k;
        rho_all(:, k)    = rho_k;
        min_Fz_t(k)      = minFz_k;

        % Ροπές αρθρώσεων στο {W} - Εξ. (65)-(66), (75)
        F_W = R_ramp * F_R;
        for i = 1:4
            tau_all(:, i, k) = solve_leg_torques( ...
                q_all(:,i,k), dq_all(:,i,k), ddq_all(:,i,k), i, ...
                dCb_W, ddCb_W, R_ramp, zeros(3), zeros(3), [0;0;0], [0;0;0], F_W(:,i), robot);
        end
    end

    res = struct( ...
        'anim_type', 'plane', ...
        't', t_sim, 'q', q_all, 'dq', dq_all, 'ddq', ddq_all, ...
        'tau', tau_all, 'F_grf', F_grf_R, 'mu_req', mu_all, 'min_Fz', min_Fz_t, ...
        'Pw', Pw_all, 'r_gam', r_gam_a, 'CoM_w', CoM_w, 'CoM_g', CoM_g, ...
        'is_st', is_st, 'slope_deg', prm.slope_deg, 'R_ramp', R_ramp, ...
        'T_period', T_c, 'plot_tmax', T_c, 'leg_plot', 1, ...
        'max_ay', A_y * w_s^2, 'Mg', robot.M_tot * robot.g, 'rho_f', rho_all,'ZMP_w', ZMP_w);
end

function res = run_stair_case(prm, robot, cfg)
    % Προσομοίωση βάδισης σε 1 ή 4 σκαλοπάτια - Εξ. (77)-(91)
    ter     = struct('x_edges', prm.x_edges, 'z_levels', prm.z_levels);
    n_cyc   = prm.n_cycles;
    dt      = prm.dt;

    h_stair = prm.h_stair;
    S_step  = prm.S_step;
    T_stair = prm.T_stair;
    v_x     = S_step / T_stair;
    x_c     = prm.x_c;
    A_y     = prm.A_y;
    k_sway  = prm.k_sway;            % Συντελεστής ομαλότητας πλευρικού tanh sway
    A_phi   = deg2rad(prm.A_phi_deg);
    w_sway  = 2*pi / T_stair;
    w_sm    = prm.w_sm;              % Συντελεστής ομαλότητας εδάφους - Εξ. (77)
    u_pad   = prm.u_pad;             % Περιθώριο 4-ποδικής στήριξης στις μεταβάσεις
    h_boost = prm.h_boost;           % Ομαλή ανύψωση κορμού στην κατάβαση (ψ < 0)
    u_lo    = u_pad;
    u_hi    = 0.25 - u_pad;
    sw_frac = u_hi - u_lo;
    T_sw    = sw_frac * T_stair;
    Lb      = robot.Lb;

    % Προυπολογισμός σημείων πατήματος μακριά από τις ακμές των σκαλοπατιών
    foot_x = zeros(4, n_cyc + 2);
    foot_z = zeros(4, n_cyc + 2);
    for i = 1:4
        pi_phase = robot.leg_phase(i);
        for m = -1 : n_cyc
            t_td  = (m + pi_phase + 0.25) * T_stair;
            x_des = v_x * t_td + robot.h(1, i) + x_c + 0.375 * S_step;
            if m == -1
                x_land = snap_foothold_stairs(x_des, -inf, ter);
            else
                x_land = snap_foothold_stairs(x_des, foot_x(i, m + 1), ter);
            end
            foot_x(i, m + 2) = x_land;
            foot_z(i, m + 2) = get_terrain_z(x_land, ter);
        end
    end

    t_sim = gait_times(T_stair,dt,n_cyc,[0 u_lo u_hi]);
    N     = length(t_sim);

    q_all   = zeros(3, 4, N);   dq_all  = zeros(3, 4, N);   ddq_all = zeros(3, 4, N);
    tau_all = zeros(3, 4, N);   F_grf_W = zeros(3, 4, N);   mu_all  = zeros(4, N);
    rho_all = zeros(4, N);      min_Fz_t= zeros(1, N);      r_gam_a = zeros(3, 4, N);
    Pw_all  = zeros(3, 4, 4, N);CoM_w   = zeros(3, N);      CoM_g   = zeros(3, N);        ZMP_w = zeros(3, N);
    is_st   = true(4, N);       psi_all = zeros(1, N);

    psi_prev     = 0.0;
    min_calf_clr = inf;
    max_cos3_raw = 0;
    min_knee_clr = inf;

    for k = 1:N
        tn = t_sim(k);

        % Οριζόντια κίνηση (x, y) με μονότονο tanh sway & Roll φ - Εξ. (80)
        xb   = v_x * tn;  dxb = v_x;  ddxb = 0;
        sa   = sin(w_sway * tn);
        ca   = cos(w_sway * tn);
        th_y = tanh(k_sway * sa);
        sc2  = sech(k_sway * sa)^2;
        tk   = tanh(k_sway);

        yb   = -(A_y / tk) * th_y;
        dyb  = -(A_y / tk) * k_sway * w_sway * sc2 * ca;
        ddyb =  (A_y / tk) * k_sway * (w_sway^2) * sc2 * (2*k_sway*th_y*ca^2 + sa);

        phi   =  A_phi * sa;
        dphi  =  A_phi * w_sway * ca;
        ddphi = -A_phi * (w_sway^2) * sa;

        % Pitch ψ μέσω Newton-Raphson - Εξ. (81)-(82)
        psi = psi_prev;
        for iter = 1:20
            xF = xb + (Lb/2)*cos(psi) + x_c;
            xR = xb - (Lb/2)*cos(psi) + x_c;
            [zF, zFp, ~] = smooth_terrain_profile(xF, ter, w_sm);
            [zR, zRp, ~] = smooth_terrain_profile(xR, ter, w_sm);

            F_nr     = Lb*sin(psi) + zR - zF;                      % Εξ. (81)
            dF_nr    = Lb*cos(psi) + (Lb/2)*sin(psi)*(zRp + zFp);
            step_psi = F_nr / dF_nr;
            psi      = psi - step_psi;                             % Εξ. (82)
            if abs(step_psi) < 1e-12, break; end
        end
        psi_prev   = psi;
        psi_all(k) = psi;

        % Χωρικές παράγωγοι εδάφους - Εξ. (77)-(79) και αναλυτικές ψ̇, ψ̈ - Εξ. (83)-(86)
        xF = xb + (Lb/2)*cos(psi) + x_c;
        xR = xb - (Lb/2)*cos(psi) + x_c;
        [zF, zFp, zFpp] = smooth_terrain_profile(xF, ter, w_sm);
        [zR, zRp, zRpp] = smooth_terrain_profile(xR, ter, w_sm);

        denom = Lb*cos(psi) + (Lb/2)*sin(psi)*(zFp + zRp);
        dpsi  = dxb * (zFp - zRp) / denom;                         % Εξ. (84)
        dxR   = dxb + (Lb/2)*sin(psi)*dpsi;                        % Εξ. (83)
        dxF   = dxb - (Lb/2)*sin(psi)*dpsi;

        ddpsi = ( zFpp*dxF^2 - zRpp*dxR^2 + ...
                  dpsi^2 * (Lb*sin(psi) - (Lb/2)*cos(psi)*(zFp + zRp)) ) / denom;   % Εξ. (86)
        ddxR  = ddxb + (Lb/2)*cos(psi)*dpsi^2 + (Lb/2)*sin(psi)*ddpsi;              % Εξ. (85)
        ddxF  = ddxb - (Lb/2)*cos(psi)*dpsi^2 - (Lb/2)*sin(psi)*ddpsi;

        % Κατακόρυφη κίνηση Κ.Μ. - Εξ. (80) + ομαλή ανύψωση στην κατάβαση (ψ < 0)
        eps_b = 0.08;  psi_ref = 0.45;
        r_b     = sqrt(psi^2 + eps_b^2);
        k_b     = h_boost / (2 * psi_ref);
        bz      = k_b * (r_b - psi);
        dbz_dp  = k_b * (psi / r_b - 1);
        ddbz_dp = k_b * (eps_b^2 / r_b^3);

        zb   = 0.5*(zF + zR) + h_stair + bz;
        dzb  = 0.5*(zFp*dxF + zRp*dxR) + dbz_dp * dpsi;
        ddzb = 0.5*(zFpp*dxF^2 + zFp*ddxF + zRpp*dxR^2 + zRp*ddxR) + ...
               ddbz_dp * dpsi^2 + dbz_dp * ddpsi;

        Cb_w   = [xb;   yb;   zb  ];
        dCb_w  = [dxb;  dyb;  dzb ];
        ddCb_w = [ddxb; ddyb; ddzb];

        CoM_w(:, k) = Cb_w;
        CoM_g(:, k) = [xb; yb; get_terrain_z(xb, ter)];


        % Πίνακας Rb, παράγωγοι, ω{B}, ω̇{B} & dH{W} - Εξ. (87)-(90)
        [Rb, dRb, ddRb, wB, dwB] = robot.body_kin(phi, psi, 0,  dphi, dpsi, 0,  ddphi, ddpsi, 0);
        dH_w = dRb * robot.I_body * wB + Rb * robot.I_body * dwB;  % Εξ. (90)

        % Τροχιές πελμάτων (Bézier) & κινηματική 4 ποδιών - Εξ. (4)-(12), (21)-(38), (91)
        r_W_all = zeros(3, 4);
        for i = 1:4
            l1_eff    = robot.leg_side(i) * robot.l1;
            phase_tot = tn / T_stair - robot.leg_phase(i);
            m_cyc     = floor(phase_tot);
            u_cyc     = phase_tot - m_cyc;
            if abs(u_cyc-u_lo) < 1e-13, u_cyc = u_lo; end
            if abs(u_cyc-u_hi) < 1e-13, u_cyc = u_hi; end
            idx_prev  = max(1, min(n_cyc + 2, m_cyc + 1));
            idx_next  = max(1, min(n_cyc + 2, m_cyc + 2));
            y_foot    = robot.h(2, i) + l1_eff;

            if u_cyc >= u_lo && u_cyc < u_hi && m_cyc >= 0 && m_cyc < n_cyc
                is_st(i, k) = false;
                s_sw = (u_cyc - u_lo) / sw_frac;
                B = get_bezier_ctrl_opt(foot_x(i, idx_prev), foot_z(i, idx_prev), ...
                        foot_x(i, idx_next), foot_z(i, idx_next), ter);
                
                [pb, dpb, ddpb] = robot.bez(s_sw, B(1,:), B(2,:));
                P_w   = [pb(1);            y_foot; pb(2)          ];
                dP_w  = [dpb(1)/T_sw;      0;      dpb(2)/T_sw    ];
                ddP_w = [ddpb(1)/(T_sw^2); 0;      ddpb(2)/(T_sw^2)];
            else
                is_st(i, k) = true;
                if m_cyc < 0
                    idx_st = 1;
                elseif m_cyc >= n_cyc || u_cyc < u_lo
                    idx_st = idx_prev;
                else
                    idx_st = idx_next;
                end
                P_w   = [foot_x(i, idx_st); y_foot; foot_z(i, idx_st)];
                dP_w  = [0; 0; 0];
                ddP_w = [0; 0; 0];
            end

            r_W   = P_w   - Cb_w;                                  % Εξ. (5), (91)
            dr_W  = dP_w  - dCb_w;                                 % Εξ. (6)
            ddr_W = ddP_w - ddCb_w;                                % Εξ. (7)
            r_W_all(:, i) = r_W;

            r_gam            = Rb'  * r_W - robot.h(:, i);         % Εξ. (10)
            dr_gam           = dRb' * r_W + Rb' * dr_W;            % Εξ. (11)
            ddr_gam          = ddRb'* r_W + 2*(dRb'*dr_W) + Rb'*ddr_W; % Εξ. (12)
            r_gam_a(:, i, k) = r_gam;

            L_chk        = sqrt(max(1e-9, r_gam(2)^2 + r_gam(3)^2 - l1_eff^2));
            c3_chk       = (r_gam(1)^2 + L_chk^2 - robot.l2^2 - robot.l3^2) / (2*robot.l2*robot.l3);
            max_cos3_raw = max(max_cos3_raw, abs(c3_chk));

            [q_i, dq_i, ddq_i, pA, pK, pGam] = solve_leg_kinematics(r_gam, dr_gam, ddr_gam, l1_eff, robot);
            q_all(:, i, k)   = q_i;
            dq_all(:, i, k)  = dq_i;
            ddq_all(:, i, k) = ddq_i;

            hip_W              = Cb_w + Rb * robot.h(:, i);        % Εξ. (4)
            Pw_all(:, 1, i, k) = hip_W;
            Pw_all(:, 2, i, k) = hip_W + Rb * pA;
            Pw_all(:, 3, i, k) = hip_W + Rb * pK;
            Pw_all(:, 4, i, k) = hip_W + Rb * pGam;
        end

        [clr_k, ~, ~] = check_calf_clearance(Pw_all(:, :, :, k), ter);
        min_calf_clr  = min(min_calf_clr, clr_k);

        [k_clr, ~]    = check_knee_clearance(Pw_all(:, :, :, k), ter);
        min_knee_clr  = min(min_knee_clr, k_clr);

        % Δυνάμεις εδάφους GRF στο {W} - Εξ. (68)-(70)
        g_W = [0; 0; -robot.g];
        if cfg.use_multibody_grf
            F_legs_W = [0;0;0];  M_legs_W = [0;0;0];  mr_legs_W = [0;0;0];
            for i = 1:4
                [Fl, Ml, mrl] = robot.leg_dyn( ...
                    q_all(:,i,k), dq_all(:,i,k), ddq_all(:,i,k), ...
                    robot.leg_side(i)*robot.l1, robot.h(:,i), ...
                    dCb_w, ddCb_w, Rb, dRb, ddRb, wB, dwB);
                F_legs_W  = F_legs_W  + Fl;
                M_legs_W  = M_legs_W  + Ml;
                mr_legs_W = mr_legs_W + mrl;
            end
            m_legs_tot = 4 * (robot.m1 + robot.m2 + robot.m3);
            F_req_W = robot.m_body*(ddCb_w - g_W) + F_legs_W - m_legs_tot*g_W;
            M_req_W = dH_w + M_legs_W - cross(mr_legs_W, g_W);
        else
            F_req_W = robot.M_tot * (ddCb_w - g_W);
            M_req_W = dH_w;

           
        end

        z_ref = mean(Pw_all(3, 4, is_st(:,k), k));
        dz_z  = Cb_w(3) - z_ref;
        x_zmp = Cb_w(1) - (dz_z * F_req_W(1) + M_req_W(2)) / F_req_W(3);
        y_zmp = Cb_w(2) + (M_req_W(1) - dz_z * F_req_W(2)) / F_req_W(3);
        ZMP_w(:, k) = [x_zmp; y_zmp; z_ref];

        [F_W, mu_k, minFz_k, rho_k] = solve_grf(r_W_all, is_st(:,k), F_req_W, M_req_W, cfg);
        F_grf_W(:, :, k) = F_W;
        mu_all(:, k)     = mu_k;
        rho_all(:, k)    = rho_k;
        min_Fz_t(k)      = minFz_k;

        % Ροπές αρθρώσεων στο {W} - Εξ. (65)-(66)
        for i = 1:4
            tau_all(:, i, k) = solve_leg_torques( ...
                q_all(:,i,k), dq_all(:,i,k), ddq_all(:,i,k), i, ...
                dCb_w, ddCb_w, Rb, dRb, ddRb, wB, dwB, F_W(:,i), robot);
        end
    end


        fprintf('  (%.2f s)\n',toc);

    res = struct( ...
        'anim_type', 'stairs', 'ter', ter, ...
        't', t_sim, 'q', q_all, 'dq', dq_all, 'ddq', ddq_all, ...
        'tau', tau_all, 'F_grf', F_grf_W, 'mu_req', mu_all, 'min_Fz', min_Fz_t, ...
        'Pw', Pw_all, 'r_gam', r_gam_a, 'CoM_w', CoM_w, 'CoM_g', CoM_g, ...
        'is_st', is_st, 'psi', psi_all, 'min_calf_clr', min_calf_clr, ...
        'T_period', t_sim(end), 'plot_tmax', t_sim(end), 'leg_plot', 1, ...
        'max_ay', A_y * w_sway^2, 'Mg', robot.M_tot * robot.g, 'rho_f', rho_all,'ZMP_w', ZMP_w,...
        'min_knee_clr', min_knee_clr, 'max_cos3', max_cos3_raw);

end

function z = get_terrain_z(x, ter)
% Βηματικό ύψος z(x) σκαλοπατιών
    idx = find(x >= ter.x_edges(1:end-1) & x < ter.x_edges(2:end), 1, 'first');
    if isempty(idx)
        if x < ter.x_edges(1), idx = 1; else, idx = length(ter.z_levels); end
    end
    z = ter.z_levels(idx);
end

function [z, dz, ddz] = smooth_terrain_profile(x, ter, w)
% Ομαλοποιημένο προφίλ εδάφους tanh και παράγωγοι - Εξ. (77)-(79)
    z = ter.z_levels(1);  dz = 0;  ddz = 0;
    for k = 1:(length(ter.z_levels) - 1)
        x_rk = ter.x_edges(k + 1);
        dz_k = ter.z_levels(k + 1) - ter.z_levels(k);
        u_k  = (x - x_rk) / w;
        th   = tanh(u_k);
        sc2  = sech(u_k)^2;
        z    = z   + 0.5 * dz_k * (1 + th);       % Εξ. (77)
        dz   = dz  + 0.5 * dz_k * sc2 / w;        % Εξ. (78)
        ddz  = ddz - dz_k * sc2 * th / (w^2);     % Εξ. (79)
    end
end

function x_safe = snap_foothold_stairs(x_des, x_prev, ter)
% Μετατόπιση σημείου πατήματος μακριά από ακμές ανάβασης/κατάβασης
    x_safe = x_des;
    n_ris  = length(ter.z_levels) - 1;
    for i = 1:n_ris
        xr = ter.x_edges(i + 1);
        dz = ter.z_levels(i + 1) - ter.z_levels(i);
        if dz > 0.01
            if x_safe > xr - 0.08 && x_safe < xr + 0.09
                if (x_safe < xr) && ((xr - 0.08) - x_prev >= 0.22)
                    x_safe = xr - 0.08;
                else
                    x_safe = xr + 0.09;
                end
            end
        elseif dz < -0.01
            has_next_drop = (i < n_ris) && ((ter.x_edges(i + 2) - xr) < 0.50);
            if has_next_drop, drop_guard = 0.34; else, drop_guard = 0.38; end
            if x_safe > xr - 0.06 && x_safe < xr + drop_guard
                if (x_safe <= xr + 0.16) && ((xr - 0.06) - x_prev >= 0.20)
                    x_safe = xr - 0.06;
                else
                    x_safe = xr + drop_guard;
                end
            end
        end
    end
end

function B = get_bezier_ctrl_opt(x0, z0, x1, z1, ter)
% Σημεία ελέγχου (2x6) 
    dx    = x1 - x0;
    edges = ter.x_edges(2:end-1);
    edges = edges(edges > x0 & edges < x1);
    if ~isempty(edges), xr_b = edges(end); else, xr_b = 0.5*(x0 + x1); end

    if z1 > z0 + 0.01
        % ΑΝΑΒΑΣΗ:
        B = [x0,  x0,  x0 + 0.15*dx,  x0 + 0.55*dx,  x0 + 0.90*dx,  x1;
             z0,  z1,  z1 + 0.09,     z1 + 0.09,     z1 + 0.035,    z1];

    elseif z1 < z0 - 0.01
        % ΚΑΤΑΒΑΣΗ:
        h_desc = 0.065;
        x_mid  = min(x1, max(xr_b + 0.08, x0 + 0.72*dx));
        B = [x0,  x0 + 0.25*dx,  x_mid,         x1,                 x1,                  x1;
             z0,  z0 + h_desc,   z0 + h_desc,   z0 + 0.40*h_desc,   z1 + 0.50*(z0 - z1), z1];

    else
        % ΕΠΙΠΕΔΟ ΒΗΜΑ:
        h_flat = 0.060;
        B = [x0,  x0 + 0.15*dx,  x0 + 0.35*dx,  x0 + 0.65*dx,  x0 + 0.85*dx,  x1;
             z0,  z0 + h_flat,   z0 + h_flat,   z0 + h_flat,   z0 + h_flat,   z1];
    end
end

function [clr, min_leg, min_tp] = check_calf_clearance(Pw_k, ter)
% Ελάχιστη απόσταση κνήμης από τις ακμές των σκαλοπατιών
    n_ris   = length(ter.z_levels) - 1;
    corners = zeros(n_ris, 2);
    for m = 1:n_ris
        corners(m, :) = [ter.x_edges(m+1), max(ter.z_levels(m), ter.z_levels(m+1))];
    end

    u_vec   = linspace(0.0, 0.99, 50);
    min_pen = 0.0;  pen_leg = 1;  pen_tp = 1;
    min_crn = inf;  crn_leg = 1;  crn_tp = 1;

    for i = 1:4
        pk = Pw_k(:, 3, i);   pf = Pw_k(:, 4, i);

        for u = u_vec
            pt = (1 - u)*pk + u*pf;
            dz = pt(3) - get_terrain_z(pt(1), ter);
            if dz < min_pen, min_pen = dz; pen_leg = i; pen_tp = u; end
        end

        A2 = [pk(1), pk(3)];  B2 = [pf(1), pf(3)];
        AB = B2 - A2;         ab2 = dot(AB, AB);
        for m = 1:n_ris
            C2 = corners(m, :);
            tp = max(0, min(1, dot(C2 - A2, AB) / ab2));
            d  = norm((A2 + tp*AB) - C2);
            if d < min_crn, min_crn = d; crn_leg = i; crn_tp = tp; end
        end
    end

    if min_pen < -1e-4
        clr = min_pen;  min_leg = pen_leg;  min_tp = pen_tp;
    else
        clr = min_crn;  min_leg = crn_leg;  min_tp = crn_tp;
    end
end

function [d_min, leg_id] = check_knee_clearance(Pw_k, ter)
% Ελάχιστη 2D απόσταση του γονάτου Κ από επιφάνεια της σκάλας
    n_lvl = length(ter.z_levels);

    segs = zeros(2*n_lvl - 1, 4);
    idx  = 0;
    for m = 1:n_lvl
        idx = idx + 1;
        segs(idx, :) = [ter.x_edges(m), ter.z_levels(m), ter.x_edges(m+1), ter.z_levels(m)];
        if m < n_lvl
            idx = idx + 1;
            segs(idx, :) = [ter.x_edges(m+1), ter.z_levels(m), ter.x_edges(m+1), ter.z_levels(m+1)];
        end
    end

    d_min  = inf;
    leg_id = 1;
    for i = 1:4
        P = [Pw_k(1, 3, i), Pw_k(3, 3, i)];            % Θέση γονάτου (X, Z)
        if P(2) < get_terrain_z(P(1), ter)
            d_leg = P(2) - get_terrain_z(P(1), ter);   % Αρνητική αν διεισδύει
        else
            d_leg = inf;
            for s = 1:size(segs, 1)
                A  = segs(s, 1:2);
                B  = segs(s, 3:4);
                AB = B - A;
                ab2 = dot(AB, AB);
                if ab2 < 1e-12, continue; end
                tp = max(0, min(1, dot(P - A, AB) / ab2));
                d_leg = min(d_leg, norm(P - (A + tp*AB)));
            end
        end
        if d_leg < d_min
            d_min  = d_leg;
            leg_id = i;
        end
    end
end


%% ========================================================================
%  ΤΟΠΙΚΕΣ ΣΥΝΑΡΤΗΣΕΙΣ - ΔΙΑΓΡΑΜΜΑΤΑ
%  ========================================================================

function plot_all_foot_trajectories(results, parent_tab)
    tg       = uitabgroup(parent_tab);
    has_case = @(id) id <= length(results) && ~isempty(results{id});

    if has_case(1)
        r1  = results{1};
        i1  = r1.t <= r1.T_period + 1e-9;
        pl1 = squeeze(r1.r_gam(:, 1, i1));
        sw1 = ~r1.is_st(1, i1);
        ax  = axes('Parent', uitab(tg, 'Title', '1. Επίπεδο 0°'));
        hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on'); axis(ax, 'equal');
        plot(ax, pl1(1, sw1),  pl1(3, sw1),  'r-', 'LineWidth', 2.2, 'DisplayName', 'Swing (0%-25% t/T)');
        plot(ax, pl1(1, ~sw1), pl1(3, ~sw1), 'b-', 'LineWidth', 2.2, 'DisplayName', 'Stance (25%-100% t/T)');
        xlabel(ax, 'x_{loc} ως προς ισχίο [m]', 'FontSize', 11);
        ylabel(ax, 'z_{loc} ως προς ισχίο [m]', 'FontSize', 11);
        title(ax, ['Τροχιά Πέλματος - ' r1.title], 'FontSize', 11);
        legend(ax, 'Location', 'best');
    end

    if has_case(2)
        r2  = results{2};
        i2w = r2.t <= min(2.5, r2.t(end));
        pw2 = squeeze(r2.Pw(:, 4, 1, i2w));
        ax  = axes('Parent', uitab(tg, 'Title', '2. Κλίση 15°'));
        hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on'); axis(ax, 'equal');
        xr = linspace(min(pw2(1,:))-0.2, max(pw2(1,:))+0.3, 50);
        plot(ax, xr, xr*tand(r2.slope_deg), 'k-', 'LineWidth', 1.5, 'DisplayName', 'Επίπεδο Ράμπας 15°');
        plot(ax, pw2(1,:), pw2(3,:), 'r-', 'LineWidth', 2.0, 'DisplayName', 'Τροχιά Πέλματος RL');
        xlabel(ax, 'X_{world} [m]', 'FontSize', 11); ylabel(ax, 'Z_{world} [m]', 'FontSize', 11);
        title(ax, 'Τροχιά Πέλματος - Κλίση 15°', 'FontSize', 11);
        legend(ax, 'Location', 'best');
    end

    if has_case(3)
        r3  = results{3};
        pw3 = squeeze(r3.Pw(:, 4, 3, :));
        ax  = axes('Parent', uitab(tg, 'Title', '3. Σκαλοπάτι 200mm'));
        hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on'); axis(ax, 'equal');
        draw_terrain_profile_2d(ax, r3.ter);
        plot(ax, pw3(1,:), pw3(3,:), 'r-', 'LineWidth', 2.2, 'DisplayName', 'Τροχιά Πέλματος FL');
        xlabel(ax, 'X_{world} [m]', 'FontSize', 11); ylabel(ax, 'Z_{world} [m]', 'FontSize', 11);
        title(ax, 'Τροχιά Πέλματος - Σκαλοπάτι 200 mm', 'FontSize', 11);
        legend(ax, 'Location', 'best');
    end

    if has_case(4)
        r4   = results{4};
        pw4f = squeeze(r4.Pw(:, 4, 3, :));
        pw4r = squeeze(r4.Pw(:, 4, 1, :));
        ax   = axes('Parent', uitab(tg, 'Title', '4. Σκάλα 4x200mm'));
        hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on'); axis(ax, 'equal');
        draw_terrain_profile_2d(ax, r4.ter);
        plot(ax, pw4f(1,:), pw4f(3,:), 'r-',  'LineWidth', 2.0, 'DisplayName', 'Μπροστινό Πόδι (FL)');
        plot(ax, pw4r(1,:), pw4r(3,:), 'b--', 'LineWidth', 1.6, 'DisplayName', 'Πίσω Πόδι (RL)');
        xlabel(ax, 'X_{world} [m]', 'FontSize', 11); ylabel(ax, 'Z_{world} [m]', 'FontSize', 11);
        title(ax, 'Τροχιά Πέλματος - Σκάλα 4 \times 200 mm', 'FontSize', 11);
        legend(ax, 'Location', 'best');
    end

    for c = 5:length(results)
        if isempty(results{c}), continue; end
        rc  = results{c};
        pwc = squeeze(rc.Pw(:, 4, 1, :));
        ax  = axes('Parent', uitab(tg, 'Title', rc.short));
        hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on'); axis(ax, 'equal');
        plot3(ax, pwc(1,:), pwc(2,:), pwc(3,:), 'r-', 'LineWidth', 1.8, 'DisplayName', 'Πέλμα RL');
        plot3(ax, rc.CoM_w(1,:), rc.CoM_w(2,:), rc.CoM_w(3,:), 'b--', 'LineWidth', 1.5, 'DisplayName', 'Κ.Μ. Κορμού');
        view(ax, 30, 25);
        xlabel(ax, 'X [m]'); ylabel(ax, 'Y [m]'); zlabel(ax, 'Z [m]');
        title(ax, ['3D Τροχιά - ' rc.title], 'FontSize', 11);
        legend(ax, 'Location', 'best');
    end
end

function draw_terrain_profile_2d(ax, ter)
    xp = []; zp = [];
    for i = 1:length(ter.z_levels)
        xp = [xp, ter.x_edges(i), ter.x_edges(i+1)];
        zp = [zp, ter.z_levels(i), ter.z_levels(i)];
    end
    fill(ax, [xp, xp(end), xp(1)], [zp, -0.08, -0.08], [0.88 0.90 0.92], ...
         'EdgeColor', [0.25 0.25 0.28], 'LineWidth', 1.4, 'DisplayName', 'Προφίλ Σκαλοπατιών');
end

function plot_case_individual_figures(r, parent_tab, robot)
    tg      = uitabgroup(parent_tab);
    idx     = r.t <= r.plot_tmax + 1e-9;
    t_pct   = 100 * (r.t(idx) / r.T_period);
    j       = r.leg_plot;
    leg_str = robot.leg_names{j};

    switch r.short
        case 'Κ1_Επίπεδο_0deg',    case_lbl = 'Κ1: Crawling 0°';
        case 'Κ2_Ράμπα_15deg',     case_lbl = 'Κ2: Crawling 15°';
        case 'Κ3_Σκαλοπάτι_200mm', case_lbl = 'Κ3: Σκαλοπάτι 200 mm';
        case 'Κ4_Σκάλα_4x200mm',   case_lbl = 'Κ4: Σκάλα 4x200 mm';
        otherwise,                 case_lbl = r.title;
    end

    sgn     = [1; -1; -1];   % Αντιστροφή προσήμου απεικόνισης για θ2, θ3 [1;1;1]
    th_deg  = sgn .* rad2deg(squeeze(r.q(:, j, idx)));
    dth_r   = sgn .* squeeze(r.dq(:, j, idx));
    ddth_r  = sgn .* squeeze(r.ddq(:, j, idx));
    tau_j   = sgn .* squeeze(r.tau(:, j, idx));
    pwr_j   = tau_j .* dth_r;
    grf_pct = 100 * reshape(r.F_grf(3, j, idx), 1, []) / r.Mg;

    ax = axes('Parent', uitab(tg, 'Title', '1. Γωνίες'));
    plot(ax, t_pct, th_deg(1,:), 'k', t_pct, th_deg(2,:), 'b', t_pct, th_deg(3,:), 'r', 'LineWidth', 1.6);
    format_pct_axes(ax, case_lbl, 'Γωνίες Αρθρώσεων', 'Γωνία [deg]', leg_str, ...
                    {'\theta_1 (Hip Roll)', '\theta_2 (Hip Pitch)', '\theta_3 (Knee Pitch)'});

    ax = axes('Parent', uitab(tg, 'Title', '2. GRF (Fz/Mg)'));
    plot(ax, t_pct, grf_pct, 'k-', 'LineWidth', 1.8);
    yline(ax, 0, 'r--', 'LineWidth', 1.0);
    format_pct_axes(ax, case_lbl, 'Κάθετη Αντίδραση Εδάφους', 'F_z / (M \cdot g)  [%]', leg_str, ...
                    {leg_str, 'Όριο επαφής F_z = 0'});

    ax = axes('Parent', uitab(tg, 'Title', '3. Ταχύτητες'));
    plot(ax, t_pct, dth_r(1,:), 'k', t_pct, dth_r(2,:), 'b', t_pct, dth_r(3,:), 'r', 'LineWidth', 1.6);
    format_pct_axes(ax, case_lbl, 'Γωνιακές Ταχύτητες', '\omega [rad/s]', leg_str, ...
                    {'\omega_1 (Roll)', '\omega_2 (Hip)', '\omega_3 (Knee)'});

    ax = axes('Parent', uitab(tg, 'Title', '4. Επιταχύνσεις'));
    plot(ax, t_pct, ddth_r(1,:), 'k', t_pct, ddth_r(2,:), 'b', t_pct, ddth_r(3,:), 'r', 'LineWidth', 1.6);
    format_pct_axes(ax, case_lbl, 'Γωνιακές Επιταχύνσεις', '\alpha [rad/s^2]', leg_str, ...
                    {'\alpha_1 (Roll)', '\alpha_2 (Hip)', '\alpha_3 (Knee)'});

    ax = axes('Parent', uitab(tg, 'Title', '5. Ροπές'));
    plot(ax, t_pct, tau_j(1,:), 'k', t_pct, tau_j(2,:), 'b', t_pct, tau_j(3,:), 'r', 'LineWidth', 1.6);
    format_pct_axes(ax, case_lbl, 'Ροπές Actuators', '\tau [Nm]', leg_str, ...
                    {'\tau_1 (Roll)', '\tau_2 (Hip)', '\tau_3 (Knee)'});

    ax = axes('Parent', uitab(tg, 'Title', '6. τ vs RPM'));
    hold(ax, 'on'); grid(ax, 'on'); box(ax, 'on');
    plot(ax, (30/pi)*dth_r(1,:), tau_j(1,:), 'k-', 'LineWidth', 1.4, 'DisplayName', 'Hip Roll (\theta_1)');
    plot(ax, (30/pi)*dth_r(2,:), tau_j(2,:), 'b-', 'LineWidth', 1.5, 'DisplayName', 'Hip Pitch (\theta_2)');
    plot(ax, (30/pi)*dth_r(3,:), tau_j(3,:), 'r-', 'LineWidth', 1.5, 'DisplayName', 'Knee Pitch (\theta_3)');
    xline(ax, 0, ':', 'Color', [0.4 0.4 0.4], 'HandleVisibility', 'off');
    yline(ax, 0, ':', 'Color', [0.4 0.4 0.4], 'HandleVisibility', 'off');
    xlabel(ax, 'n [RPM]', 'FontSize', 11); ylabel(ax, '\tau [Nm]', 'FontSize', 11);
    title(ax, ['Χαρακτηριστική Λειτουργίας - ' case_lbl ' (' leg_str ')'], 'FontSize', 11);
    legend(ax, 'Location', 'best');

    ax = axes('Parent', uitab(tg, 'Title', '7. Ισχύς'));
    plot(ax, t_pct, pwr_j(1,:), 'k', t_pct, pwr_j(2,:), 'b', t_pct, pwr_j(3,:), 'r', 'LineWidth', 1.6);
    format_pct_axes(ax, case_lbl, 'Μηχανική Ισχύς', 'P [W]', leg_str, ...
                    {'P_1 (Roll)', 'P_2 (Hip)', 'P_3 (Knee)'});

    if isfield(r, 'rho_f')
        tab_fr = uitab(tg, 'Title', '8. Τριβή (KKT)');
        pax    = polaraxes('Parent', tab_fr);
        rho_j  = 100 * reshape(r.rho_f(j, idx), 1, []);
        rho_j(~r.is_st(j, idx) | ~isfinite(rho_j)) = NaN;
        polarplot(pax, 2*pi*(r.t(idx)/r.T_period), rho_j, 'k-', 'LineWidth', 1.5);
        rlim(pax, [0, 105]);
        title(pax, ['Αξιοποίηση Τριβής [%] - ' case_lbl ' (' leg_str ')']);
    end
end

function format_pct_axes(ax, case_lbl, metric_str, y_lbl, leg_str, leg_labels)
    grid(ax, 'on'); box(ax, 'on');
    xlim(ax, [0, 100]); xticks(ax, 0:10:100); xtickformat(ax, '%.0f%%');
    xlabel(ax, 't / T  [%]', 'FontSize', 11);
    ylabel(ax, y_lbl, 'FontSize', 11);
    title(ax, [metric_str ' - ' case_lbl ' (' leg_str ')'], 'FontSize', 11);
    legend(ax, leg_labels, 'Location', 'best');
end


%% ========================================================================
%  ΤΟΠΙΚΕΣ ΣΥΝΑΡΤΗΣΕΙΣ - 3D ANIMATIONS
%  ========================================================================

function animate_plane(r, cfg)
    if cfg.save_videos
        fig = figure('Name', ['Animation - ', r.title], 'Color', 'w', ...
                     'WindowStyle', 'normal', 'Position', [100 80 1080 660]);
    else
        fig = figure('Name', ['Animation - ', r.title], 'Color', 'w', ...
                     'WindowStyle', 'docked');
    end

    ax = axes('Parent', fig); hold(ax, 'on'); grid(ax, 'on'); axis(ax, 'equal');
    xlabel(ax, 'X [m]'); ylabel(ax, 'Y [m]'); zlabel(ax, 'Z [m]');
    if r.slope_deg == 0, view(ax, 30, 20); else, view(ax, 22, 16); end

    CoM_R = r.R_ramp' * r.CoM_w;
    ts = 0.25;
    xs = (floor(min(CoM_R(1,:))/ts)*ts - 1.25) : ts : (ceil(max(CoM_R(1,:))/ts)*ts + 1.50);
    ys = (floor(min(CoM_R(2,:))/ts)*ts - 1.00) : ts : (ceil(max(CoM_R(2,:))/ts)*ts + 1.00);
    nX = length(xs) - 1;  nY = length(ys) - 1;
    Vs = zeros(4*nX*nY, 3);  Ff = zeros(nX*nY, 4);  Cf = zeros(nX*nY, 3);  id = 0;
    for ix = 1:nX
        for iy = 1:nY
            id = id + 1;  x0 = xs(ix);  y0 = ys(iy);  vb = 4*(id - 1);
            Vs(vb+1:vb+4, :) = [x0 y0 0; x0+ts y0 0; x0+ts y0+ts 0; x0 y0+ts 0];
            Ff(id, :) = vb + (1:4);
            Cf(id, :) = (mod(ix+iy,2)==0)*[0.92 0.92 0.92] + (mod(ix+iy,2)~=0)*[0.78 0.81 0.85];
        end
    end
    patch(ax, 'Vertices', (r.R_ramp * Vs')', 'Faces', Ff, 'FaceVertexCData', Cf, ...
              'FaceColor', 'flat', 'EdgeColor', [0.75 0.75 0.75]);

    run_common_anim_loop(fig, ax, r, cfg, r.R_ramp(:, 3), false);
end

function animate_stairs(r, cfg)
    if cfg.save_videos
        fig = figure('Name', ['Animation - ', r.title], 'Color', 'w', ...
                     'WindowStyle', 'normal', 'Position', [100 80 1080 660]);
    else
        fig = figure('Name', ['Animation - ', r.title], 'Color', 'w', ...
                     'WindowStyle', 'docked');
    end

    ax = axes('Parent', fig); hold(ax, 'on'); grid(ax, 'on'); axis(ax, 'equal');
    xlabel(ax, 'X [m]'); ylabel(ax, 'Y [m]'); zlabel(ax, 'Z [m]');
    view(ax, 14, 12);

    ter = r.ter;  y0 = -0.8;  y1 = 0.8;  zb = -0.08;
    for i = 1:length(ter.z_levels)
        xa = ter.x_edges(i);  xb = ter.x_edges(i+1);  zh = ter.z_levels(i);
        V = [xa y0 zb; xb y0 zb; xb y1 zb; xa y1 zb; xa y0 zh; xb y0 zh; xb y1 zh; xa y1 zh];
        F = [5 6 7 8; 1 2 6 5; 3 4 8 7; 1 4 8 5; 2 3 7 6];
        col = (mod(i,2)==1)*[0.86 0.88 0.90] + (mod(i,2)==0)*[0.75 0.79 0.83];
        patch(ax, 'Vertices', V, 'Faces', F, 'FaceColor', col, ...
                  'EdgeColor', [0.3 0.3 0.35], 'LineWidth', 0.9);
    end
    run_common_anim_loop(fig, ax, r, cfg, [0; 0; 1], true);
end

function run_common_anim_loop(fig, ax, r, cfg, n_up, show_swing_trail)
    speed = cfg.playback_speed;

    % Περιθώριο στο κάτω μέρος των αξόνων ώστε να μην επικαλύπτεται το xlabel με τα κουμπιά
    if cfg.save_videos
        set(ax, 'Units', 'normalized', 'Position', [0.08 0.11 0.86 0.81]);
    else
        set(ax, 'Units', 'normalized', 'Position', [0.08 0.16 0.86 0.76]);
    end

    h_body  = patch(ax, zeros(1,4), zeros(1,4), zeros(1,4), [37, 204, 181]/255, ...
                    'FaceAlpha', 0.78, 'EdgeColor', 'k', 'LineWidth', 2);
    h_front = plot3(ax, [0 0], [0 0], [0 0], 'Color', [0 0 0], 'LineWidth', 5);

    col_com = [255, 0, 0]/255;
    h_com   = plot3(ax, 0, 0, 0, 'o', 'Color', col_com, 'MarkerFaceColor', col_com, 'MarkerSize', 7);
    h_plumb = plot3(ax, [0 0], [0 0], [0 0], '--', 'Color', col_com, 'LineWidth', 1.5);
    h_proj  = plot3(ax, 0, 0, 0, 'x', 'Color', col_com, 'MarkerSize', 10, 'LineWidth', 2.2);
    h_zmp   = plot3(ax, 0, 0, 0, 'd', 'Color', [0 0.2 0.9], 'MarkerFaceColor', [0.1 0.5 1.0], ...
                    'MarkerSize', 8, 'LineWidth', 1.5);
    h_sup   = patch(ax, [0 0 0], [0 0 0], [0 0 0], [0.2 0.8 0.3], ...
                    'FaceAlpha', 0.28, 'EdgeColor', [0.05 0.5 0.1], 'LineWidth', 1.5);

    h_l1 = gobjects(1,4);  h_l2 = gobjects(1,4);  h_l3 = gobjects(1,4);
    h_jt = gobjects(1,4);  h_ft = gobjects(1,4);  h_tr = gobjects(1,4);
    for i = 1:4
        h_l1(i) = plot3(ax, [0 0], [0 0], [0 0], 'Color', [64, 168, 165]/255, 'LineWidth', 4);
        h_l2(i) = plot3(ax, [0 0], [0 0], [0 0], 'Color', [58, 133, 130]/255, 'LineWidth', 4);
        h_l3(i) = plot3(ax, [0 0], [0 0], [0 0], 'Color', [17, 85, 97]/255,   'LineWidth', 4);
        h_jt(i) = plot3(ax, [0 0 0], [0 0 0], [0 0 0], 'ko', 'MarkerFaceColor', '#FFE200', 'MarkerSize', 5);
        h_ft(i) = plot3(ax, 0, 0, 0, 'o', 'MarkerEdgeColor', 'k', 'MarkerFaceColor', 'g', 'MarkerSize', 7);
        h_tr(i) = plot3(ax, NaN, NaN, NaN, 'r-', 'LineWidth', 1.4);
    end

    h_ttl = title(ax, r.title);
    ho    = [1 3 4 2];

    [az0, el0] = view(ax);
    camproj(ax, 'orthographic');

    % Eπιλογή όψης για εξαγωγή βίντεο ('default', 'side', 'top')
    if cfg.save_videos && isfield(cfg, 'video_view')
        switch cfg.video_view
            case 'side', view(ax, 0, 0);
            case 'top',  view(ax, 0, 90);
        end
    end

    % 5 κουμπιά
    btn_vis = 'on';  if cfg.save_videos, btn_vis = 'off'; end
    bw  = [0.12, 0.13, 0.13, 0.10, 0.10];
    gap = 0.015;
    x0  = 0.5 - (sum(bw) + (length(bw) - 1)*gap) / 2;
    bx  = x0 + [0, cumsum(bw(1:end-1) + gap)];
    by  = 0.018;  bh = 0.046;

    uicontrol('Parent', fig, 'Style', 'pushbutton', 'String', 'Ισομετρική', 'Visible', btn_vis, ...
        'Units', 'normalized', 'Position', [bx(1) by bw(1) bh], ...
        'Callback', @(~,~) view(ax, az0, el0));
    uicontrol('Parent', fig, 'Style', 'pushbutton', 'String', 'Πλάγια (X-Z)', 'Visible', btn_vis, ...
        'Units', 'normalized', 'Position', [bx(2) by bw(2) bh], ...
        'Callback', @(~,~) view(ax, 0, 0));
    uicontrol('Parent', fig, 'Style', 'pushbutton', 'String', 'Κάτοψη (X-Y)', 'Visible', btn_vis, ...
        'Units', 'normalized', 'Position', [bx(3) by bw(3) bh], ...
        'Callback', @(~,~) view(ax, 0, 90));
    h_pause = uicontrol('Parent', fig, 'Style', 'togglebutton', 'String', 'Pause', 'Visible', btn_vis, ...
        'Units', 'normalized', 'Position', [bx(4) by bw(4) bh], ...
        'Callback', @on_pause);
    uicontrol('Parent', fig, 'Style', 'pushbutton', 'String', 'Replay', 'Visible', btn_vis, ...
        'Units', 'normalized', 'Position', [bx(5) by bw(5) bh], ...
        'Callback', @on_replay);

    N_tot     = length(r.t);

    fig.UserData = struct('is_running', false, 'restart_req', false);

    % Αρχική εκτέλεση (εγγραφή βίντεο αν cfg.save_videos = true)
    play_loop(cfg.save_videos);

    function on_pause(src, ~)
        if get(src, 'Value'), set(src, 'String', 'Resume');
        else,                 set(src, 'String', 'Pause');  end
    end

    function on_replay(~, ~)
        if ~isvalid(fig), return; end
        if fig.UserData.is_running
            fig.UserData.restart_req = true;
            set(h_pause, 'Value', 0, 'String', 'Pause');
        else
            play_loop(false);
        end
    end

    function play_loop(record_vid)
        if ~isvalid(fig) || fig.UserData.is_running, return; end
        fig.UserData.is_running  = true;
        fig.UserData.restart_req = false;
        set(h_pause, 'Value', 0, 'String', 'Pause');

        vw = [];  vid_file = '';
        if record_vid
            if ~exist('videos', 'dir'), mkdir('videos'); end
            vid_file = fullfile('videos', [r.short '.mp4']);
            vw = VideoWriter(vid_file, 'MPEG-4');
            vw.FrameRate = cfg.video_fps;
            vw.Quality   = 95;
            open(vw);
            fprintf('   Εγγραφή βίντεο: %s ...\n', vid_file);
        end

        t_anim = 0;
        t_last = tic;
        k_prev = 0;

        try
            while isvalid(fig)
                if fig.UserData.restart_req
                    t_anim = 0;
                    k_prev = 0;
                    t_last = tic;
                    fig.UserData.restart_req = false;
                end

                if ~record_vid
                    dt_real = toc(t_last);
                    t_last  = tic;
                    if ~get(h_pause, 'Value'), t_anim = t_anim + dt_real * speed; end
                end

                k = find(r.t <= max(t_anim,0),1,'last');
                if k == k_prev
                    drawnow;
                    pause(0.01);
                    continue;
                end
                k_prev = k;

                cw  = r.CoM_w(:, k);
                cgw = r.CoM_g(:, k) + 0.008 * n_up;

                set(h_body,  'XData', squeeze(r.Pw(1,1,ho,k)), 'YData', squeeze(r.Pw(2,1,ho,k)), 'ZData', squeeze(r.Pw(3,1,ho,k)));
                set(h_front, 'XData', [r.Pw(1,1,3,k) r.Pw(1,1,4,k)], 'YData', [r.Pw(2,1,3,k) r.Pw(2,1,4,k)], ...
                             'ZData', [r.Pw(3,1,3,k) r.Pw(3,1,4,k)]);
                set(h_com,   'XData', cw(1),  'YData', cw(2),  'ZData', cw(3));
                set(h_plumb, 'XData', [cw(1) cgw(1)], 'YData', [cw(2) cgw(2)], 'ZData', [cw(3) cgw(3)]);
                set(h_proj,  'XData', cgw(1), 'YData', cgw(2), 'ZData', cgw(3));

                if isfield(r, 'ZMP_w')
                    zmpw = r.ZMP_w(:, k) + 0.012 * n_up;
                    set(h_zmp, 'XData', zmpw(1), 'YData', zmpw(2), 'ZData', zmpw(3));
                end

                st_w   = zeros(3, 4);
                n_st_w = 0;
                k0_tr  = find(r.t >= r.t(k)-0.65,1,'first');
                for i = 1:4
                    p0 = r.Pw(:,1,i,k);  p1 = r.Pw(:,2,i,k);  p2 = r.Pw(:,3,i,k);  p3 = r.Pw(:,4,i,k);
                    set(h_l1(i), 'XData', [p0(1) p1(1)], 'YData', [p0(2) p1(2)], 'ZData', [p0(3) p1(3)]);
                    set(h_l2(i), 'XData', [p1(1) p2(1)], 'YData', [p1(2) p2(2)], 'ZData', [p1(3) p2(3)]);
                    set(h_l3(i), 'XData', [p2(1) p3(1)], 'YData', [p2(2) p3(2)], 'ZData', [p2(3) p3(3)]);
                    set(h_jt(i), 'XData', [p0(1) p1(1) p2(1)], 'YData', [p0(2) p1(2) p2(2)], 'ZData', [p0(3) p1(3) p2(3)]);
                    set(h_ft(i), 'XData', p3(1), 'YData', p3(2), 'ZData', p3(3));

                    if r.is_st(i, k)
                        set(h_ft(i), 'MarkerFaceColor', [0.1 0.8 0.2]);
                        set(h_tr(i), 'XData', NaN, 'YData', NaN, 'ZData', NaN);
                        n_st_w = n_st_w + 1;
                        st_w(:, n_st_w) = p3 + 0.005*n_up;
                    else
                        set(h_ft(i), 'MarkerFaceColor', [0.95 0.15 0.15]);
                        if show_swing_trail
                            set(h_tr(i), 'XData', squeeze(r.Pw(1,4,i,k0_tr:k)), ...
                                         'YData', squeeze(r.Pw(2,4,i,k0_tr:k)), ...
                                         'ZData', squeeze(r.Pw(3,4,i,k0_tr:k)));
                        end
                    end
                end

                if n_st_w >= 3
                    st_cur = st_w(:, 1:n_st_w);
                    cxy = mean(st_cur(1:2, :), 2);
                    [~, ord] = sort(atan2(st_cur(2,:) - cxy(2), st_cur(1,:) - cxy(1)));
                    sp = st_cur(:, ord);
                    set(h_sup, 'XData', sp(1,:), 'YData', sp(2,:), 'ZData', sp(3,:));
                end

                cam_zoom = 1.1;
                xlim(ax, [cw(1) - 1.15*cam_zoom, cw(1) + 1.25*cam_zoom]);
                ylim(ax, [cw(2) - 0.95*cam_zoom, cw(2) + 0.95*cam_zoom]);
                zlim(ax, [cw(3) - 0.90*cam_zoom, cw(3) + 0.55*cam_zoom]);

                pct_now = mod(100 * r.t(k) / r.T_period, 100);
                if k == N_tot, pct_now = 100; end
                set(h_ttl, 'String', sprintf('%s | t/T = %4.1f%% | Sway Y = %+.1f cm', ...
                                             r.title, pct_now, 100*cw(2)));
                drawnow;
                if ~isvalid(fig), break; end

                if record_vid
                    writeVideo(vw, getframe(fig));
                    t_anim = t_anim + speed / cfg.video_fps;
                end
                if k == N_tot && ~fig.UserData.restart_req, break; end
            end
        catch ME
            if record_vid && ~isempty(vw), close(vw); end
            if isvalid(fig), fig.UserData.is_running = false; end
            rethrow(ME);
        end

        if isvalid(fig), fig.UserData.is_running = false; end
        if record_vid
            close(vw);
            fprintf('   Ολοκληρώθηκε: %s\n', vid_file);
        end
    end
end
function t = gait_times(T,dt,n,offsets)
    % Sample both sides of support changes and polynomial endpoints.
    u = linspace(0,n,n*round(T/dt)+1);
    q = (0:4*n-1)'/4 + offsets;
    s = unique([q(:).' n]);
    t = T*unique(round([u s s(2:end)-1e-8 s(1:end-1)+1e-8],13));
end
