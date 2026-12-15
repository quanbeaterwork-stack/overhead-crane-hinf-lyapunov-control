close all;
clc;

global mx my m l g dx dy Q R R_inv gamma T_pe;

%% 0. KHOI TAO THU MUC KET QUA & FILE LOG
resDir = fullfile(pwd, 'ket_qua_crane3d_nonlinear');
if ~exist(resDir, 'dir')
    mkdir(resDir);
end
logFile = fullfile(resDir, 'command_window_log.txt');
fidLog  = fopen(logFile, 'w');

logp(fidLog, '=====================================================================================\n');
logp(fidLog, '  MO PHONG DIEU KHIEN TOI UU BEN VUNG H-INFINITY (L2-GAIN) - CAN TRUC 3D PHI TUYEN\n');
logp(fidLog, '  Thoi diem chay: %s\n', datestr(now, 'dd/mm/yyyy HH:MM:SS'));
logp(fidLog, '=====================================================================================\n\n');

%% 1. THONG SO VAT LY & HAM MUC TIEU H-INFINITY
%  Muc tieu zero-sum game: J(e,u,d) = int (e'Qe + u'Ru - gamma^2*d'd) dt
mx = 1.0;    % Khoi luong xe con (kg)
my = 2.0;    % Khoi luong dam cau + xe con (kg)
m  = 0.5;    % Khoi luong tai trong (kg)
l  = 1.0;    % Chieu dai day cap (m)
g  = 9.81;   % Gia toc trong truong (m/s^2)
dx = 0.05;   % Ma sat nhot ray phuong X (N.s/m)
dy = 0.05;   % Ma sat nhot ray phuong Y (N.s/m)


Qx    = diag([4, 3, 100, 12]);
Qy    = diag([4, 3, 100, 12]);
Q     = blkdiag(Qx, Qy);
Rx    = 1.0;
Ry    = 1.0;
R     = diag([Rx, Ry]);
R_inv = inv(R);

gamma = 12.0; % Muc suy giam nhieu H-infinity tuong ung voi bo Q chong lac manh


%% 2. CO SO 25 NO-RON & KHOI TAO CHINH SACH CHAP NHAN DUOC u0 (THEOREM 2)
[idx_i, idx_j, basis_names] = get_basis_25();
N = 25;

e0 = [0.5; 0; -0.10; 0; -0.6; 0; 0.12; 0];

% Tuyen tinh hoa cuc bo quanh e = 0 chi de tim bo he so hoi tiep K0 on dinh cho u0(e) = -K0*e
% Giai phuong trinh Lyapunov (A_init - B_init*K0)'*P0 + P0*(A_init - B_init*K0) + Q + K0'*R*K0 = 0
% de lay trong so khoi tao W0 = H0 cho 20 hang tu bac 2 (5 hang tu bac 4 dat bang 0)
Ax_init = [0, 1, 0, 0; 0, -dx/mx, m*g/mx, 0; 0, 0, 0, 1; 0, dx/(mx*l), -(mx+m)*g/(mx*l), 0];
Bx_init = [0; 1/mx; 0; -1/(mx*l)];
Ay_init = [0, 1, 0, 0; 0, -dy/my, m*g/my, 0; 0, 0, 0, 1; 0, dy/(my*l), -(my+m)*g/(my*l), 0];
By_init = [0; 1/my; 0; -1/(my*l)];
A_init  = blkdiag(Ax_init, Ay_init);
B_init  = blkdiag(Bx_init, By_init);

p_init = [-1, -1, -1 + 3i, -1 - 3i];
K0 = blkdiag(acker(Ax_init, Bx_init, p_init), acker(Ay_init, By_init, p_init));
P0 = lyap((A_init - B_init*K0)', Q + K0'*R*K0);
P0 = 0.5 * (P0 + P0');

H0 = [P_to_W20(P0, idx_i, idx_j); zeros(5, 1)];
W0 = H0;
D0 = zeros(N, 1);


x0 = [e0; W0; H0; D0]; % Tong 8 + 25*3 = 83 bien ODE


%% 3. TICH PHAN HE HOC TRUC TUYEN H-INFINITY (83 BIEN ODE)
T_pe  = 950;    % Thoi diem ngat nhieu kich thich PE tren ca u va d
T_end = 1000;   % 50s cuoi khong co PE de kiem chung on dinh ve goc e = 0

logp(fidLog, '1. GIAI DOAN HOC TRUC TUYEN H-INFINITY (T_end = %.0f s, ngat PE tai %.0f s)\n', T_end, T_pe);
options = odeset('RelTol', 1e-5, 'AbsTol', 1e-7);
tic; [t, x] = ode23(@dynamics_crane3d_nonlinear, [0, T_end], x0, options); elapsed = toc;
logp(fidLog, '   Hoan thanh tich phan sau %.2f s (%d buoc).\n', elapsed, numel(t));

%% 4. TRICH XUAT DU LIEU GIAI DOAN HOC & DANH GIA HOI TU NOI TAI
E_hist = x(:, 1:8);
W_hist = x(:, 9:33);
H_hist = x(:, 34:58);
D_hist = x(:, 59:83);

W_f = W_hist(end, :)';
H_f = H_hist(end, :)';
D_f = D_hist(end, :)';

n_pts   = numel(t);
u_pol   = zeros(2, n_pts);
u_app   = zeros(2, n_pts);
d_pol   = zeros(2, n_pts);
d_app   = zeros(2, n_pts);
s2_hist = zeros(n_pts, 1);

for k = 1:n_pts
    tk = t(k);
    ek = E_hist(k, :)';
    Hk = H_hist(k, :)';
    Dk = D_hist(k, :)';

    [f_k, g_k, k_k] = crane3d_nl_fgk(ek, mx, my, m, l, g, dx, dy);
    [~, dphik]      = eval_basis_25(ek);

    u_pol(:, k) = -0.5 * R_inv * (g_k' * (dphik' * Hk));
    d_pol(:, k) = (0.5 / gamma^2) * (k_k' * (dphik' * Dk));

    s_k = dphik * (f_k + g_k*u_pol(:, k) + k_k*d_pol(:, k));
    s2_hist(k) = s_k' * s_k;

    if tk <= T_pe
        pe_ux = 0.32 * (sin(0.43*tk) + sin(0.83*tk) + sin(1.31*tk) + sin(1.81*tk) ...
                      + sin(2.39*tk) + sin(2.77*tk) + sin(4.33*tk) + sin(5.03*tk) + sin(5.77*tk));
        pe_uy = 0.46 * (sin(0.53*tk) + sin(0.97*tk) + sin(1.49*tk) + sin(2.03*tk) ...
                      + sin(2.57*tk) + sin(2.89*tk) + sin(4.49*tk) + sin(5.23*tk) + sin(6.07*tk));
        pe_dx = 0.06 * (sin(0.67*tk) + sin(1.63*tk) + sin(2.69*tk) + sin(4.63*tk) + sin(5.57*tk));
        pe_dy = 0.06 * (sin(0.73*tk) + sin(1.73*tk) + sin(2.81*tk) + sin(4.79*tk) + sin(5.93*tk));
        u_app(:, k) = u_pol(:, k) + [pe_ux; pe_uy];
        d_app(:, k) = d_pol(:, k) + [pe_dx; pe_dy];
    else
        u_app(:, k) = u_pol(:, k);
        d_app(:, k) = d_pol(:, k);
    end
end

idx_pe   = (t <= T_pe);
idx_pe1  = find(t >= T_pe - 200, 1);
idx_pe2  = find(t >= T_pe, 1);
W_drift  = norm(W_hist(idx_pe2, :) - W_hist(idx_pe1, :)) / norm(W_f);
sync_HW  = norm(H_f - W_f) / norm(W_f);
sync_DW  = norm(D_f - W_f) / norm(W_f);

logp(fidLog, '   Bien do trong giai doan hoc [0, %.0f s]:\n', T_pe);
logp(fidLog, '     - Goc lac cuc dai : max|theta_x| = %.3f rad (%.1f deg) | max|theta_y| = %.3f rad (%.1f deg)\n', ...
    max(abs(E_hist(idx_pe, 3))), rad2deg(max(abs(E_hist(idx_pe, 3)))), ...
    max(abs(E_hist(idx_pe, 7))), rad2deg(max(abs(E_hist(idx_pe, 7)))));
logp(fidLog, '     - Luc dieu khien  : max|F_x|     = %.2f N              | max|F_y|     = %.2f N\n', ...
    max(abs(u_app(1, idx_pe))), max(abs(u_app(2, idx_pe))));
logp(fidLog, '     - Do lon hoi quy  : mean(s''*s)   = %.3f\n', mean(s2_hist(idx_pe)));
logp(fidLog, '   Tieu chi hoi tu noi tai 3 mang NN:\n');
logp(fidLog, '     - Dong bo Actor-Critic : ||H - W|| / ||W|| = %.4f%%\n', 100*sync_HW);
logp(fidLog, '     - Dong bo Dist.-Critic : ||D - W|| / ||W|| = %.4f%%\n', 100*sync_DW);
logp(fidLog, '     - Do troi 200s cuoi PE : ||W(T_pe)-W(T_pe-200)|| / ||W|| = %.4f%%\n', 100*W_drift);
logp(fidLog, '     - Chuan sai so cuoi    : ||e(%.0f)||_2 = %.3e\n\n', T_end, norm(E_hist(end, :)));

%% 5. BANG 25 TRONG SO HOI TU CUA 3 MANG NN
logp(fidLog, '2. BANG 25 TRONG SO HOI TU CUA 3 MANG CRITIC - ACTOR - DISTURBANCE\n');
logp(fidLog, '%-4s | %-10s | %10s | %10s | %10s | %10s | %10s\n', ...
    'TT', 'Ham co so', 'Critic W', 'Actor H', 'Dist. D', '|H - W|', '|D - W|');
logp(fidLog, '-------------------------------------------------------------------------------\n');
for k = 1:N
    if k == 21
        logp(fidLog, '-------------------------------------------------------------------------------\n');
    end
    logp(fidLog, 'W_%-2d | %-10s | %10.4f | %10.4f | %10.4f | %10.2e | %10.2e\n', ...
        k, basis_names{k}, W_f(k), H_f(k), D_f(k), abs(H_f(k) - W_f(k)), abs(D_f(k) - W_f(k)));
end
logp(fidLog, '-------------------------------------------------------------------------------\n\n');

%% 6. GIAI DOAN 2A: KIEM CHUNG SAI SO DU HJI r_HJI(e) VA TINH DUONG DINH V_hat(e) > 0
%  Mien hoat dong thuc te Omega: |e1, e5| <= 0.8 m, |e3, e7| <= 0.25 rad (~14.3 deg)
pos_vec = linspace(-0.80, 0.80, 35);
ang_vec = linspace(-0.25, 0.25, 35);
[Grid_pos, Grid_ang] = meshgrid(pos_vec, ang_vec);
[Grid_thx, Grid_thy] = meshgrid(ang_vec, ang_vec);

Vx_hat = zeros(size(Grid_pos)); HJI_x = zeros(size(Grid_pos)); Qx_grid = zeros(size(Grid_pos));
Vy_hat = zeros(size(Grid_pos)); HJI_y = zeros(size(Grid_pos)); Qy_grid = zeros(size(Grid_pos));
Vxy_hat = zeros(size(Grid_thx)); HJI_xy = zeros(size(Grid_thx));

for r_idx = 1:size(Grid_pos, 1)
    for c_idx = 1:size(Grid_pos, 2)
        pv = Grid_pos(r_idx, c_idx);
        av = Grid_ang(r_idx, c_idx);

        ex_pt = [pv; 0; av; 0; 0; 0; 0; 0];
        [Vx_hat(r_idx, c_idx), HJI_x(r_idx, c_idx), Qx_grid(r_idx, c_idx)] = ...
            eval_hji_point(ex_pt, W_f, mx, my, m, l, g, dx, dy, Q, R_inv, gamma);

        ey_pt = [0; 0; 0; 0; pv; 0; av; 0];
        [Vy_hat(r_idx, c_idx), HJI_y(r_idx, c_idx), Qy_grid(r_idx, c_idx)] = ...
            eval_hji_point(ey_pt, W_f, mx, my, m, l, g, dx, dy, Q, R_inv, gamma);

        exy_pt = [0; 0; Grid_thx(r_idx, c_idx); 0; 0; 0; Grid_thy(r_idx, c_idx); 0];
        [Vxy_hat(r_idx, c_idx), HJI_xy(r_idx, c_idx), ~] = ...
            eval_hji_point(exy_pt, W_f, mx, my, m, l, g, dx, dy, Q, R_inv, gamma);
    end
end

rms_HJI_x  = sqrt(mean(HJI_x(:).^2));
rel_HJI_x  = rms_HJI_x / sqrt(mean(Qx_grid(:).^2));
rms_HJI_y  = sqrt(mean(HJI_y(:).^2));
rel_HJI_y  = rms_HJI_y / sqrt(mean(Qy_grid(:).^2));
rms_HJI_xy = sqrt(mean(HJI_xy(:).^2));

%% 7. GIAI DOAN 2B: KIEM CHUNG TRUC TIEP BAT DANG THUC DO LOI L2-GAIN (MIEN H-INFINITY)
%  He vong kin phi tuyen xuat phat tu e(0) = 0 chiu 3 kich ban nhieu gio ngoai d_ext in L2
%  Kiem dinh bat dang thuc suy giam nhieu: gamma_eff(t) = ||z||_L2 / ||d||_L2 <= gamma
T_test = 30;
scenarios = {'gust', 'resonant', 'multi'};
sc_labels = {'Gio giat xung Gaussian (L2)', ...
             'Gio cong huong w0 = 3.132 rad/s (L2)', ...
             'Gio da tan so co cua so (L2)'};

hinf_res = struct();
logp(fidLog, '3. KIEM CHUNG TRUC TIEP DO LOI L2-GAIN (H-INFINITY ATTENUATION, e(0)=0, gamma=%.2f)\n', gamma);
logp(fidLog, '%-38s | %10s | %10s | %11s | %11s | %s\n', ...
    'Kich ban nhieu gio ngoai d_ext(t)', 'gamma_eff', 'Ty le / g', 'max|th_x|', 'max|th_y|', 'Ket luan');
logp(fidLog, '-----------------------------------------------------------------------------------------------------\n');

for sc = 1:numel(scenarios)
    mode = scenarios{sc};
    [tt_s, ee_s, uu_s, dd_s, g_run_s, g_eff_s] = run_l2_gain_test( ...
        H_f, mode, T_test, mx, my, m, l, g, dx, dy, Q, R, R_inv);

    hinf_res(sc).mode      = mode;
    hinf_res(sc).label     = sc_labels{sc};
    hinf_res(sc).t         = tt_s;
    hinf_res(sc).E         = ee_s;
    hinf_res(sc).u         = uu_s;
    hinf_res(sc).d         = dd_s;
    hinf_res(sc).gamma_run = g_run_s;
    hinf_res(sc).gamma_eff = g_eff_s;
    hinf_res(sc).max_thx   = rad2deg(max(abs(ee_s(:, 3))));
    hinf_res(sc).max_thy   = rad2deg(max(abs(ee_s(:, 7))));

    status_str = 'DAT (<= gamma)';
    if g_eff_s > gamma
        status_str = 'VUOT NGUONG';
    end
    logp(fidLog, '%-38s | %10.4f | %9.1f%% | %8.2f deg | %8.2f deg | %s\n', ...
        sc_labels{sc}, g_eff_s, 100*g_eff_s/gamma, hinf_res(sc).max_thx, hinf_res(sc).max_thy, status_str);
end
logp(fidLog, '-----------------------------------------------------------------------------------------------------\n\n');

% Kiem chung bo sung: Tinh nhat quan ham gia tri tai diem yen ngua Nash (e(0) = e0 ~= 0)
[V0_hat, J_nash_nl, rel_nash_err, norm_e_nash_end] = run_nash_consistency_test( ...
    W_f, H_f, D_f, e0, 40, mx, my, m, l, g, dx, dy, Q, R, R_inv, gamma);

logp(fidLog, '4. KIEM CHUNG NHAT QUAN GIA TRI DIEM YEN NGUA NASH (e(0) = e0, NHIEU XAU NHAT d*(e))\n');
logp(fidLog, '   - Ham gia tri mang Critic du bao : V_hat(e0)        = %.4f\n', V0_hat);
logp(fidLog, '   - Chi phi tich phan phi tuyen    : J_NL(e0, u*, d*) = %.4f\n', J_nash_nl);
logp(fidLog, '   - Sai lech tuong doi             : |V_hat - J_NL| / |J_NL| = %.3f%%\n', 100*rel_nash_err);
logp(fidLog, '   - On dinh vong kin duoi d*(e)    : ||e(40s)||_2 = %.3e\n\n', norm_e_nash_end);

%% 8. VE 4 DO THI CHUAN BAO CAO H-INFINITY (300 DPI)
hFig = gobjects(4, 1);

% --- HINH 1: 8 TRANG THAI SAI SO VA 2 LUC DIEU KHIEN TRONG GIAI DOAN HOC ---
hFig(1) = figure('Name', 'Fig 1: Trang thai sai so va Luc dieu khien', ...
    'Color', 'w', 'Position', [40, 70, 1080, 680]);

subplot(3, 2, 1);
plot(t, E_hist(:, 1), 'b', 'LineWidth', 1.1); hold on;
plot(t, E_hist(:, 2), 'Color', [0.85, 0.33, 0.10], 'LineWidth', 0.9);
xline(T_pe, '--k', 'LineWidth', 0.9);
grid on; ylabel('Kenh X (m, m/s)');
title('Kenh X: Vi tri e_1 & Van toc e_2');
legend('e_1 = x - x_d', 'e_2 = dx/dt', 'Location', 'northeast');

subplot(3, 2, 2);
plot(t, E_hist(:, 5), 'b', 'LineWidth', 1.1); hold on;
plot(t, E_hist(:, 6), 'Color', [0.85, 0.33, 0.10], 'LineWidth', 0.9);
xline(T_pe, '--k', 'LineWidth', 0.9);
grid on; ylabel('Kenh Y (m, m/s)');
title('Kenh Y: Vi tri e_5 & Van toc e_6');
legend('e_5 = y - y_d', 'e_6 = dy/dt', 'Location', 'northeast');

subplot(3, 2, 3);
plot(t, E_hist(:, 3), 'b', 'LineWidth', 1.1); hold on;
plot(t, E_hist(:, 4), 'Color', [0.47, 0.67, 0.19], 'LineWidth', 0.9);
xline(T_pe, '--k', 'LineWidth', 0.9);
grid on; ylabel('Goc (rad, rad/s)');
title('Kenh X: Goc lac \theta_x & Toc do goc d\theta_x/dt');
legend('e_3 = \theta_x', 'e_4 = d\theta_x/dt', 'Location', 'northeast');

subplot(3, 2, 4);
plot(t, E_hist(:, 7), 'b', 'LineWidth', 1.1); hold on;
plot(t, E_hist(:, 8), 'Color', [0.47, 0.67, 0.19], 'LineWidth', 0.9);
xline(T_pe, '--k', 'LineWidth', 0.9);
grid on; ylabel('Goc (rad, rad/s)');
title('Kenh Y: Goc lac \theta_y & Toc do goc d\theta_y/dt');
legend('e_7 = \theta_y', 'e_8 = d\theta_y/dt', 'Location', 'northeast');

subplot(3, 2, 5);
plot(t, u_app(1, :), 'Color', [0.75, 0.85, 0.98], 'LineWidth', 0.8); hold on;
plot(t, u_pol(1, :), 'b', 'LineWidth', 1.1);
xline(T_pe, '--r', 'Ngat PE', 'LineWidth', 0.9, 'LabelVerticalAlignment', 'bottom');
grid on; xlabel('Time (s)'); ylabel('F_x (N)');
title('Luc dieu khien kenh X: F_x(t)');
legend('F_x thuc te (u_x + PE_{ux})', 'F_x Actor H_\infty', 'Location', 'northeast');

subplot(3, 2, 6);
plot(t, u_app(2, :), 'Color', [0.98, 0.80, 0.78], 'LineWidth', 0.8); hold on;
plot(t, u_pol(2, :), 'r', 'LineWidth', 1.1);
xline(T_pe, '--k', 'Ngat PE', 'LineWidth', 0.9, 'LabelVerticalAlignment', 'bottom');
grid on; xlabel('Time (s)'); ylabel('F_y (N)');
title('Luc dieu khien kenh Y: F_y(t)');
legend('F_y thuc te (u_y + PE_{uy})', 'F_y Actor H_\infty', 'Location', 'northeast');

sgtitle(sprintf('Giai doan hoc truc tuyen H_\\infty (\\gamma = %.1f, Ngat PE tai %.0f s)', gamma, T_pe));

% --- HINH 2: QUY DAO HOI TU DONG BO 25 TRONG SO CUA 3 MANG NN ---
hFig(2) = figure('Name', 'Fig 2: Hoi tu 3 mang Critic - Actor - Disturbance (25 no-ron)', ...
    'Color', 'w', 'Position', [100, 80, 1020, 680]);

subplot(3, 1, 1);
plot_weights_hinf(t, W_hist, T_pe, 'Mang Critic W(t) — 20 bac 2 noi kenh (net lien) + 5 bac 4 phi tuyen (net dut dam)');

subplot(3, 1, 2);
plot_weights_hinf(t, H_hist, T_pe, 'Mang Actor H(t) — 20 bac 2 noi kenh (net lien) + 5 bac 4 phi tuyen (net dut dam)');

subplot(3, 1, 3);
plot_weights_hinf(t, D_hist, T_pe, 'Mang Disturbance D(t) — 20 bac 2 noi kenh (net lien) + 5 bac 4 phi tuyen (net dut dam)');
xlabel('Time (s)');

sgtitle(sprintf('Hoi tu dong bo 25 trong so H_\\infty (||H-W||/||W|| = %.4f%%, ||D-W||/||W|| = %.4f%%)', ...
    100*sync_HW, 100*sync_DW));

% --- HINH 3: MAT 3D HAM GIA TRI PHI TUYEN V_hat(e) VA SAI SO DU HJI r_HJI(e) ---
hFig(3) = figure('Name', 'Fig 3: Mat 3D Ham gia tri V_hat va Sai so du HJI', ...
    'Color', 'w', 'Position', [150, 80, 1060, 680]);

subplot(2, 2, 1); mesh(Grid_pos, Grid_ang, Vx_hat);
title('Ham gia tri H_\infty: V_{hat}(e_1, e_3) - Kenh X');
xlabel('e_1 (m)'); ylabel('e_3 = \theta_x (rad)'); zlabel('V_{hat}');

subplot(2, 2, 2); mesh(Grid_pos, Grid_ang, HJI_x);
title(sprintf('Sai so du HJI r_{HJI} - Kenh X (Rel = %.2f%%)', 100*rel_HJI_x));
xlabel('e_1 (m)'); ylabel('e_3 = \theta_x (rad)'); zlabel('r_{HJI}');

subplot(2, 2, 3); mesh(Grid_pos, Grid_ang, Vy_hat);
title('Ham gia tri H_\infty: V_{hat}(e_5, e_7) - Kenh Y');
xlabel('e_5 (m)'); ylabel('e_7 = \theta_y (rad)'); zlabel('V_{hat}');

subplot(2, 2, 4); mesh(Grid_pos, Grid_ang, HJI_y);
title(sprintf('Sai so du HJI r_{HJI} - Kenh Y (Rel = %.2f%%)', 100*rel_HJI_y));
xlabel('e_5 (m)'); ylabel('e_7 = \theta_y (rad)'); zlabel('r_{HJI}');

sgtitle(sprintf('Kiem chung nghiem phuong trinh HJI phi tuyen tren mien \\Omega (\\gamma = %.1f)', gamma));

% --- HINH 4: KIEM CHUNG TRUC TIEP MIEN H-INFINITY (3 KICH BAN GIO & DO LOI L2-GAIN) ---
hFig(4) = figure('Name', 'Fig 4: Kiem chung H-infinity & Do loi L2-gain', ...
    'Color', 'w', 'Position', [200, 70, 1080, 680]);

sc1 = hinf_res(1);
subplot(2, 2, 1);
plot(sc1.t, rad2deg(sc1.E(:, 3)), 'b', 'LineWidth', 1.2); hold on;
plot(sc1.t, rad2deg(sc1.E(:, 7)), 'r--', 'LineWidth', 1.2);
grid on; xlabel('Time (s)'); ylabel('Goc lac (deg)');
title(sprintf('KB 1: Gio giat Gaussian (max|\\theta_x|=%.2f^\\circ, max|\\theta_y|=%.2f^\\circ)', ...
    sc1.max_thx, sc1.max_thy));
legend('\theta_x(t)', '\theta_y(t)', 'Location', 'northeast');

sc2 = hinf_res(2);
subplot(2, 2, 2);
plot(sc2.t, rad2deg(sc2.E(:, 3)), 'b', 'LineWidth', 1.2); hold on;
plot(sc2.t, rad2deg(sc2.E(:, 7)), 'r--', 'LineWidth', 1.2);
grid on; xlabel('Time (s)'); ylabel('Goc lac (deg)');
title(sprintf('KB 2: Gio cong huong \\omega_0 = 3.132 rad/s (max|\\theta_x|=%.2f^\\circ, |\\theta_y|=%.2f^\\circ)', ...
    sc2.max_thx, sc2.max_thy));
legend('\theta_x(t)', '\theta_y(t)', 'Location', 'northeast');

sc3 = hinf_res(3);
subplot(2, 2, 3);
plot(sc3.t, rad2deg(sc3.E(:, 3)), 'b', 'LineWidth', 1.2); hold on;
plot(sc3.t, rad2deg(sc3.E(:, 7)), 'r--', 'LineWidth', 1.2);
grid on; xlabel('Time (s)'); ylabel('Goc lac (deg)');
title(sprintf('KB 3: Gio da tan so co cua so (max|\\theta_x|=%.2f^\\circ, |\\theta_y|=%.2f^\\circ)', ...
    sc3.max_thx, sc3.max_thy));
legend('\theta_x(t)', '\theta_y(t)', 'Location', 'northeast');

subplot(2, 2, 4);
cols = {'b', 'r', [0.0, 0.55, 0.25]};
for sc = 1:numel(hinf_res)
    plot(hinf_res(sc).t, hinf_res(sc).gamma_run, 'Color', cols{sc}, 'LineWidth', 1.4); hold on;
end
yline(gamma, '--k', sprintf('Nguong H_\\infty: \\gamma = %.1f', gamma), ...
    'LineWidth', 1.3, 'LabelHorizontalAlignment', 'left');
ylim([0, gamma + 1.0]);
grid on; xlabel('Time (s)'); ylabel('\gamma_{eff}(t) = ||z||_{L2} / ||d||_{L2}');
title('Bat dang thuc do loi L_2-gain: \gamma_{eff}(t) \leq \gamma');
legend(sprintf('KB 1: Gio giat (%.2f)', sc1.gamma_eff), ...
       sprintf('KB 2: Cong huong (%.2f)', sc2.gamma_eff), ...
       sprintf('KB 3: Da tan so (%.2f)', sc3.gamma_eff), ...
       'Location', 'southeast');

sgtitle('Kiem chung hieu nang chong gio & do loi L_2-gain (H_\infty, e(0)=0)');

%% 9. LUU 4 DO THI (.FIG + .PNG), BANG CSV VA DU LIEU (.MAT)
figNames = {'Fig1_Trang_Thai_Va_Luc', ...
            'Fig2_Trong_So_3_Mang_NN', ...
            'Fig3_Mat_3D_V_Va_HJI', ...
            'Fig4_Kiem_Chung_Hinf_L2Gain'};

for k = 1:numel(figNames)
    savefig(hFig(k), fullfile(resDir, [figNames{k}, '.fig']));
    exportgraphics(hFig(k), fullfile(resDir, [figNames{k}, '.png']), 'Resolution', 300);
end

T_weights = table((1:N)', basis_names, W_f, H_f, D_f, abs(H_f - W_f), abs(D_f - W_f), ...
    'VariableNames', {'STT', 'HamCoSo', 'Critic_W', 'Actor_H', 'Dist_D', 'SaiLech_HW', 'SaiLech_DW'});
writetable(T_weights, fullfile(resDir, 'bang_trong_so_nonlinear.csv'));

T_hinf = table(sc_labels', [hinf_res.gamma_eff]', repmat(gamma, numel(hinf_res), 1), ...
    [hinf_res.max_thx]', [hinf_res.max_thy]', ...
    'VariableNames', {'KichBanNhieu', 'GammaEff_L2', 'NguongGamma', 'MaxThetaX_deg', 'MaxThetaY_deg'});
writetable(T_hinf, fullfile(resDir, 'bang_kiem_chung_Hinf.csv'));

save(fullfile(resDir, 'ket_qua_day_du_nonlinear.mat'), ...
    't', 'E_hist', 'W_hist', 'H_hist', 'D_hist', 'W_f', 'H_f', 'D_f', ...
    'u_pol', 'u_app', 'd_pol', 'd_app', 'sync_HW', 'sync_DW', 'W_drift', ...
    'rms_HJI_x', 'rel_HJI_x', 'rms_HJI_y', 'rel_HJI_y', 'rms_HJI_xy', ...
    'Vx_hat', 'Vy_hat', 'Vxy_hat', 'HJI_x', 'HJI_y', 'HJI_xy', ...
    'hinf_res', 'V0_hat', 'J_nash_nl', 'rel_nash_err', 'norm_e_nash_end', ...
    'mx', 'my', 'm', 'l', 'g', 'dx', 'dy', 'Q', 'R', 'gamma', ...
    'T_pe', 'T_end', 'elapsed', 'basis_names', 'figNames', 'T_weights', 'T_hinf');

% Luu struct bo dieu khien phi tuyen H-infinity ngay trong thu muc du an
adp8_nl = struct('W_critic', W_f, 'H_actor', H_f, 'D_dist', D_f, ...
                 'basis_names', {basis_names}, 'mx', mx, 'my', my, ...
                 'm', m, 'l', l, 'g', g, 'dx', dx, 'dy', dy, ...
                 'Q', Q, 'R', R, 'gamma', gamma, ...
                 'rel_HJI_x', rel_HJI_x, 'rel_HJI_y', rel_HJI_y, ...
                 'gamma_eff_gust', hinf_res(1).gamma_eff, ...
                 'gamma_eff_resonant', hinf_res(2).gamma_eff, ...
                 'gamma_eff_multi', hinf_res(3).gamma_eff);
save(fullfile(pwd, 'adp_8state_nonlinear_model.mat'), 'adp8_nl');

logp(fidLog, '=====================================================================================\n');
logp(fidLog, 'Da luu 4 hinh (.fig + .png), log (.txt), 2 bang (.csv) va du lieu (.mat) vao:\n  %s\n', resDir);
logp(fidLog, 'Lan sau chi can bam Run file xem_ket_qua_nonlinear.m de mo lai toan bo ket qua!\n');
logp(fidLog, '=====================================================================================\n');

fclose(fidLog);

%% =========================================================================
%  CAC HAM PHU TRO CUC BO
%  =========================================================================
function logp(fid, varargin)
    fprintf(1, varargin{:});
    if fid > 0
        fprintf(fid, varargin{:});
    end
end

function [f_vec, g_mat, k_mat] = crane3d_nl_fgk(ev, mx, my, m, l, g, dx, dy)
    e2 = ev(2); e3 = ev(3); e4 = ev(4);
    e6 = ev(6); e7 = ev(7); e8 = ev(8);

    s3 = sin(e3); c3 = cos(e3);
    s7 = sin(e7); c7 = cos(e7);

    M0    = mx*my + m*mx*(s7^2) + m*my*(s3^2)*(c7^2);
    Phi_c = g*c3*c7 + l*(e4^2)*(c7^2) + l*(e8^2);

    f2 = (m*my*s3*c7*Phi_c - (my + m*s7^2)*dx*e2 + m*s3*s7*c7*dy*e6) / M0;
    f4 = (2*s7/c7)*e4*e8 ...
       + (-g*s3*(mx*my + m*mx*s7^2 + m*my*c7^2) ...
          - m*my*l*s3*c3*c7*((e4^2)*(c7^2) + e8^2) ...
          + (my + m*s7^2)*c3*dx*e2 - m*s3*c3*s7*c7*dy*e6) / (l*c7*M0);
    f6 = (m*mx*s7*Phi_c + m*s3*s7*c7*dx*e2 - (mx + m*(s3^2)*(c7^2))*dy*e6) / M0;
    f8 = (-mx*(my + m)*g*c3*s7 - mx*(my + m)*l*(e4^2)*s7*c7 ...
          + m*l*(my*s3^2 - mx)*(e8^2)*s7*c7 ...
          - (my + m)*s3*s7*dx*e2 + (mx + m*s3^2)*c7*dy*e6) / (l*M0);

    f_vec = [e2; f2; e4; f4; e6; f6; e8; f8];

    g_mat = [0, 0;
             (my + m*s7^2)/M0,                 -(m*s3*s7*c7)/M0;
             0, 0;
             -((my + m*s7^2)*c3)/(l*c7*M0),     (m*s3*c3*s7)/(l*M0);
             0, 0;
             -(m*s3*s7*c7)/M0,                  (mx + m*(s3^2)*(c7^2))/M0;
             0, 0;
             ((my + m)*s3*s7)/(l*M0),          -((mx + m*s3^2)*c7)/(l*M0)];

    k_mat = [0, 0;
             (my*(s3^2)*(c7^2))/M0,             (my*s3*s7*c7)/M0;
             0, 0;
             (mx*(my + m*s7^2)*c3)/(m*l*c7*M0), -(my*s3*c3*s7)/(l*M0);
             0, 0;
             (mx*s3*s7*c7)/M0,                  (mx*s7^2)/M0;
             0, 0;
             -(mx*(my + m)*s3*s7)/(m*l*M0),     (my*(mx + m*s3^2)*c7)/(m*l*M0)];
end

function [V_val, r_hji, q_val] = eval_hji_point(ev, W, mx, my, m, l, g, dx, dy, Q, R_inv, gamma)
% Tinh gia tri xap xi V_hat(e) = W'*phi(e) va sai so du phuong trinh HJI phi tuyen
% (van der Schaft 1992 / Vamvoudakis 2012):
%   r_HJI(e) = gradV'*f(e) + e'*Q*e - 0.25*gradV'*g*R^-1*g'*gradV + (0.25/gamma^2)*gradV'*k*k'*gradV
    [phi, dphi] = eval_basis_25(ev);
    [fv, gm, km] = crane3d_nl_fgk(ev, mx, my, m, l, g, dx, dy);
    V_val = W' * phi;
    gradV = dphi' * W;
    q_val = ev' * Q * ev;
    r_hji = gradV'*fv + q_val ...
          - 0.25*(gradV'*gm*R_inv*gm'*gradV) ...
          + (0.25/gamma^2)*(gradV'*km*km'*gradV);
end

function [tt, ee, uu, dd, gamma_run, gamma_eff] = run_l2_gain_test(H_f, mode, T_test, mx, my, m, l, g, dx, dy, Q, R, R_inv)
% Kiem chung truc tiep bat dang thuc L2-gain (van der Schaft, Eq. 49) tu trang thai e(0) = 0:
%   gamma_eff(t) = sqrt( int_0^t (e'Qe + u'Ru) dt / int_0^t ||d_ext||^2 dt ) <= gamma
    d_fun  = @(tau) external_wind_l2(tau, mode);
    ode_fn = @(tau, ev) closed_loop_hinf(tau, ev, H_f, d_fun, mx, my, m, l, g, dx, dy, R_inv);
    [tt, ee] = ode45(ode_fn, [0, T_test], zeros(8, 1), odeset('RelTol', 1e-6, 'AbsTol', 1e-8));

    n_k = numel(tt);
    uu  = zeros(2, n_k);
    dd  = zeros(2, n_k);
    z2  = zeros(n_k, 1);
    d2  = zeros(n_k, 1);
    for k = 1:n_k
        ek = ee(k, :)';
        [~, gm, ~] = crane3d_nl_fgk(ek, mx, my, m, l, g, dx, dy);
        [~, dphi]  = eval_basis_25(ek);
        uu(:, k)   = -0.5 * R_inv * (gm' * (dphi' * H_f));
        dd(:, k)   = d_fun(tt(k));
        z2(k)      = ek'*Q*ek + uu(:, k)'*R*uu(:, k);
        d2(k)      = dd(:, k)'*dd(:, k);
    end

    cum_z2    = cumtrapz(tt, z2);
    cum_d2    = cumtrapz(tt, d2);
    gamma_run = zeros(n_k, 1);
    valid     = (cum_d2 > 1e-8);
    gamma_run(valid) = sqrt(cum_z2(valid) ./ cum_d2(valid));
    gamma_eff = sqrt(cum_z2(end) / cum_d2(end));
end

function [V0_hat, J_nash, rel_err, norm_end] = run_nash_consistency_test(W_f, H_f, D_f, e0, T_test, mx, my, m, l, g, dx, dy, Q, R, R_inv, gamma)
% Kiem chung nhat quan diem yen ngua Nash: so sanh gia tri Critic du bao V_hat(e0)
% voi chi phi tich phan phi tuyen thuc te J_NL(e0, u*, d*) = int (e'Qe + u*'Ru* - gamma^2*d*'d*) dt
    ode_fn = @(~, ev) closed_loop_nash(ev, H_f, D_f, mx, my, m, l, g, dx, dy, R_inv, gamma);
    [tt, ee] = ode45(ode_fn, [0, T_test], e0, odeset('RelTol', 1e-6, 'AbsTol', 1e-8));

    rk = zeros(numel(tt), 1);
    for k = 1:numel(tt)
        ek = ee(k, :)';
        [~, gm, km] = crane3d_nl_fgk(ek, mx, my, m, l, g, dx, dy);
        [~, dphi]   = eval_basis_25(ek);
        uk = -0.5 * R_inv * (gm' * (dphi' * H_f));
        dk = (0.5 / gamma^2) * (km' * (dphi' * D_f));
        rk(k) = ek'*Q*ek + uk'*R*uk - gamma^2*(dk'*dk);
    end
    [phi0, ~] = eval_basis_25(e0);
    V0_hat    = W_f' * phi0;
    J_nash    = trapz(tt, rk);
    rel_err   = abs(V0_hat - J_nash) / abs(J_nash);
    norm_end  = norm(ee(end, :));
end

function de = closed_loop_hinf(tau, ev, H_f, d_fun, mx, my, m, l, g, dx, dy, R_inv)
    [fv, gm, km] = crane3d_nl_fgk(ev, mx, my, m, l, g, dx, dy);
    [~, dphi]    = eval_basis_25(ev);
    u  = -0.5 * R_inv * (gm' * (dphi' * H_f));
    d  = d_fun(tau);
    de = fv + gm*u + km*d;
end

function de = closed_loop_nash(ev, H_f, D_f, mx, my, m, l, g, dx, dy, R_inv, gamma)
    [fv, gm, km] = crane3d_nl_fgk(ev, mx, my, m, l, g, dx, dy);
    [~, dphi]    = eval_basis_25(ev);
    u  = -0.5 * R_inv * (gm' * (dphi' * H_f));
    d  = (0.5 / gamma^2) * (km' * (dphi' * D_f));
    de = fv + gm*u + km*d;
end

function d = external_wind_l2(tau, mode)
    switch mode
        case 'gust'
            dx_w = 1.5 * exp(-0.5*((tau - 3.0)/0.8)^2) - 0.9 * exp(-0.5*((tau - 10.0)/1.0)^2);
            dy_w = -1.2 * exp(-0.5*((tau - 4.5)/0.9)^2) + 1.0 * exp(-0.5*((tau - 12.0)/0.8)^2);
            d = [dx_w; dy_w];
        case 'resonant'
            w0  = sqrt(9.81);
            env = exp(-0.25*tau) * (tau <= 15);
            d   = [1.2 * env * sin(w0*tau); 1.2 * env * cos(w0*tau)];
        case 'multi'
            env = exp(-0.20*max(tau - 2.0, 0)) * (tau >= 1.0 && tau <= 16.0);
            d   = [0.8 * env * (sin(1.5*tau) + 0.6*cos(3.1*tau));
                   0.8 * env * (cos(1.8*tau) - 0.5*sin(2.9*tau))];
    end
end

function [idx_i, idx_j, names] = get_basis_25()
    idx_i = zeros(20, 1); idx_j = zeros(20, 1); names = cell(25, 1);
    cnt = 0;
    for blk = [0, 4]
        for i = 1:4
            for j = i:4
                cnt = cnt + 1;
                idx_i(cnt) = blk + i;
                idx_j(cnt) = blk + j;
                if i == j
                    names{cnt} = sprintf('e%d^2', idx_i(cnt));
                else
                    names{cnt} = sprintf('e%d*e%d', idx_i(cnt), idx_j(cnt));
                end
            end
        end
    end
    names(21:25) = {'e1^4'; 'e3^4'; 'e5^4'; 'e7^4'; 'e3^2*e7^2'};
end

function W = P_to_W20(P, idx_i, idx_j)
    W = zeros(20, 1);
    for k = 1:20
        if idx_i(k) == idx_j(k)
            W(k) = P(idx_i(k), idx_j(k));
        else
            W(k) = 2 * P(idx_i(k), idx_j(k));
        end
    end
end

function [phi, dphi] = eval_basis_25(e)
    e1=e(1); e2=e(2); e3=e(3); e4=e(4);
    e5=e(5); e6=e(6); e7=e(7); e8=e(8);

    phi = [e1^2; e1*e2; e1*e3; e1*e4; e2^2; e2*e3; e2*e4; e3^2; e3*e4; e4^2;
           e5^2; e5*e6; e5*e7; e5*e8; e6^2; e6*e7; e6*e8; e7^2; e7*e8; e8^2;
           e1^4; e3^4; e5^4; e7^4; (e3^2)*(e7^2)];

    dphi_x = [2*e1, 0,    0,    0;
              e2,   e1,   0,    0;
              e3,   0,    e1,   0;
              e4,   0,    0,    e1;
              0,    2*e2, 0,    0;
              0,    e3,   e2,   0;
              0,    e4,   0,    e2;
              0,    0,    2*e3, 0;
              0,    0,    e4,   e3;
              0,    0,    0,    2*e4];

    dphi_y = [2*e5, 0,    0,    0;
              e6,   e5,   0,    0;
              e7,   0,    e5,   0;
              e8,   0,    0,    e5;
              0,    2*e6, 0,    0;
              0,    e7,   e6,   0;
              0,    e8,   0,    e6;
              0,    0,    2*e7, 0;
              0,    0,    e8,   e7;
              0,    0,    0,    2*e8];

    dphi_nl = [4*e1^3, 0, 0,           0, 0,      0, 0,           0;
               0,      0, 4*e3^3,      0, 0,      0, 0,           0;
               0,      0, 0,           0, 4*e5^3, 0, 0,           0;
               0,      0, 0,           0, 0,      0, 4*e7^3,      0;
               0,      0, 2*e3*(e7^2), 0, 0,      0, 2*(e3^2)*e7, 0];

    dphi = [dphi_x, zeros(10, 4);
            zeros(10, 4), dphi_y;
            dphi_nl];
end

function plot_weights_hinf(t, Hist, T_pe, title_str)
    plot(t, Hist(:, 1:20), 'LineWidth', 0.95); hold on;
    plot(t, Hist(:, 21:25), '--', 'LineWidth', 1.35);
    xline(T_pe, ':k', 'LineWidth', 0.9);
    grid on;
    ylabel('Trong so');
    title(title_str);
end
