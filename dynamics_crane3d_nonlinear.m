function xout = dynamics_crane3d_nonlinear(t, x)
    global mx my m l g dx dy Q R R_inv gamma T_pe;

    %% 1. THAM SO THUAT TOAN HOC DONG BO H-INFINITY (THEOREM 2 - VAMVOUDAKIS 2012)
    N  = 25;
    a1 = 700;           % Toc do hoc Critic (chuong trinh toi uu hoa sai so du HJI)
    a2 = 0.010;         % Toc do hoc Actor
    a3 = 0.010;         % Toc do hoc Disturbance
    F2 = 50 * eye(N);   % Ma tran on dinh Actor (thoa dieu kien Schur D22 > 0)
    F4 = 50 * eye(N);   % Ma tran on dinh Disturbance

    %% 2. TACH 8 BIEN TRANG THAI VA 3 VECTOR TRONG SO (TONG 83 BIEN)
    ev = x(1:8);        % Sai so trang thai (8x1)
    W  = x(9:33);       % Trong so Critic NN (25x1)
    H  = x(34:58);      % Trong so Actor NN (25x1)
    D  = x(59:83);      % Trong so Disturbance NN (25x1)

    e1 = ev(1); e2 = ev(2); e3 = ev(3); e4 = ev(4);
    e5 = ev(5); e6 = ev(6); e7 = ev(7); e8 = ev(8);

    %% 3. MO HINH PHI TUYEN AFFINE TACH RIENG NHIEU UNMATCHED:
    %     e_dot = f(e) + g(e)*u + k(e)*d
    %  voi u = [Fx; Fy] (luc ray) va d = [dwx; dwy] (luc gio ngang tac dong len tai m)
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

    % Ma tran phan phoi luc dieu khien g(e) (8x2)
    g_mat = [0, 0;
             (my + m*s7^2)/M0,                 -(m*s3*s7*c7)/M0;
             0, 0;
             -((my + m*s7^2)*c3)/(l*c7*M0),     (m*s3*c3*s7)/(l*M0);
             0, 0;
             -(m*s3*s7*c7)/M0,                  (mx + m*(s3^2)*(c7^2))/M0;
             0, 0;
             ((my + m)*s3*s7)/(l*M0),          -((mx + m*s3^2)*c7)/(l*M0)];

    % Ma tran phan phoi nhieu gio unmatched k(e) (8x2) suy tu M(q)^(-1)*Jp(q)'
    k_mat = [0, 0;
             (my*(s3^2)*(c7^2))/M0,             (my*s3*s7*c7)/M0;
             0, 0;
             (mx*(my + m*s7^2)*c3)/(m*l*c7*M0), -(my*s3*c3*s7)/(l*M0);
             0, 0;
             (mx*s3*s7*c7)/M0,                  (mx*s7^2)/M0;
             0, 0;
             -(mx*(my + m)*s3*s7)/(m*l*M0),     (my*(mx + m*s3^2)*c7)/(m*l*M0)];

    %% 4. JACOBIAN CO SO 25 NO-RON dphix (25x8)
    %  Gom 20 ham bac 2 noi kenh + 5 ham bac 4 chan/ghep cheo 3D (bao toan doi xung HJI)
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

    dphix = [dphi_x, zeros(10, 4);
             zeros(10, 4), dphi_y;
             dphi_nl];

    %% 5. CHINH SACH DIEM YEN NGUA NASH: ACTOR u*(e) VA DISTURBANCE d*(e)
    %  u*(e) = -0.5 * R^-1 * g(e)' * gradV_actor,  d*(e) = (0.5/gamma^2) * k(e)' * gradV_dist
    u = -0.5 * R_inv * (g_mat' * (dphix' * H));
    d = (0.5 / gamma^2) * (k_mat' * (dphix' * D));

    %% 6. BIEN HOI QUY s = dphi(e)*e_dot VA SAI SO DU HJI (BELLMAN ERROR ec)
    %  Phuong trinh HJI: W'*s + (e'Qe + u'Ru - gamma^2*d'd) = ec -> 0
    s  = dphix * (f_vec + g_mat*u + k_mat*d);
    Y  = -(ev'*Q*ev + u'*R*u - (gamma^2)*(d'*d));
    ec = W'*s - Y;

    %% 7. LUAT CAP NHAT DONG BO 3 MANG NN (THEOREM 2 - VAMVOUDAKIS & LEWIS 2012)
    %  Critic: gradient chuan hoa Levenberg-Marquardt giam thieu 0.5*ec^2
    m_vec = s / (s'*s + 1)^2;
    mW    = m_vec' * W;

    Win = -a1 * m_vec * ec;

    %  Actor & Disturbance: bam theo Critic qua ma tran on dinh F2, F4 va so hang cheo D1, E1
    D1  = dphix * g_mat * R_inv * g_mat' * dphix';
    Hin = a2 * (F2*W - F2*H) + 0.25 * a2 * (D1 * H) * mW;

    E1  = dphix * k_mat * k_mat' * dphix';
    Din = a3 * (F4*W - F4*D) - (0.25 * a3 / gamma^2) * (E1 * D) * mW;

    %% 8. NHIEU KICH THICH PE DA TAN SO TREN CA KENH u VA d (NE CONG HUONG)
    %  Tan so cong huong he: w0 = 3.132, wny = 3.502, wnx = 3.836 rad/s
    %  Chon cac tan so nguyen to / lech nhau tranh dai [3.0, 4.1] rad/s
    if t <= T_pe
        pe_ux = 0.32 * (sin(0.43*t) + sin(0.83*t) + sin(1.31*t) + sin(1.81*t) ...
                      + sin(2.39*t) + sin(2.77*t) + sin(4.33*t) + sin(5.03*t) + sin(5.77*t));
        pe_uy = 0.46 * (sin(0.53*t) + sin(0.97*t) + sin(1.49*t) + sin(2.03*t) ...
                      + sin(2.57*t) + sin(2.89*t) + sin(4.49*t) + sin(5.23*t) + sin(6.07*t));
        pe_dx = 0.06 * (sin(0.67*t) + sin(1.63*t) + sin(2.69*t) + sin(4.63*t) + sin(5.57*t));
        pe_dy = 0.06 * (sin(0.73*t) + sin(1.73*t) + sin(2.81*t) + sin(4.79*t) + sin(5.93*t));

        u_app = u + [pe_ux; pe_uy];
        d_app = d + [pe_dx; pe_dy];
    else
        u_app = u;
        d_app = d;
    end

    %% 9. GHEP VECTOR DAO HAM 83 BIEN
    de   = f_vec + g_mat*u_app + k_mat*d_app;
    xout = [de; Win; Hin; Din];
end
