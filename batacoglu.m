%% batacoglu_final.m
clear; clc; close all;

%% Engine & kinematic parameters
B      = 75.0e-3;       % bore [m]
S      = 84.7e-3;       % stroke [m]
L      = 140.85e-3;     % rod length [m]
r      = S/2;           % crank radius [m]
CR     = 10.5;          % compression ratio
Ncyl   = 4;             % number of cylinders

N_rpm  = 3000;          % engine speed [rpm]
omega  = 2*pi*N_rpm/60; % [rad/s]

gamma  = 1.35;          % specific heat ratio
Rgas   = 287;           % gas constant [J/(kg*K)]

%% Derived geometric & volume parameters
Ap     = pi/4 * B^2;          % piston area [m^2]
Vd     = Ap * S;              % displacement volume per cyl [m^3]
Vc     = Vd / (CR - 1);       % clearance volume per cyl [m^3]

%% Crank‐angle grid (0 → 720 deg)
theta  = linspace(0, 4*pi, 1441);  % rad
deg_th = rad2deg(theta);           % deg

%% 1) Instantaneous volume from piston displacement
% piston displacement from TDC [m]
s = r*(1 - cos(theta)) ...
  + L - sqrt(L^2 - (r*sin(theta)).^2);

% cylinder volume vs theta [m^3]
V_theta = Vc + Ap * s;

%% 2) Piston kinematics
% 2a) Analytical derivative ds/dtheta
ds_dtheta = r*sin(theta) ...
    + (r^2 * sin(theta).*cos(theta)) ...
      ./ sqrt(L^2 - (r*sin(theta)).^2);

% 2b) Piston velocity [m/s]
v_piston = ds_dtheta * omega;

%% 3) Sanity checks
Up_mean = 2 * S * N_rpm / 60;    % mean piston speed [m/s]
Up_peak = max(abs(v_piston));    % peak piston speed [m/s]
fprintf('Vd = %.1f cm^3, Vc = %.1f cm^3\n', Vd*1e6, Vc*1e6);
fprintf('Mean piston speed = %.2f m/s, Peak = %.2f m/s\n', Up_mean, Up_peak);

%% 4) Plot instantaneous volume
figure('Name','Cylinder Volume vs Crank Angle','NumberTitle','off');
plot(deg_th, V_theta*1e6, 'LineWidth',1.5);
xlabel('Crank Angle \theta [deg]');
ylabel('Volume V(\theta) [cm^3]');
title('Instantaneous Cylinder Volume (0–720°)');
grid on; xlim([0 720]); xticks(0:60:720);

%% 5) Plot piston velocity
figure('Name','Piston Velocity vs Crank Angle','NumberTitle','off');
plot(deg_th, v_piston, 'LineWidth',1.5);
xlabel('Crank Angle \theta [deg]');
ylabel('Velocity v_p(\theta) [m/s]');
title(sprintf('Piston Velocity at %d rpm', N_rpm));
grid on; xlim([0 720]); xticks(0:60:720);

%% 6) Trapped mass & initial P-T
AngleToIVC_deg = 20;              % IVC timing, deg ABDC (compression side) [deg]
AngleIVC_deg   = 180 + AngleToIVC_deg;      % IVC crank angle [deg]

AngleToEVO_deg = 40;              % EVO timing, deg BBDC (expansion side) [deg]
AngleEVO_deg   = 540 - AngleToEVO_deg;      % EVO crank angle [deg]

P0     = 1e5;     % intake pressure [Pa]
T0     = 300;     % intake temperature [K]

% volume at IVC
V_IVC = interp1(deg_th, V_theta, AngleIVC_deg);

% trapped mass per cylinder [kg]
m_cyl = P0 * V_IVC / (Rgas * T0);

fprintf('IVC @ %.0f°: V = %.1f cm^3, m_trapped = %.3f g\n', ...
        AngleIVC_deg, V_IVC*1e6, m_cyl*1e3);
fprintf('EVO @ %.0f°\n', AngleEVO_deg);

%% 7) Wiebe heat-release submodel
LHV      = 44e6;             % [J/kg]
AFR_st   = 14.7;             % stoichiometric AFR
m_fuel   = m_cyl / AFR_st;   % fuel mass [kg]
Q_in     = m_fuel * LHV;     % total energy [J]

theta_ig  = 350;             % start of combustion [deg]
theta_dur = 40;              % duration [deg]
a_wiebe   = 5;               % shape param a
m_wiebe   = 2;               % shape param m

phi = (deg_th - theta_ig) / theta_dur;

% mass fraction burned (normalized so Xb -> 1 exactly at end of burn)
Xb = zeros(size(phi));
in_burn = (phi >= 0) & (phi <= 1);
Xb(in_burn) = (1 - exp(-a_wiebe * phi(in_burn).^(m_wiebe+1))) ...
               / (1 - exp(-a_wiebe));
Xb(phi > 1) = 1;

dXb_dtheta = gradient(Xb, theta);
dXb_dtheta(~in_burn) = 0;

Qdot_theta = Q_in * dXb_dtheta;  % [J/rad]

%% 8) Plot Wiebe submodels
figure('Name','Mass Fraction Burned','NumberTitle','off');
plot(deg_th, Xb, 'LineWidth',1.5);
xlabel('Crank Angle \theta [deg]'); ylabel('X_b');
title('Wiebe: Mass Fraction Burned');
grid on; xlim([theta_ig-20, theta_ig+theta_dur+20]);

figure('Name','Heat-Release Rate','NumberTitle','off');
plot(deg_th, Qdot_theta, 'LineWidth',1.5);
xlabel('Crank Angle \theta [deg]'); ylabel('Qdot [J/rad]');
title('Wiebe: Heat-Release Rate');
grid on; xlim([theta_ig-20, theta_ig+theta_dur+20]);

%% 9) Energy integration (T,P)
cv     = Rgas/(gamma-1);
T_wall = 400;

T = NaN(size(theta));
P = NaN(size(theta));

[~, idx_IVC] = min(abs(deg_th - AngleIVC_deg));
[~, idx_EVO] = min(abs(deg_th - AngleEVO_deg));

T(idx_IVC) = T0;
P(idx_IVC) = P0;

dVdtheta = gradient(V_theta, theta);

Cw = 130;  % Woschni coefficient
Hc = Vc / Ap;

for i = idx_IVC : idx_EVO-1
    Qin_dot   = Qdot_theta(i);
    Wdot      = P(i) * dVdtheta(i);
    Up        = abs(v_piston(i)) + 2;
    h         = Cw * B^(-0.2) * (P(i)/1e5)^0.8 * (T(i)/300)^(-0.53) * Up^0.8;
    s_i       = s(i);
    A_lat     = pi * B * (Hc + s_i);
    A_tot     = Ap + A_lat;
    Qloss_dot = h * A_tot * (T(i) - T_wall) / omega;
    
    dT_dtheta   = (Qin_dot - Wdot - Qloss_dot) / (m_cyl * cv);
    delta_theta = theta(i+1) - theta(i);
    T(i+1)      = T(i) + dT_dtheta * delta_theta;
    
    P(i+1)      = m_cyl * Rgas * T(i+1) / V_theta(i+1);
end

%% 10) Plot T and P
figure('Name','In-Cylinder Temperature','NumberTitle','off');
plot(deg_th(idx_IVC:idx_EVO), T(idx_IVC:idx_EVO), 'LineWidth',1.5);
xlabel('Crank Angle \theta [deg]'); ylabel('T [K]');
title('In-Cylinder Temperature vs \theta');
grid on; xlim([AngleIVC_deg AngleEVO_deg]);

figure('Name','In-Cylinder Pressure','NumberTitle','off');
plot(deg_th(idx_IVC:idx_EVO), P(idx_IVC:idx_EVO)/1e5, 'LineWidth',1.5);
xlabel('Crank Angle \theta [deg]'); ylabel('P [bar]');
title('In-Cylinder Pressure vs \theta');
grid on; xlim([AngleIVC_deg AngleEVO_deg]);

%% 11) Normalized P-V diagram
figure('Name','Normalized P-V Diagram','NumberTitle','off');
semilogy(V_theta(idx_IVC:idx_EVO)/Vc, P(idx_IVC:idx_EVO)/1e5, 'LineWidth',1.5);
xlabel('V/V_c'); ylabel('P [bar]');
title('Normalized P-V Diagram (log-log)');
grid on;

%% 12) Indicated performance metrics
V_cycle = V_theta(idx_IVC:idx_EVO);
P_cycle = P(idx_IVC:idx_EVO);
W_i     = trapz(V_cycle, P_cycle);    % J per cycle
IMEP    = W_i / Vd;                   % Pa
P_ind   = W_i * (N_rpm/60) / 2;       % W per cyl (4-stroke: 1 power event / 2 rev)
eta_th  = W_i / Q_in;                 % thermal efficiency

fprintf('\nIndicated work per cyl = %.1f J\n', W_i);
fprintf('IMEP = %.2f bar\n', IMEP/1e5);
fprintf('Indicated power per cyl = %.2f kW\n', P_ind/1e3);
fprintf('Thermal efficiency = %.1f %%\n', eta_th*100);

A      = 1.5;    % bar
b_fmep = 1e-4;   % bar/rpm
C      = 0;      % bar/(rpm)^2

FMEP = A + b_fmep*N_rpm + C*N_rpm^2;   % [bar]
BMEP = (IMEP/1e5) - FMEP;              % bar
Tb   = BMEP * 1e5 * Vd / (4*pi);       % [N·m] (4-stroke divisor)
Pb   = Tb * 2*pi*N_rpm/60 / 1e3;       % [kW]

fprintf('\nFriction MEP = %.2f bar\n', FMEP);
fprintf('Brake MEP    = %.2f bar\n', BMEP);
fprintf('Brake Torque = %.1f N·m\n', Tb);
fprintf('Brake Power  = %.1f kW\n', Pb);

%% 13) Brake Power vs Engine Speed (1000-6000 rpm)
N_list  = 1000:500:6000;        % rpm
Pb_list = zeros(size(N_list));

for k = 1:numel(N_list)
    N_rpm_k    = N_list(k);
    FMEP_k     = A + b_fmep*N_rpm_k + C*N_rpm_k^2;    % [bar]
    BMEP_k     = (IMEP/1e5) - FMEP_k;                 % [bar]
    Tb_k       = BMEP_k * 1e5 * Vd / (4*pi);          % [N·m]
    Pb_list(k) = Tb_k * 2*pi*N_rpm_k/60 / 1e3;        % [kW]
end

figure('Name','Brake Power vs Engine Speed','NumberTitle','off');
plot(N_list, Pb_list, '-o', 'LineWidth',1.5);
xlabel('Engine Speed [rpm]');
ylabel('Brake Power [kW]');
title('Brake Power vs Engine Speed');
grid on;