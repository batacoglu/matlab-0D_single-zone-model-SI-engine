%% batacogluV2.m

clc; clear; close all;

%% Engine Parameters

Bore = 75.0e-3; % Bore [m]
Stroke = 84.7e-3; % Stroke [m]
RodLength = 140.85e-3; % Connecting Rod Length [m]
CrankRadius = Stroke/2; % Crank Radius [m]
CompRatio = 10.5; % Compression Ratio
NoCylinder = 4; % Number of Cylinders

RPM = 3000; % Engine Speed [rpm]
Omega = 2*pi*RPM/60; % [rad/s]

HeatRatio = 1.35; % Specific Heat Ratio
GasR = 287; % Gas Constant [J/(kg*K)]

%% Derived Geometric & Volume Parameters

AreaPiston = pi/4 * Bore^2; % Piston Area [m^2]
VolumeDisplacement = AreaPiston .* Stroke; % Displacement Volume per Cylinder [m^3]
VolumeClearance = VolumeDisplacement / (CompRatio - 1); % Clearance Volume per Cylinder [m^3]

%% Crank‐Angle Grid (0 → 720 deg)

ThetaRad = linspace(0, 4*pi, 1441);  % rad
ThetaDeg = rad2deg(ThetaRad); % deg

%% 1) Instantaneous Volume from Piston Displacement

% Piston Displacement from TDC [m]
LengthDisplacement = CrankRadius*(1 - cos(ThetaRad)) ...
  + RodLength - sqrt(RodLength^2 - (CrankRadius*sin(ThetaRad)).^2);

% Instantaneous Cylinder Volume [m^3]
VolumeInstant = VolumeClearance + AreaPiston.*LengthDisplacement;

%% 2) Piston Kinematics

% Analytical Derivative ds/dtheta
dS_dTheta = CrankRadius*sin(ThetaRad) ...
    + (CrankRadius^2 * sin(ThetaRad).*cos(ThetaRad)) ...
      ./ sqrt(RodLength^2 - (CrankRadius*sin(ThetaRad)).^2);

% Piston Velocity [m/s]
VelocityPiston = dS_dTheta * Omega;

%% Checks #1

MeanPistonVelocity = 2*Stroke*RPM/60; % Mean Piston Speed [m/s]
PeakPistonSpeed = max(abs(VelocityPiston)); % Peak Piston Speed [m/s]
fprintf('Vd = %.1f cm^3, Vc = %.1f cm^3\n', VolumeDisplacement*1e6, VolumeClearance*1e6);
fprintf('Mean piston speed = %.2f m/s, Peak = %.2f m/s\n', MeanPistonVelocity, PeakPistonSpeed);

%% 3) Plot Instantaneous Volume

figure('Name','Cylinder Volume vs Crank Angle','NumberTitle','off');
plot(ThetaDeg, VolumeInstant*1e6, 'LineWidth', 1.5);
xlabel('Crank Angle \theta [deg]');
ylabel('Volume V(\theta) [cm^3]');
title('Instantaneous Cylinder Volume (0–720°)');
grid on; xlim([0 720]); xticks(0:60:720);

%% 4) Plot Piston Velocity

figure('Name','Piston Velocity vs Crank Angle','NumberTitle','off');
plot(ThetaDeg, VelocityPiston, 'LineWidth', 1.5);
xlabel('Crank Angle \theta [deg]');
ylabel('Velocity v_p(\theta) [m/s]');
title(sprintf('Piston Velocity at %d rpm', RPM));
grid on; xlim([0 720]); xticks(0:60:720);

%% 5) Trapped Mass for Energy Balance & Initial P–T

AngleToIVC = 20; % Ranges between 33:7 deg before TDC [deg]
AngleIVC = deg2rad(180 + AngleToIVC); % [rad]

AngletoEVO = 40; % [deg]
AngleEVO = deg2rad(540 - AngletoEVO); % [rad]

PressureIntake = 1e5; % Intake Pressure [Pa]
TemperatureIntake = 300; % Intake Temperature [K]

% Volume at IVC
VolumeIVC = interp1(ThetaRad, VolumeInstant, AngleIVC);

% Trapped Mass per Cylinder [kg]
MassPerCylinder = PressureIntake * VolumeIVC / (GasR * TemperatureIntake);

fprintf('IVC @ %d°: V = %.1f cm^3, m_trapped = %.3f g\n', ...
        rad2deg(AngleIVC), VolumeIVC*1e6, MassPerCylinder*1e3);
fprintf('EVO @ %.0f°:', rad2deg(AngleEVO));

%% 6) Wiebe Heat Release Submodel

LHV = 44e6; % [J/kg]
AFR_St = 14.7; % Stoichiometric Air-Fuel Ratio
MassFuel = MassPerCylinder / AFR_St; % Fuel Mass [kg]
Qin = MassFuel * LHV; % Total Energy [J]

CombustionStartDeg = 350; % Start of Combustion [deg]
CombustionDurationDeg = 40; % Combustion Duration [deg]
WiebeA = 5; % Shape Parameter A
WiebeM = 2; % Shape Parameter M

Phi = (ThetaDeg - CombustionStartDeg) ./ CombustionDurationDeg;

% Mass Fraction Burned
Xb = zeros(size(Phi)); % Xb

BurnIdx = (Phi >= 0) & (Phi <= 1);

% Normalized Wiebe
Xb(BurnIdx) = (1 - exp(-WiebeA * Phi(BurnIdx).^(WiebeM + 1))) ...
               ./ (1 - exp(-WiebeA));

Xb(Phi > 1) = 1;

dXb_dTheta = gradient(Xb, ThetaRad);
dXb_dTheta(~BurnIdx) = 0;

Qdot_Theta = Qin .* dXb_dTheta;  % [J/rad]

%% 7) Plotting Wiebe Submodels

figure('Name','Mass Fraction Burned','NumberTitle','off');
plot(ThetaDeg, Xb, 'LineWidth', 1.5);
xlabel('Crank Angle \theta [deg]'); ylabel('X_b');
title('Wiebe: Mass Fraction Burned');
grid on; xlim([CombustionStartDeg-10, CombustionStartDeg+CombustionDurationDeg+10]);

figure('Name','Heat-Release Rate','NumberTitle','off');
plot(ThetaDeg, Qdot_Theta, 'LineWidth', 1.5);
xlabel('Crank Angle \theta [deg]'); ylabel('Qdot [J/rad]');
title('Wiebe: Heat-Release Rate');
grid on; xlim([CombustionStartDeg-10, CombustionStartDeg+CombustionDurationDeg+10]);

%% 8) Energy Integration (T,P)

Cv = GasR / (HeatRatio - 1);
TemperatureWall = 500;

Temperature = NaN(size(ThetaRad));
Pressure = NaN(size(ThetaRad));

[~, IndexIVC] = min(abs(ThetaRad - AngleIVC));
Temperature(IndexIVC) = TemperatureIntake;
Pressure(IndexIVC) = PressureIntake;

[~, IndexEVO] = min(abs(ThetaRad - AngleEVO));

dV_dTheta = gradient(VolumeInstant, ThetaRad);

WoschniCoefficient = 130;  % Woschni Coefficient
HeightClearance = VolumeClearance / AreaPiston;

Bore_mm = Bore * 1e3;

for i = IndexIVC : numel(ThetaRad) - 1
    Qin_dot = Qdot_Theta(i);
    Wdot = Pressure(i) * dV_dTheta(i);
    GasVelocity = abs(VelocityPiston(i)) + 2;

    % Must use mm for Bore, and MPa for Pressure
    WoschniFactor = WoschniCoefficient * Bore_mm^(-0.2) * (Pressure(i)/1e6)^0.8 ...
        * (Temperature(i)/300)^(-0.53) * GasVelocity^0.8;

    CurrentDisplacement = LengthDisplacement(i);
    AreaLateral = pi * Bore * (HeightClearance + CurrentDisplacement);
    AreaTotal = AreaPiston + AreaLateral;
    Qloss_dot = WoschniFactor*AreaTotal*(Temperature(i) - TemperatureWall) / Omega;
    
    dT_dTheta = (Qin_dot - Wdot - Qloss_dot) / (MassPerCylinder * Cv);
    Delta_Theta = ThetaRad(i+1) - ThetaRad(i);

    Temperature(i+1) = Temperature(i) + dT_dTheta * Delta_Theta;
    Pressure(i+1) = MassPerCylinder * GasR * Temperature(i+1) / VolumeInstant(i+1);
end

%% 9) Plot Temperature and Pressure

figure('Name','In-Cylinder Temperature','NumberTitle','off');
plot(ThetaDeg(IndexIVC:IndexEVO), Temperature(IndexIVC:IndexEVO), 'LineWidth', 1.5);
xlabel('Crank Angle \theta [deg]'); ylabel('Temperature [K]');
title('In-Cylinder Temperature vs \theta');
grid on; xlim([180 540]); xticks(180:30:540);

figure('Name','In-Cylinder Pressure','NumberTitle','off');
plot(ThetaDeg(IndexIVC:IndexEVO), Pressure(IndexIVC:IndexEVO)/1e5, 'LineWidth', 1.5);
xlabel('Crank Angle \theta [deg]'); ylabel('Pressure [bar]');
title('In-Cylinder Pressure vs \theta');
grid on; xlim([180 540]); xticks(180:30:540);

%% 10) Normalized P-V Diagram (Semi-Log)

IVC_Deg = rad2deg(AngleIVC);
EVO_Deg = rad2deg(AngleEVO);

figure('Name','Normalized P-V Diagram','NumberTitle','off');
semilogy(VolumeInstant(IndexIVC:IndexEVO)/VolumeClearance, ...
    Pressure(IndexIVC:IndexEVO)/1e5, 'LineWidth', 1.5);
xlabel('V/V_c'); ylabel('P [bar]');
title('Normalized P-V Diagram (Semi-Log)');
grid on; xlim([0 13]);

%% 11) Indicated Performance Metrics

VolumeCycle = VolumeInstant(IndexIVC:IndexEVO);
PressureCycle = Pressure(IndexIVC:IndexEVO);
WorkIndicated = trapz(VolumeCycle, PressureCycle); % J per Cycle
IMEP = WorkIndicated / VolumeDisplacement; % Pa
PowerIndicated = WorkIndicated * (RPM/60); % W per Cycle
ThermalEfficiencyIndicated  = WorkIndicated / Qin;  % thermal efficiency

fprintf('\nIndicated work per cyl = %.1f J\n', WorkIndicated);
fprintf('IMEP = %.2f bar\n', IMEP/1e5);
fprintf('Indicated power per cyl = %.2f kW\n', PowerIndicated/1e3);
fprintf('Thermal efficiency = %.1f %%\n', ThermalEfficiencyIndicated*100);

A = 0.7; % bar
B = 1.5e-4; % bar/rpm
C = 2e-8; % bar/(rpm)^2
D = 0.006; % Unitless

% I LEFT AT HERE
% NEED TO IMPLEMENT DYNAMIC IMEP
% FOR BRAKE POWER / RPM PLOT

[PressureMax, IndexMax] = max(PressureCycle);
PressureMaxBar = PressureMax/1e5;

% Chenn-Flynn Friction Correlation Model
FMEP = A + B*RPM + C*RPM^2 + D*PressureMaxBar; % [bar]
BMEP = (IMEP/1e5) - FMEP; % [bar]
TorqueBrake = BMEP * 1e5 * VolumeDisplacement / (2*pi); % [N·m]
PowerBrake = TorqueBrake * Omega / 1e3;  % [kW]

fprintf('\nFriction MEP = %.2f bar\n', FMEP);
fprintf('Brake MEP = %.2f bar\n', BMEP);
fprintf('Brake Torque = %.1f N·m\n', TorqueBrake);
fprintf('Brake Power = %.1f kW\n', PowerBrake);

%% 12) Brake Power vs Engine Speed (1,000:6,000 RPM)

RPM_Array = 1000:500:6000; % RPM
PowerBrakeArray = zeros(size(RPM_Array));

for k = 1:numel(RPM_Array)
    K_RPM = RPM_Array(k);
    % friction MEP at this speed
    K_FMEP = A + B*K_RPM + C*K_RPM^2; % [bar]
    % brake MEP (using constant IMEP from earlier)
    K_BMEP = (IMEP/1e5) - K_FMEP; % [bar]
    % torque and power
    K_TemperatureBrake = K_BMEP * 1e5 * VolumeDisplacement / (2*pi); % [N·m]
    PowerBrakeArray(k) = K_TemperatureBrake * 2*pi*K_RPM/60 / 1e3; % [kW]
end

% plot
figure('Name','Brake Power vs Engine Speed','NumberTitle','off');
plot(RPM_Array, PowerBrakeArray, '-o', 'LineWidth',1.5);
xlabel('Engine Speed [rpm]');
ylabel('Brake Power [kW]');
title('Brake Power vs Engine Speed');
grid on;