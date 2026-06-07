clear; close all;
tic
% Tank properties
H = 1.15;       % Tank height (meters)
D_outer = 0.5;
D_inner = 0.502;
R_outer = D_outer/2;    % Outer radius of tank wall [m]
R_inner = D_inner/2;    % Inner radius of tank wall [m]
tank_k = 45;    % tank wall Thermal conductivity [W/m-K]

R = R_inner;        % Inner radius [m] for grid point operation
N = 50;        % Number of vertical sections
dh = H / N;    % Height step size
h = linspace(0, H, N); % Vertical positions
t1 = 0.02; t2 = 0.08; t0 = 0.02;
di = 0.56515; d1 = di + 2*t1; d2 = d1 + 2*t2; do = d2 + 2*t0;

% Initial temperature distribution (stratified)
% T_hot = 60;     % Top temperature (°C)
T_cold = 20;    % Bottom temperature (°C)
h_m = H/2;     % Thermocline position (m)
% k = 10;         % Stratification steepness

% T = T_cold*ones(1, N);
Tref = 20.1389;             % Reference ambient temp
% Temperature gradient
T_low = 34.167;     % 34°C in Kelvin
T_high1 = 51.3333;    % 51°C in Kelvin
T_high2 = 51.1667;    % 52°C in Kelvin
boundaryPoint = 0.2; 
j_boundary = round(boundaryPoint / dh);  % Index separating the 0.2 m height
T = zeros(1, N);
T(:, 1:j_boundary) = T_low;      % 0 to 0.2 m → 33°C
for j = j_boundary+1:N
    z = (j - (j_boundary+1)) * dh;            % axial position
    T(:,j) = T_high2 + (T_high1 - T_high2) * (z / (H - boundaryPoint));  % linear interpolation in height; % 0.21 m and up → 51
end

%% Water and Air Properties (constant)
lamda = 5;
alpha = 0.143e-6*lamda; % Effective Thermal diffusivity [m^2/s]
rho = 997;            % Density [kg/m^3]
cp = 4182;            % Specific heat [J/kg.K]
k = alpha * rho * cp; % Thermal conductivity [W/m.K]
beta = 0.00021;       % Thermal expansion [1/K]
g = 9.81;             % Gravity [m/s^2]
v1 = 1.0035e-06; v2 = 15.353e-06; % Kinematic Viscosity [m^2/s]
Pr1 = 7.0092; Pr2 = 0.7335; % Prandtl number
kin = 0.598; kout = 0.0455; % Thermal conductivity [W/m-K]
Tamb = 20.32;

%% Assign the geometry radii and thermal conductivities
ri = R_inner;  ro = R_outer; % insulation layer radius and outer radius [m]
ki = tank_k; ko = tank_k; % Thermal conductivities (Tank and Jacket) [W/m-K] 

%% To compute the heat transfer coefficients
Ts = (mean(mean(T)) + Tref)/2; Tf1 = (mean(mean(T)) + Ts)/2 + 273.15; Tf2 = (Tref + Ts)/2 + 273.15;
Betavalue1 = ThermalCoeff(Tf1);
Betavalue2 = 1/Tf2;
Gr1 = g*Betavalue1*(mean(mean(T)) - Ts)*H^3/v1^2;
Gr2 = g*Betavalue2*(Ts - Tref)*dh^3/v2^2;
Ra1 = Gr1 * Pr1; Ra2 = Gr2 * Pr2;
Nu1 = (0.825 + 0.387*Ra1^(1/6)/(1+(0.492/Pr1)^(9/16))^(8/27))^2;
Nu2 = (0.825 + 0.387*Ra2^(1/6)/(1+(0.492/Pr2)^(9/16))^(8/27))^2;
hi = Nu1*kin/H; ho = Nu2*kout/dh;

% Overall Heat transfer coefficient
UAs = 1/(1/(2*pi*hi*ri*dh) + log(ro/ri)/(2*pi*ko*dh) + 1/(2*pi*ho*ro*dh)); 
% Outer cross-section area and volume
Aconv = pi*D_outer^2/4;
Vi = Aconv*dh;

% A = pi*di^2/4;
% Vi = A*dh;

%% Simulation Settings
% Predefine heater zones
qgen = zeros(1,N);
Heater_length = 0.4;
Heater_width = 0.03;
% Bottom heater ~ 0.3m from bottom
heater_bot_pos = 0.3;
j_bot = round(heater_bot_pos / dh);
% Top heater ~ 0.9m from bottom
heater_top_pos = 0.9;
j_top = round(heater_top_pos / dh);
% Bottom thermistor ~ 0.35m from bottom
thermistor_bot_pos = 0.5;
thermistor_bot = round(thermistor_bot_pos / dh);
% Top heater ~ 1.01m from bottom
thermistor_top_pos = 1.00;
thermistor_top = round(thermistor_top_pos / dh);
% length and width position of the heating element
len = round(Heater_length / dh);
heater_rad = round(Heater_width / dh);
q_heater = 6000; % Power per heater [W]
volume_heated = (Heater_length*Heater_width*dh*pi*2);
q_vol = q_heater / (volume_heated); % Volumetric heat rate

% External heat source (solar coil or electric heater)
Q = 6000;        % Power input (W)
heating_zone = (h >= 0.3 & h <= 0.8); % Heating in the bottom-mid zone
V_heated = sum(heating_zone) * dh * H/N; % Heated volume fraction

%% Control thresholds
% Upper Controller variables
T_upper_setPoint = 63; % 63°C
hysteresis = 1; % 1°C
T_upper_setPoint_Offset = T_upper_setPoint - hysteresis;
T_upper_differential = 6; % 6°C
% Lower controller variables
T_lower_setPoint = 60; % 60°C
T_lower_setPoint_Offset = T_lower_setPoint - hysteresis;
T_lower_differential = 9; % 7°C
% Control switch default
heater_top_on = false;
heater_bot_on = false;

% Thermal mixing properties (with baffles)
% alpha = 1.43161186e-4 * ones(1, N); % Default thermal diffusivity

% Simulation time settings
dt = 2;           % Time step (seconds)
t_end = 7200;       % Total simulation time
steps = t_end / dt;
% Define operational periods (in seconds or hours)
soak_start = 0; % Start soak after 0 sec.
soak_duration = 7200; % Soak for 2 hours

Tinlet = 20.32; % inlet temperature from supply
T_new = T;

w = zeros(N, 1); % Axial velocity

vdot = 3.0; % volumetric flow rate in gallon per minute
vdotconv = vdot * 6.309e-05; % convert to m3/sec
mdot_in = vdotconv*rho;      % Mass flow rate in kg/s 
mdot_out = mdot_in;          % inflow = outflow

% Time evolution storage
T_history = zeros(N, steps);
T_history(:,1) = T';
T_history2 = zeros(N, steps);
T_history2(:,1) = T';
% Time evolution storage
hi_history = zeros(steps, 1);
hi_history(1, 1) = hi;
ho_history = zeros(steps, 1);
ho_history(1, 1) = ho;
UAs_history = zeros(steps, 1);
UAs_history(1, 1) = UAs;


% Thermocouple sensors in three locations
sensor_heights = [1.05, 0.6, 0.15];  % in meters
sensor_z_indices = round(sensor_heights / dh);  % Convert to grid points
num_sensors = length(sensor_z_indices);
sensor_log = zeros(steps, num_sensors);            % Preallocate log matrix
for s = 1:num_sensors
    j = sensor_z_indices(s);
    % Record average temperature across radius at this height
    sensor_log(1, s) = T(1, j);
end

% Draw variables
is_drawing = false;
% Operational mode tracking
current_mode = "Normal";
operational_mode = strings(steps,1);

for t = 2:steps
      current_time = t * dt;
    
    if current_time <= (soak_start + soak_duration)
        current_mode = "Soak";
        is_drawing = false;
    else
        current_mode = "Normal";
        is_drawing = true;
    end
    operational_mode(t) = current_mode;
    % Heater control
    % Heater control temperature
    T_top_avg_UT = mean(T(:,thermistor_top )); % Upper thermistor
    T_bot_avg_LT = mean(T(:,thermistor_bot)); % Lower thermistor

     % Top and bottom heater control
     % During soak period, turn off both heaters
    if strcmp(current_mode, "Soak")
        top_heater_on = false;
        bottom_heater_on = false;
    else
         % Control logic for other periods
    end
     if is_drawing == true
        heater_top_on = false;
        heater_bot_on = false;
     end
     % Reset heat generation
    qgen(:) = 0;
    if heater_bot_on == true
        qgen(j_bot:j_bot+heater_rad) = q_vol;
    end
    if heater_top_on == true
        qgen(j_top:j_top+heater_rad) = q_vol;
    end 

    % Finite difference for heat diffusion (stratification effects)
    T_new = T;    

    if strcmp(current_mode, "Soak")
        for i = 2:N-1
        
           T_new(i) = T(i) + alpha * dt / dh^2 * (T(i+1) - 2*T(i) + T(i-1)) + ...
                dt*qgen(1,i)/(rho*cp);
        end
    else
        for j = 2:N-1
                    deltaT = T(j) - T(j-1);
                    % deltaT = T(j) - Tref;
                    w(j) = sqrt(abs(g * beta * deltaT * dh)) * sign(deltaT);
                    % if is_drawing
                    z = (j - 1) * dh;
                    if z < H
                       w(j) = max(abs(w(j)), 0.01)* sign(deltaT);  % limit vertical flow near inlet
                    end
                    % end
                    % w(i,j) = sqrt(max(0, g * beta * deltaT * dz));
        end

        for j = 2:N-1
            % Advection terms (upwind scheme)
            if w(j) >= 0
                dTdz_adv = (T(j) - T(j-1)) / dh;
            else
                dTdz_adv = (T(j+1) - T(j)) / dh;
            end
        end

         for i = 2:N-1
        
            T_new(i) = T(i) - w(i)*dTdz_adv*dt + alpha * dt / dh^2 * (T(i+1) - 2*T(i) + T(i-1)) + ...
                dt*qgen(1,i)/(rho*cp);
        end
    end
    

    % Inlet and outlet conditions
    % inlet_cells = round(0.1/dh);
    % outlet_cells = round(1.1/dh);
    % inletrad_cells = round(0.01/dh);
    % outletrad_cells = round(0.02/dh);
    % 
    % % Inlet - cold water enters at bottom and hot water leaves at the top
    % if is_drawing
    %     % Inlet water enters at the inlet cell
    %     T_new(1:inlet_cells+4) = Tinlet;
    %     % Outlet - hot water exits at the outlet cell 
    %     T_new(outlet_cells:N) = T_new(outlet_cells-1);
    % end

  
    % 
    % Heat loss due to convective heat transfer
    heat_conv = (UAs*(T - Tref)/(rho*cp*Vi)) * dt;
    T_new = T_new - heat_conv;
    
  if strcmp(current_mode, "Soak")
  k = 4*sqrt(4*alpha*t);
  for i = 2:N
    T_new(i) = T(i) + (T_new(i) - T(i)) ./ (1 + exp(-k * (h(i) - h_m)));
  end
  else
  end
                
    Ts = (mean(T_new) + Tref)/2; Tf1 = (mean(T_new) + Ts)/2 + 273.15; Tf2 = (Tref + Ts)/2 + 273.15;
    Betavalue1 = ThermalCoeff(Tf1);
    Betavalue2 = 1/Tf2;
    Gr1 = g*Betavalue1*(mean(T_new) - Ts)*dh^3/v1^2;
    Gr2 = g*Betavalue2*(Ts - Tref)*dh^3/v2^2;
    Ra1 = Gr1 * Pr1; Ra2 = Gr2 * Pr2;
    Nu1 = (0.825 + 0.387*Ra1^(1/6)/(1+(0.492/Pr1)^(9/16))^(8/27))^2;
    Nu2 = (0.825 + 0.387*Ra2^(1/6)/(1+(0.492/Pr2)^(9/16))^(8/27))^2;
    hi = Nu1*kin/H; ho = Nu2*kout/dh;

    UAs = 1/(1/(2*pi*hi*ri*dh) + log(ro/ri)/(2*pi*ko*dh) + 1/(2*pi*ho*ro*dh)); 
  
    % Update temperature profile
    hi_history(t, 1) = hi;
    ho_history(t, 1) = ho;
    UAs_history(t, 1) = UAs;
    T = T_new;
    T_history(:,t) = T';

     for s = 1:num_sensors
        j = sensor_z_indices(s);
        % Record average temperature across radius at this height
        sensor_log(t, s) = T(1, j);
     end
   
    % Plot and save video every N steps
    if mod(t,20)==0
        figure(1);  % Use the predefined figure
        imagesc(linspace(0,H,N), linspace(0,H,N), T);
        colorbar;
        hold on;

        title(["Temperature at t = ", num2str(t*dt), " s"]);
        xlabel("Height (m)"); ylabel("");
        % drawnow;
        hold off;
    end
end
toc
%% Final Visualization
figure(2);
subplot(2,1,1);
% imagesc([0 R_inner], [0 L], T);
imagesc(linspace(0,H,N), linspace(0,H,N), T);
colorbar;
title('Final Temperature Distribution');
xlabel('Axial Position (m)');
ylabel('');
zf = linspace(0,H,N); df = mean(T,1);
subplot(2,1,2);
plot(zf, df, 'b-', 'LineWidth', 2);
title('Average Temperature Profile');
xlabel('Axial Position (m)');
ylabel('Temperature (°C)');
grid on;

y = linspace(0, t_end, steps);

figure(3);
hold on;
plot(h, T_history(:,1), 'r-', 'LineWidth', 1.5); % Initial profile (t = 0s)
plot(h, T_history(:,round(t_end/dt)), 'm-',  'LineWidth', 1.5); % final profile
hold off;

xlabel('Tank Height (m)');
ylabel('Temperature (°C)');
title('Temperature Evolution in Hot water Tank');
legend('Initial Temperature Profile', 'Final Temperature Profile', 'Location','best');
grid on;


% set(gca, 'YDir', 'reverse'); % Reverse y-axis for tank representation
% subplot(3,1,1),contour(x,y,T),colormap
% title('Temperature (Steady State)'),xlabel('x'),ylabel('y'),colorbar
% subplot(3,1,2),

figure(4);
pcolor(y,h,T_history),shading interp,
title('Temperature Colormap in Stratified Hot Water Tank'),xlabel('Time (sec.)'),ylabel('Tank Height (m)'),
% Define custom colormap (bottom: blue, middle: green, top: red)
% custom_map = [0 0 1;  % Blue (bottom)
%               0 1 0;  % Green (middle)
%               1 0 0]; % Red (top)
% 
% % Interpolate to create a smooth gradient
% nColors = 256; % Number of colors in the gradient
% cmap = interp1([0 0.5 1], custom_map, linspace(0, 1, nColors));
% 
% % Apply colormap
% colormap(cmap);
% 
% % Add color bar
% colorbar;
% Define custom colormap (Blue → Green → Deep Red)
% Define custom colormap (Bottom: Blue, Middle: Green, Top: Light Red)
custom_map = [0 0 1;     % Blue (Bottom)
              0 1 0;     % Green (Middle)
              1 0.0 0.0]; % Light Red (Top)

% Increase color resolution
nColors = 156; 
x = [0 0.5 1]; % Positioning of colors
xi = linspace(0, 1, nColors); % Linear interpolation
cmap = interp1(x, custom_map, xi); % Generate smoother colormap

% Apply colormap
colormap(cmap);

% Add color bar
colorbar;
% Increase axis text (numbers) size
set(gca, 'FontSize', 8, 'FontWeight', 'bold');

% Increase colorbar text size
c = colorbar;
set(c, 'FontSize', 8, 'FontWeight', 'bold');

% Increase axis labels
xlabel('Time (sec.)', 'FontSize', 10, 'FontWeight', 'bold');
ylabel('Tank Height (m)', 'FontSize', 10, 'FontWeight', 'bold');
title('Temperature Distribution in the Tank over Time', 'FontSize', 12, 'FontWeight', 'bold');

figure(5);
hold on;
u = (1:steps)*dt;
for s = 1:num_sensors
    plot(u, sensor_log(:,s), 'DisplayName', ['TC',num2str(s), ' at z = ', num2str(sensor_heights(s)), ' m'], 'LineWidth', 1.5);
end
xlabel('Time (s)');
ylabel('Temperature (K)');
title('Sensor Temperature Readings Over Time');
legend('Location','best');
grid on;
hold off;