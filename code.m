% Air Conditioning Control System Simulation
clc; clear; close all;

%% System parameters
M    = 100;   % Thermal mass (kg)
C    = 1005;  % Specific heat capacity of air (J/kg·K)
kA   = 50;    % Heat transfer coefficient * Area (W/K)
X    = 0.1;   % Wall thickness (m)
m_dot= 0.1;   % Air exchange rate (kg/s)
Cp   = 1005;  % Specific heat capacity at constant pressure (J/kg·K)

%% Sensor parameters
m_sen = 0.01;  % Mass of sensor (kg)
c_sen = 400;   % Specific heat capacity of sensor (J/kg·K)
h_conv= 10;    % Convective heat transfer coefficient (W/m^2·K)
A_sen = 0.001; % Surface area of sensor (m^2)

%% Controller parameters (PID)
Kp = 100; Ki = 1; Kd = 10;

%% Temperature setpoint and ambient
T_setpoint = 22;   % °C
T_ambient  = 30;   % °C

%% Create transfer functions
s = tf('s');

% Room transfer function
room_tf = 1 / (M*C*s + m_dot*Cp + kA/X);

% Sensor transfer function
sensor_tf = 1 / ( (m_sen*c_sen)/(h_conv*A_sen)*s + 1 );

% Controller (PID)
controller = pid(Kp, Ki, Kd);

% Combine transfer functions
open_loop   = controller * room_tf * sensor_tf;
closed_loop = feedback(open_loop, 1);

%% Simulation time
t = 0:0.1:3600; % 1 hour simulation

%% Simulate system response
[y, t] = lsim(closed_loop, T_setpoint*ones(size(t)) - T_ambient, t);
y = y + T_ambient; % Add ambient temperature

%% Calculate key metrics
S = stepinfo(y, t, T_setpoint);
rise_time     = S.RiseTime;
settling_time = S.SettlingTime;
peak_time     = S.PeakTime;
overshoot     = S.Overshoot;

%% Display results
fprintf('Temperature Setpoint: %.2f °C\n', T_setpoint);
fprintf('Rise Time: %.2f s\n', rise_time);
fprintf('Settling Time: %.2f s\n', settling_time);
fprintf('Peak Time: %.2f s\n', peak_time);
fprintf('Overshoot: %.2f %%\n', overshoot);

%% Plot response
figure;
plot(t/60, y, 'b', 'LineWidth', 1.5);
hold on;
yline(T_setpoint, '--r', 'Setpoint');
title('Air Conditioning System Response');
xlabel('Time (minutes)');
ylabel('Temperature (°C)');
grid on;

%% Stability analysis using pole location
[num, den] = tfdata(closed_loop, 'v');
poles = roots(den);
is_stable = all(real(poles) < 0);

fprintf('Stability analysis using pole location method:\n');
if is_stable
    fprintf('The system is stable (all poles have negative real parts).\n');
else
    fprintf('The system is unstable (at least one pole has a non-negative real part).\n');
end

fprintf('System poles:\n');
disp(poles);

% Count unstable poles
unstable_poles = sum(real(poles) >= 0);
fprintf('Number of unstable poles: %d\n', unstable_poles);

% Determine dominant poles
[~, idx] = sort(abs(real(poles)));
dominant_poles = poles(idx(1:min(2, end)));
fprintf('Dominant poles:\n');
disp(dominant_poles);

%% Routh-Hurwitz stability analysis
n = length(den) - 1; % Order of the system
R = zeros(n+1, ceil((n+1)/2));

% First two rows of Routh array
R(1,:) = den(1:2:end);
R(2,:) = den(2:2:end);

% Fill Routh array
for i = 3:n+1
    for j = 1:ceil((n+1)/2)-1
        R(i,j) = (R(i-1,1)*R(i-2,j+1) - R(i-2,1)*R(i-1,j+1)) / R(i-1,1);
    end
end

% Check for sign changes
sign_changes = sum(diff(sign(R(:,1))) ~= 0);

if sign_changes == 0
    fprintf('The system is stable according to the Routh-Hurwitz criterion.\n');
else
    fprintf('The system is unstable according to the Routh-Hurwitz criterion.\n');
    fprintf('Number of sign changes in the first column: %d\n', sign_changes);
end

% Display Routh array
disp('Routh Array:');
disp(R);

%% Additional stability check
poles = pole(closed_loop);
if all(real(poles) < 0)
    fprintf('All poles are in the left half-plane, confirming stability.\n');
else
    fprintf('Warning: Some poles are not in the left half-plane.\n');
end

disp('System poles:');
disp(poles);