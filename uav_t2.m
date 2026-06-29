clear all;
close all;
clc;


g = 9.81;
m = 0.029;   % massa 

% drag
Dx = 0.02;
Dy = 0.02;
Dz = 0.03;
D = diag([Dx, Dy, Dz]);

%% modelo linear: x = [p; v], input = u_a (acho que era isto…)
A = [zeros(3,3), eye(3);
     zeros(3,3), -D];

B = [zeros(3,3);
     eye(3)];

%% LQR — controlador
Q = diag([30, 30, 35, 4, 4, 5]);
R = 0.2*eye(3);

K = lqr(A, B, Q, R);

disp('LQR gain K:');
disp(K);

disp('Closed-loop eigenvalues:');
disp(eig(A-B*K));

%% simulação — 
Dt = 0.01;
t = 0:Dt:10;
N = length(t);

%% estados — linear vs nonlinear 
x_lin = zeros(6,N);
x_nl  = zeros(6,N);

% tudo parado
x0 = [0; 0; 0; 0; 0; 0];

x_lin(:,1) = x0;
x_nl(:,1)  = x0;

% referência — o drone quer ir para aq
p_ref = [2; 2; 1.5];
v_ref = [0; 0; 0];
x_ref = [p_ref; v_ref];

%% guardar 
u_lin_hist = zeros(3,N);
u_nl_hist  = zeros(3,N);

phi_hist   = zeros(1,N);
theta_hist = zeros(1,N);
T_hist     = zeros(1,N);

%% limites
ua_max = 5.0;              % aceleração máxima (eq)
angle_max = 30*pi/180;    % roll/pitch máximo (30º, senão cai)
T_max = 2.5*m*g;           % thrust máximo
T_min = 0.0;

for k = 1:N

    %% =========================
    % modelo line
    %% =========================
    ua_lin = -K*(x_lin(:,k) - x_ref);

    % saturação básica,
    ua_lin = max(min(ua_lin, ua_max), -ua_max);

    u_lin_hist(:,k) = ua_lin;

    dx_lin = A*x_lin(:,k) + B*ua_lin;

    if k < N
        x_lin(:,k+1) = x_lin(:,k) + Dt*dx_lin;
    end

    %% =========================
    % modelo nonlinear~~
    %% =========================
    ua_nl = -K*(x_nl(:,k) - x_ref);

    % saturar ~
    ua_nl = max(min(ua_nl, ua_max), -ua_max);

    u_nl_hist(:,k) = ua_nl;

    % converter aceleração para anf peq
    theta_cmd = ua_nl(1)/g;   % pitch improvisado
    phi_cmd   = -ua_nl(2)/g;  % roll ao contrário 
    T_cmd     = m*(ua_nl(3) + g); % thrust para não cair

    % saturar tudo
    phi_cmd   = max(min(phi_cmd, angle_max), -angle_max);
    theta_cmd = max(min(theta_cmd, angle_max), -angle_max);
    T_cmd     = max(min(T_cmd, T_max), T_min);

    phi_hist(k) = phi_cmd;
    theta_hist(k) = theta_cmd;
    T_hist(k) = T_cmd;

    % extrair estado nonlinear
    p = x_nl(1:3,k);
    v = x_nl(4:6,k);

    % dinâmica nonlinear — yaw = 0 
    phi = phi_cmd;
    theta = theta_cmd;
    T = T_cmd;

    dp = v;
    dv = [ (T/m)*cos(phi)*sin(theta);
          -(T/m)*sin(phi);
           (T/m)*cos(phi)*cos(theta) - g ] - D*v;

    dx_nl = [dp; dv];

    if k < N
        x_nl(:,k+1) = x_nl(:,k) + Dt*dx_nl;
    end
end

%% gráficos

% posição — linear vs nonlinear (spoiler: divergem um bocadinho)
figure;
subplot(3,1,1);
plot(t, x_lin(1,:), '--'); hold on;
plot(t, x_nl(1,:), '-');
plot(t, p_ref(1)*ones(size(t)), ':');
grid on;
ylabel('x [m]');
legend('x linear','x nonlinear','x ref');
title('Position Tracking: Linear vs Nonlinear Model');

subplot(3,1,2);
plot(t, x_lin(2,:), '--'); hold on;
plot(t, x_nl(2,:), '-');
plot(t, p_ref(2)*ones(size(t)), ':');
grid on;
ylabel('y [m]');
legend('y linear','y nonlinear','y ref');

subplot(3,1,3);
plot(t, x_lin(3,:), '--'); hold on;
plot(t, x_nl(3,:), '-');
plot(t, p_ref(3)*ones(size(t)), ':');
grid on;
xlabel('t [s]');
ylabel('z [m]');
legend('z linear','z nonlinear','z ref');

% veloc
figure;
subplot(3,1,1);
plot(t, x_lin(4,:), '--'); hold on;
plot(t, x_nl(4,:), '-');
grid on;
ylabel('v_x [m/s]');
legend('v_x linear','v_x nonlinear');
title('Velocity Response: Linear vs Nonlinear Model');

subplot(3,1,2);
plot(t, x_lin(5,:), '--'); hold on;
plot(t, x_nl(5,:), '-');
grid on;
ylabel('v_y [m/s]');
legend('v_y linear','v_y nonlinear');

subplot(3,1,3);
plot(t, x_lin(6,:), '--'); hold on;
plot(t, x_nl(6,:), '-');
grid on;
xlabel('t [s]');
ylabel('v_z [m/s]');
legend('v_z linear','v_z nonlinear');

% acelerações eq — basicamente o que o LQR manda fazer
figure;
subplot(3,1,1);
plot(t, u_lin_hist(1,:), '--'); hold on;
plot(t, u_nl_hist(1,:), '-');
grid on;
ylabel('u_{a,x}');
legend('linear','nonlinear');
title('Equivalent Acceleration Commands');

subplot(3,1,2);
plot(t, u_lin_hist(2,:), '--'); hold on;
plot(t, u_nl_hist(2,:), '-');
grid on;
ylabel('u_{a,y}');
legend('linear','nonlinear');

subplot(3,1,3);
plot(t, u_lin_hist(3,:), '--'); hold on;
plot(t, u_nl_hist(3,:), '-');
grid on;
xlabel('t [s]');
ylabel('u_{a,z}');
legend('linear','nonlinear');

% comando n linearr — ângulos e thrust (a vida real)
figure;
subplot(3,1,1);
plot(t, phi_hist*180/pi);
grid on;
ylabel('\phi [deg]');
title('Nonlinear Model: Attitude and Thrust Commands');

subplot(3,1,2);
plot(t, theta_hist*180/pi);
grid on;
ylabel('\theta [deg]');

subplot(3,1,3);
plot(t, T_hist); hold on;
plot(t, m*g*ones(size(t)), '--');
grid on;
xlabel('t [s]');
ylabel('T [N]');
legend('T command','mg');

% erro 
e_lin = x_lin(1:3,:) - p_ref;
e_nl  = x_nl(1:3,:)  - p_ref;

e_lin_norm = sqrt(sum(e_lin.^2,1));
e_nl_norm  = sqrt(sum(e_nl.^2,1));

figure;
plot(t, e_lin_norm, '--'); hold on;
plot(t, e_nl_norm, '-');
grid on;
xlabel('t [s]');
ylabel('||p - p_{ref}||');
legend('linear model','nonlinear model');
title('Position Tracking Error Norm');
