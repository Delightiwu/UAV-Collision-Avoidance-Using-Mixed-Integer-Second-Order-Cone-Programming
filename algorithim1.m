% UAV Collision Avoidance 
clc;
clear;
close all;

% Problem parameters
N = 101; % Number of time steps
V = 5; % UAV speed (m/s)
omega_max = deg2rad(20); %  change implemented radian to degree Maximum angular velocity (deg/s)

% Initial conditions
x0 = 0; y0 = 0; theta0 = deg2rad(0);

% Target position
xf = 110; yf = 0; thetaf = deg2rad(0) ;

max_iters = 10; % Maximum number of iterations
epsilon = 1e-2; % Tolerance for convergence

% Obstacle positions and radii 
obs1 = [];
NumObs = size(obs1, 1); % Number of obstacles

% % bounds
% l_up = zeros(NumObs, N); 
% l_down = zeros(NumObs, N);

% Linear constraint parameter
D = 1000;

%profiles for each iteration
p_k = linspace(cos(theta0), cos(thetaf), N)';
p_profiles = zeros(max_iters, N);
q_k = linspace(sin(theta0), sin(thetaf), N)';
q_profiles = zeros(max_iters, N);
tf_k = norm([xf - x0; yf - y0])/V; % Initial flight time


% Define optimization variables in YALMIP
dtau = 1/(N-1);
tf = sdpvar(1,1);
s = spdvar(1,1)
dt = tf * dtau; % Discretization step size for time
x = sdpvar(N,1); 
y = sdpvar(N,1);
p = sdpvar(N,1);
q = sdpvar(N,1);
AP = sdpvar(N,1);
AQ = sdpvar(N,1);
theta = sdpvar(N,1);
omega = sdpvar(N,1);
alpha = sdpvar(N,1);
%eta = binvar(NumObs, N, 'full'); % Binary variables for collision avoidance

for iter = 1:max_iters
   
    constraints = [];
    
    % Objective function
    objective = tf ;
    
    % Initial conditions
    constraints = [constraints, x(1)==x0, y(1)==y0, p(1)== cos(theta0), q(1)== sin(theta0)];
    
    % Terminal conditions
    constraints = [constraints, x(N)==xf, y(N)==yf, p(N)== cos(thetaf), q(N)== sin(thetaf)];
    
    % Dynamics and SOC constraints
    for i = 1:N-1
        constraints = [constraints, x(i+1) - x(i) == p(i) * dt];
        constraints = [constraints, y(i+1) - y(i) == q(i) * dt];
        constraints = [constraints, p(i+1) - p(i) == AP(i)* dt];
        constraints = [constraints, q(i+1) - q(i) == AQ(i) * dt];
        constraints = [constraints, AP(i) == -tf^2 * omega(i) * q(i)];
        constraints = [constraints, AQ(i) == tf^2 * omega(i) * p(i)];
    end
    % SOC constraint 
    for i = 1:N
        constraints = [constraints, p(i)^2 + q(i)^2 <= tf^2];
        constraints = [constraints, p(i)^2 + q(i)^2 >= tf^2];
         
    % Control constraint
        constraints = [constraints, AP(i)^2 + AQ(i)^2 <= alpha(i)^2];
        constraints = [constraints, alpha(i) <= tf^2 * omega_max];
    end
        
%    % Collision avoidance constraints for each obstacle
%    for j = 1:NumObs
%         for i = 1:N
%             if l_up(j, i) ~= 0 && l_down(j, i) ~= 0 % Check valid bounds
%                 constraints = [constraints, y(i) >= l_up(j, i) + D * (eta(j, i) - 1)];
%                 constraints = [constraints, y(i) <= l_down(j, i) + D * eta(j, i)];
%             end
%         end
%     end
    options = sdpsettings('solver', 'mosek', 'verbose', 1);
    diagnostics = optimize(constraints, objective, options);

    %new values at the end of the iteration
    p_new = value(p);
    p_profiles(iter, :) = p_new;
    q_new = value(q);
    q_profiles(iter, :) = q_new;
    
   % Convergence check
   if max(norm(p_new-p_k,'inf'),norm(q_new-q_k,'inf'))<epsilon
        disp('Converged!');
        break;
    end  
    % Update delta_k for the next iteration
    p_k = p_new;
    q_k = q_new;
end
%% Final Solution
tf_opt=value(tf);
x_opt=value(x); 
y_opt=value(y);

%% Plot
figure; plot(x_opt,y_opt,'b'); grid on;
xlabel('x (m)'); ylabel('y (m)');
title('Optimized UAV Trajectory via SOCP');
    
