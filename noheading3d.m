% UAV Trajectory Optimization - Refined and Convex Formulation with Obstacles & Iteration
clc;
clear;
close all;

% Problem Parameters
N = 101; % Number of time steps
V = 5; % UAV speed (m/s)
omega_max = deg2rad(20); % Maximum angular velocity (rad/s)

% Initial Conditions
x0 = 0; y0 = 0; theta0 = deg2rad(0);
xf = 110; yf = 0; thetaf = deg2rad(0);

max_iters = 10; % Max iterations for SCP
epsilon = 1e-2; % Convergence tolerance

% Define Obstacles (x, y, radius)
obstacles = [50, 0, 10; 30, 20, 8; 70, -10, 12; 90, 10, 10]; % Example obstacles
NumObs = size(obstacles, 1);
x_k = linspace(x0, xf, N)'; 
y_k = linspace(y0, yf, N)'; 

% Initialize Variables (Avoid NaNs)
p_k = linspace(cos(theta0), cos(thetaf), N)';
q_k = linspace(sin(theta0), sin(thetaf), N)';

% Iterative Convex Programming
for iter = 1:max_iters
    disp(['Iteration: ', num2str(iter)]);
    
    % Define optimization variables in YALMIP
    tf = sdpvar(1,1);
    dtau = 1/(N-1);
    dt = tf * dtau;
    
    x = sdpvar(N,1);
    y = sdpvar(N,1);
    theta = sdpvar(N,1);
    p = sdpvar(N,1);
    q = sdpvar(N,1);
    AP = sdpvar(N,1);
    AQ = sdpvar(N,1);
    alpha= sdpvar(N,1);
    omega = sdpvar(N,1);
    
    constraints = [];

    % Objective Function (Minimize Flight Time)
    objective = tf;

    % Boundary Conditions
    constraints = [constraints, x(1) == x0, y(1) == y0, theta(1) == theta0];
    constraints = [constraints, x(N) == xf, y(N) == yf, theta(N) == thetaf];

    % Dynamics Constraints
    for i = 1:N-1
        constraints = [constraints, x(i+1) - x(i) == V * p(i) * dt];
        constraints = [constraints, y(i+1) - y(i) == V * q(i) * dt];
        constraints = [constraints, theta(i+1) - theta(i) == omega(i) * dt];
        
        constraints = [constraints, p(i) == cos(theta(i)) * tf];
        constraints = [constraints, q(i) == sin(theta(i))* tf];
        
        constraints = [constraints, AP(i) == -omega(i) * q(i) * tf];
        constraints = [constraints, AQ(i) == omega(i) * p(i) * tf];
    end

    % Velocity Constraint (Ensure UAV Moves at Fixed Speed)
    for i = 1:N
        constraints = [constraints, norm([p(i); q(i)]) <= tf];
        constraints = [constraints, norm([p(i); q(i)]) >= tf];
    end

    % Control Constraints
    for i = 1:N
        constraints = [constraints, norm([AP(i); AQ(i)]) <= alpha(i)];
         constraints = [constraints, alpha(i) <= tf * tf * omega_max];
    end
    
    % Obstacle Avoidance Constraints
    for j = 1:NumObs
        for i = 1:N
            obs_x = obstacles(j, 1);
            obs_y = obstacles(j, 2);
            obs_r = obstacles(j, 3);
            % Linearized Collision Avoidance Constraint
            constraints = [constraints, (x(i) - obs_x) * (x_k(i) - obs_x) + (y(i) - obs_y) * (y_k(i) - obs_y) >= obs_r^2];
        end
    end
    
    options = sdpsettings('solver', 'mosek', 'verbose', 1);
    diagnostics = optimize(constraints, objective, options);

    % Check Solver Status
    if diagnostics.problem ~= 0
        disp(['Solver failed at iteration: ', num2str(iter)]);
        break;
    end

    % Update Variables for Next Iteration
    x_k = value(x);
    y_k = value(y);
    theta_k = value(theta);
    tf_k = value(tf);
    
    % Convergence Check
    if iter > 1 && max(norm(x_k - value(x), inf), norm(y_k - value(y), inf)) < epsilon
        disp('Converged!');
        break;
    end
end

% Final Solution
x_opt = value(x);
y_opt = value(y);
theta_opt = value(theta);
tf_opt = value(tf);

%% Plot 
figure; hold on;
plot(x_opt, y_opt, 'b', 'LineWidth', 2);

% Plot Obstacles
for j = 1:NumObs
    viscircles(obstacles(j,1:2), obstacles(j,3), 'Color', 'r');
end

grid on;
xlabel('x (m)'); ylabel('y (m)');
title('Optimized UAV Trajectory with Obstacles & Iterative Convex Optimization');
