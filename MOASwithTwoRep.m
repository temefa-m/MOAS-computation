%% ========================================================================
%  Script: Unified MOAS Computation and Comparison (V-rep vs. H-rep)
%  Description:
%      Computes and compares the Maximal Output Admissible Set (MOAS / O_inf)
%      for discrete-time LTI systems using two complementary methodologies:
%        1. Vertex-based Representation (V-rep: Algorithm 3)
%        2. Half-space Representation via Linear Programming (H-rep / LP)
%
%  System Dynamics:
%      x(k+1) = A * x(k)
%      y(k)   = C * x(k)
%  Constraints:
%      HY * y <= KY
% ========================================================================

clc; clear; close all;

%% 1. Common System Definition and Constraint Parameters
A = [0.5  1.0;
     0.0  1.0];

C = [1.0  0.0;
     1.0  1.0];

% Output constraint set: HY * y <= KY (symmetric unit square)
HY = [ 1  0;
       0  1;
      -1  0;
       0 -1];
KY = ones(size(HY, 1), 1);

t_max = 10;
S0 = HY * C; % Base constraint at step t = 0


%% ========================================================================
%% PART 1: Vertex-Based Representation (V-rep / Vertex Inclusion)
%% ========================================================================
fprintf('--- Running Part 1: Vertex-Based MOAS (V-rep) ---\n');

% Initial vertices of Q_0 from S_0 * x <= 1
V_Q = [ 1,  0;
        1, -2;
       -1,  0;
       -1,  2]; % Each row is an extreme point [x1, x2]

H_accum_V = S0;
K_accum_V = KY;
ts_V = 0;
converged_V = false;

for t = 0:t_max
    % Propagate constraints to step t + 1: S_{t+1} = HY * C * A^(t+1)
    St_plus_1 = HY * C * (A^(t + 1));
    
    % Evaluate vertex inclusion condition: S_{t+1} * v_l <= 1 for all vertices
    product_matrix = St_plus_1 * V_Q'; % Size: (num_constraints) x (num_vertices)
    max_val = max(product_matrix(:));
    
    if max_val <= 1.0001
        ts_V = t;
        converged_V = true;
        fprintf('V-rep Algorithm converged at step ts = %d.\n', ts_V);
        break;
    else
        % Append new boundary half-spaces and update polyhedral vertices
        H_accum_V = [H_accum_V; St_plus_1];
        K_accum_V = [K_accum_V; KY];
        V_Q = compute_vertices_2d(H_accum_V, K_accum_V);
    end
end

if ~converged_V
    ts_V = t_max;
    fprintf('V-rep Algorithm reached max iterations (t_max = %d).\n', ts_V);
end

% Order vertices counter-clockwise for visualization
k_hull = convhull(V_Q(:, 1), V_Q(:, 2));
V_sorted = V_Q(k_hull, :);


%% ========================================================================
%% PART 2: Half-Space Representation (H-rep / Linear Programming)
%% ========================================================================
fprintf('\n--- Running Part 2: LP-Based MOAS (H-rep) ---\n');

H_MOAS = S0;
K_MOAS = KY;
ts_H = 0;
converged_H = false;

lp_options = optimoptions('linprog', 'Display', 'off');

for t = 1:t_max
    St = HY * C * (A^t);
    
    % Check constraint redundancy via Linear Programming:
    %   max (h_row * x)  s.t.  H_MOAS * x <= K_MOAS
    is_redundant_all = true;
    for j = 1:size(St, 1)
        h_row = St(j, :);
        f_obj = -h_row; % Minimization of negative objective in linprog
        
        [~, fval, exitflag] = linprog(f_obj, H_MOAS, K_MOAS, [], [], [], [], lp_options);
        
        if exitflag == 1
            max_val = -fval;
            if max_val > 1.0001
                is_redundant_all = false;
            end
        else
            is_redundant_all = false;
        end
    end
    
    if is_redundant_all && ~converged_H
        ts_H = t - 1;
        converged_H = true;
        fprintf('H-rep (LP) Algorithm converged at step ts = %d.\n', ts_H);
        break;
    else
        H_MOAS = [H_MOAS; St];
        K_MOAS = [K_MOAS; KY];
    end
end

if ~converged_H
    ts_H = t_max;
    fprintf('H-rep Algorithm reached max iterations (t_max = %d).\n', ts_H);
end

% Grid evaluation for H-rep rendering
grid_range = 1.5;
n_pts = 350;
x1_lin = linspace(-grid_range, grid_range, n_pts);
x2_lin = linspace(-grid_range, grid_range, n_pts);
[X1, X2] = meshgrid(x1_lin, x2_lin);

is_inside_H = true(size(X1));
for i = 1:size(H_MOAS, 1)
    is_inside_H = is_inside_H & ((H_MOAS(i,1)*X1 + H_MOAS(i,2)*X2) <= K_MOAS(i) + 1e-5);
end


%% ========================================================================
%% PART 3: Side-by-Side Comparative Visualization
%% ========================================================================
figure('Color', 'w', 'Position', [100, 150, 1300, 550]);

% --- Subplot 1: Vertex-based Representation (V-rep) ---
subplot(1, 2, 1);
hold on; grid on; box on; axis equal;
patch(V_sorted(:, 1), V_sorted(:, 2), [0.70, 0.85, 1.00], ...
      'EdgeColor', [0.0, 0.3, 0.8], 'LineWidth', 1.8, 'FaceAlpha', 0.75);
plot(V_Q(:, 1), V_Q(:, 2), 'ro', 'MarkerSize', 7, ...
     'MarkerFaceColor', 'r', 'LineWidth', 1.2);

xlim([-grid_range, grid_range]); ylim([-grid_range, grid_range]);
xlabel('$x_1$', 'Interpreter', 'latex', 'FontSize', 13);
ylabel('$x_2$', 'Interpreter', 'latex', 'FontSize', 13);
title(sprintf('V-Representation MOAS ($t_s = %d$)', ts_V), ...
      'Interpreter', 'latex', 'FontSize', 13);
legend({'MOAS Region ($\mathcal{O}_\infty$)', 'Extreme Vertices ($V_Q$)'}, ...
       'Interpreter', 'latex', 'Location', 'northeast', 'FontSize', 10);

% --- Subplot 2: Half-space Representation (H-rep / LP) ---
subplot(1, 2, 2);
hold on; grid on; box on; axis equal;
contourf(X1, X2, double(is_inside_H), [0.5, 0.5], ...
         'FaceColor', [0.70, 0.85, 1.00], 'EdgeColor', 'none');

line_styles = {'-', '--', '-.', ':', '-'};
colors = lines(ts_H + 1);
x1_plot = linspace(-grid_range, grid_range, 200);

for step = 0:ts_H
    S_curr = HY * C * (A^step);
    for j = 1:size(S_curr, 1)
        a_coef = S_curr(j, 1);
        b_coef = S_curr(j, 2);
        if abs(b_coef) > 1e-4
            x2_plot = (1 - a_coef * x1_plot) / b_coef;
            idx_valid = (abs(x2_plot) <= grid_range);
            plot(x1_plot(idx_valid), x2_plot(idx_valid), ...
                 'Color', colors(step + 1, :), ...
                 'LineStyle', line_styles{mod(step, 4) + 1}, ...
                 'LineWidth', 1.2);
        end
    end
end

xlim([-grid_range, grid_range]); ylim([-grid_range, grid_range]);
xlabel('$x_1$', 'Interpreter', 'latex', 'FontSize', 13);
ylabel('$x_2$', 'Interpreter', 'latex', 'FontSize', 13);
title(sprintf('H-Representation MOAS ($t_s = %d$)', ts_H), ...
      'Interpreter', 'latex', 'FontSize', 13);
legend({'MOAS Region ($\mathcal{O}_\infty$)'}, ...
       'Interpreter', 'latex', 'Location', 'northeast', 'FontSize', 10);


%% ========================================================================
%% Helper Function: Compute 2D Polyhedral Vertices from Half-spaces
%% ========================================================================
function V = compute_vertices_2d(H, K)
    % COMPUTE_VERTICES_2D Computes the extreme points (vertices) of a 
    % 2D bounded polyhedron H * x <= K by checking pairwise line intersections.
    
    num_lines = size(H, 1);
    pts = [];

    for i = 1:num_lines
        for j = i+1:num_lines
            A_sub = [H(i, :); H(j, :)];
            
            % If lines are non-parallel, compute intersection
            if abs(det(A_sub)) > 1e-6
                pt = A_sub \ [K(i); K(j)];
                
                % Check feasibility with respect to all half-space constraints
                if all((H * pt) <= K + 1e-5)
                    pts = [pts; pt']; %#ok<AGROW>
                end
            end
        end
    end
    
    % Remove duplicate points
    V = unique(round(pts, 6), 'rows');
end