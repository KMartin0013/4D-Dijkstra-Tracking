%% DEMO_4D_DIJKSTRA Minimal runnable demo of four-directional (4D) Dijkstra tracking
%
%  This self-contained MATLAB script demonstrates the two core algorithmic
%  extensions used for satellite-derived river plume transport tracking:
%    1. Four-directional (four-way) velocity projection onto orthogonal
%       (u, v) and 45-degree rotated diagonal (u', v') axes to construct
%       a directed travel-time adjacency matrix.
%    2. Iterative time-window updating for a non-stationary surface current
%       field, in which velocities at already-reached grid nodes are frozen
%       while unreached nodes adopt the velocity field of the next window.
%
%  The demo generates a small synthetic ocean velocity field (no external
%  data or toolboxes required), runs both the 4-directional and conventional
%  2-directional schemes for comparison, backtracks example optimal pathways,
%  and visualizes the resulting transit-time field and trajectories.
%
%  REQUIREMENTS:
%    - Dijk_m_heap.m (and optionally Dijk_m.m) in the same directory.
%    - Standard MATLAB (no Mapping Toolbox or external packages needed).
%
%  LICENSE:
%    GNU General Public License v2.0 (see LICENSE file).

clear; clc; close all;

%% 1. Configure Synthetic Ocean Grid and Simulation Parameters
grid_res   = 0.5;                % Spatial resolution (degrees)
lon_vec    = 105.0:grid_res:111.0; % West-to-east longitude vector (13 cols)
lat_vec    = 13.0:-grid_res:8.0;   % North-to-south latitude vector (11 rows)
[lon, lat] = meshgrid(lon_vec, lat_vec);
[m, n]     = size(lon);
num        = numel(lon);

% Simple synthetic western coastline mask (true = land, false = ocean)
land_mask = (lon <= 105.5 & lat >= 9.0) | (lon <= 106.0 & lat >= 10.5);

% Estuary release point (must lie on an ocean grid cell)
origin_lon = 106.5;
origin_lat = 9.5;
orig = find(lon == origin_lon & lat == origin_lat, 1);
assert(~isempty(orig) && ~land_mask(orig), 'Origin must be a valid ocean node.');

% Time-window settings (e.g., 4 weekly windows = 28-day simulation)
n_windows  = 4;       % Number of sequential velocity time windows
dt_window  = 7;       % Duration of each time window (days)
max_days   = n_windows * dt_window;

% Solver selection: 'heap' (Dijk_m_heap.m) or 'standard' (Dijk_m.m)
solver_mode = 'heap';

%% 2. Generate Synthetic Time-Evolving Velocity Fields (m/s)
%  Each window represents a temporally averaged surface current field
%  (e.g., weekly geostrophic + Ekman currents). Here the flow transitions
%  from a northeastward coastal jet (windows 1-2) to an eastward offshore
%  deflection with a southeastern recirculation cell (windows 3-4).
U_series = zeros(m, n, n_windows);
V_series = zeros(m, n, n_windows);

for w = 1:n_windows
    phase = (w - 1) / max(n_windows - 1, 1); % Evolves from 0 to 1

    % Background northeastward coastal flow shifting eastward offshore
    u_bg = 0.22 + 0.14 * phase + 0.06 * cos((lat - 9.5) * pi / 4);
    v_bg = 0.26 * (1 - 0.65 * phase) - 0.10 * phase * (lon - 107.0) / 4.0;

    % Add a mild mesoscale anticyclonic recirculation in the southeast
    dx = lon - 109.5;
    dy = lat - 9.5;
    r2 = dx.^2 + dy.^2;
    eddy_amp = 0.12 * (0.4 + 0.6 * phase) * exp(-r2 / 3.5);
    u_eddy   =  eddy_amp .* dy;
    v_eddy   = -eddy_amp .* dx;

    U_w = u_bg + u_eddy;
    V_w = v_bg + v_eddy;

    % Ensure the bottom-right corner node (index = num) directs flow inward
    % so every ocean domain boundary behaves cleanly with the archival solver
    U_w(m, n) = -0.15;
    V_w(m, n) =  0.10;

    % Apply land mask (zero velocity on land cells)
    U_w(land_mask) = 0;
    V_w(land_mask) = 0;

    U_series(:, :, w) = U_w;
    V_series(:, :, w) = V_w;
end

%% 3. Run Iterative Time-Window Tracking: 4-Directional vs. 2-Directional
fprintf('=== Running 4-Directional (4D) Time-Evolving Dijkstra Tracking ===\n');
[dd_4d, pred_4d, U_eff_4d, V_eff_4d] = run_time_window_dijkstra( ...
    U_series, V_series, lon, lat, orig, dt_window, '4D', solver_mode);

fprintf('\n=== Running 2-Directional (Orthogonal) Comparison ===\n');
[dd_2d, pred_2d, U_eff_2d, V_eff_2d] = run_time_window_dijkstra( ...
    U_series, V_series, lon, lat, orig, dt_window, '2D', solver_mode);

%% 4. Backtrack Example Pathways and Print Summary
targets = [ ...
    108.5, 11.5;   % Offshore northeast target
    110.0, 10.5;   % Far-field eastern target
    110.0,  8.5    % Southeastern recirculation target
];

fprintf('\n--- Transit-Time Comparison at Sample Targets (within %d days) ---\n', max_days);
fprintf('%-18s %12s %12s %12s\n', 'Target (Lon,Lat)', '4D (days)', '2D (days)', 'Diff (4D-2D)');
routes_4d = cell(size(targets, 1), 1);
routes_2d = cell(size(targets, 1), 1);

for t = 1:size(targets, 1)
    idx = find(lon == targets(t, 1) & lat == targets(t, 2), 1);
    t4  = dd_4d(idx);
    t2  = dd_2d(idx);
    fprintf('(%5.1fE, %4.1fN)   %12.2f %12.2f %12.2f\n', ...
        targets(t, 1), targets(t, 2), t4, t2, t4 - t2);

    if ~isnan(t4) && t4 <= max_days
        routes_4d{t} = backtrack_path(pred_4d, orig, idx);
    end
    if ~isnan(t2) && t2 <= max_days
        routes_2d{t} = backtrack_path(pred_2d, orig, idx);
    end
end

%% 5. Visualize Transit-Time Field and Optimal Trajectories
figure('Name', '4D vs 2D Dijkstra River Plume Tracking Demo', 'Color', 'w', ...
    'Position', [100, 100, 1050, 440]);

% Panel (a): Four-Directional (4D) result
subplot(1, 2, 1);
plot_panel(lon, lat, dd_4d, U_eff_4d, V_eff_4d, land_mask, ...
    origin_lon, origin_lat, targets, routes_4d, max_days, ...
    '(a) Four-Directional (4D) Time-Evolving Dijkstra');

% Panel (b): Conventional Two-Directional (2D) result
subplot(1, 2, 2);
plot_panel(lon, lat, dd_2d, U_eff_2d, V_eff_2d, land_mask, ...
    origin_lon, origin_lat, targets, routes_2d, max_days, ...
    '(b) Conventional Two-Directional (2D) Dijkstra');

%% ========================================================================
%  Local Helper Functions
%  ========================================================================

function [dd_map, pred_map, U_eff, V_eff] = run_time_window_dijkstra( ...
    U_series, V_series, lon, lat, orig, dt_window, scheme, solver_mode)
% RUN_TIME_WINDOW_DIJKSTRA Execute iterative time-window Dijkstra tracking.
%
%   At window l = 1, the entire domain uses velocity field 1.
%   At window l > 1, velocity vectors at all nodes already reached within
%   previous windows (transit time <= (l - 1) * dt_window, plus the origin)
%   are frozen from the prior effective field, while unreached nodes adopt
%   the updated velocity field of window l.

[m, n, n_windows] = size(U_series);
num = m * n;

U_prev = U_series(:, :, 1);
V_prev = V_series(:, :, 1);
dd_map = nan(m, n);

for w = 1:n_windows
    U_curr = U_series(:, :, w);
    V_curr = V_series(:, :, w);

    if w == 1
        U_eff = U_curr;
        V_eff = V_curr;
    else
        % Freeze velocities at already-reached nodes from earlier windows
        t_cut   = (w - 1) * dt_window;
        reached = find(~isnan(dd_map) & (dd_map <= t_cut));
        reached = unique([reached(:); orig]);

        U_eff = U_curr;
        V_eff = V_curr;
        U_eff(reached) = U_prev(reached);
        V_eff(reached) = V_prev(reached);
    end

    % Build directed travel-time adjacency matrix (in days)
    tim = build_cost_matrix(U_eff, V_eff, lon, lat, scheme);

    % Run the selected core Dijkstra solver
    switch lower(solver_mode)
        case 'heap'
            [d_vec, path_vec] = Dijk_m_heap(num, tim, orig);
        case 'standard'
            [d_vec, path_vec] = Dijk_m(num, tim, orig);
        otherwise
            error('Unknown solver_mode "%s". Use ''heap'' or ''standard''.', solver_mode);
    end

    % Convert solver output: unreachable nodes (0 except at orig) -> NaN
    dd_map = reshape(d_vec, m, n);
    dd_map(dd_map == 0) = NaN;
    dd_map(orig) = 0;

    pred_map = reshape(path_vec, m, n);

    U_prev = U_eff;
    V_prev = V_eff;

    n_reached = sum(~isnan(dd_map(:)) & dd_map(:) <= w * dt_window);
    fprintf('  Window %d/%d (<= %2d days): %d ocean nodes reached.\n', ...
        w, n_windows, w * dt_window, n_reached);
end
end

function tim = build_cost_matrix(U, V, lon, lat, scheme)
% BUILD_COST_MATRIX Construct the [num x num] directed travel-time matrix.
%
%   scheme = '4D': Four-directional velocity decomposition (u, v, u', v'),
%                  permitting zonal, meridional, and 45-deg diagonal steps.
%   scheme = '2D': Conventional orthogonal decomposition (u, v) only.
%
%   Grid convention: rows run north-to-south (decreasing latitude) and
%   columns run west-to-east (increasing longitude), matching meshgrid.

[m, n] = size(U);
num    = m * n;
velo   = sqrt(U.^2 + V.^2);

% 45-degree rotated diagonal velocity components (m/s)
Up = (U - V) * sqrt(2) / 2; % Southeast (+) / Northwest (-)
Vp = (U + V) * sqrt(2) / 2; % Northeast (+) / Southwest (-)

R_earth = 6370000; % Mean Earth radius (m), matching the published workflow
tim     = inf(num, num);
tim(1:num+1:end) = 0;

for i = 1:num
    if velo(i) == 0
        continue;
    end
    [r, c] = ind2sub([m, n], i);

    % Candidate downstream transitions: [dRow, dCol, component_speed]
    if strcmpi(scheme, '4D')
        steps = [ ...
            0,             sign(U(i)),  abs(U(i));  % Zonal (E/W)
            -sign(V(i)),   0,           abs(V(i));  % Meridional (N/S)
            sign(Up(i)),   sign(Up(i)), abs(Up(i)); % Diagonal (SE/NW)
            -sign(Vp(i)),  sign(Vp(i)), abs(Vp(i))  % Diagonal (NE/SW)
        ];
    elseif strcmpi(scheme, '2D')
        steps = [ ...
            0,             sign(U(i)),  abs(U(i));  % Zonal (E/W)
            -sign(V(i)),   0,           abs(V(i))   % Meridional (N/S)
        ];
    else
        error('Unknown scheme "%s". Use ''4D'' or ''2D''.', scheme);
    end

    for s = 1:size(steps, 1)
        nr  = r + steps(s, 1);
        nc  = c + steps(s, 2);
        spd = steps(s, 3);

        if spd > 0 && nr >= 1 && nr <= m && nc >= 1 && nc <= n
            j = sub2ind([m, n], nr, nc);
            if j ~= i && velo(j) ~= 0
                dist_m    = haversine_m(lat(i), lon(i), lat(j), lon(j), R_earth);
                tim(i, j) = dist_m / spd / 86400; % Travel time in days
            end
        end
    end
end
end

function d_m = haversine_m(lat1, lon1, lat2, lon2, R)
% HAVERSINE_M Great-circle distance (meters) between two lat/lon points.
dlat = (lat2 - lat1) * pi / 180;
dlon = (lon2 - lon1) * pi / 180;
a    = sin(dlat / 2).^2 + cos(lat1 * pi / 180) .* cos(lat2 * pi / 180) .* sin(dlon / 2).^2;
d_m  = 2 * R * atan2(sqrt(a), sqrt(1 - a));
end

function route = backtrack_path(pred_map, orig, target)
% BACKTRACK_PATH Reconstruct node sequence from orig to target.
route = target;
curr  = target;
guard = 0;
max_steps = numel(pred_map);

while curr ~= orig && curr ~= 0 && guard < max_steps
    curr  = pred_map(curr);
    route = [curr, route]; %#ok<AGROW>
    guard = guard + 1;
end

if isempty(route) || route(1) ~= orig
    route = [];
end
end

function plot_panel(lon, lat, dd_map, U_eff, V_eff, land_mask, ...
    origin_lon, origin_lat, targets, routes, max_days, panel_title)
% PLOT_PANEL Plot gridded transit time, velocity vectors, and routes.
dd_plot = dd_map;
dd_plot(dd_plot > max_days) = NaN;
dd_plot(land_mask) = NaN;

h_img = imagesc(lon(1, :), lat(:, 1), dd_plot);
set(h_img, 'AlphaData', ~isnan(dd_plot));
set(gca, 'YDir', 'normal', 'Color', [0.97, 0.97, 0.97]);
hold on;

% Shade land cells in medium gray
h_land = imagesc(lon(1, :), lat(:, 1), double(land_mask));
set(h_land, 'AlphaData', double(land_mask), 'CData', repmat(reshape([0.75, 0.75, 0.75], 1, 1, 3), size(land_mask)));

% Overlay effective velocity vectors
quiver(lon, lat, U_eff, V_eff, 0.7, 'Color', [0.25, 0.25, 0.25]);

% Plot optimal pathways to sample targets
for t = 1:numel(routes)
    rt = routes{t};
    if ~isempty(rt)
        plot(lon(rt), lat(rt), '-r', 'LineWidth', 1.8);
    end
end

% Plot origin and target markers
plot(origin_lon, origin_lat, 'kp', 'MarkerFaceColor', 'y', 'MarkerSize', 12);
plot(targets(:, 1), targets(:, 2), 'ko', 'MarkerFaceColor', 'm', 'MarkerSize', 6);

caxis([0, max_days]);
cb = colorbar;
ylabel(cb, 'Transit time (days)');
xlabel('Longitude (°E)');
ylabel('Latitude (°N)');
title(panel_title);
axis tight;
box on;
end
