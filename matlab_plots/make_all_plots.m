function make_all_plots()
% MAKE_ALL_PLOTS  Generates every report figure from the CSV files written by
% code/export_plot_data.py (results/plot/*.csv). Figures are saved as 300-dpi PNG
% in ../plots. Run from MATLAB:   cd matlab_plots; make_all_plots
% or batch:   matlab -batch "cd('matlab_plots'); make_all_plots"
%
% RPOD docking windows and approach

here  = fileparts(mfilename('fullpath'));
D     = fullfile(here, '..', 'results', 'plot');
F     = fullfile(here, '..', 'plots');
if ~exist(F, 'dir'), mkdir(F); end

S = style();
set(groot, 'defaultAxesFontName', 'Helvetica', 'defaultTextFontName', 'Helvetica', ...
    'defaultAxesFontSize', 9, 'defaultAxesBox', 'off', 'defaultAxesTickDir', 'out', ...
    'defaultAxesXGrid', 'on', 'defaultAxesYGrid', 'on', 'defaultAxesGridAlpha', 0.15, ...
    'defaultLineLineWidth', 1.2, 'defaultFigureColor', 'w');

fig_spin(D, F, S);
fig_groundtrack(D, F, S);
fig_gantt(D, F, S, 'A', 'Given orbit (10:30 going north) - conditions over 10-20 Jul 2026');
fig_gantt(D, F, S, 'B', 'Alternate orbit (10:30 going south) - conditions and valid docking windows');
fig_zoom(D, F, S, 'B', 'Alternate orbit - zoom on each valid docking window', 'Window W');
fig_zoom(D, F, S, 'A', 'Given orbit - best near misses (all conditions met for less than 9 min)', 'Near-miss #');
fig_phase_sweep(fullfile(here, '..', 'results'), F, S);
fig_p2_trajectory(D, F, S);
fig_p2_3d(D, F, S);
fig_p2_dv(D, F, S);
fig_p2_cam(D, F, S);
fig_p2_sunaxes(D, F, S);
fig_funnel(fullfile(here, '..', 'results'), F, S);
fig_passes(fullfile(here, '..', 'results'), F, S);
fig_p2_range(D, F, S);
fig_gmat_eclipse(fullfile(here, '..', 'results'), F, S);
fig_gmat_passes_day(fullfile(here, '..', 'results'), F, S);
fig_daily_best(fullfile(here, '..', 'results'), F, S);
fig_assumption_effect(fullfile(here, '..', 'results'), F, S);
fig_lit_latitude(D, F, S);
fig_p2_xyz(D, F, S);
fprintf('MATLAB figures written to %s\n', F);
end

% =========================================================================
function S = style()
S.sun   = [0.949 0.694 0.204];   % sunlit
S.ill   = [0.478 0.318 0.584];   % illumination
S.gs    = [0.184 0.400 0.565];   % ground station
S.ok    = [0.165 0.616 0.333];   % valid
S.bad   = [0.753 0.224 0.169];   % violation / manoeuvre
S.grey  = [0.60 0.65 0.70];
S.k     = [0.15 0.15 0.15];
S.epoch = datetime(2026,7,1,6,30,0,'TimeZone','UTC');
S.mstart = 777600;               % mission start [s from epoch]
S.stations = {'Svalbard','Bengaluru','Wellington','Los Angeles'};
end

function save_fig(fig, F, name)
ax = findall(fig, 'Type', 'axes');
for k = 1:numel(ax), ax(k).Toolbar.Visible = 'off'; end
exportgraphics(fig, fullfile(F, name), 'Resolution', 300);
close(fig);
end

function d = jul_day(t_s, S)
% fractional day-of-July (UTC) for a time in seconds from the orbit epoch
d = 1 + (t_s + 6.5*3600) / 86400;
end

function bars(ax, ivs, y, h, c)
% draw intervals [start end] (any unit) as horizontal bars at height y
if isempty(ivs), return; end
x = [ivs(:,1) ivs(:,2) ivs(:,2) ivs(:,1)]';
yy = repmat([y-h/2; y-h/2; y+h/2; y+h/2], 1, size(ivs,1));
patch(ax, x, yy, c, 'EdgeColor', 'none');
end

% =========================================================================
function fig_spin(D, F, S)
P  = readmatrix(fullfile(D, 'spin_port_10min.csv'));
Cn = readmatrix(fullfile(D, 'spin_cone_6h.csv'));
O  = readmatrix(fullfile(D, 'sun_angle_one_orbit.csv'));
fig = figure('Units', 'centimeters', 'Position', [2 2 27 8.2]);
tl = tiledlayout(fig, 1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');

ax = nexttile(tl);
plot(ax, P(:,2), P(:,4), 'Color', S.ill); hold(ax, 'on');
plot(ax, 0, 0, '+', 'Color', S.k, 'MarkerSize', 10);
axis(ax, 'equal'); xlim(ax, [-0.3 0.3]); ylim(ax, [-0.3 0.3]);
xlabel(ax, 'Port axis X_{LVLH} (radial)'); ylabel(ax, 'Port axis Z_{LVLH} (cross-track)');
title(ax, 'Port-axis tip seen along +V-bar (10 min)', 'FontWeight', 'normal');

ax = nexttile(tl);
plot(ax, (Cn(:,1) - Cn(1,1))/3600, Cn(:,2), 'Color', S.gs, 'LineWidth', 0.8);
xlabel(ax, 'Hours from mission start'); ylabel(ax, 'Port angle from +V-bar [deg]');
title(ax, 'Coning (nutation) of the port axis', 'FontWeight', 'normal'); ylim(ax, [0 20]);

ax = nexttile(tl); hold(ax, 'on');
tm = (O(:,1) - O(1,1)) / 60;
ecl = O(:,4) == 0;
e = find(diff([0; ecl; 0]) == 1); f = find(diff([0; ecl; 0]) == -1) - 1;
for k = 1:numel(e)
    patch(ax, tm([e(k) f(k) f(k) e(k)]), [0 0 180 180], S.k, 'FaceAlpha', 0.12, 'EdgeColor', 'none');
end
patch(ax, [0 tm(end) tm(end) 0], [30 30 60 60], S.ok, 'FaceAlpha', 0.18, 'EdgeColor', 'none');
h1 = plot(ax, tm, O(:,2), 'Color', S.ill, 'LineWidth', 0.6);
h2 = plot(ax, tm, O(:,3), 'Color', S.sun, 'LineWidth', 2);
ylim(ax, [0 180]); xlim(ax, [0 tm(end)]); yticks(ax, 0:30:180);
xlabel(ax, 'Minutes from mission start'); ylabel(ax, 'Angle [deg]');
title(ax, 'Sun angle over one orbit (alternate orbit)', 'FontWeight', 'normal');
legend(ax, [h1 h2], {'Sun angle at port', 'Sun angle to +V-bar'}, 'Location', 'northeast', 'FontSize', 7);
text(ax, 2, 45, '30-60 deg band', 'FontSize', 7, 'Color', S.ok);
save_fig(fig, F, 'target_spinning.png');
end

% =========================================================================
function fig_groundtrack(D, F, S)
G = readtable(fullfile(D, 'ground_stations.csv'));
topo = load('topo.mat');              % base-MATLAB elevation grid (coastlines)
fig = figure('Units', 'centimeters', 'Position', [2 2 27 10]);
tl = tiledlayout(fig, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
ttl = {'Given orbit (10:30 going north)', 'Alternate orbit (10:30 going south)'};
cases = {'A', 'B'};
for c = 1:2
    T = readmatrix(fullfile(D, ['groundtrack_' cases{c} '.csv']));
    ax = nexttile(tl); hold(ax, 'on');
    lon = [0:359] - 0.5; lon(lon > 180) = lon(lon > 180) - 360; %#ok<NBRAK>
    [lon_s, idx] = sort(lon);
    contour(ax, lon_s, -89.5:89.5, topo.topo(:, idx), [0 0], 'Color', [0.55 0.55 0.55], 'LineWidth', 0.5);
    plot(ax, T(1:3:end,3), T(1:3:end,2), '.', 'Color', [S.grey 0.25], 'MarkerSize', 1);
    g = T(:,4) == 1;
    plot(ax, T(g,3), T(g,2), '.', 'Color', S.ill, 'MarkerSize', 2);
    % 5-deg station footprints
    Re = 6378.137; rs = Re + 550; el = deg2rad(5);
    lam = pi/2 - el - asin(Re/rs*cos(el));
    az = linspace(0, 2*pi, 361);
    for k = 1:height(G)
        la0 = deg2rad(G.lat_deg(k)); lo0 = deg2rad(G.lon_deg(k));
        plat = asin(sin(la0)*cos(lam) + cos(la0)*sin(lam)*cos(az));
        plon = lo0 + atan2(sin(az)*sin(lam)*cos(la0), cos(lam) - sin(la0)*sin(plat));
        plon = mod(rad2deg(plon) + 180, 360) - 180; plat = rad2deg(plat);
        brk = [0 find(abs(diff(plon)) > 180) numel(plon)];
        for b = 1:numel(brk)-1
            ii = brk(b)+1:brk(b+1);
            plot(ax, plon(ii), plat(ii), 'Color', S.gs, 'LineWidth', 1.1);
        end
        plot(ax, G.lon_deg(k), G.lat_deg(k), '^', 'MarkerFaceColor', S.gs, 'MarkerEdgeColor', 'w', 'MarkerSize', 7);
        text(ax, G.lon_deg(k) + 4, G.lat_deg(k) - 6, G.name{k}, 'FontSize', 7, 'Color', S.gs, 'FontWeight', 'bold');
    end
    w = T(:,5) == 1;
    plot(ax, T(w,3), T(w,2), '.', 'Color', S.ok, 'MarkerSize', 9);
    xlim(ax, [-180 180]); ylim(ax, [-90 90]); xticks(ax, -180:60:180); yticks(ax, -90:30:90);
    xlabel(ax, 'Longitude [deg]'); if c == 1, ylabel(ax, 'Latitude [deg]'); end
    title(ax, ttl{c}, 'FontWeight', 'normal'); box(ax, 'on');
end
hl = [plot(nan, nan, 's', 'MarkerFaceColor', S.ill, 'MarkerEdgeColor', 'none'), ...
      plot(nan, nan, '-', 'Color', S.gs), plot(nan, nan, 's', 'MarkerFaceColor', S.ok, 'MarkerEdgeColor', 'none')];
legend(hl, {'Sunlit and port at 30-60 deg', '5 deg station footprint', 'Valid docking window'}, ...
    'Location', 'southoutside', 'Orientation', 'horizontal', 'FontSize', 8);
save_fig(fig, F, 'ground_track.png');
end

% =========================================================================
function fig_gantt(D, F, S, tag, ttl)
I = readmatrix(fullfile(D, ['gantt_intervals_' tag '.csv']));
labels = [{'Sunlit (no eclipse)', 'Illumination 30-60 deg'}, strcat({'GS '}, S.stations), {'VALID WINDOW (>= 9 min)'}];
cols = {S.sun, S.ill, S.gs, S.gs, S.gs, S.gs};
fig = figure('Units', 'centimeters', 'Position', [2 2 27 10.5]);
tlg = tiledlayout(fig, 1, 1, 'Padding', 'compact');
ax = nexttile(tlg); hold(ax, 'on');
n = 6;
for ty = 1:6
    iv = I(I(:,1) == ty, 2:3);
    bars(ax, jul_day(iv, S), n + 1 - ty, 0.7, cols{ty});
end
W = I(I(:,1) == 7, 2:3);
NM = I(I(:,1) == 8, 2:3);
for k = 1:size(W,1)
    x = jul_day(W(k,1), S);
    bars(ax, jul_day(W(k,:), S) + [0 0.01], 0, 0.7, S.ok);   % widened for visibility
    xline(ax, x, '--', 'Color', S.ok, 'LineWidth', 1);
    dt = S.epoch + seconds(W(k,1));
    text(ax, x + 0.04, 0, {sprintf('W%d', k), datestr(dt, 'dd mmm HH:MM')}, 'FontSize', 7.5, ...
        'Color', S.ok, 'HorizontalAlignment', 'left', 'VerticalAlignment', 'middle', 'FontWeight', 'bold', ...
        'BackgroundColor', 'w', 'Margin', 0.5);
end
if isempty(W)
    text(ax, 15.27, 0, 'NO VALID DOCKING WINDOW (all constraints >= 9 min)', 'Color', S.bad, ...
        'FontWeight', 'bold', 'HorizontalAlignment', 'center', 'FontSize', 9, 'BackgroundColor', 'w');
    for k = 1:size(NM,1)
        x = jul_day(NM(k,1), S);
        bars(ax, jul_day(NM(k,:), S) + [0 0.01], 0, 0.7, S.bad);
        text(ax, x, -0.55, sprintf('%.1f min', (NM(k,2)-NM(k,1))/60), 'FontSize', 7, ...
            'Color', S.bad, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'top');
    end
end
yticks(ax, 0:n); yticklabels(ax, flip(labels));
xlim(ax, jul_day([S.mstart S.mstart + 864000], S)); ylim(ax, [-1 n + 0.6]);
xticks(ax, 10:20); xticklabels(ax, arrayfun(@(d) sprintf('%d Jul', d), 10:20, 'UniformOutput', false));
ax.YGrid = 'off'; xlabel(ax, 'Date (UTC, 2026)');
title(tlg, ttl, 'FontWeight', 'bold', 'FontSize', 10);
save_fig(fig, F, [ternary(tag == 'A', 'given', 'other') '_orbit_timeline.png']);
end

% =========================================================================
function fig_zoom(D, F, S, tag, ttl, prefix)
files = dir(fullfile(D, ['zoom_' tag '_*_meta.txt']));
n = numel(files);
fig = figure('Units', 'centimeters', 'Position', [2 2 27 6.4*n]);
tl = tiledlayout(fig, n, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
for k = 1:n
    Z = readmatrix(fullfile(D, sprintf('zoom_%s_%d.csv', tag, k)));
    m = strsplit(strtrim(fileread(fullfile(D, sprintf('zoom_%s_%d_meta.txt', tag, k)))), ',');
    a = str2double(m{1}); b = str2double(m{2}); st = m{3};
    tmin = @(t) minutes(timeofday(S.epoch + seconds(t)));   % minutes of day UTC
    ax = nexttile(tl); hold(ax, 'on');
    yyaxis(ax, 'left');
    rows = {'Sunlit', 'Illum. 30-60 deg', ['GS ' st], 'All constraints'};
    cols = {S.sun, S.ill, S.gs, S.ok};
    for r = 1:4
        msk = Z(:, 1 + r) == 1;
        e = find(diff([0; msk; 0]) == 1); f = find(diff([0; msk; 0]) == -1) - 1;
        bars(ax, [tmin(Z(e,1)) tmin(Z(f,1)) + 1/60], 5 - r, 0.7, cols{r});
    end
    x0 = tmin(a);
    rectangle(ax, 'Position', [x0, -0.35, 9, 0.7], 'EdgeColor', S.k, 'LineWidth', 1, 'LineStyle', '-');
    hatch_x = x0:0.25:x0 + 9;
    for h = hatch_x(1:end-1)
        plot(ax, [h h + 0.25], [-0.35 0.35], '-', 'Color', [S.k 0.6], 'LineWidth', 0.5);
    end
    ylim(ax, [-0.8 4.6]); yticks(ax, 0:4); yticklabels(ax, [{'9-min approach'}, flip(rows)]);
    ax.YColor = S.k; ax.YGrid = 'off';
    yyaxis(ax, 'right');
    plot(ax, tmin(Z(:,1)), Z(:,6), '-', 'Color', [S.k 0.55], 'LineWidth', 0.7);
    yline(ax, [30 60], ':', 'Color', S.k);
    ylim(ax, [0 180]); ylabel(ax, 'Sun angle at port [deg]'); ax.YColor = S.k;
    xl = [tmin(Z(1,1)) tmin(Z(end,1))]; xlim(ax, xl);
    tk = ceil(xl(1)/5)*5:5:xl(2); xticks(ax, tk);
    xticklabels(ax, arrayfun(@(v) sprintf('%02d:%02d', floor(v/60), mod(round(v), 60)), tk, 'UniformOutput', false));
    d0 = S.epoch + seconds(a); d1 = S.epoch + seconds(b);
    title(ax, sprintf('%s%d   %s - %s UTC   (%.2f min, %s)', prefix, k, datestr(d0, 'dd mmm yyyy HH:MM:SS'), ...
        datestr(d1, 'HH:MM:SS'), (b - a)/60, st), 'FontWeight', 'normal');
    ax.TitleHorizontalAlignment = 'left';
end
xlabel(tl, 'UTC');
title(tl, ttl, 'FontWeight', 'bold', 'FontSize', 10);
save_fig(fig, F, [ternary(tag == 'B', 'other_orbit_windows_zoomed', 'given_orbit_almost') '.png']);
end

function fig_phase_sweep(R, F, S)
% Given orbit: longest stretch with all three conditions for every starting
% position (0-359 deg, from phase_sweep.py). Shows that a 9-min window exists
% for only a few starting positions, and only by a few seconds.
T   = readtable(fullfile(R, 'phase_sweep_given_orbit.csv'));
u   = T.u0_deg;  L = T.longest_all_conditions_min;
win = T.n_docking_windows > 0;
nW  = sum(win);  need = 9;

fig = figure('Units', 'centimeters', 'Position', [2 2 17 6.3]);
ax  = axes(fig); hold(ax, 'on');
plot(ax, u, L, '-', 'Color', [S.grey 0.9], 'LineWidth', 0.8, 'HandleVisibility', 'off');
scatter(ax, u(~win), L(~win), 8, S.gs, 'filled', 'MarkerFaceAlpha', 0.55);
scatter(ax, u(win),  L(win),  42, S.ok, 'filled', 'MarkerEdgeColor', 'k');
yline(ax, need, '--', 'Color', S.bad, 'LineWidth', 1.3, 'HandleVisibility', 'off');
text(ax, 112, need + 0.04, '9 min needed for the approach', 'FontSize', 8, 'Color', S.bad, 'VerticalAlignment', 'bottom');
scatter(ax, 0, L(u == 0), 46, S.k, 'd', 'filled');
kw = find(win)';
for j = 1:numel(kw)
    k = kw(j);  ha = 'center';  x = u(k);  y = L(k) + 0.12;
    if j < numel(kw) && u(kw(j + 1)) - u(k) < 20, y = L(k) + 0.42; end  % lift when a neighbour is close
    if u(k) < 20 || (j > 1 && u(k) - u(kw(j - 1)) < 20), ha = 'left'; x = u(k) + 3; end
    if u(k) > 330, ha = 'right'; x = u(k) + 2; end
    text(ax, x, y, sprintf('%d deg: %.0f s', u(k), L(k) * 60), 'FontSize', 7.5, ...
         'HorizontalAlignment', ha, 'VerticalAlignment', 'bottom', ...
         'Color', S.ok * 0.7, 'FontWeight', 'bold');
end
xlim(ax, [0 360]); xticks(ax, 0:30:360); ylim(ax, [5.4 9.85]); yticks(ax, 6:1:9);
xlabel(ax, 'Starting position of the target along its orbit on 1 Jul 2026 [deg from the node]');
ylabel(ax, 'Longest stretch [min]');
title(ax, sprintf('Given orbit: a 9-min window is possible for only %d of %d starting positions (%.1f%%)', ...
      nW, numel(u), 100 * nW / numel(u)), 'FontSize', 9);
legend(ax, {'No window', 'Window (Wellington)', sprintf('Start at the node: %.2f min', L(u == 0))}, ...
       'Location', 'south', 'Orientation', 'horizontal', 'FontSize', 7.5, 'Box', 'on');
save_fig(fig, F, 'given_orbit_start_sweep.png');
end

function out = ternary(c, a, b)
if c, out = a; else, out = b; end
end

% =========================================================================
function [T, M, meta] = p2_load(D)
T = readmatrix(fullfile(D, 'p2_trajectory.csv'));
M = readtable(fullfile(D, 'p2_maneuvers.csv'), 'TextType', 'string');
meta = readtable(fullfile(D, 'p2_meta.csv'));
end

function fig_p2_trajectory(D, F, S)
[T, M, meta] = p2_load(D);
fig = figure('Units', 'centimeters', 'Position', [2 2 27 10]);
tl = tiledlayout(fig, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
ax = nexttile(tl); hold(ax, 'on');
d1 = readmatrix(fullfile(D, 'p2_drift_1.csv')); d2 = readmatrix(fullfile(D, 'p2_drift_2.csv'));
th = linspace(0, 2*pi, 200);
patch(ax, 10*cos(th), 10*sin(th), S.bad, 'FaceAlpha', 0.06, 'EdgeColor', S.bad, 'LineStyle', ':');
h1 = plot(ax, d1(1:1500,2), d1(1:1500,1), '--', 'Color', [0.30 0.55 0.80], 'LineWidth', 1);
h2 = plot(ax, d2(1:1500,2), d2(1:1500,1), '--', 'Color', [0.95 0.55 0.20], 'LineWidth', 1);
h0 = plot(ax, T(:,3), T(:,2), '-', 'Color', S.gs, 'LineWidth', 2.4);
imp = M(M.kind == "impulse", :);
lab = containers.Map({'M1', 'M2', 'M3'}, {'M1 (S0)', 'M2 (HP1)', 'M3/M4 (HP2)'});
off = containers.Map({'M1', 'M2', 'M3'}, {[4 7], [4 9], [-4 -12]});
for k = 1:height(imp)
    [~, i] = min(abs(T(:,1) - imp.t_s(k)));
    plot(ax, T(i,3), T(i,2), 'o', 'MarkerFaceColor', S.bad, 'MarkerEdgeColor', 'w', 'MarkerSize', 7);
    if isKey(lab, char(imp.id(k)))
        o = off(char(imp.id(k)));
        text(ax, T(i,3) + o(1), T(i,2) + o(2), lab(char(imp.id(k))), 'Color', S.bad, 'FontSize', 8, 'FontWeight', 'bold');
    end
end
plot(ax, 0, 0, 's', 'MarkerFaceColor', S.k, 'MarkerEdgeColor', S.k, 'MarkerSize', 10);
text(ax, -30, 7, 'Target', 'FontSize', 8);
quiver(ax, 0, 0, 25, 0, 0, 'Color', S.ill, 'LineWidth', 1.4, 'MaxHeadSize', 0.6);
text(ax, 34, 19, 'docking axis (+V-bar)', 'Color', S.ill, 'FontSize', 7);
axis(ax, 'equal'); xlim(ax, [-60 160]); ylim(ax, [-110 60]);
xlabel(ax, 'Along-track y (+V-bar) [m]'); ylabel(ax, 'Radial x (+R-bar, up) [m]');
title(ax, 'Approach in the orbital plane (target LVLH)', 'FontWeight', 'normal');
legend(ax, [h0 h1 h2], {'Planned path', 'Free drift if M2 fails', 'Free drift if radial thrust fails at HP1'}, ...
    'Location', 'northeast', 'FontSize', 7);

ax = nexttile(tl); hold(ax, 'on');
patch(ax, [meta.t_m3 meta.t_m4 meta.t_m4 meta.t_m3], [-100 -100 160 160], S.ok, 'FaceAlpha', 0.12, 'EdgeColor', 'none');
patch(ax, [meta.win_len 600 600 meta.win_len], [-100 -100 160 160], S.k, 'FaceAlpha', 0.08, 'EdgeColor', 'none');
p = plot(ax, T(:,1), T(:,2:4), 'LineWidth', 1.6);
p(1).Color = [0.20 0.45 0.75]; p(2).Color = [0.95 0.50 0.10]; p(3).Color = [0.20 0.65 0.30];
r = plot(ax, T(:,1), vecnorm(T(:,2:4), 2, 2), 'k--', 'LineWidth', 1);
for k = 1:height(imp)
    xline(ax, imp.t_s(k), ':', imp.id(k), 'Color', S.bad, 'LabelVerticalAlignment', 'top', 'FontSize', 7);
end
text(ax, meta.t_m3 + 3, -85, 'hold HP2', 'FontSize', 7, 'Color', S.ok);
text(ax, meta.win_len + 4, 0, {'window', 'closed'}, 'FontSize', 7);
xlim(ax, [0 600]); ylim(ax, [-100 160]);
xlabel(ax, 'Time from window opening [s]'); ylabel(ax, 'Relative position [m]');
title(ax, 'Relative position history in window W1', 'FontWeight', 'normal');
legend(ax, [p; r], {'x radial', 'y along-track', 'z cross-track', 'range'}, 'Location', 'east', 'FontSize', 7);
save_fig(fig, F, 'approach_path.png');
end

function fig_p2_3d(D, F, S)
[T, M, meta] = p2_load(D);
fig = figure('Units', 'centimeters', 'Position', [2 2 16 12]);
ax = axes(fig); hold(ax, 'on');
plot3(ax, T(:,3), T(:,4), T(:,2), '-', 'Color', S.gs, 'LineWidth', 2.4);
imp = M(M.kind == "impulse", :);
for k = 1:height(imp)
    [~, i] = min(abs(T(:,1) - imp.t_s(k)));
    plot3(ax, T(i,3), T(i,4), T(i,2), 'o', 'MarkerFaceColor', S.bad, 'MarkerEdgeColor', 'w', 'MarkerSize', 7);
    if imp.id(k) == "M2"
        text(ax, T(i,3) + 3, T(i,4), T(i,2) + 7, 'M2 (HP1)', 'FontSize', 8, 'Color', S.bad, 'FontWeight', 'bold');
    elseif imp.id(k) == "M3"
        text(ax, T(i,3), T(i,4), T(i,2) - 9, 'M3/M4 (HP2)', 'FontSize', 8, 'Color', S.bad, 'FontWeight', 'bold', 'HorizontalAlignment', 'right');
    end
end
plot3(ax, 0, 0, 0, 's', 'MarkerFaceColor', S.k, 'MarkerEdgeColor', S.k, 'MarkerSize', 10);
quiver3(ax, 0, 0, 0, 30*meta.ax_y, 30*meta.ax_z, 30*meta.ax_x, 0, 'Color', S.ill, 'LineWidth', 2);
text(ax, 31*meta.ax_y, 31*meta.ax_z - 3, 31*meta.ax_x + 14, 'docking axis', 'Color', S.ill, 'FontSize', 8);
quiver3(ax, 0, 0, 0, 45*meta.sun_y, 45*meta.sun_z, 45*meta.sun_x, 0, 'Color', S.sun, 'LineWidth', 2);
text(ax, 46*meta.sun_y, 46*meta.sun_z, 46*meta.sun_x, 'Sun (W1 start)', 'Color', [0.65 0.45 0.05], 'FontSize', 8);
text(ax, T(1,3) - 4, T(1,4), T(1,2) - 8, 'M1 at S0 (-80, 120, 20) m', 'FontSize', 8, 'Color', S.bad, 'HorizontalAlignment', 'right');
plot3(ax, T(:,3), T(:,4), -100*ones(size(T,1),1), ':', 'Color', S.grey);   % ground shadow of the path
grid(ax, 'on'); box(ax, 'on'); daspect(ax, [1 1 1]);
xlim(ax, [-10 130]); ylim(ax, [-25 30]); zlim(ax, [-100 45]); view(ax, -38, 18);
xlabel(ax, 'y along-track [m]'); ylabel(ax, 'z cross-track [m]'); zlabel(ax, 'x radial [m]');
title(ax, '3-D approach, docking axis and Sun direction', 'FontWeight', 'normal');
save_fig(fig, F, 'approach_3d.png');
end

function fig_p2_dv(D, F, S)
[~, M, meta] = p2_load(D);
Tr = readmatrix(fullfile(D, 'p2_trade.csv'));
M = M(M.dv_mag > 1e-4, :);
fig = figure('Units', 'centimeters', 'Position', [2 2 27 8.5]);
tl = tiledlayout(fig, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
ax = nexttile(tl); hold(ax, 'on');
b = bar(ax, categorical(M.id, M.id), M.dv_mag, 0.65, 'FaceColor', 'flat', 'EdgeColor', 'none');
for k = 1:height(M)
    if M.kind(k) == "impulse", b.CData(k,:) = S.gs; else, b.CData(k,:) = S.ill; end
end
text(ax, 1:height(M), M.dv_mag + 0.015, compose('%.3f', M.dv_mag), 'HorizontalAlignment', 'center', 'FontSize', 8);
dv = char(916);   % Greek capital delta, rendered without the TeX interpreter
ylabel(ax, [dv 'v [m/s]'], 'Interpreter', 'none'); ylim(ax, [0 0.7]);
title(ax, sprintf('%sv per manoeuvre (total %.3f m/s)', dv, meta.total_dv), 'FontWeight', 'normal', 'Interpreter', 'none');
hl = [bar(ax, nan, nan, 'FaceColor', S.gs), bar(ax, nan, nan, 'FaceColor', S.ill)];
legend(ax, hl, {'Impulsive', 'Continuous (forced straight line)'}, 'FontSize', 7);

ax = nexttile(tl); hold(ax, 'on');
plot(ax, Tr(:,1), Tr(:,2), 'Color', S.gs, 'LineWidth', 2);
[~, i] = min(abs(Tr(:,1) - meta.T1));
plot(ax, Tr(i,1), Tr(i,2), 'o', 'MarkerFaceColor', S.bad, 'MarkerEdgeColor', 'w', 'MarkerSize', 8);
[mn, j] = min(Tr(:,2));
plot(ax, Tr(j,1), mn, 'o', 'MarkerFaceColor', S.ok, 'MarkerEdgeColor', 'w', 'MarkerSize', 8);
text(ax, Tr(i,1) + 25, Tr(i,2), sprintf('selected T1 = %d s: %.2f m/s\n(window-limited)', meta.T1, Tr(i,2)), 'FontSize', 8, 'Color', S.bad, 'Interpreter', 'none');
text(ax, Tr(j,1) - 170, mn + 0.25, sprintf('minimum %.2f m/s at %d s', mn, Tr(j,1)), 'FontSize', 8, 'Color', S.ok, 'HorizontalAlignment', 'center');
ylim(ax, [0 3]); xlabel(ax, ['Transfer time S0 ' char(8594) ' HP1, T1 [s]'], 'Interpreter', 'none');
ylabel(ax, [dv 'v(M1) + ' dv 'v(M2) [m/s]'], 'Interpreter', 'none');
title(ax, 'Transfer-time trade (CW two-impulse)', 'FontWeight', 'normal');
save_fig(fig, F, 'fuel_used.png');
end

function fig_p2_cam(D, F, S)
N = readtable(fullfile(D, 'p2_cam_names.csv'), 'TextType', 'string');
fig = figure('Units', 'centimeters', 'Position', [2 2 17 11]);
ax = axes(fig); hold(ax, 'on');
cc = lines(height(N)); h = gobjects(height(N), 1);
for k = 1:height(N)
    R = readmatrix(fullfile(D, sprintf('p2_cam_%d.csv', k)));
    lw = 1; if contains(N.name(k), "Posigrade (+V)"), lw = 2.6; end
    h(k) = plot(ax, R(:,2), R(:,1), 'Color', cc(k,:), 'LineWidth', lw);
end
plot(ax, 0, 0, 's', 'MarkerFaceColor', S.k, 'MarkerEdgeColor', S.k, 'MarkerSize', 8);
plot(ax, 10, 0, 'o', 'MarkerFaceColor', S.bad, 'MarkerEdgeColor', 'w');
axis(ax, 'equal'); xlabel(ax, 'Along-track y [m]'); ylabel(ax, 'Radial x [m]');
title(ax, 'CAM options from HP2 (0.1 m/s, one orbit of free drift)', 'FontWeight', 'normal');
legend(ax, h, compose('%s: min %.1f m', N.name, N.min_range_m), 'Location', 'southoutside', 'NumColumns', 2, 'FontSize', 7);
save_fig(fig, F, 'escape_burns.png');
end

function fig_p2_sunaxes(D, F, S)
A = readmatrix(fullfile(D, 'p2_sun_angle_axes.csv'));
fig = figure('Units', 'centimeters', 'Position', [2 2 17 8.5]);
ax = axes(fig); hold(ax, 'on');
patch(ax, [0 A(end,1) A(end,1) 0], [30 30 60 60], S.ok, 'FaceAlpha', 0.15, 'EdgeColor', 'none');
nm = {'+V-bar', '-V-bar', '-R-bar (nadir)', '+R-bar (zenith)', '+H-bar', '-H-bar', 'Selected: +V-bar, 5 deg cant to -H'};
cc = [0.95 0.50 0.10; 0.6 0.6 0.6; 0.20 0.45 0.75; 0.55 0.35 0.65; 0.4 0.4 0.4; 0.75 0.75 0.75; S.ok];
h = gobjects(7, 1);
for k = 1:7
    lw = 1.1; if k == 7, lw = 2.8; end
    h(k) = plot(ax, A(:,1), A(:,k+1), 'Color', cc(k,:), 'LineWidth', lw);
end
ylim(ax, [0 180]); yticks(ax, 0:30:180); xlim(ax, [0 A(end,1)]);
xlabel(ax, 'Time from window W1 opening [s]'); ylabel(ax, 'Sun angle at docking port [deg]');
title(ax, 'Sun angle for candidate docking axes during the approach', 'FontWeight', 'normal');
legend(ax, h, nm, 'Location', 'eastoutside', 'FontSize', 7);
save_fig(fig, F, 'sun_on_port.png');
end

% =========================================================================
function fig_funnel(R, F, S)
% How many 9-minute chances are left after each condition is added
orb = {'A_LTAN', 'B_LTDN'};  nm = {'Given orbit (10:30 north)', 'Alternate orbit (10:30 south)'};
N = zeros(2, 4);
for o = 1:2
    P = readtable(fullfile(R, orb{o}, 'ground_station_passes.csv'), 'TextType', 'string');
    I = readtable(fullfile(R, orb{o}, 'illumination_intervals.csv'), 'TextType', 'string');
    W = readtable(fullfile(R, orb{o}, 'docking_windows.csv'), 'TextType', 'string');
    N(o, :) = [sum(P.meets_9min == "YES"), sum(I.duration_s >= 540), ...
               sum(I.duration_s >= 540 & I.sunlit_throughout == "YES"), height(W)];
end
fig = figure('Units', 'centimeters', 'Position', [2 2 17 7.5]);
ax = axes(fig); hold(ax, 'on');
b = bar(ax, N', 0.8, 'EdgeColor', 'none');
b(1).FaceColor = S.gs; b(2).FaceColor = S.ok;
for o = 1:2
    xt = b(o).XEndPoints;
    text(ax, xt, N(o, :) + 3, string(N(o, :)), 'HorizontalAlignment', 'center', 'FontSize', 8, 'FontWeight', 'bold');
end
xticks(ax, 1:4);
ax.XTickLabelRotation = 0;  ax.TickLabelInterpreter = 'tex';
lab = {'Station pass\newline9 min or more', 'Port lit at 30-60 deg\newlinefor 9 min', ...
       'and target not\newlinein shadow', 'All three together\newline(windows)'};
xticklabels(ax, lab);
ylabel(ax, 'Number found, 10-20 Jul 2026'); ylim(ax, [0 150]);
title(ax, 'How many 9-minute chances are left as each condition is added', 'FontWeight', 'normal');
legend(ax, nm, 'Location', 'northeast', 'FontSize', 8);
save_fig(fig, F, 'chances_left.png');
end

function fig_passes(R, F, S)
% Length of every station pass against its highest elevation
orb = {'A_LTAN', 'B_LTDN'};  ttl = {'Given orbit (10:30 north)', 'Alternate orbit (10:30 south)'};
cc = [S.gs; S.bad; S.ok; S.sun];  mk = {'o', 's', '^', 'd'};
fig = figure('Units', 'centimeters', 'Position', [2 2 27 8.5]);
tl = tiledlayout(fig, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
for o = 1:2
    P = readtable(fullfile(R, orb{o}, 'ground_station_passes.csv'), 'TextType', 'string');
    ax = nexttile(tl); hold(ax, 'on');
    h = gobjects(4, 1);
    for s = 1:4
        q = P.station == S.stations{s};
        h(s) = scatter(ax, P.max_elevation_deg(q), P.duration_min(q), 18, cc(s, :), mk{s}, 'filled', 'MarkerFaceAlpha', 0.75);
    end
    yline(ax, 9, '--', 'Color', S.k, 'LineWidth', 1.1, 'HandleVisibility', 'off');
    text(ax, 88, 9.1, '9 min needed', 'FontSize', 7.5, 'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom');
    xlim(ax, [0 90]); ylim(ax, [0 10.5]); xticks(ax, 0:15:90);
    xlabel(ax, 'Highest elevation in the pass [deg]'); ylabel(ax, 'Pass length [min]');
    title(ax, sprintf('%s: %d passes, %d of 9 min or more', ttl{o}, height(P), sum(P.meets_9min == "YES")), 'FontWeight', 'normal');
    legend(ax, h, S.stations, 'Location', 'southeast', 'FontSize', 7);
end
save_fig(fig, F, 'station_passes.png');
end

function fig_p2_range(D, F, S)
% Distance to the target and closing speed during the approach in W1
[~, M, meta] = p2_load(D);
T = readmatrix(fullfile(D, 'p2_trajectory.csv'));
t = T(:, 1);  r = vecnorm(T(:, 2:4), 2, 2);
v = vecnorm([gradient(T(:, 2), t), gradient(T(:, 3), t), gradient(T(:, 4), t)], 2, 2);
fig = figure('Units', 'centimeters', 'Position', [2 2 27 8]);
tl = tiledlayout(fig, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
burns = M.t_s(M.kind == "impulse" & M.dv_mag > 1e-4);
ids   = M.id(M.kind == "impulse" & M.dv_mag > 1e-4);
for k = 1:2
    ax = nexttile(tl); hold(ax, 'on');
    if k == 1, y = r; yl = 'Distance to target [m]'; tt = 'Distance to the target';
    else,      y = v; yl = 'Speed relative to target [m/s]'; tt = 'Relative speed'; end
    patch(ax, [meta.t_contact meta.win_len meta.win_len meta.t_contact], [0 0 1 1] * max(y) * 1.15, S.ok, 'FaceAlpha', 0.12, 'EdgeColor', 'none');
    plot(ax, t, y, 'Color', S.gs, 'LineWidth', 1.8);
    xline(ax, meta.win_len, '-', 'Window closes', 'Color', S.bad, 'FontSize', 7, 'LabelVerticalAlignment', 'top', 'LabelHorizontalAlignment', 'left');
    for j = 1:numel(burns)
        xline(ax, burns(j), ':', ids(j), 'Color', S.k, 'FontSize', 7, 'LabelVerticalAlignment', 'top');
    end
    xlim(ax, [0 meta.win_len + 10]); ylim(ax, [0 max(y) * 1.15]);
    xlabel(ax, 'Time from window W1 opening [s]'); ylabel(ax, yl);
    title(ax, tt, 'FontWeight', 'normal');
end
text(nexttile(tl, 1), meta.t_contact - 5, max(r) * 0.55, sprintf('contact at %d s,\n%d s spare', meta.t_contact, meta.win_len - meta.t_contact), ...
     'FontSize', 7.5, 'HorizontalAlignment', 'right', 'Color', S.ok * 0.7);
save_fig(fig, F, 'approach_distance_speed.png');
end

% =========================================================================
function fig_gmat_eclipse(R, F, S)
% Shadow length of every orbit, read from the GMAT eclipse results
orb = {'A_LTAN', 'B_LTDN'};  nm = {'Given orbit (10:30 north)', 'Alternate orbit (10:30 south)'};
cc = [S.gs; S.ok];
fig = figure('Units', 'centimeters', 'Position', [2 2 17 6.5]);
ax = axes(fig); hold(ax, 'on');
for o = 1:2
    E = readtable(fullfile(R, orb{o}, 'eclipse_windows.csv'), 'TextType', 'string', 'VariableNamingRule', 'preserve');
    t = datetime(E{:, 2}, 'InputFormat', 'yyyy-MM-dd HH:mm:ss');
    d = days(t - datetime(2026, 7, 10)) + 10;
    plot(ax, d, E.total_duration_min, '.-', 'Color', cc(o, :), 'MarkerSize', 7, ...
         'DisplayName', sprintf('%s: %d eclipses', nm{o}, height(E)));
end
xlim(ax, [10 20]); xticks(ax, 10:20); ylim(ax, [33.3 35]);
xlabel(ax, 'Day of July 2026'); ylabel(ax, 'Time in shadow per orbit [min]');
title(ax, 'Eclipse length from GMAT for every orbit, 10-20 Jul 2026', 'FontWeight', 'normal');
legend(ax, 'Location', 'south', 'FontSize', 8);
save_fig(fig, F, 'gmat_eclipse_length.png');
end

% =========================================================================
function fig_gmat_passes_day(R, F, S)
% Number of station passes each day, read from the GMAT contact results
orb = {'A_LTAN', 'B_LTDN'};  ttl = {'Given orbit (10:30 north)', 'Alternate orbit (10:30 south)'};
cc = [S.gs; S.bad; S.ok; S.sun];
fig = figure('Units', 'centimeters', 'Position', [2 2 27 8]);
tl = tiledlayout(fig, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
for o = 1:2
    P = readtable(fullfile(R, orb{o}, 'ground_station_passes.csv'), 'TextType', 'string');
    t = datetime(P.AOS_UTC, 'InputFormat', 'yyyy-MM-dd HH:mm:ss');
    dd = 10 + floor(days(t - datetime(2026, 7, 10, 6, 30, 0)));
    N = zeros(10, 4);
    for k = 1:10
        for s = 1:4
            N(k, s) = sum(dd == 9 + k & P.station == S.stations{s});
        end
    end
    ax = nexttile(tl); hold(ax, 'on');
    b = bar(ax, 10:19, N, 'stacked', 'EdgeColor', 'none');
    for s = 1:4, b(s).FaceColor = cc(s, :); end
    xticks(ax, 10:19); ylim(ax, [0 32]);
    xlabel(ax, 'Mission day (starts 06:30 UTC on the date shown, July 2026)'); ylabel(ax, 'Passes per day');
    title(ax, sprintf('%s: %d passes in total', ttl{o}, height(P)), 'FontWeight', 'normal');
    legend(ax, b, S.stations, 'Location', 'northoutside', 'Orientation', 'horizontal', 'FontSize', 7);
end
save_fig(fig, F, 'gmat_passes_per_day.png');
end

% =========================================================================
function fig_daily_best(R, F, S)
% Longest stretch meeting all conditions on each day, both orbits
orb = {'A_LTAN', 'B_LTDN'};  nm = {'Given orbit (10:30 north)', 'Alternate orbit (10:30 south)'};
days_ = 10:20;  B = zeros(numel(days_), 2);
for o = 1:2
    N = readtable(fullfile(R, orb{o}, 'near_miss_intervals.csv'), 'TextType', 'string');
    d = day(datetime(N.start_UTC, 'InputFormat', 'yyyy-MM-dd HH:mm:ss'));
    for k = 1:numel(days_)
        q = d == days_(k);
        if any(q), B(k, o) = max(N.all_constraints_duration_min(q)); end
    end
end
fig = figure('Units', 'centimeters', 'Position', [2 2 17 7.5]);
ax = axes(fig); hold(ax, 'on');
b = bar(ax, days_, B, 0.85, 'EdgeColor', 'none');
b(1).FaceColor = S.gs; b(2).FaceColor = S.ok;
yline(ax, 9, '--', 'Color', S.bad, 'LineWidth', 1.3, 'HandleVisibility', 'off');
text(ax, 14.5, 9.15, '9 min needed', 'FontSize', 8, 'Color', S.bad, 'VerticalAlignment', 'bottom');
for o = 1:2
    xt = b(o).XEndPoints;  q = B(:, o) >= 9;
    text(ax, xt(q), B(q, o) + 0.2, compose('%.2f', B(q, o)), 'HorizontalAlignment', 'center', 'FontSize', 7.5, 'FontWeight', 'bold');
end
xticks(ax, days_); xlim(ax, [9.4 20.6]); ylim(ax, [0 11]);
xlabel(ax, 'UTC date, July 2026 (the period ends at 06:30 on 20 Jul)');
ylabel(ax, 'Longest stretch [min]');
title(ax, 'Longest stretch each day with all three conditions met', 'FontWeight', 'normal');
legend(ax, nm, 'Location', 'northeast', 'FontSize', 8);
save_fig(fig, F, 'best_stretch_per_day.png');
end

% =========================================================================
function fig_assumption_effect(R, F, S)
% How each assumption changes the longest stretch (given orbit, formula model)
C = readtable(fullfile(R, 'sensitivity_cases.csv'), 'TextType', 'string');
u0 = startsWith(C{:, 1}, "Initial argument of latitude");
lab = ["Baseline (as assumed)"; "Exact J2 run, 550 km as instantaneous"; "Partial shadow counted as sunlit"; ...
       "Station limit 0 deg instead of 5 deg"; "Attitude quaternion read the other way"; ...
       "Other start positions (30-330 deg)"; "Alternate orbit (10:30 south)"];
v0 = C.longest_all_constraint_interval_min(~u0);  st0 = C.station(~u0);  nw0 = C.n_docking_windows(~u0);
uv = C.longest_all_constraint_interval_min(u0);
v = [v0(1:5); max(uv); v0(6)];  st = [st0(1:5); "Wellington"; st0(6)];  nw = [nw0(1:5); sum(C.n_docking_windows(u0)); nw0(6)];
n = numel(v);  y = n:-1:1;
fig = figure('Units', 'centimeters', 'Position', [2 2 17 7.5]);
ax = axes(fig); hold(ax, 'on');
xline(ax, 9, '--', 'Color', S.bad, 'LineWidth', 1.3, 'Layer', 'bottom');
text(ax, 9.05, n + 0.55, '9 min needed', 'FontSize', 8, 'Color', S.bad);
for k = 1:n
    c = ternary(v(k) >= 9, S.ok, S.gs);
    barh(ax, y(k), v(k), 0.6, 'FaceColor', c, 'EdgeColor', 'none');
    if k == 6
        plot(ax, [min(uv) max(uv)], [y(k) y(k)], '-', 'Color', S.k, 'LineWidth', 1.2);
        txt = sprintf('%.2f-%.2f min (%s)', min(uv), max(uv), st(k));
    else
        txt = sprintf('%.2f min (%s)', v(k), st(k));
    end
    if nw(k) > 0, txt = sprintf('%s, %d windows', txt, nw(k)); end
    text(ax, v(k) + 0.15, y(k), txt, 'FontSize', 7.5, 'VerticalAlignment', 'middle', 'BackgroundColor', 'w', 'Margin', 0.5);
end
yticks(ax, 1:n); yticklabels(ax, flip(lab)); ylim(ax, [0.4 n + 0.8]); xlim(ax, [0 13.5]);
xlabel(ax, 'Longest stretch meeting all conditions [min]');
title(ax, 'Effect of each assumption on the given-orbit result (formula model)', 'FontWeight', 'normal');
save_fig(fig, F, 'assumption_effect.png');
end

% =========================================================================
function fig_lit_latitude(D, F, S)
% Where the target is when the port is lit (30-60 deg) and the target is in sunlight
G = readtable(fullfile(D, 'ground_stations.csv'), 'TextType', 'string');
Re = 6378.137; rs = Re + 550; el = deg2rad(5);
lam = rad2deg(pi/2 - el - asin(Re/rs*cos(el)));      % ground reach of a 5 deg station
fig = figure('Units', 'centimeters', 'Position', [2 2 17 8]);
ax = axes(fig); hold(ax, 'on');
cases = {'A', 'B'};  cc = [S.gs; S.ok];
nm = {'Given orbit (10:30 north)', 'Alternate orbit (10:30 south)'};
edges = -90:5:90;
for c = 1:2
    T = readmatrix(fullfile(D, ['groundtrack_' cases{c} '.csv']));
    g = T(:, 4) == 1;
    hrs = histcounts(T(g, 2), edges) * 10 / 3600;     % 10 s samples -> hours
    stairs(ax, edges, [hrs hrs(end)], 'Color', cc(c, :), 'LineWidth', 1.6, 'DisplayName', nm{c});
end
yl = 16;
nmcol = G.Properties.VariableNames{1};
for k = 1:height(G)
    patch(ax, G.lat_deg(k) + lam*[-1 1 1 -1], [0 0 yl yl], S.grey, 'FaceAlpha', 0.12, 'EdgeColor', 'none', 'HandleVisibility', 'off');
    xline(ax, G.lat_deg(k), ':', 'Color', S.k, 'HandleVisibility', 'off');
    text(ax, G.lat_deg(k) + 1, yl*0.97, G.(nmcol)(k), 'Rotation', 90, 'FontSize', 7, 'HorizontalAlignment', 'right', 'VerticalAlignment', 'top');
end
sug = {-72.0, 'Troll (suggested)'; -53.2, 'Punta Arenas (suggested)'};
for k = 1:2
    xline(ax, sug{k, 1}, '--', 'Color', S.bad, 'HandleVisibility', 'off');
    text(ax, sug{k, 1} + 1, yl*0.97, sug{k, 2}, 'Rotation', 90, 'FontSize', 7, 'Color', S.bad, 'HorizontalAlignment', 'right', 'VerticalAlignment', 'top');
end
xlim(ax, [-90 90]); xticks(ax, -90:15:90); ylim(ax, [0 yl]);
xlabel(ax, 'Latitude of the target [deg]   (grey band = area each station can see at 5 deg)');
ylabel(ax, 'Hours in the 10 days');
title(ax, 'Where the target is when its port is lit at 30-60 deg and it is in sunlight', 'FontWeight', 'normal');
legend(ax, 'Location', 'northoutside', 'Orientation', 'horizontal', 'FontSize', 8);
save_fig(fig, F, 'lit_port_latitude.png');
end

% =========================================================================
function fig_p2_xyz(D, F, S)
% Chaser position components in LVLH during the approach
[T, M, ~] = p2_load(D);
t = T(:, 1);
fig = figure('Units', 'centimeters', 'Position', [2 2 17 7]);
ax = axes(fig); hold(ax, 'on');
plot(ax, t, T(:, 2), 'Color', S.bad, 'LineWidth', 1.6, 'DisplayName', 'x (radial, up)');
plot(ax, t, T(:, 3), 'Color', S.gs, 'LineWidth', 1.6, 'DisplayName', 'y (along-track)');
plot(ax, t, T(:, 4), 'Color', S.ok, 'LineWidth', 1.6, 'DisplayName', 'z (cross-track)');
yline(ax, 0, '-', 'Color', S.grey, 'HandleVisibility', 'off');
imp = M(M.kind == "impulse", :);
for k = 1:height(imp)
    xline(ax, imp.t_s(k), ':', imp.id(k), 'Color', S.k, 'HandleVisibility', 'off', 'FontSize', 7, 'LabelVerticalAlignment', 'bottom');
end
xlim(ax, [0 max(t)]);
xlabel(ax, 'Time from window W1 opening [s]'); ylabel(ax, 'Position from the target [m]');
title(ax, 'Chaser position in LVLH during the approach', 'FontWeight', 'normal');
legend(ax, 'Location', 'northeast', 'FontSize', 8);
save_fig(fig, F, 'approach_xyz.png');
end
