% AP with decscription

CT = 1;
type_list = {'Epicardium', 'Mid-myocardial', 'Endocardium'};
type = type_list{CT};
params = [1, 1, 1];

HT = 0.02;
STOPTIME = 380;
HR = 60;
LIM = 50;

% Run vectorized batch solver for a single cell
[t_tmpl, V_tmpl] = TenTusscher2mod_batch(HT, STOPTIME, CT, params, HR);
V_tmpl = V_tmpl(:);

V_min  = min(V_tmpl);
V_max  = max(V_tmpl);
V_half = V_min + 0.5 * (V_max - V_min);

% Automatically detect 50% depolarization and repolarization crossings
idx_dep = find(V_tmpl >= V_half, 1, 'first');
idx_rep = find(V_tmpl(idx_dep:end) <= V_half, 1, 'first') + idx_dep - 1;

t_dep = t_tmpl(idx_dep);
t_rep = t_tmpl(idx_rep);

x_size = @(x) t_dep + (t_rep - t_dep) * x;
y_size = @(y) V_max - (V_max - V_min) * y;
y_base = floor(V_min / 10) * 10; % e.g., -90 mV

figure(23);
clf;
hold on;

% APD50 indicator
plot([t_dep, t_rep], [V_half, V_half], 'g', 'LineWidth', 2.5);
text(x_size(0.5), y_size(0.5), 'APD', ...
    'HorizontalAlignment', 'center', ...
    'VerticalAlignment', 'bottom', ...
    'Color', 'g', ...
    'FontWeight', 'bold', ...
    'FontSize', 12);

% DEP time indicator
plot([t_dep, t_dep], [V_half, y_base], 'b--', 'LineWidth', 1);
text(x_size(0.1), y_size(1.05), 'DEP time', ...
    'HorizontalAlignment', 'center', ...
    'VerticalAlignment', 'bottom', ...
    'Color', 'b', ...
    'FontWeight', 'bold', ...
    'FontSize', 12);

% REP time indicator
plot([t_rep, t_rep], [V_half, y_base], 'r--', 'LineWidth', 1);
text(x_size(1.10), y_size(1.05), 'REP time', ...
    'HorizontalAlignment', 'center', ...
    'VerticalAlignment', 'bottom', ...
    'Color', 'r', ...
    'FontWeight', 'bold', ...
    'FontSize', 12);

% Action potential trace
plot(t_tmpl, V_tmpl, 'k', 'LineWidth', 2.5);
ylabel('Amplitude [mV]', 'FontSize', 15);
xlabel('Time [ms]', 'FontSize', 15);
title(sprintf('AP phases (%s)', type), 'FontWeight', 'bold', 'FontSize', 20);
xlim([-LIM, STOPTIME + LIM]);

% Phase labels
text(x_size(-0.08), y_size(0.60), 'phase 0', 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'FontWeight', 'bold', 'FontSize', 15);
text(x_size(0.10),  y_size(0.25), sprintf('phase 1\nI_{to}'), 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'FontWeight', 'bold', 'FontSize', 15);
text(x_size(0.50),  y_size(0.08), sprintf('phase 2\nI_{Ca}'), 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'FontWeight', 'bold', 'FontSize', 15);
text(x_size(1.15),  y_size(0.60), sprintf('phase 3\nI_{Kr} + I_{Ks}'), 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'FontWeight', 'bold', 'FontSize', 15);
text(x_size(1.30),  y_size(0.95), 'phase 4', 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'FontWeight', 'bold', 'FontSize', 15);

hold off;

%% plot AP LUT

% Generate base 1 ms LUTs for all cell types (CT = 1, 2, 3)
% LUT_all = getApLut_niceApd(140, 415);

% Plotting settings
ct_to_plot = [1, 3];
plot_step  = 40; % [ms] step between plotted templates
type_list  = {'Epicardium', 'Mid-myocardial', 'Endocardium'};

figure(24);
clf;
tiledlayout(1, numel(ct_to_plot), 'TileSpacing', 'compact', 'Padding', 'compact');

for p = 1:numel(ct_to_plot)
    ct  = ct_to_plot(p);
    LUT = LUT_all{ct};

    % Select templates from the 1 ms LUT using plot_step
    all_apds  = [LUT.APD];
    step_dir  = sign(all_apds(end) - all_apds(1));
    if step_dir == 0, step_dir = 1; end
    plot_apds = all_apds(1) : (step_dir * abs(plot_step)) : all_apds(end);

    plot_idx = find(ismember(all_apds, plot_apds));
    n_plot   = numel(plot_idx);

    colors = [linspace(1, 0, n_plot)', zeros(n_plot, 1), linspace(0, 1, n_plot)'];

    nexttile;
    hold on;

    for j = 1:n_plot
        idx = plot_idx(j);
        t   = LUT(idx).t;
        V   = LUT(idx).V;
        apd = LUT(idx).APD;

        if j == 1 || j == n_plot
            plot(t, V, 'Color', colors(j, :), 'LineWidth', 1.2, ...
                'DisplayName', sprintf('APD_{50} = %d ms', apd));
        else
            plot(t, V, 'Color', colors(j, :), 'LineWidth', 1.2, ...
                'HandleVisibility', 'off');
        end
    end

    yline(0.5, '--k', 'Alpha', 0.5, 'HandleVisibility', 'off');
    xlabel('Time [ms]');
    ylabel('Normalized V_m [-]');
    title(sprintf('AP Templates LUT (%s, CT=%d | step %d ms)', ...
        type_list{ct}, ct, plot_step));
    xlim([0, 600]);
    ylim([0, 1]);
    grid on;
    legend('Location', 'southwest');
    hold off;
end
%% SAVE LUT FILE

file_path = fullfile(PROJECT_PATH, "inverseMy", "getApLut", "data", "AP_withAPD_140_415.mat");
save(file_path, "LUT_all");