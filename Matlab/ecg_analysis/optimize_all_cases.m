path = fullfile(DATA_PATH, "Dataset");
N = size(dir(path), 1) - 2; % remove '.' and '..'
EM = struct();
RESULTS = struct();

for signal_types = 3:4
    ref_signal = sprintf('signal_%d', signal_types); % 3 for LV pacing or 4 for RV pacing
    signal_results = cell(0);
    errors_messages = string();
    fprintf("\nProcessing %s\n", ref_signal);

    for subject_num = 11:29
        subject_name = sprintf('subject_%03d', subject_num);
        printProgress(subject_num-10, N-10, subject_name);
        try    
            SubjectPath = fullfile(path, subject_name);
            DATA = readSubject(SubjectPath);
    
            RESULT = process_subject(DATA, ref_signal);
            signal_results{end+1} = RESULT;
        catch ME
            log_str = sprintf("Error in %s: %s", subject_name, error2text(ME));
            errors_messages(end+1, 1) = log_str;
        end
    end
    if signal_types == 3
        EM.LV = errors_messages;
        results_LV = signal_results;
    elseif signal_types == 4
        EM.RV = errors_messages;
        results_RV = signal_results;
    end
end

save(fullfile(DATA_PATH, "Dataset", "optimized_results_LV.mat"), "results_LV");
save(fullfile(DATA_PATH, "Dataset", "optimized_results_RV.mat"), "results_RV");
save(fullfile(DATA_PATH, "Dataset", "errors_messages.mat"), "EM");

%% ------------------------------------------------------------------------
% ----------------------------- ANALYSE SINGLE CASE -----------------------
% -------------------------------------------------------------------------
subject_num = 12; % one step optimizations LV [11, 16] RV [11, 17, 19, 23, 24]

subject_name = sprintf('subject_%03d', subject_num);
path = fullfile(DATA_PATH, "Dataset");
SubjectPath = fullfile(path, subject_name);
DATA = readSubject(SubjectPath);

RESULT_LV = process_subject(DATA, sprintf('signal_%d', 3));
RESULT_RV = process_subject(DATA, sprintf('signal_%d', 4));
show_single_result(subject_name, RESULT_LV, RESULT_RV, PROJECT_PATH);

%%

for i = 1:size(results_RV, 2)
    fprintf("%s steps: %d\n", results_RV{1,i}.subject_name, size(results_RV{1,i}.rep, 2));
end

%% ------------------------------------------------------------------------
% -------------------------------- FUNCTIONS ------------------------------
% -------------------------------------------------------------------------

function show_single_result(subject_name, result_lv, result_rv, project_path)
    % SHOW_SINGLE_RESULT - Visualizes 3D repolarization evolution and 12-lead ECG
    % optimization steps for LV and/or RV pacing results of a single subject.
    %
    % Usage:
    %   show_single_result("subject_015", res_lv, res_rv)
    %   show_single_result("subject_015", res_lv)
    %   show_single_result("subject_015", [], res_rv)

    if nargin < 2, result_lv = []; end
    if nargin < 3, result_rv = []; end

    has_lv = ~isempty(result_lv);
    has_rv = ~isempty(result_rv);
    if ~has_lv && ~has_rv
        error('show_single_result:NoInput', 'At least one of result_lv or result_rv must be provided.');
    end

    qtripy_en = true;
    ecg_en    = true;
    lpass_vis = 5; % Set to 1 to disable extra visualization smoothing

    % =====================================================================
    % 1. ECG SIGNALS VISUALIZATION (SEPARATE FIGURES FOR LV AND RV)
    % =====================================================================
    if ecg_en
        if nargin < 4 || isempty(project_path)
            if evalin('base', 'exist(''PROJECT_PATH'', ''var'')')
                project_path = evalin('base', 'PROJECT_PATH');
            else
                error('show_single_result:MissingProjectPath', ...
                    'PROJECT_PATH not found in base workspace. Pass it as the 4th argument.');
            end
        end

        LAY = loadmat(fullfile(project_path, 'inverseArno', 'BEM', 'inverse', 'mla', 'standard12.mla'));

        if has_lv
            fig_title = sprintf('LV result for %s', string(subject_name));
            plot_ecg_evolution(101, fig_title, result_lv, LAY, lpass_vis);
        end

        if has_rv
            fig_title = sprintf('RV result for %s', string(subject_name));
            plot_ecg_evolution(102, fig_title, result_rv, LAY, lpass_vis);
        end
    end

    % =====================================================================
    % 2. 3D REPOLARIZATION EVOLUTION (TOP TO BOTTOM PER PACING COLUMN)
    % =====================================================================
    if qtripy_en
        n_lv = 0; if has_lv, n_lv = numel(result_lv.rep); end
        n_rv = 0; if has_rv, n_rv = numel(result_rv.rep); end

        n_cols = double(has_lv) + double(has_rv);
        n_rows = max(n_lv, n_rv);

        q = initResult3D();
        q.disable_debounce();
        q.set_panels_number(n_cols, n_rows); % (cols, rows) layout matching vertical stacking
        q.background_color("white");
        q.color_range(200, 400);
        q.text(string(subject_name), [0.45, 0.97]);

        col_idx = 1;
        if has_lv
            plot_3d_column(q, result_lv, "LV", col_idx, n_cols, n_rows);
            col_idx = col_idx + 1;
        end
        if has_rv
            plot_3d_column(q, result_rv, "RV", col_idx, n_cols, n_rows);
        end
    end
end

%% ========================================================================
%  HELPER: PLOT ECG SIGNAL EVOLUTION WITH BLUE SHADING
%  ========================================================================
function plot_ecg_evolution(fig_num, fig_title, res, LAY, lpass_vis)
    num_steps  = numel(res.signal_sim);
    signal_ref = res.signal_ref;

    % Blue shading gradient from light sky blue (init) to deep blue (final)
    c_light = [0.55, 0.82, 0.99];
    c_dark  = [0.05, 0.35, 0.70];
    t_grad  = linspace(0, 1, num_steps)';
    step_colors = c_light + t_grad .* (c_dark - c_light);
    step_lws    = linspace(1.2, 1.8, num_steps);

    fig = figure(fig_num);
    clf(fig);
    set(fig, 'Name', fig_title, 'Color', 'w');
    hold on;

    % Plot bold black reference signal first to initialize layout
    lines_before = findall(fig, 'Type', 'line');
    sigplot(signal_ref, fig_title, LAY, 2.2, 'k', 1);
    ref_lines = setdiff(findall(fig, 'Type', 'line'), lines_before);

    % Overlay each optimization step and apply exact RGB shading
    fprintf('%s | CORR per step:', fig_title);
    for k = 1:num_steps
        sig_k = res.signal_sim{k};
        if lpass_vis > 1
            sig_k = lowpassma(sig_k, lpass_vis);
        end

        lines_before = findall(fig, 'Type', 'line');
        sigplot(sig_k, '', LAY, step_lws(k), 'b', 1);
        new_lines = setdiff(findall(fig, 'Type', 'line'), lines_before);
        set(new_lines, 'Color', step_colors(k, :));

        if k == 1
            fprintf(' init=%.3f', res.corr_sim(k));
        else
            fprintf(' step%d=%.3f', k - 1, res.corr_sim(k));
        end
    end
    fprintf('\n');

    % Bring reference ECG lines to the foreground over simulated curves
    for i = 1:numel(ref_lines)
        uistack(ref_lines(i), 'top');
    end

    % Non-intrusive overlay legend showing shading progression and correlations
    ax_leg = axes(fig, 'Position', [0, 0, 1, 1], 'Visible', 'off', ...
        'HitTest', 'off', 'PickableParts', 'none');
    hold(ax_leg, 'on');

    leg_handles = gobjects(1, num_steps + 1);
    leg_labels  = cell(1, num_steps + 1);

    leg_handles(1) = plot(ax_leg, NaN, NaN, 'Color', 'k', 'LineWidth', 2.2);
    leg_labels{1}  = 'ref';

    for k = 1:num_steps
        leg_handles(k + 1) = plot(ax_leg, NaN, NaN, ...
            'Color', step_colors(k, :), 'LineWidth', step_lws(k));
        if k == 1
            leg_labels{k + 1} = sprintf('init (r=%.3f)', res.corr_sim(k));
        else
            leg_labels{k + 1} = sprintf('%d loop (r=%.3f)', k - 1, res.corr_sim(k));
        end
    end

    legend(ax_leg, leg_handles, leg_labels, 'Location', 'northeast', 'Box', 'on');
end

%% ========================================================================
%  HELPER: PLOT 3D REPOLARIZATION STEPS TOP-TO-BOTTOM IN ONE COLUMN
%  ========================================================================
function plot_3d_column(q, res, pacing_label, col_idx, n_cols, n_rows)
    num_steps = numel(res.rep);
    x_pos     = (col_idx - 1) / n_cols + 0.05;

    for k = 1:num_steps
        q.set_active_panel(col_idx, k);
        q.surface(res.VER, res.TRI);
        q.values(res.rep{k});

        if k == 1
            step_name = "init";
        else
            step_name = sprintf("iter %d", k - 1);
        end

        y_pos = 1 - (k - 1) / n_rows - 0.06;
        label = sprintf("%s %s | corr: %.3f", pacing_label, step_name, res.corr_sim(k));
        q.text(label, [x_pos, y_pos]);
    end
end

function RESULT = process_subject(DATA, ref_signal_name)
    GEOM.type = 'ventricles';
    lead_system = 'xstandard12lead'; % 'x65Nijmegen' 'x12plus3leads' 'xstandard12lead';
    
    available_signals = fieldnames(DATA.SIGNALS.ECG_BEATS.VMEDIANECG);
    if ~ismember(ref_signal_name, available_signals)
        error("SIGNAL %s not found for this subject.", ref_signal_name);
    end
    
    available_signals_info = fieldnames(DATA.SIGNALS.INFO);
    if ~ismember(ref_signal_name, available_signals_info)
        error("INFO for %s not found for this subject.", ref_signal_name);
    end
    
    % =====================================================================
    % SIGNAL PREPROCESSING & MORPHOLOGY (FROM MAPPER MEDIANV)
    % =====================================================================
    mapper_cat = 'x12ECG'; % Change to 'BSM' if using body surface mapping .imap
    
    % Select the first MEDIANV entry that contains a valid medianecg waveform
    median_beats = DATA.MAPPER.(mapper_cat).(ref_signal_name).BEATS.MEDIANV;
    beat_idx = find(arrayfun(@(b) isfield(b.RES, 'medianecg') && ~isempty(b.RES.medianecg), median_beats), 1, 'first');
    if isempty(beat_idx)
        error('No valid medianecg waveform found in DATA.MAPPER.%s.%s.BEATS.MEDIANV.', mapper_cat, ref_signal_name);
    end
    
    mapper_res      = median_beats(beat_idx).RES;
    morph_data      = mapper_res.SPECS;
    onset_qrs       = round(morph_data.onsetqrs);
    end_twave       = round(morph_data.endtwave);
    duration_qrs    = morph_data.qrsduration;
    twave_peak      = morph_data.time_apexT - onset_qrs;
    
    % Build and baseline-correct the cropped Reference Signal
    GEOM.BSM = baselinecor(mapper_res.medianecg(:, onset_qrs:end_twave));
    
    % Build clean SPECS structure, removing unused legacy parameters
    GEOM.SPECS = struct();
    GEOM.SPECS.onsetqrs     = 1; % Start of the cropped matrix
    GEOM.SPECS.onsetp       = 0;
    GEOM.SPECS.signalLength = size(GEOM.BSM, 2);
    GEOM.SPECS.qrstduration = duration_qrs;
    GEOM.SPECS.time_Jpoint  = duration_qrs; % End of QRS relative to start
    GEOM.SPECS.time_apexT   = twave_peak;

    % Geometry matrices
    GEOM.VER        = DATA.VENTR.geom.VER;
    GEOM.ITRI       = DATA.VENTR.geom.ITRI;
    GEOM.AMA        = DATA.VENTR.VEDL.AMA.(lead_system);
    if isfield(DATA.VENTR, 'TVEDL') && isfield(DATA.VENTR.TVEDL, 'AMA') && ...
       isfield(DATA.VENTR.TVEDL.AMA, lead_system)
        GEOM.AMA_tvedl = DATA.VENTR.TVEDL.AMA.(lead_system);
    end
    GEOM.DIST       = DATA.VENTR.DIST3D;
    GEOM.DISTsurf   = DATA.VENTR.DISTsurf;
    GEOM.DIST2W     = DATA.VENTR.DISTanis;
    GEOM.ADJ2W      = DATA.VENTR.ADJanis;   
    GEOM.neigh      = DATA.VENTR.ADJneigh;  
    GEOM.ADJ        = DATA.VENTR.ADJ3D;     
    GEOM.LAY        = loadmat(fullfile(PROJECT_PATH, '\inverseArno\BEM\inverse\mla\standard12.mla'));
    GEOM.RegionIdx  = DATA.GEOM.ventr.segments;
    
    num_nodes           = length(GEOM.VER);
    GEOM.TVER           = zeros(size(GEOM.BSM, 1), 3); % Note: GEOM.BSM is not yet assigned here, consider moving this below GEOM.BSM assignment
    GEOM.purkinjever    = zeros(num_nodes, 1);
    GEOM.Lpurkinjever   = zeros(num_nodes, 1);
    GEOM.Rpurkinjever   = zeros(num_nodes, 1);
    GEOM.Rfreewallver   = zeros(num_nodes, 1);

    % Node type assignment (endoVER: 1 = endocardium -> CT 3, 0 = epicardium -> CT 1)
    if isfield(DATA, 'GEOM') && isfield(DATA.GEOM, 'ventr') && ...
       isfield(DATA.GEOM.ventr, 'endoVER') && ~isempty(DATA.GEOM.ventr.endoVER)
        GEOM.endoVER = DATA.GEOM.ventr.endoVER(:);
        if length(GEOM.endoVER) ~= num_nodes
            warning('process_subject:EndoVERSizeMismatch', ...
                'endoVER length (%d) does not match num_nodes (%d).', length(GEOM.endoVER), num_nodes);
        end
    else
        warning('process_subject:MissingEndoVER', ...
            'Node type array (DATA.GEOM.ventr.endoVER) is missing. Defaulting all nodes to epicardial (CT = 1).');
        GEOM.endoVER = zeros(num_nodes, 1);
    end
    
    % =====================================================================
    % LOOKUP TABLE SETUP
    % =====================================================================
    lut_file_path = fullfile(PROJECT_PATH, "inverseMy", "getApLut", "data", "AP_withAPD_140_415.mat");
    load(lut_file_path, 'LUT_all');
    lower_lim = twave_peak - duration_qrs * 0.25;
    upper_lim = twave_peak + duration_qrs * 0.45;
    
    % Filter each cell type LUT independently for plausible APD templates
    if iscell(LUT_all)
        GEOM.LUT = cell(size(LUT_all));
        for ct = 1:numel(LUT_all)
            if isempty(LUT_all{ct}), continue; end
            sub_lut = LUT_all{ct};
            filtered = sub_lut([sub_lut.APD] > lower_lim & [sub_lut.APD] < upper_lim);
            if isempty(filtered)
                warning('process_subject:EmptyFilteredLUT', ...
                    'APD filtering [%.1f, %.1f] emptied LUT{%d}. Falling back to unfiltered LUT{%d}.', ...
                    lower_lim, upper_lim, ct, ct);
                GEOM.LUT{ct} = sub_lut;
            else
                GEOM.LUT{ct} = filtered;
            end
        end
    else
        % Backward compatibility for flat struct LUT
        GEOM.LUT = LUT([LUT.APD] > lower_lim & [LUT.APD] < upper_lim);
    end
    
    % =====================================================================
    % INITIAL GUESS FOR DEPOLARIZATION & REPOLARIZATION
    % =====================================================================
    % Fetch static mapper depolarization
    init_dep = DATA.MAPPER.x12ECG.(ref_signal_name).BEATS.MEDIANV(1).RES.finaldep;
    if(size(init_dep, 1) ~= num_nodes)
        error("init_dep size (%d,%d) is different than num_nodes (%d)", size(init_dep, 1), size(init_dep, 2), num_nodes);
    end
    
    % Setup Repolarization gradient based on pacing protocol
    if (ref_signal_name == "signal_4") % RV pacing
        gradient_direction = [-1, 0, 0];
    elseif (ref_signal_name == "signal_3") % LV pacing 
        gradient_direction = [1, 0, 0]; 
    else
        error("Unrecognised ref_signal_name - %s", ref_signal_name);
    end
    init = lineargradientscan(GEOM, gradient_direction, [lower_lim, upper_lim]);
    init_rep = init.rep;
    
    % =====================================================================
    % INVERSE MODEL CONFIGURATION & EXECUTION
    % =====================================================================
    murep = 1e-5;
    param_configs(1).name = 'Repolarization';
    param_configs(1).initial_value = init_rep;
    param_configs(1).mu = murep;
    param_configs(1).bounds = [150, 400];
    
    settings = struct();
    settings.edl_mode     = 'VEDL'; % 'VEDL' (vertex-based) or 'TVEDL' (triangle-based)
    settings.maxiter      = 4;
    settings.lpass        = 1;
    settings.mode         = 4;
    settings.useWeighedRd = 0;
    settings.MINRD        = 0.18;
    settings.stopcrit     = 1e-4;
    settings.plot_en      = true;
    settings.verbose      = false;
    
    fixed_dep = init_dep;
    opt_func = @(INV, params, notchopt, amplopt) gettres_v_rep(INV, params, fixed_dep, notchopt, amplopt);
    
    inv_model   = INVERSE_MODEL(GEOM, param_configs, settings, opt_func);
    inv_results = inv_model.run_optimization();

    % =====================================================================
    % COMPILE RESULTS
    % =====================================================================
    num_steps = numel(inv_results.signals);
    
    RESULT = struct();
    RESULT.edl_mode     = upper(string(settings.edl_mode));
    RESULT.subject_name = DATA.subject;
    RESULT.signal_name  = ref_signal_name;
    RESULT.lead_name    = lead_system;
    RESULT.VER          = DATA.GEOM.ventr.VER;
    RESULT.TRI          = DATA.GEOM.ventr.ITRI;
    RESULT.fixed_dep    = fixed_dep;
    RESULT.signal_ref   = GEOM.BSM;

    % Dynamic per-step trajectories (index 1 = initial guess, end = last accepted step)
    RESULT.signal_sim = inv_results.signals;        % 1 x num_steps cell array of [leads x time]
    RESULT.corr_sim   = inv_results.corr;           % 1 x num_steps double vector (scalar Pearson r)
    RESULT.rep        = cell(1, num_steps);         % 1 x num_steps cell array of [num_nodes x 1]
    RESULT.repminmax  = zeros(num_steps, 2);        % num_steps x 2 matrix of [min, max]
    
    for k = 1:num_steps
        rep_k = inv_results.params{k}{1};
        RESULT.rep{k}          = rep_k;
        RESULT.repminmax(k, :) = [round(min(rep_k)), round(max(rep_k))];
    end
end