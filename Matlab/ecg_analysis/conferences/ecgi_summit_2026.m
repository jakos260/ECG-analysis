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

save(fullfile(DATA_PATH, "Dataset", "ecgi_2026_result_LV.mat"), "results_LV");
save(fullfile(DATA_PATH, "Dataset", "ecgi_2026_result_RV.mat"), "results_RV");
save(fullfile(DATA_PATH, "Dataset", "errors_messages.mat"), "EM");

%% ------------------------------------------------------------------------
% ----------------------------- PLOT ALL ----------------------------------
% -------------------------------------------------------------------------
output_dir = "C:\Users\Admin\Documents\Projects\ecg_project\Scripts\data";
% file_name = "ecgi_2026_result_LV.mat";
file_name = "ecgi_2026_result_RV.mat";

loaded_results = load(fullfile(DATA_PATH, file_name));
results = loaded_results.results(:,3:7);

for i = 1:size(results, 2)
    repmean_init = round(mean(results{i}.rep_init));
    repmedi_init = round(median(results{i}.rep_init));
    repq_25_init = round(quantile(results{i}.rep_init, 0.25));
    repq_75_init = round(quantile(results{i}.rep_init, 0.75));
    repmean_final = round(mean(results{i}.rep_final));
    repmedi_final = round(median(results{i}.rep_final));
    repq_25_final = round(quantile(results{i}.rep_final, 0.25));
    repq_75_final = round(quantile(results{i}.rep_final, 0.75));
    fprintf("%s %s corr rep[min max] init: %.3f [%d %d] final: %.3f [%d %d]", results{i}.subject_name, results{i}.signal_name, results{i}.corr_init(1,2), results{i}.repminmax_init(1), results{i}.repminmax_init(2), results{i}.corr_final(1,2), results{i}.repminmax_final(1), results{i}.repminmax_final(2));
    fprintf(" | median[Q1,Q3] init: %d [%d %d] final: %d [%d %d]\n", repmedi_init, repq_25_init, repq_75_init, repmedi_final, repq_25_final, repq_75_final);
end

% show_single_result(DATA, RESULT);
% display_results_grid(results);

%% ------------------------------------------------------------------------
% ----------------------------- ANALYSE SINGLE CASE -----------------------
% -------------------------------------------------------------------------
subject_num = 23;

subject_name = sprintf('subject_%03d', subject_num);
SubjectPath = fullfile(path, subject_name);
DATA = readSubject(SubjectPath);

RESULT_LV = process_subject(DATA, sprintf('signal_%d', 3));
RESULT_RV = process_subject(DATA, sprintf('signal_%d', 4));
% show_single_result(RESULT);

%% ------------------------------------------------------------------------
% -------------------------------- FUNCTIONS ------------------------------
% -------------------------------------------------------------------------

function display_results_grid(results)
    % DISPLAY_RESULTS_GRID Visualizes inv_rep from an array of results
    % using a 3D grid layout via Result3D.
    
    % Set default grid dimensions (4x2) if not provided
    % if nargin < 3
    %     grid_rows = 2;
    % end
    % if nargin < 4
    %     grid_cols = 5;
    % end
    % 
    num_results = numel(results);
    % max_panels = grid_rows * grid_cols;
    
    q = initResult3D();
    q.disable_debounce();
    q.set_panels_number(num_results, 2);
    q.background_color("white");
    q.color_range(200, 400); % Optional: Un-comment to lock color scale
    
    % Iterate over the results, up to the maximum number of panels
    for i = 1:num_results        
        % upper row - INIT RESULT
        q.set_active_panel(i, 1);
        q.surface(results{i}.VER, results{i}.TRI);
        q.values(results{i}.rep_init);
        panel_label = sprintf("corr(12ecg): %.3f", results{i}.corr_init(1, 2));
        q.text(panel_label, [0.1, 0.9], 10);

        % bottom row - FINAL RESULT
        q.set_active_panel(i, 2);
        q.surface(results{i}.VER, results{i}.TRI);
        q.values(results{i}.rep_final);
        panel_label = sprintf("corr(12ecg): %.3f", results{i}.corr_final(1, 2));
        q.text(panel_label, [0.1, 0.9], 10);
    end
end

function show_single_result(RESULT)
    qtripy_en = false;
    ecg_en = true;

    if ecg_en
        signal_name     = RESULT.signal_name;
        LAY             = loadmat(fullfile(PROJECT_PATH, '\inverseArno\BEM\inverse\mla\standard12.mla'));

        signal_ref      = RESULT.signal_ref;
        signal_init     = RESULT.signal_init;
        signal_final    = RESULT.signal_final;

        figure(1); clf; hold on;
        set(gcf, 'Name', 'Result');
        sigplot(signal_ref, 'Black = Measured, Blue = sim_init, Red = sim_final', LAY, 1.5, 'k', 1);
        sigplot(lowpassma(signal_init, 5), '', LAY, 1.5, 'b', 1);
        sigplot(lowpassma(signal_final, 5), '', LAY, 1.5, 'r', 1);
        
        corr_init   = corrcoef(signal_ref, signal_init);
        corr_final  = corrcoef(signal_ref, signal_final);
        fprintf("Result CORR sim_init: %.3f sim_final:%.3f\n", corr_init(1,2), corr_final(1,2));
    end

    if qtripy_en
        q = initResult3D();
        
        q.disable_debounce();
        q.set_panels_number(1,2);
        q.background_color("white");
        q.color_range(200, 400);
        % q.text(RESULT.signal_name, [0.3, 0.95]);
        
        % inv
        q.set_active_panel(1, 1);
        q.surface(RESULT.VER, RESULT.TRI);
        q.values(RESULT.inv_rep);
        q.text(sprintf("inv(ap)_rep corr:%.2f", RESULT.final_corr(1,2)), [0.1, 0.9]);

        % init_rep
        q.set_active_panel(1, 2);
        q.surface(RESULT.VER, RESULT.TRI);
        q.values(RESULT.init_rep);
        q.text(sprintf("init_rep corr:%.2f", RESULT.init_corr(1,2)), [0.1, 0.4]);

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
    
    mapper_res   = median_beats(beat_idx).RES;
    morph_data   = mapper_res.SPECS;
    onset_qrs    = round(morph_data.onsetqrs);
    end_twave    = round(morph_data.endtwave);
    duration_qrs = morph_data.qrsduration;
    twave_peak = morph_data.time_apexT - onset_qrs;
    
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
    GEOM.AMA        = DATA.VENTR.AMA.(lead_system);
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
    murep = 1e-4;
    param_configs(1).name = 'Repolarization';
    param_configs(1).initial_value = init_rep;
    param_configs(1).mu = murep;
    param_configs(1).bounds = [150, 400];
    
    settings = struct();
    settings.maxiter = 4;
    settings.lpass = 1;
    settings.mode = 4;
    settings.useWeighedRd = 0;
    settings.MINRD = 0.18;
    settings.stopcrit = 1e-4;
    settings.plot_en = true;
    settings.verbose = false;
    
    fixed_dep = init_dep;
    opt_func = @(INV, params, notchopt, amplopt) gettres_v_rep(INV, params, fixed_dep, notchopt, amplopt);
    
    inv_model   = INVERSE_MODEL(GEOM, param_configs, settings, opt_func);
    inv_results = inv_model.run_optimization();

    % =====================================================================
    % COMPILE RESULTS
    % =====================================================================
    num_steps = numel(inv_results.signal_history);
    
    RESULT = struct();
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