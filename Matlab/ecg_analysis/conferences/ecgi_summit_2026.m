path = fullfile(DATA_PATH, "Dataset");
N = size(dir(path), 1) - 2; % remove '.' and '..'
ref_signal = sprintf('signal_%d', 3); % 3 for LV pacing or 4 for RV pacing

results = cell(0);
errors_messages = string();

for subject_num = 11:29
    subject_name = sprintf('subject_%03d', subject_num);
    printProgress(subject_num-10, N-11, subject_name);
    try    
        SubjectPath = fullfile(path, subject_name);
        DATA = readSubject(SubjectPath);
    
        RESULT = process_subject(DATA, ref_signal);
        results{end+1} = RESULT;
    catch ME
        log_str = sprintf("Error in %s: %s", subject_name, error2text(ME));
        errors_messages(end+1, 1) = log_str;
    end
end


output_dir = DATA_PATH;
file_name = sprintf("ecgi_2026_result_%s.mat", ref_signal);

% save(fullfile(output_dir, file_name), "results");
%%
EM = struct();
EM.LV = errors_messages_LV;
EM.RV = errors_messages_RV;
save(fullfile(output_dir, "errors_messages.mat"), "EM");

%% ------------------------------------------------------------------------
% ----------------------------- PLOT ALL ----------------------------------
% -------------------------------------------------------------------------
output_dir = "C:\Users\Admin\Documents\Projects\ecg_project\Scripts\data";
% file_name = "ecgi_2026_result_signal_3.mat";
file_name = "ecgi_2026_result_signal_4.mat";

loaded_results = load(fullfile(output_dir, file_name));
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
subject_num = 24;

subject_name = sprintf('subject_%03d', subject_num);
SubjectPath = fullfile(path, subject_name);
DATA = readSubject(SubjectPath);

RESULT_LV = process_subject(DATA, sprintf('signal_%d', 3)); % 3 for LV pacing or 4 for RV pacing
RESULT_RV = process_subject(DATA, sprintf('signal_%d', 4)); % 3 for LV pacing or 4 for RV pacing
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
    GEOM.endoVER        = zeros(num_nodes, 1);
    GEOM.pS = [];
    GEOM.anisotropyRatio = 0.5; % value only to save in logs
    
    % =====================================================================
    % LOOKUP TABLE SETUP
    % =====================================================================
    lut_file_path = fullfile(PROJECT_PATH, "inverseMy", "getApLut", "data", "AP_withAPD_140_415.mat");
    load(lut_file_path);
    lower_lim = twave_peak - duration_qrs * 0.25;
    upper_lim = twave_peak + duration_qrs * 0.45;
    
    % Filter LUT for plausible APD templates
    GEOM.LUT = LUT([LUT.APD] > lower_lim & [LUT.APD] < upper_lim);
    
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


    init_eval = opt_func(inv_model.INV, {init_rep}, struct('pot',[]), struct('pot',[]));
    % =====================================================================
    % COMPILE RESULTS
    % =====================================================================
    RESULT = struct();
    
    % RESULT.subject_name = DATA.
    RESULT.subject_name = DATA.subject;
    RESULT.signal_name  = ref_signal_name;
    RESULT.lead_name    = lead_system;
    RESULT.VER          = DATA.GEOM.ventr.VER;
    RESULT.TRI          = DATA.GEOM.ventr.ITRI;

    RESULT.fixed_dep    = fixed_dep;
    RESULT.rep_init     = init_rep;
    RESULT.rep_final    = inv_results.final_params{1};

    RESULT.signal_ref   = GEOM.BSM;
    RESULT.signal_init  = init_eval.PHIA;
    RESULT.signal_final = inv_results.simulated_ecg;

    RESULT.corr_init    = corrcoef(GEOM.BSM, init_eval.PHIA);
    RESULT.corr_final   = corrcoef(GEOM.BSM, inv_results.simulated_ecg);

    RESULT.repminmax_init   = [round(min(RESULT.rep_init)),  round(max(RESULT.rep_init))];
    RESULT.repminmax_final  = [round(min(RESULT.rep_final)), round(max(RESULT.rep_final))];
end