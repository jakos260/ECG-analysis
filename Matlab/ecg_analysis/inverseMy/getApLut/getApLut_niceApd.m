function LUT_all = getApLut_niceApd(start_apd, stop_apd, step_apd, CT_list, HR)
% GETAPLUT_NICEAPD Builds APD50-aligned AP template LUTs for cell types CT=1,2,3
% in a single vectorized ODE batch call (default resolution: 1 ms).
%
% USAGE:
%   LUT_all = getApLut_niceApd()                          % 140..380 ms, 1 ms step, CT=[1,2,3]
%   LUT_all = getApLut_niceApd(140, 380)                  % custom range, 1 ms step
%   LUT_all = getApLut_niceApd(140, 380, 1, [1, 2, 3], 75)

    if nargin < 1 || isempty(start_apd), start_apd = 140;       end
    if nargin < 2 || isempty(stop_apd),  stop_apd  = 380;       end
    if nargin < 3 || isempty(step_apd),  step_apd  = 1;         end
    if nargin < 4 || isempty(CT_list),   CT_list   = [1, 2, 3]; end
    if nargin < 5 || isempty(HR),        HR        = 75;        end

    num_sweeps = 1500; % sweep samples per cell type for fine 1 ms resolution
    sim_time   = 800;  % [ms]
    HT         = 0.1;  % [ms]

    % Build one combined batch across all requested cell types
    n_ct       = numel(CT_list);
    total_sims = n_ct * num_sweeps;

    CT_vec     = zeros(total_sims, 1);
    phases_mod = ones(total_sims, 3);

    for c = 1:n_ct
        ct = CT_list(c);
        idx_range = (c - 1) * num_sweeps + (1:num_sweeps);
        CT_vec(idx_range) = ct;

        % Log-spaced phase3_mod gives uniform APD density toward longer templates;
        % phase2_mod capped at 1.45 keeps the phase-2 dome below the phase-0 peak.
        if ct == 2
            p2 = linspace(0.40, 1.45, num_sweeps)';
            p3 = logspace(log10(6.50), log10(0.45), num_sweeps)';
        else
            p2 = linspace(0.45, 1.45, num_sweeps)';
            p3 = logspace(log10(3.50), log10(0.35), num_sweeps)';
        end

        phases_mod(idx_range, 2) = p2;
        phases_mod(idx_range, 3) = p3;
    end

    fprintf('Building AP LUTs (%d..%d ms, step %d ms) for CT = [%s]...\n', ...
        start_apd, stop_apd, step_apd, num2str(CT_list));

    tic;
    [t, V_batch] = TenTusscher2mod_batch(HT, sim_time, CT_vec, phases_mod, HR, 0, 10);
    fprintf('Batch ODE simulation finished in %.2f s.\n', toc);

    % Target APD grid
    step_val = abs(step_apd);
    if start_apd <= stop_apd
        target_apds = start_apd : step_val : stop_apd;
    else
        target_apds = start_apd : -step_val : stop_apd;
    end
    num_targets = numel(target_apds);
    warn_tol    = max(1.0, step_val);

    % Post-process, filter, and map targets per cell type
    LUT_all  = cell(1, 3);
    ct_names = {'Epicardium', 'Mid-myocardial', 'Endocardium'};

    for c = 1:n_ct
        ct     = CT_list(c);
        offset = (c - 1) * num_sweeps;

        all_apds     = NaN(num_sweeps, 1);
        all_t_deps   = NaN(num_sweeps, 1);
        V_norm_store = cell(num_sweeps, 1);

        for i = 1:num_sweeps
            row_idx = offset + i;
            V = V_batch(row_idx, :).';

            % 1. Pre-normalization physiological filters
            if any(isnan(V)) || V(1) > -75
                continue;
            end
            V_min = min(V);
            V_max = max(V);
            if (V_max - V_min) < 80
                continue;
            end

            V_norm = (V - V_min) / (V_max - V_min);

            idx_dep = find(V_norm >= 0.5, 1, 'first');
            if isempty(idx_dep); continue; end

            % 2. "Loss of Dome" filter for Epicardium
            if ct == 1
                idx_5ms   = idx_dep + round(5 / HT);
                idx_40ms  = idx_dep + round(40 / HT);
                idx_100ms = idx_dep + round(100 / HT);

                if idx_100ms <= numel(V_norm)
                    dome_peak = max(V_norm(idx_40ms:idx_100ms));
                    notch_min = min(V_norm(idx_5ms:idx_40ms));
                    if dome_peak < 0.75 || notch_min < 0.60
                        continue;
                    end
                end
            end

            % 3. APD50 calculation + EAD / baseline stability checks at APD90
            idx_apd50_rel = find(V_norm(idx_dep:end) <= 0.5, 1, 'first');
            if isempty(idx_apd50_rel); continue; end
            idx_apd50 = idx_apd50_rel + idx_dep - 1;

            idx_apd90_rel = find(V_norm(idx_apd50:end) <= 0.1, 1, 'first');
            if isempty(idx_apd90_rel); continue; end
            idx_apd90 = idx_apd90_rel + idx_apd50 - 1;

            if max(V_norm(idx_apd90:end)) > 0.15
                continue;
            end

            idx_rest = find(V_norm(idx_apd90:end) <= 0.05, 1, 'first');
            if isempty(idx_rest)
                continue;
            end

            all_apds(i)     = t(idx_apd50) - t(idx_dep);
            all_t_deps(i)   = t(idx_dep);
            V_norm_store{i} = V_norm;
        end

        valid_mask = ~isnan(all_apds);
        if ~any(valid_mask)
            error('No simulations passed filters for CT=%d (%s).', ct, ct_names{ct});
        end

        % Filter out depolarization-time anomalies
        expected_t_dep = mode(all_t_deps(valid_mask));
        valid_mask     = valid_mask & (abs(all_t_deps - expected_t_dep) < 5.0);
        valid_indices  = find(valid_mask);
        valid_apds     = all_apds(valid_indices);

        % Map to target APDs
        LUT_ct = repmat(struct('phase_mod', [], 'V', [], 't', [], ...
                               't_dep', [], 'raw_APD', [], 'APD', []), 1, num_targets);

        map_label = sprintf('Mapping APDs (CT=%d: %s)', ct, ct_names{ct});
        max_err   = 0;

        for k = 1:num_targets
            target = target_apds(k);
            [min_diff, rel_best] = min(abs(valid_apds - target));
            best_local_idx  = valid_indices(rel_best);
            best_global_idx = offset + best_local_idx;

            max_err = max(max_err, min_diff);

            LUT_ct(k).phase_mod = phases_mod(best_global_idx, 2:3);
            LUT_ct(k).V         = V_norm_store{best_local_idx};
            LUT_ct(k).t         = t;
            LUT_ct(k).t_dep     = all_t_deps(best_local_idx);
            LUT_ct(k).raw_APD   = all_apds(best_local_idx);
            LUT_ct(k).APD       = target;

            printProgress(k, num_targets, map_label);
        end

        fprintf('CT=%d (%s): %d/%d valid | APD50 span: %.1f-%.1f ms | max mapping err: %.2f ms\n', ...
            ct, ct_names{ct}, numel(valid_indices), num_sweeps, ...
            min(valid_apds), max(valid_apds), max_err);

        if max_err > warn_tol
            warning('CT=%d (%s): Max APD50 mapping error (%.2f ms) exceeded %.1f ms tolerance.', ...
                ct, ct_names{ct}, max_err, warn_tol);
        end

        LUT_all{ct} = LUT_ct;
    end
end