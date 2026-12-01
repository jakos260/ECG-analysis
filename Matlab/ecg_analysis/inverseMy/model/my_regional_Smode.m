function S = my_regional_Smode(INV, dep, rep)
    % MY_REGIONAL_SMODE - Builds action potential matrix S using cell-type-specific
    % LUT templates (CT 1: epicardium, CT 3: endocardium) per AHA region.
    %
    % Inputs:
    %   INV - Structure containing INV.T, INV.RegionIdx, INV.LUT (1x3 cell), and INV.endoVER
    %   dep - Vector of depolarization times [N x 1]
    %   rep - Vector of repolarization times [N x 1]

    num_nodes   = size(INV.T, 1);
    num_samples = size(INV.T, 2);
    S = zeros(num_nodes, num_samples);
    t_eval = INV.T(1, :); % Global ECG time vector

    % Ensure column vectors
    region_idx = INV.RegionIdx(:);

    % Extract node type mask (0 = epicardium -> CT 1, 1 = endocardium -> CT 3)
    if isfield(INV, 'endoVER') && ~isempty(INV.endoVER)
        endo_vec = INV.endoVER(:);
    else
        warning('my_regional_Smode:MissingEndoVER', ...
            'INV.endoVER is missing. Defaulting all nodes to epicardial (CT = 1).');
        endo_vec = zeros(num_nodes, 1);
    end

    % Align lengths safely across all node-indexed vectors
    valid_len = min([num_nodes, length(dep), length(rep), length(region_idx), length(endo_vec)]);
    region_idx = region_idx(1:valid_len);
    endo_vec   = endo_vec(1:valid_len);

    node_ct = ones(valid_len, 1);       % Default: CT = 1 (epicardium)
    node_ct(endo_vec == 1) = 3;         % Endocardium: CT = 3

    num_regions = max(region_idx);

    % Handle legacy non-cell LUT transparently if ever passed
    if ~iscell(INV.LUT)
        lut_cells = {INV.LUT, [], INV.LUT};
    else
        lut_cells = INV.LUT;
    end

    active_cts = [1, 3]; % CT = 2 is unused

    for ct = active_cts
        if ct > numel(lut_cells) || isempty(lut_cells{ct})
            warning('my_regional_Smode:EmptyLUT', ...
                'LUT{%d} is missing or empty. Skipping nodes with CT = %d.', ct, ct);
            continue;
        end

        lut_ct   = lut_cells{ct};
        all_apds = [lut_ct.APD];
        if isempty(all_apds), continue; end

        for r = 1:num_regions
            % Isolate nodes belonging to the current AHA region and cell type
            nodes_in_cluster = find(region_idx == r & node_ct == ct);
            if isempty(nodes_in_cluster), continue; end

            % 1. Compute mean target APD for this regional cell-type sub-cluster
            avg_dep = mean(dep(nodes_in_cluster));
            avg_rep = mean(rep(nodes_in_cluster));
            target_APD = avg_rep - avg_dep;
            if target_APD < 1, target_APD = 1; end

            % 2. Select closest physiological template from the cell-type LUT
            [~, best_idx]  = min(abs(all_apds - target_APD));
            V_template     = lut_ct(best_idx).V;
            t_tt2          = lut_ct(best_idx).t;
            t_dep_template = lut_ct(best_idx).t_dep;
            APD_template   = lut_ct(best_idx).APD;

            % Precompute static template masks outside node loop
            mask_dep = t_tt2 <= t_dep_template;
            mask_rep = ~mask_dep;
            t_dep_shifted = t_tt2(mask_dep) - t_dep_template;
            t_rep_offset  = t_tt2(mask_rep) - t_dep_template;

            % 3. Map template to individual nodes with local APD micro-scaling
            for n = 1:length(nodes_in_cluster)
                node  = nodes_in_cluster(n);
                dep_n = dep(node);
                rep_n = rep(node);
                APD_n = rep_n - dep_n;
                if APD_n < 1, APD_n = 1; end

                t_mapped = zeros(size(t_tt2));
                t_mapped(mask_dep) = t_dep_shifted + dep_n;
                t_mapped(mask_rep) = dep_n + t_rep_offset * (APD_n / APD_template);

                S(node, :) = interp1(t_mapped, V_template, t_eval, 'linear', 0);
            end
        end
    end
end