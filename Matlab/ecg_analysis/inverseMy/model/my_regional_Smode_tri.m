function [S_tri, S_ver] = my_regional_Smode_tri(INV, dep, rep)
    % MY_REGIONAL_SMODE_TRI - Computes triangle-based action potential matrix S_tri
    % for TVEDL by combining sub-triangle depolarization propagation (getTriS) with
    % cell-type-specific LUT plateau/repolarization waveforms (CT 1: epi, CT 3: endo).
    %
    % Outputs:
    %   S_tri - [N_tri x N_time] source matrix for exact TVEDL forward (AMA_tri * S_tri)
    %   S_ver - [N_ver x N_time] vertex repolarization matrix for OPTIMIZE_NPARAM Jacobian

    num_nodes   = size(INV.T, 1);
    num_samples = size(INV.T, 2);
    t_eval      = INV.T(1, :); % [1 x N_time], starts at 0

    % ---------------------------------------------------------------------
    % 1. Build vertex-level repolarization waveforms from LUT (S_ver)
    %    Held at V_peak before upstroke peak so S_dep_tri drives the QRS ramp.
    % ---------------------------------------------------------------------
    S_ver      = zeros(num_nodes, num_samples);
    region_idx = INV.RegionIdx(:);

    if isfield(INV, 'endoVER') && ~isempty(INV.endoVER)
        endo_vec = INV.endoVER(:);
    else
        warning('my_regional_Smode_tri:MissingEndoVER', ...
            'INV.endoVER is missing. Defaulting all nodes to epicardial (CT = 1).');
        endo_vec = zeros(num_nodes, 1);
    end

    valid_len  = min([num_nodes, length(dep), length(rep), length(region_idx), length(endo_vec)]);
    region_idx = region_idx(1:valid_len);
    endo_vec   = endo_vec(1:valid_len);

    node_ct = ones(valid_len, 1);
    node_ct(endo_vec == 1) = 3;

    num_regions = max(region_idx);

    if ~iscell(INV.LUT)
        lut_cells = {INV.LUT, [], INV.LUT};
    else
        lut_cells = INV.LUT;
    end

    for ct = [1, 3]
        if ct > numel(lut_cells) || isempty(lut_cells{ct}), continue; end
        lut_ct   = lut_cells{ct};
        all_apds = [lut_ct.APD];
        if isempty(all_apds), continue; end

        for r = 1:num_regions
            nodes_in_cluster = find(region_idx == r & node_ct == ct);
            if isempty(nodes_in_cluster), continue; end

            avg_dep    = mean(dep(nodes_in_cluster));
            avg_rep    = mean(rep(nodes_in_cluster));
            target_APD = max(avg_rep - avg_dep, 1);

            [~, best_idx]  = min(abs(all_apds - target_APD));
            V_template     = lut_ct(best_idx).V(:)';
            t_tt2          = lut_ct(best_idx).t(:)';
            t_dep_template = lut_ct(best_idx).t_dep;
            APD_template   = lut_ct(best_idx).APD;

            % Hold pre-peak segment at V_peak to separate upstroke from plateau/repolarization
            [V_peak, peak_idx] = max(V_template);
            t_rep_template = t_tt2(peak_idx:end);
            V_rep_template = V_template(peak_idx:end);
            t_rep_offset   = t_rep_template - t_dep_template;

            for n = 1:length(nodes_in_cluster)
                node  = nodes_in_cluster(n);
                dep_n = dep(node);
                APD_n = max(rep(node) - dep_n, 1);

                t_mapped = dep_n + t_rep_offset * (APD_n / APD_template);

                % Left of peak -> V_peak; right of template end -> 0
                S_ver(node, :) = interp1(t_mapped, V_rep_template, t_eval, 'linear', 0);
                S_ver(node, t_eval < t_mapped(1)) = V_peak;
            end
        end
    end

    % ---------------------------------------------------------------------
    % 2. Compute sub-triangle depolarization envelope S_dep_tri in [0, 1]
    %    Vectorized algebraic equivalent of getTriS.c (u1 .* u2)
    % ---------------------------------------------------------------------
    S_dep_tri = compute_tri_dep_envelope(INV.ITRI, dep, t_eval);

    % ---------------------------------------------------------------------
    % 3. Combine smooth triangle depolarization with averaged vertex LUTs
    % ---------------------------------------------------------------------
    S_tri = S_dep_tri .* (INV.P_v2t * S_ver);
end

% =========================================================================
% ============== HELPERS ==================================================
% =========================================================================

function S_dep_tri = compute_tri_dep_envelope(ITRI, dep, t_eval)
    % Vectorized exact planar-wavefront depolarization fraction (fixed getTriS_2.c).
    % C1-continuous across [t0, t1, t2] without divisions by zero on degenerate edges.
    if size(ITRI, 1) == 3 && size(ITRI, 2) ~= 3
        ITRI = ITRI';
    end

    % Sort the 3 vertex depolarization times per triangle: t0 <= t1 <= t2
    tri_deps = sort(dep(ITRI), 2);
    t0 = tri_deps(:, 1);
    t1 = tri_deps(:, 2);
    t2 = tri_deps(:, 3);

    t_row = t_eval(:)'; % [1 x N_time]
    S_dep_tri = zeros(size(ITRI, 1), numel(t_row));

    % Regime 1: 1 vertex active (t0 <= t < t1) -> growing active sub-triangle
    % Denominator (t1 - t0) * (t2 - t0) is strictly > 0 wherever m1 is true
    m1 = (t_row >= t0) & (t_row < t1);
    if any(m1(:))
        f1 = ((t_row - t0).^2) ./ ((t1 - t0) .* (t2 - t0));
        S_dep_tri(m1) = f1(m1);
    end

    % Regime 2: 2 vertices active (t1 <= t < t2) -> full area minus shrinking inactive sub-triangle
    % Denominator (t2 - t0) * (t2 - t1) is strictly > 0 wherever m2 is true
    m2 = (t_row >= t1) & (t_row < t2);
    if any(m2(:))
        f2 = 1.0 - ((t2 - t_row).^2) ./ ((t2 - t0) .* (t2 - t1));
        S_dep_tri(m2) = f2(m2);
    end

    % Regime 3: all 3 vertices active (t >= t2)
    S_dep_tri(t_row >= t2) = 1.0;
end