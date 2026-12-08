function [AMA_A, AMA_VEDL, AMA_TVEDL] = getAMA(DATA, ver)
    AMA_A = [];
    AMA_VEDL = [];
    AMA_TVEDL = [];

    if ~isfield(DATA, 'GEOM') || ~isfield(DATA.GEOM, 'thorax') || ~isfield(DATA.GEOM.thorax, 'VER')
        return;
    end

    hasA     = isfield(DATA, 'ATRIA') && isfield(DATA.ATRIA, 'THORAX') && ~isempty(DATA.ATRIA.THORAX);
    hasVEDL  = isfield(DATA, 'VENTR') && isfield(DATA.VENTR, 'VEDL') && ...
               isfield(DATA.VENTR.VEDL, 'THORAX') && ~isempty(DATA.VENTR.VEDL.THORAX);
    hasTVEDL = isfield(DATA, 'VENTR') && isfield(DATA.VENTR, 'TVEDL') && ...
               isfield(DATA.VENTR.TVEDL, 'THORAX') && ~isempty(DATA.VENTR.TVEDL.THORAX);

    if ~hasA && ~hasVEDL && ~hasTVEDL
        return;
    end

    nLeads = size(ver, 1);
    meanTh = mean(DATA.GEOM.thorax.VER, 1);

    if hasA,     AMA_A     = zeros(nLeads, size(DATA.ATRIA.THORAX, 2));       end
    if hasVEDL,  AMA_VEDL  = zeros(nLeads, size(DATA.VENTR.VEDL.THORAX, 2));  end
    if hasTVEDL, AMA_TVEDL = zeros(nLeads, size(DATA.VENTR.TVEDL.THORAX, 2)); end

    for i = 1:nLeads
        TRIS = linetris(DATA.GEOM.thorax.VER, DATA.GEOM.thorax.ITRI, ver(i, :), [meanTh(1), meanTh(2), ver(i, 3)]);
        if isempty(TRIS)
            TRIS = linetris(DATA.GEOM.thorax.VER, DATA.GEOM.thorax.ITRI, ver(i, :), meanTh);
            TRIS(TRIS(:, 2) < 0, :) = [];
        end
        TRIS(abs(TRIS(:, end)) > min(abs(TRIS(:, end))), :) = [];

        itri = DATA.GEOM.thorax.ITRI(TRIS(1), :);
        u = TRIS(1, 3);
        v = TRIS(1, 4);

        if hasA
            T = DATA.ATRIA.THORAX;
            AMA_A(i, :) = T(itri(1), :) + (T(itri(2), :) - T(itri(1), :)) * u + (T(itri(3), :) - T(itri(1), :)) * v;
        end
        if hasVEDL
            T = DATA.VENTR.VEDL.THORAX;
            AMA_VEDL(i, :) = T(itri(1), :) + (T(itri(2), :) - T(itri(1), :)) * u + (T(itri(3), :) - T(itri(1), :)) * v;
        end
        if hasTVEDL
            T = DATA.VENTR.TVEDL.THORAX;
            AMA_TVEDL(i, :) = T(itri(1), :) + (T(itri(2), :) - T(itri(1), :)) * u + (T(itri(3), :) - T(itri(1), :)) * v;
        end
    end
end