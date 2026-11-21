function DATA = readMapperResults(DATA, subject_folder)
    % Define path to mapper folder
    mapperdir = fullfile(subject_folder, 'mapper');
    
    % Initialize MAPPER struct
    if ~isfield(DATA, 'MAPPER')
        DATA.MAPPER = struct();
    end

    % Locate *.imap files
    imap_files = dir(fullfile(mapperdir, '*.imap'));
    
    if isempty(imap_files)
        warning('No *.imap files found in %s', mapperdir);
        return;
    end

    for i = 1:length(imap_files)
        fn = fullfile(imap_files(i).folder, imap_files(i).name);
        
        % Extract imap base name (e.g., '12ECG' or 'BSM')
        [~, mapper_name, ~] = fileparts(imap_files(i).name);
        
        % Ensure valid MATLAB struct field name (e.g., '12ECG' -> 'x12ECG')
        if ~isempty(mapper_name) && ~isletter(mapper_name(1))
            mapper_cat = ['x' mapper_name];
        else
            mapper_cat = mapper_name;
        end
        
        if isempty(mapper_cat)
            continue;
        end

        try
            imapStr = fileread(fn);
        catch
            continue;
        end

        % Extract individual ECGFiledata blocks
        fileBlocks = regexp(imapStr, '(?s)<ECGFiledata.*?</ECGFiledata>', 'match');
        
        for b = 1:length(fileBlocks)
            block = fileBlocks{b};
            
            % Extract original ECG filename
            fname_token = regexp(block, '<ECGfilename>\s*([^<]+)\s*</ECGfilename>', 'tokens', 'once');
            if isempty(fname_token)
                continue;
            end
            rawFileName = strtrim(fname_token{1});

            % Split filename and strip primary extension (.ecg / .bsm)
            type_idx = regexpi(rawFileName, '\.(ecg|bsm)');
            if isempty(type_idx)
                continue;
            end

            orig_base = rawFileName(1:type_idx(1)-1);
            rest = rawFileName(type_idx(1):end);

            if startsWith(rest, '.ecg', 'IgnoreCase', true)
                if length(rest) > 4, rest = rest(5:end); else rest = ''; end
            elseif startsWith(rest, '.bsm', 'IgnoreCase', true)
                if length(rest) > 4, rest = rest(5:end); else rest = ''; end
            end

            beat_str = '';
            ext_str = 'ALL';

            if startsWith(rest, '_')
                dot_idx = strfind(rest, '.');
                if isempty(dot_idx)
                    beat_str = rest(2:end);
                else
                    beat_str = rest(2:dot_idx(1)-1);
                    ext_str = upper(rest(dot_idx(1)+1:end));
                end
            elseif startsWith(rest, '.')
                ext_str = upper(rest(2:end));
            end

            % Resolve mapped signal name (signal_X / baseline_X) using SIGNALS.INFO
            out_name = '';
            if isfield(DATA, 'SIGNALS') && isfield(DATA.SIGNALS, 'INFO')
                out_names = fieldnames(DATA.SIGNALS.INFO);
                for k = 1:length(out_names)
                    if isfield(DATA.SIGNALS.INFO.(out_names{k}), 'original_name') && ...
                       strcmpi(DATA.SIGNALS.INFO.(out_names{k}).original_name, orig_base)
                        out_name = out_names{k};
                        break;
                    end
                end
            end
            
            if isempty(out_name)
                safe_base = orig_base;
                if ~isletter(safe_base(1)), safe_base = ['s' safe_base]; end
                if isfield(DATA.SIGNALS.INFO, safe_base)
                    out_name = safe_base;
                else
                    continue; % Skip if signal does not exist in SIGNALS.INFO
                end
            end

            % --- Extract result sections (e.g., <medianvresults>) and fallback to ALL ---
            sectionTokens = regexp(block, '(?s)<([a-zA-Z0-9_]+results)>(.*?)</\1>', 'tokens');
            block_left = regexprep(block, '(?s)<([a-zA-Z0-9_]+results)>.*?</\1>', '');
            
            sectionsToProcess = {};
            if ~isempty(strtrim(block_left)) && ~isempty(regexp(block_left, '<(CyncRESULT|MEANTSIDIAGNOSTIC)', 'once'))
                sectionsToProcess{end+1} = {'ALL', block_left};
            end
            
            for s = 1:length(sectionTokens)
                sectionsToProcess{end+1} = {sectionTokens{s}{1}, sectionTokens{s}{2}};
            end
            
            if isempty(sectionsToProcess)
                sectionsToProcess = {{'ALL', block}};
            end
            
            for s = 1:length(sectionsToProcess)
                sectionName = upper(strrep(sectionsToProcess{s}{1}, 'results', ''));
                sectionContent = sectionsToProcess{s}{2};
                
                beatBlocks = regexp(sectionContent, '(?s)<(CyncRESULT|MEANTSIDIAGNOSTIC).*?</\1>', 'match');
                valid_beat_idx = 1; 
                
                for d = 1:length(beatBlocks)
                    dBlock = beatBlocks{d};
                    
                    % Extract morphological timestamps from .imap
                    onset_qrs_val  = parseTag(dBlock, 'onsetQRS', NaN);
                    end_qrs_val    = parseTag(dBlock, 'EndQRS', NaN);
                    peak_twave_val = parseTag(dBlock, 'PeakTwave', NaN);
                    twave_end_val  = parseTag(dBlock, 'Twave_end', NaN);
                    peak_qrs_val   = parseTag(dBlock, 'PeakQRS', NaN);
                    
                    MAPRES = struct();
                    
                    % 1. Standard mapper outputs
                    MAPRES.initdep   = parseTagArray(dBlock, 'initdep');
                    MAPRES.finaldep  = parseTagArray(dBlock, 'finaldep');
                    MAPRES.initrep   = parseTagArray(dBlock, 'initialcorrelation'); 
                    MAPRES.finalrep  = parseTagArray(dBlock, 'finalrep');
                    MAPRES.mudep     = parseTagArray(dBlock, 'initdepvelocity'); 
                    MAPRES.murep     = parseTagArray(dBlock, 'repslope'); 
                    MAPRES.initfoci  = parseTagArray(dBlock, 'truthorigin'); 
                    
                    if isempty(MAPRES.initfoci)
                        MAPRES.initfoci = parseTagArray(dBlock, 'DEPREPtruthLocation');
                    end

                    % 2. Morphology (.imap SPECS)
                    MAPRES.SPECS = struct();
                    MAPRES.SPECS.onsetqrs    = onset_qrs_val;
                    MAPRES.SPECS.time_Jpoint = end_qrs_val;
                    MAPRES.SPECS.time_apexT  = peak_twave_val;
                    MAPRES.SPECS.endtwave    = twave_end_val;
                    MAPRES.SPECS.PeakQRS     = peak_qrs_val;
                    MAPRES.SPECS.onsetP      = parseTag(dBlock, 'Pwave_onset', NaN); 
                    
                    MAPRES.SPECS.qrsduration  = MAPRES.SPECS.time_Jpoint - MAPRES.SPECS.onsetqrs;
                    MAPRES.SPECS.qrstduration = MAPRES.SPECS.endtwave - MAPRES.SPECS.onsetqrs;

                    % 3. Decode <medianecg> inside <medianvresults>
                    hasMedianEcg = false;
                    if strcmp(sectionName, 'MEDIANV')
                        medianEcgB64 = parseTagString(dBlock, 'medianecg');
                        if ~isempty(medianEcgB64)
                            useLeads = parseTagArray(dBlock, 'medianuseleads');
                            MAPRES.medianecg = decodeMedianEcg(medianEcgB64, numel(useLeads));
                            hasMedianEcg = ~isempty(MAPRES.medianecg);
                        end
                    end

                    % Skip completely empty blocks
                    hasMapperData = ~(isempty(MAPRES.initdep) && isempty(MAPRES.finaldep) && ...
                                      isempty(MAPRES.initrep) && isempty(MAPRES.finalrep) && ...
                                      isempty(MAPRES.mudep)   && isempty(MAPRES.murep)    && ...
                                      isempty(MAPRES.initfoci));
                    hasSpecsData = ~isnan(onset_qrs_val) || ~isnan(end_qrs_val);
                    
                    if ~hasMapperData && ~hasSpecsData && ~hasMedianEcg
                        continue; 
                    end

                    % Assign to target category (MEDIANV, ALL, etc.)
                    target_ext = ext_str;
                    if strcmp(ext_str, 'ALL') && ~strcmp(sectionName, 'ALL')
                        target_ext = sectionName;
                    elseif ~strcmp(sectionName, 'ALL')
                        target_ext = [ext_str '_' sectionName];
                    end

                    if ~isempty(beat_str)
                        beat_num = str2double(beat_str);
                        if ~isnan(beat_num)
                            DATA.MAPPER.(mapper_cat).(out_name).BEATS.(target_ext)(beat_num).RES = MAPRES;
                        end
                    else
                        DATA.MAPPER.(mapper_cat).(out_name).BEATS.(target_ext)(valid_beat_idx).RES = MAPRES;
                        valid_beat_idx = valid_beat_idx + 1;
                    end
                end
            end
        end
    end
end

% --- Helper Functions ---
function val = parseTag(xmlBlock, tagName, defaultVal)
    pattern = ['<' tagName '>\s*([^<]+)\s*</' tagName '>'];
    tok = regexp(xmlBlock, pattern, 'tokens', 'once');
    if ~isempty(tok)
        parts = strsplit(tok{1}, ',');
        num = str2double(strtrim(parts{1}));
        if ~isnan(num)
            val = num;
            return;
        end
    end
    val = defaultVal;
end

function valArray = parseTagArray(xmlBlock, tagName)
    valArray = [];
    pattern = ['<' tagName '>\s*([^<]+)\s*</' tagName '>'];
    tok = regexp(xmlBlock, pattern, 'tokens', 'once');
    if ~isempty(tok)
        parts = strsplit(tok{1}, ',');
        nums = str2double(strtrim(parts));
        if ~all(isnan(nums))
            valArray = nums';
        end
    end
end

function strVal = parseTagString(xmlBlock, tagName)
    % Fast extraction without regex backtracking on long Base64 payloads
    strVal = '';
    openTag = ['<' tagName '>'];
    closeTag = ['</' tagName '>'];
    idxStart = strfind(xmlBlock, openTag);
    if isempty(idxStart)
        return;
    end
    contentStart = idxStart(1) + length(openTag);
    idxEnd = strfind(xmlBlock(contentStart:end), closeTag);
    if isempty(idxEnd)
        return;
    end
    strVal = strtrim(xmlBlock(contentStart : contentStart + idxEnd(1) - 2));
end

function ecgData = decodeMedianEcg(b64Str, nLeadsHint)
    ecgData = [];
    if isempty(b64Str)
        return;
    end

    % Strip whitespace and decode Base64
    b64Clean = regexprep(b64Str, '\s+', '');
    compressedBytes = matlab.net.base64decode(b64Clean);
    if isempty(compressedBytes)
        return;
    end

    % Detect Qt qCompress prefix (4-byte big-endian uint32 size + 0x78 zlib header)
    if numel(compressedBytes) > 6 && compressedBytes(5) == 120
        rawBytes = decompressZlib(compressedBytes(5:end));
    elseif numel(compressedBytes) > 2 && compressedBytes(1) == 120
        rawBytes = decompressZlib(compressedBytes);
    else
        rawBytes = compressedBytes;
    end

    if isempty(rawBytes)
        return;
    end

    ecgData = parseBinaryEcg(rawBytes, nLeadsHint);
end

function rawBytes = decompressZlib(zlibBytes)
    rawBytes = uint8([]);
    bais = java.io.ByteArrayInputStream(typecast(uint8(zlibBytes(:)), 'int8'));
    iis  = java.util.zip.InflaterInputStream(bais);
    try
        try
            % Standard Java 9+ API
            outSigned = iis.readAllBytes();
        catch
            % Fallback for MATLAB versions using Java 8
            baos = java.io.ByteArrayOutputStream();
            isc  = com.mathworks.mlwidgets.io.InterruptibleStreamCopier.getInterruptibleStreamCopier();
            isc.copyStream(iis, baos);
            outSigned = baos.toByteArray();
        end
        rawBytes = typecast(outSigned, 'uint8');
        rawBytes = rawBytes(:)';
    catch ME
        warning(ME.identifier, 'Failed to decompress zlib stream in <medianecg>: %s', ME.message);
    end
    iis.close();
    bais.close();
end

function ecgData = parseBinaryEcg(rawBytes, nLeadsHint)
    persistent warnedUnknownFormat;
    [~, ~, endian] = computer;
    needSwap = (endian == 'L');

    % Case 1: Qt QDataStream serialized PMatrix (big-endian)
    % Layout: [uint32 strByteLen][UTF-16BE className][uint32 version][uint32 nRows][uint32 nCols][float32/64 data]
    if numel(rawBytes) >= 30
        strByteLen = double(readBigEndianUint32(rawBytes(1:4), needSwap));
        headerEnd = 4 + strByteLen + 12;
        if strByteLen > 0 && mod(strByteLen, 2) == 0 && headerEnd < numel(rawBytes)
            nameU16 = typecast(rawBytes(5 : 4 + strByteLen), 'uint16');
            if needSwap
                nameU16 = swapbytes(nameU16);
            end
            className = char(nameU16);

            if strcmp(className, 'PMatrix')
                metaPos = 4 + strByteLen;
                % meta(1): version/type, meta(2): nRows (leads), meta(3): nCols (samples)
                meta  = readBigEndianUint32(rawBytes(metaPos + 1 : metaPos + 12), needSwap);
                nRows = double(meta(2));
                nCols = double(meta(3));
                payload = rawBytes(headerEnd + 1 : end);
                nElems = nRows * nCols;

                if nRows > 0 && nCols > 0
                    if numel(payload) == nElems * 4
                        u32 = typecast(payload, 'uint32');
                        if needSwap, u32 = swapbytes(u32); end
                        vals = double(typecast(u32, 'single'));
                        ecgData = reshape(vals, [nCols, nRows])';
                        return;
                    elseif numel(payload) == nElems * 8
                        u64 = typecast(payload, 'uint64');
                        if needSwap, u64 = swapbytes(u64); end
                        vals = typecast(u64, 'double');
                        ecgData = reshape(vals, [nCols, nRows])';
                        return;
                    end
                end
            end
        end
    end

    % Case 2: Binary ';;mbfmat' format (consistent with loadmat in readSubject.m)
    if numel(rawBytes) >= 24 && strcmp(char(rawBytes(1:8)), ';;mbfmat')
        dims = double(typecast(rawBytes(17:24), 'int32'));
        nRows = dims(1);
        nCols = dims(2);
        payload = rawBytes(25:end);
        if nRows > 0 && nCols > 0
            nElems = nRows * nCols;
            if numel(payload) >= nElems * 8
                vals = typecast(payload(1:nElems*8), 'double');
                ecgData = reshape(vals, [nCols, nRows])';
                return;
            elseif numel(payload) >= nElems * 4
                vals = double(typecast(payload(1:nElems*4), 'single'));
                ecgData = reshape(vals, [nCols, nRows])';
                return;
            end
        end
    end

    % Case 3: Plain ASCII matrix (rows cols followed by float values)
    isAscii = all(rawBytes == 9 | rawBytes == 10 | rawBytes == 13 | (rawBytes >= 32 & rawBytes <= 126));
    if isAscii
        nums = sscanf(char(rawBytes), '%f');
        if numel(nums) >= 3 && nums(1) > 0 && nums(2) > 0 && ...
           nums(1) == floor(nums(1)) && nums(2) == floor(nums(2)) && ...
           numel(nums) >= 2 + nums(1) * nums(2)
            nRows = nums(1);
            nCols = nums(2);
            ecgData = reshape(nums(3 : 2 + nRows*nCols), [nCols, nRows])';
            return;
        end
    end

    % Fallback: Return raw decompressed bytes and print header diagnostics once
    ecgData = rawBytes;
    if isempty(warnedUnknownFormat)
        warnedUnknownFormat = true;
        previewLen = min(40, numel(rawBytes));
        hexPreview = sprintf('%02X ', rawBytes(1:previewLen));
        asciiBytes = rawBytes(1:previewLen);
        asciiBytes(asciiBytes < 32 | asciiBytes > 126) = uint8('.');
        warning(['Unrecognized decompressed <medianecg> layout (%d bytes, nLeadsHint=%d).\n' ...
                 'First %d bytes (HEX):   %s\n' ...
                 'First %d bytes (ASCII): %s'], ...
                 numel(rawBytes), nLeadsHint, previewLen, hexPreview, previewLen, char(asciiBytes));
    end
end

function vals = readBigEndianUint32(bytes, needSwap)
    vals = typecast(bytes, 'uint32');
    if needSwap
        vals = swapbytes(vals);
    end
end