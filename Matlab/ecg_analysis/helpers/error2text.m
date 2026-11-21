function result = error2text(ME)

    stack = ME.stack;
    % Jeśli wolisz kolejność od wywołującego do miejsca błędu, zamień na:
    % stack = flip(ME.stack);

    n = numel(stack);
    parts = strings(1, n);

    for i = 1:n
        [~, name, ext] = fileparts(stack(i).file);
        parts(i) = sprintf("%s%s:L%d", name, ext, stack(i).line);
    end

    stackStr = strjoin(parts, " -> ");
    if isempty(ME.stack)
        stackStr = "empty stack";
    end

    result = sprintf("%s | %s", ME.message, stackStr);
end