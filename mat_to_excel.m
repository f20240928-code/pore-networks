function mat_to_excel_full(matFile, excelFile)

data = load(matFile);

if isfile(excelFile)
    delete(excelFile);
end

writeStructFull(data, '', excelFile);

disp('✅ FULL export complete');

end


function writeStructFull(s, prefix, excelFile)

fields = fieldnames(s);

for i = 1:length(fields)

    field = fields{i};
    value = s.(field);

    % Sheet naming
    if isempty(prefix)
        sheetName = field;
    else
        sheetName = [prefix '_' field];
    end

    sheetName = sheetName(1:min(31,length(sheetName)));

    fprintf('Writing: %s\n', sheetName);

    % ----------------------------
    % NUMERIC / LOGICAL
    % ----------------------------
    if isnumeric(value) || islogical(value)
        writematrix(value, excelFile, 'Sheet', sheetName);

    % ----------------------------
    % TABLE
    % ----------------------------
    elseif istable(value)
        writetable(value, excelFile, 'Sheet', sheetName);

    % ----------------------------
    % STRUCT
    % ----------------------------
    elseif isstruct(value)

        if numel(value) == 1
            % normal struct → recurse
            writeStructFull(value, sheetName, excelFile);

        else
            % struct array → force expansion
            for k = 1:numel(value)
                newPrefix = [sheetName '_idx' num2str(k)];
                newPrefix = newPrefix(1:min(31,length(newPrefix)));

                writeStructFull(value(k), newPrefix, excelFile);
            end
        end

    % ----------------------------
    % CELL
    % ----------------------------
    elseif iscell(value)
        try
            writematrix(cell2mat(value), excelFile, 'Sheet', sheetName);
        catch
            writecell(string(value), excelFile, 'Sheet', sheetName);
        end

    % ----------------------------
    % STRING / CHAR
    % ----------------------------
    elseif ischar(value) || isstring(value)
        writecell({value}, excelFile, 'Sheet', sheetName);

    else
        fprintf('⚠️ Skipped unsupported: %s\n', sheetName);
    end

end

end