function[Trig,UCur,time] = importOsciData(filename)
    scope1_tmp = importfile(filename);
    Trig   = scope1_tmp.Ch1;
    UCur = scope1_tmp.Ch2;
    time = scope1_tmp.time; 
end



function scope = importfile(filename)

opts = delimitedTextImportOptions("NumVariables", 4);
opts.DataLines = [3, Inf];
opts.Delimiter = ",";

% Specify column names and types
opts.VariableNames = ["time", "Ch1", "Ch2", "Ch3"];
opts.VariableTypes = ["double", "double", "double", "double"];

% Specify file level properties
opts.ExtraColumnsRule = "ignore";
opts.EmptyLineRule = "read";

% Import the data
scope = readtable(filename, opts);
end