%%%%%%%%%%%%%%%%
% Aging Tests SiC FETs
% Here: Analysis Vth over Ages
%%%%%%%%%%%%%%%%

close all; clear all; clc;

%% Load Data
datapath = 'MeasuredData/vth/';
files = {'vth_0000.csv','vth_0100.csv','vth_0350.csv','vth_0750.csv','vth_1500.csv','vth_2500.csv','vth_3500.csv','vth_10000.csv'};

meas_data = [];
iterNum = [];

for i=1:length(files)

    file_tmp = [datapath files{i}];

    [meas_d, iterNum_d ]= importVTH(file_tmp);

    iterNum(end+1)  =iterNum_d;
    meas_data = cat(3,meas_data,meas_d);
end

clear meas_d file_tmp file_tmp iterNum_d i files_ciss files_crss files_coss ciss_files coss_files crss_files 

%% Analysis
I_minCon = 10e-3 ; %A, according to Datasheet 10mA (Def of Vth)
vth = [];

for i=1:length(iterNum)
    [ix] = findClosestIndex(meas_data(:,2,i),I_minCon);
    vth(end+1) = meas_data(ix,1,i);
end

vth = [iterNum' vth'];
vth = sortrows(vth,1);

Vth0.Vth0=vth;
Vth0.data = meas_data;

%% Plot
figure;
hold on;
plot(vth(:,1),vth(:,2),'-x');
yline(mean(vth(:,2)),'--',['Mean: ' num2str(round(mean(vth(:,2)),2)) 'V']);
title('Vth over Lifetime');
xlabel('Number Avalanches');
ylabel('Vth (V)');
grid on;
hold off;
ylim([3.2 3.4]);


%% Functions
function [ix] = findClosestIndex(Vector,Val)

[~,ix] = min(abs(Vector-Val));

end

function [meas,nums] = importVTH(filename)
dataLines = [155, 1155];

opts = delimitedTextImportOptions("NumVariables", 16, "Encoding", "UTF-8");

% Specify range and delimiter
opts.DataLines = dataLines;
opts.Delimiter = ",";

% Specify column names and types
opts.VariableNames = ["Var1", "Name", "Polarity", "Temp", "VarName5", "VarName6", "VarName7", "Var8", "Var9", "Var10", "Var11", "Var12", "Var13", "Var14", "Var15", "Var16"];
opts.SelectedVariableNames = ["Name", "Polarity", "Temp", "VarName5", "VarName6", "VarName7"];
opts.VariableTypes = ["char", "char", "double", "double", "double", "double", "double", "char", "char", "char", "char", "char", "char", "char", "char", "char"];

% Specify file level properties
opts.ExtraColumnsRule = "ignore";
opts.EmptyLineRule = "read";

% Specify variable properties
opts = setvaropts(opts, ["Var1", "Name", "Var8", "Var9", "Var10", "Var11", "Var12", "Var13", "Var14", "Var15", "Var16"], "WhitespaceRule", "preserve");
opts = setvaropts(opts, ["Var1", "Name", "Var8", "Var9", "Var10", "Var11", "Var12", "Var13", "Var14", "Var15", "Var16"], "EmptyFieldRule", "auto");

% Import the data
vth0 = readtable(filename, opts);

Vds=zeros(height(vth0),1);
Igate=Vds;
Vgate = Vds;
IDS = Vds;
Vth = Vds;

for i=1:height(vth0) 
    Vds(i) = str2double(vth0.Name(i));
    Igate(i) = vth0.Polarity(i);
    Vgate(i) = vth0.Temp(i);
    IDS(i) = vth0.VarName5(i);
    Vth(i) = vth0.VarName7(i);
end

meas = [Vgate IDS];

% Get Number of Iterations
nums = extractBetween(filename,'vth_','.csv');
nums = str2double(nums);

end