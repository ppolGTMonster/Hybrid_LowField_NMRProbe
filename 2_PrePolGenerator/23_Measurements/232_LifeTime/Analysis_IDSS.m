%%%%%%%%%%%%%%%%
% Aging Tests SiC FETs
% Here: Analysis IDSS (Leakage Current, when FET switched off) over Ages
%%%%%%%%%%%%%%%%

close all; clear all;clc;

%% Load Data
datapath = 'MeasuredData/idss/';
idss_files = [datapath 'idss*.csv'];
files = {'idss_0000.csv','idss_0100.csv','idss_0350.csv','idss_0750.csv','idss_2500.csv','idss_3500.csv','idss_10000.csv'};


meas_data = [];
iterNum = [];

for i=1:length(files)
    file_tmp = [datapath files{i}];

    [meas_d, iterNum_d ]= importIDSS(file_tmp);

    iterNum(end+1)  =iterNum_d;
    meas_data = cat(3,meas_data,meas_d);
end



%% Analysis
% Check at UDS=10V (approx open circuit voltage current source)
uds = 10;
idss_atUds = [];

for i=1:length(iterNum)
    [ix] = findClosestIndex(meas_data(:,1,i),uds);

    idss_atUds(end+1) = meas_data(ix,2,i);
end
idss_atUds = idss_atUds*1e12; %Change to  pA
idss_atUds = [iterNum' idss_atUds'];
idss_atUds = sortrows(idss_atUds,1);


IDS0.IDS0 = idss_atUds;
IDS0.Data = meas_data;
IDS0.Aval = iterNum;

%% Plot
close all;

figure;
hold on;
plot(idss_atUds(:,1),abs(idss_atUds(:,2)),'-x');
yline(mean(abs(idss_atUds(:,2))),'--',['Mean: ' num2str(round(mean(abs(idss_atUds(:,2))),2)) 'pA']);
title('IDSS over Lifetime @ UDS=10V');
xlabel('Number Avalanches');
ylabel('IDSS (pA)');
grid on;
hold off;


iterNum_sort = sort(iterNum);

label_txt = {};

figure;
hold on;
for i=1:length(iterNum_sort)
    ix = find(iterNum==iterNum_sort(i));
    plot(meas_data(:,1,ix), meas_data(:,2,ix)*1e12,'-x');
    xline(uds,'--','Vds(Exp)');
    label_txt{end+1} = ['Run ' num2str(iterNum_sort(i))];
end
xlabel('Vds (V)');
ylabel('Idss (pA)');
title('IDSS');
legend(label_txt);
set(gca,'XScale','log');
ylim([-500 500]);
grid on;
hold off;






%% Functions


function [ix] = findClosestIndex(Vector,Val)

[~,ix] = min(abs(Vector-Val));

end

function [meas,nums]  = importIDSS(filename)
dataLines = [152, Inf];

% Set up the Import Options and import the data
opts = delimitedTextImportOptions("NumVariables", 12, "Encoding", "UTF-8");

% Specify range and delimiter
opts.DataLines = dataLines;
opts.Delimiter = ",";

% Specify column names and types
opts.VariableNames = ["Var1", "Name", "IDSSMinYAxis", "IDSSMaxYAxis", "IDSSYAxisScale", "Var6", "Var7", "Var8", "Var9", "Var10", "Var11", "Var12"];
opts.SelectedVariableNames = ["Name", "IDSSMinYAxis", "IDSSMaxYAxis", "IDSSYAxisScale"];
opts.VariableTypes = ["char", "char", "double", "double", "double", "char", "char", "char", "char", "char", "char", "char"];

% Specify file level properties
opts.ExtraColumnsRule = "ignore";
opts.EmptyLineRule = "read";

% Specify variable properties
opts = setvaropts(opts, ["Var1", "Name", "Var6", "Var7", "Var8", "Var9", "Var10", "Var11", "Var12"], "WhitespaceRule", "preserve");
opts = setvaropts(opts, ["Var1", "Name", "Var6", "Var7", "Var8", "Var9", "Var10", "Var11", "Var12"], "EmptyFieldRule", "auto");

% Import the data
ids0 = readtable(filename, opts);

Vgs=zeros(height(ids0),1);
Igate=Vgs;
IDS = Vgs;
UDS = Vgs;

for i=1:height(ids0)
    Vgs(i)= str2double(ids0.Name(i));
    Igate(i) = ids0.IDSSMinYAxis(i);
    IDS(i) = ids0.IDSSMaxYAxis(i);
    UDS(i) = ids0.IDSSYAxisScale(i);
end

meas = [UDS IDS];

% Get Number of Iterations
nums = extractBetween(filename,'idss_','.csv');
nums = str2double(nums);


end