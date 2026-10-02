%%%%%%%%%%%%%%%%
% Aging Tests SiC FETs
% Here: Analysis Ciss/Coss/Crss over Ages
%%%%%%%%%%%%%%%%

close all; clear all; clc;

%% Load Data
datapath = 'MeasuredData';
files_ciss = {'ciss_0000.csv','ciss_0100.csv','ciss_0350.csv','ciss_0750.csv','ciss_1500.csv','ciss_2500.csv','ciss_3500.csv','ciss_10000.csv'};
files_coss = {'coss_0000.csv','coss_0100.csv','coss_0350.csv','coss_0750.csv','coss_1500.csv','coss_2500.csv','coss_3500.csv','coss_10000.csv'};
files_crss = {'crss_0000.csv','crss_0100.csv','crss_0350.csv','crss_0750.csv','crss_1500.csv','crss_2500.csv','crss_3500.csv','crss_10000.csv'};

ciss_data = [];coss_data = [];crss_data = [];iterNum = [];

for i=1:length(files_ciss)
    file_tmp = [datapath  '\ciss\' files_ciss{i}];
    [meas_d, iterNum_d ]= importC(file_tmp);
    iterNum(end+1)  =iterNum_d;
    ciss_data = cat(3,ciss_data,meas_d);

    file_tmp = [datapath  '\coss\' files_coss{i}];
    [meas_d, iterNum_d ]= importC(file_tmp);
    %iterNum(end+1)  =iterNum_d;
    coss_data = cat(3,coss_data,meas_d);

    file_tmp = [datapath '\crss\'  files_crss{i}];
    [meas_d, iterNum_d ]= importC(file_tmp);
    %iterNum(end+1)  =iterNum_d;
    crss_data = cat(3,crss_data,meas_d);
end

clear meas_d file_tmp file_tmp iterNum_d i files_ciss files_crss files_coss ciss_files coss_files crss_files 

%% Analysis
% Check  at UDS=7V (approx working point of coil in cc-mode)
uds = 7;
c_atUds = [];

for i=1:length(iterNum)
    [ix_ciss] = findClosestIndex(ciss_data(:,1,i),uds);
    [ix_coss] = findClosestIndex(coss_data(:,1,i),uds);
    [ix_crss] = findClosestIndex(crss_data(:,1,i),uds);

    temp = [ciss_data(ix_ciss,2,i) coss_data(ix_coss,2,i) crss_data(ix_crss,2,i)];
    c_atUds = [c_atUds; temp];
end

c_atUds = [iterNum' c_atUds];
c_atUds = sortrows(c_atUds,1);

%% Plot
close all;
iterNum_sort = sort(iterNum);
label_txt = {};
uds = 7;

figure;
ax0 = tiledlayout(3,1);
title(ax0,'C over Lifetime');

ax1 = nexttile();
hold on;
for i=1:length(iterNum_sort)
    ix = find(iterNum==iterNum_sort(i));
    data_temp = ciss_data(:,:,ix);
    [ix_uds] = findClosestIndex(data_temp(:,1),uds);
    if i==length(iterNum_sort)
        plot(ax1,data_temp(:,1),1e9*data_temp(:,2),'-o');
    else
        plot(ax1,data_temp(:,1),1e9*data_temp(:,2),'-x');
    end
    label_txt{end+1} = ['Run ' num2str(iterNum_sort(i))];
end
xlabel(ax1,'Vds (V)');
ylabel(ax1,'C (pF)');
title(ax1,'Ciss');
xline(ix_uds,'--','Vds(Exp)');
% legend(label_txt);
set(gca,'XScale','log');
% set(gca,'YScale','log');
grid on;
hold off;

ax1 = nexttile();
hold on;
for i=1:length(iterNum_sort)
    ix = find(iterNum==iterNum_sort(i));
    data_temp = coss_data(:,:,ix);
    [ix_uds] = findClosestIndex(data_temp(:,1),uds);

    if i==length(iterNum_sort)
        plot(ax1,data_temp(:,1),1e9*data_temp(:,2),'-o');
    else
        plot(ax1,data_temp(:,1),1e9*data_temp(:,2),'-x');
    end
end
xlabel(ax1,'Vds (V)');
ylabel(ax1,'C (pF)');
title(ax1,'Coss');
xline(ix_uds,'--','Vds(Exp)');
% legend(label_txt);
set(gca,'XScale','log');
% set(gca,'YScale','log');
grid on;
hold off;

ax1 = nexttile();
hold on;
for i=1:length(iterNum_sort)
    ix = find(iterNum==iterNum_sort(i));
    data_temp = crss_data(:,:,ix);
        [ix_uds] = findClosestIndex(data_temp(:,1),uds);

    if i==length(iterNum_sort)
        plot(ax1,data_temp(:,1),1e9*data_temp(:,2),'-o');
    else
        plot(ax1,data_temp(:,1),1e9*data_temp(:,2),'-x');
    end
end
xlabel(ax1,'Vds (V)');
ylabel(ax1,'C (pF)');
title(ax1,'Crss');
xline(ix_uds,'--','Vds(Exp)');
legend(label_txt);
set(gca,'XScale','log');
% set(gca,'YScale','log');
grid on;
hold off;



figure;
hold on;
plot(c_atUds(:,1),1e9*c_atUds(:,2),'-x');
plot(c_atUds(:,1),1e9*c_atUds(:,3),'-x');
plot(c_atUds(:,1),1e9*c_atUds(:,4),'-x');

title(['C over Lifetime @ VDS ' num2str(uds) ' V']);
xlabel('Number Avalanches');
ylabel('C (pF)');
legend('Ciss','Coss','Crss');
grid on;
hold off;



    C0.C0 = c_atUds;
    C0.ciss = ciss_data;
    C0.coss = coss_data;
    C0.crss = crss_data;

%% Functions

function [ix] = findClosestIndex(Vector,Val)

[~,ix] = min(abs(Vector-Val));

end

function [meas, nums] = importC(filename)
dataLines = [155, Inf];


% Set up the Import Options and import the data
opts = delimitedTextImportOptions("NumVariables", 11, "Encoding", "UTF-8");

% Specify range and delimiter
opts.DataLines = dataLines;
opts.Delimiter = " ";

% Specify column names and types
opts.VariableNames = ["Var1", "VarName2", "VarName3", "VarName4", "VarName5", "VarName6", "VarName7", "VarName8", "VarName9", "VarName10", "VarName11"];
opts.SelectedVariableNames = ["VarName2", "VarName3", "VarName4", "VarName5", "VarName6", "VarName7", "VarName8", "VarName9", "VarName10", "VarName11"];
opts.VariableTypes = ["char", "char", "double", "char", "char", "double", "double", "double", "double", "double", "double"];

% Specify file level properties
opts.ExtraColumnsRule = "ignore";
opts.EmptyLineRule = "read";
opts.ConsecutiveDelimitersRule = "join";
opts.LeadingDelimitersRule = "ignore";

% Specify variable properties
opts = setvaropts(opts, ["Var1", "VarName2", "VarName4", "VarName5"], "WhitespaceRule", "preserve");
opts = setvaropts(opts, ["Var1", "VarName2", "VarName4", "VarName5"], "EmptyFieldRule", "auto");
opts = setvaropts(opts, ["VarName3", "VarName6", "VarName7", "VarName8", "VarName9", "VarName10"], "TrimNonNumeric", true);
opts = setvaropts(opts, ["VarName3", "VarName6", "VarName7", "VarName8", "VarName9", "VarName10"], "ThousandsSeparator", ",");

% Import the data
cin = readtable(filename, opts);


VDS=zeros(height(cin),1);
CISS=VDS;

for i=1:height(cin)
    VDS(i) = cin.VarName10(i);
    CISS(i) = cin.VarName7(i);
end

meas = [VDS CISS];

% Get Number of Iterations
if contains(filename,'coss')
    nums = extractBetween(filename,'coss_','.csv');
elseif contains(filename,'ciss')
    nums = extractBetween(filename,'ciss_','.csv');
elseif contains(filename,'crss')
    nums = extractBetween(filename,'crss_','.csv');
else
    nums='';
end
nums = str2double(nums);
end