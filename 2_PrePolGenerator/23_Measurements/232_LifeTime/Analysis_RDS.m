%%%%%%%%%%%%%%%%
% Aging Tests SiC FETs
% Here: Analysis R DS over Ages
%%%%%%%%%%%%%%%%

close all; clear all; clc;

%% Load Data
datapath = 'MeasuredData/ids/';
files = {'ids_0000.csv','ids_0100.csv','ids_0350.csv','ids_0750.csv','ids_1500.csv','ids_2500.csv','ids_3500.csv','ids_10000.csv'};

NumSweeps=17;
NumPointsPerSweep=101;


meas_data = [];
iterNum = [];

for i=1:length(files)

    file_tmp = [datapath files{i}];
    [meas_d, iterNum_d ]= importIDS(file_tmp,NumSweeps, NumPointsPerSweep);

    iterNum(end+1)  =iterNum_d;
    meas_data = cat(4,meas_data,meas_d);
end

clear meas_d file_tmp files iterNum_d i 

%% Analysis
fitRange = [0.1, 1.0]; % Range, where RDSon is fitted (linear area) 
RDSon = [];

for i1=1:length(iterNum)

        temp = meas_data(:,:,:,i1);
        RDSon_temp = [];

        for i2=1:length(temp(1,:,1))

            ids = temp(:,i2,3);
            vds = temp(:,i2,4);
            vgate = temp(:,i2,2);
            i_start = findClosestIndex(vds,fitRange(1));
            i_stopp = findClosestIndex(vds,fitRange(2));

            ids = ids(i_start:i_stopp);
            vds = vds(i_start:i_stopp);

            p = polyfit(ids, vds, 1); %Linearer Fit
            RDSon_temp(end+1) = p(1) *1000; %mOhm
        end
        RDSon = [RDSon; RDSon_temp];
end


Vgate = mean(meas_data(:,:,2,1),1);

choose_Vgate = 14.5; % Operating Point PrePol Gen
i= findClosestIndex(Vgate,choose_Vgate);

RDSon_choose = [iterNum' RDSon(:,i)];
RDSon_choose  =sortrows(RDSon_choose,1);

VDS =   squeeze(meas_data(:,i,4,:));
IDS =   squeeze(meas_data(:,i,3,:));
  

R0.R0 = RDSon_choose;
R0.IDS=IDS;
R0.VDS=VDS;

%% Plot
figure;
hold on;
plot(RDSon_choose(:,1),RDSon_choose(:,2),'-x');
yline(mean(RDSon_choose(:,2)),'--',['Mean: ' num2str(round(mean(RDSon_choose(:,2)),2)) 'mOhm']);
title(['RDSon over Lifetime @ Vgate=' num2str(choose_Vgate) 'V']);
xlabel('Number Avalanches');
ylabel('RDSon (mOhm)');
grid on;
hold off;
ylim([160 190]);







%% Functions

function [ix] = findClosestIndex(Vector,Val)

    [~,ix] = min(abs(Vector-Val));

end

function [meas, nums] = importIDS(filename,NumSweeps, NumPointsPerSweep)

dataLines = [155, 1871];

opts = delimitedTextImportOptions("NumVariables", 19, "Encoding", "UTF-8");

% Specify range and delimiter
opts.DataLines = dataLines;
opts.Delimiter = ",";

% Specify column names and types
opts.VariableNames = ["Var1", "Name", "Polarity", "Temp", "VarName5", "VarName6", "Var7", "Var8", "Var9", "Var10", "Var11", "Var12", "Var13", "Var14", "Var15", "Var16", "Var17", "Var18", "Var19"];
opts.SelectedVariableNames = ["Name", "Polarity", "Temp", "VarName5", "VarName6"];
opts.VariableTypes = ["char", "char", "double", "double", "double", "double", "char", "char", "char", "char", "char", "char", "char", "char", "char", "char", "char", "char", "char"];

% Specify file level properties
opts.ExtraColumnsRule = "ignore";
opts.EmptyLineRule = "read";

% Specify variable properties
opts = setvaropts(opts, ["Var1", "Name", "Var7", "Var8", "Var9", "Var10", "Var11", "Var12", "Var13", "Var14", "Var15", "Var16", "Var17", "Var18", "Var19"], "WhitespaceRule", "preserve");
opts = setvaropts(opts, ["Var1", "Name", "Var7", "Var8", "Var9", "Var10", "Var11", "Var12", "Var13", "Var14", "Var15", "Var16", "Var17", "Var18", "Var19"], "EmptyFieldRule", "auto");

% Import the data
ids0000 = readtable(filename, opts);

Igate=zeros(height(ids0000),1);
Vgate=Igate;
IDS = Igate;
VDS = Igate;
Ta = Igate;

for i=1:height(ids0000)
    Igate(i) = str2double(ids0000.Name(i));
    Vgate(i) = ids0000.Polarity(i);
    IDS(i) = ids0000.Temp(i);
    VDS(i) = ids0000.VarName5(i);
    Ta(i) = ids0000.VarName6(i);
end

% Reshapen needed, as all meaurements in one row
Igate = reshape(Igate,[NumPointsPerSweep NumSweeps]);
Vgate = reshape(Vgate,[NumPointsPerSweep NumSweeps]);
IDS = reshape(IDS,[NumPointsPerSweep NumSweeps]);
VDS = reshape(VDS,[NumPointsPerSweep NumSweeps]);
Ta = reshape(Ta,[NumPointsPerSweep NumSweeps]);

temp = cat(3,Igate,Vgate);
temp = cat(3,temp,IDS);
temp = cat(3,temp, VDS);
temp = cat(3,temp, Ta);

meas = temp;


% Get Number of Iterations
nums = extractBetween(filename,'ids_','.csv');
nums = str2double(nums);

end