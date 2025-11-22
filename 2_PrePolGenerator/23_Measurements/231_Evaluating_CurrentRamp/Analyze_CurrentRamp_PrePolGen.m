% %%%%%%%%%%%%%%%%%%%
%   Evaluation Setup of Polarization Generator. 
%   Here final setup (used for measurements) for non-adiabatic SwitchOff
%   The osciloscope used saves the measurement Data in a text file
%   Connection: Ch1 Trigger Bp On | Ch2 Voltage across Coil
%   Your used Osci may safe it in another way -> adapt the function "importOsciData"
%%%%%%%%%%%%%%%%%%%%%

clc; clear all; close all;

% USER Settings
Cur0_start = [23.865,21.67,19.76,17.565,15.905,13.7,11.755,9.81,7.59,5.64,3.69,1.74];   % A, The measured set DC Current during Prepolarization 
num_avgs=3; % Number of measurements at the same setting
L = 80e-6;  %H, Inductance Coil

% Chose Files
list_files = 'normal_6s_';  % Start Name of our measured files
list_index=1:36;            % Increasing number of our measured files (we named it e.g. normal_6s_1.csv), which should be evaluated
folder = 'MeasuredRamp\';


%% Load Data
Cur_legend={};
for i=1:length(Cur0_start)
    Cur_legend= [Cur_legend [num2str(round(Cur0_start(i))) ' A']];
end

numBp = length(list_files);

AVL_Bp3 = zeros(10000,length(Cur0_start),num_avgs);
Trig_Bp3 = AVL_Bp3;
UCur_Bp3 = AVL_Bp3;
time_Bp3 = AVL_Bp3;

list_index_old = list_index;
for i = 1:length(Cur0_start)

    for i2=1:num_avgs
        name = [list_files num2str(list_index_old(1)) '.csv'];
        list_index_old(1)=[];
        [Trig,UCur,time] = importOsciData([folder name]);
        Trig_Bp3(1:length(Trig),i,i2)   = Trig;
        UCur_Bp3(1:length(Trig),i,i2) = UCur;
        time_Bp3(1:length(Trig),i,i2) = time; 
    end
end

Trig_Bp3 = Trig_Bp3(1:length(Trig),:,:);
UCur_Bp3 = UCur_Bp3(1:length(Trig),:,:);
time_Bp3 = time_Bp3(1:length(Trig),:,:);


%% Moving Average
movAVG = 10;
Trig_Bp3 = movmean(Trig_Bp3,movAVG,1);

movAVG =10;
UCur_Bp3 = movmean(UCur_Bp3,movAVG,1);



%% Correct small Osci related offset in UCur
[~,idx] = min(abs(time_Bp3(:,1,1)));

for i = 1:length(Cur0_start)
    for i2=1:num_avgs
        avg = mean(UCur_Bp3(1:idx,i,i2),'omitnan'); 
        UCur_Bp3(:,i,i2) = UCur_Bp3(:,i,i2) - avg;  
    end
end

%% Calculate Integral from Induction Coil
[Cur_Bp3,constBp3] = inverseFaraday(time_Bp3,UCur_Bp3,Cur0_start);
Cur_Bp3_avg = mean(Cur_Bp3,3);
[switchTime_Bp3] = calcSwitchOffTime(time_Bp3,Cur_Bp3_avg);

%% Calculate Avalanche Voltage from part with linear slope
U_AVL_Bp3=[];

for i=1:length(Cur0_start)
    offset = round(switchTime_Bp3(i,1)/3)*1e-9;
    timespan = [switchTime_Bp3(i,2)+offset switchTime_Bp3(i,3)-offset];
    [~,index_start] = min(abs(time_Bp3(:,i)-timespan(1)),[],'omitnan');
    [~,index_stopp] = min(abs(time_Bp3(:,i)-timespan(2)),[],'omitnan');
    ddi = Cur_Bp3(index_stopp,i) - Cur_Bp3(index_start,i);
    ddt = time_Bp3(index_stopp,i) -  time_Bp3(index_start,i);    
    U_AVL_Bp3(end+1) = abs(L*ddi/ddt);
end


%% Plots

figure('WindowState','maximized');
ax=tiledlayout(1,3);
title(ax,'Different Polarization Fields');

ax=nexttile;
title('Overlay Average');
hold on;
for i=1:length(Cur0_start)
    plot(time_Bp3(:,i,1)*1e9,Cur_Bp3_avg(:,i));    
end
yline(0,':');
ylabel('Bp Current (A)');
xlabel('Time (nsec)');
legend(Cur_legend);
hold off;
xlim([-50 2500]);
ylim([-1 25]);

ax=nexttile;
plot(flipud(switchTime_Bp3(:,1)),'-x');
title('Switch Time');
ylabel('Time (ns)');
xlabel('Bp Current (A)');
set(gca,'xtick',[1:(length(Cur0_start))],'xticklabel',fliplr(Cur_legend));

ax=nexttile;
plot(fliplr(U_AVL_Bp3),'-x');
title('Induced Voltage');
ylabel('U (V)');
xlabel('Bp Current (A)');
set(gca,'xtick',[1:(length(Cur0_start))],'xticklabel',fliplr(Cur_legend));
xlim([0 (length(Cur0_start)+1)]);




%% FUNCTIONS


function [switchTime] = calcSwitchOffTime(time,I)
sz = size(I);
switchTime = [];
    for i1=1:sz(2)

        time_tmp = time(:,i1);
        I_tmp = I(:,i1);

        %Variante 2 mit 95%
        start_thres = 0.95;
        thres_I = start_thres * max(I_tmp);
        index = zerocrossing(I_tmp-thres_I,1);
        start = time_tmp(index);

        index_start = index;

        %% STOPP
        index = zerocrossing(I_tmp,index_start);
        stopp = time_tmp(index);
    
        %% Switch Time
        switchTime = [switchTime;(stopp-start) * 1e9 start stopp]; %in ns
    end
end


function[index_first] = zerocrossing(v,start)
    index = find(diff(sign(v)));
    %First Crossing
    index_first = find(index>start,1);
    index_first = index(index_first);
end


function [I,const] = inverseFaraday(t,U,I0)
szU = size(U);
dI = zeros(szU);
const = zeros(szU);
I = zeros(szU);

U(isnan(U)==true) = 0;

for i2=1:szU(2)

    for i3=1:szU(3)
        temp = -1*cumtrapz(t(:,i2,i3), U(:,i2,i3));
        dI(:,i2,i3) = temp;
        diffI = mean(temp(1:10)) - mean(temp(end-10:end),'omitnan');
        const(:,i2,i3) = ones(szU(1),1) * I0(i2)./diffI;
        I(:,i2,i3) = I0(i2) + const(:,i2,i3).*dI(:,i2,i3);
    end 
end
const = squeeze(mean(const,1));
end





