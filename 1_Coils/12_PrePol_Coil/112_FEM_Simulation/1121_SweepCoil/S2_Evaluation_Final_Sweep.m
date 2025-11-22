% ============================================================
% FEMM Postprocessing Script
% Imports the generated sweep Results (sweep_result.csv) and plots the result
% ============================================================


clc; clear all; close all;


% --- USER SETTINGS ---
filename = 'sweep_result_finalCoil.csv';
n_ly = 7;       % Number of sweep steps: Length of the PrePol Coil
n_nMid = 3;     % Number of sweep steps: number of layers
ch_finalCoil = [3,22]; % final Coil: n_nMid | n_ly


%% Analysis

% Load Data
[n,len,data,R,L,Bcen] = LoadCSVData(filename,n_ly, n_nMid);

% 2D Colour Plots 
figure('WindowState','maximized');
ax = tiledlayout(1,3);
title(ax, 'Simulation Prepolarization Coil');

ax = nexttile;
sig = squeeze(data(:,:,1))';
pcolor(n,len,sig);
hold on;
contour(n,len,sig,5,'LineColor','k');
a = colorbar;
shading interp;
ylabel(ax,'Length Coil [mm]');
xlabel(ax,'Number Layer (Mid)');
clim(ax,[60 250]);
title(ax,'R (mOhm)');
xline(ch_finalCoil(1),'w--','finalCoil');yline(ch_finalCoil(2),'w--');

ax = nexttile;
sig = squeeze(data(:,:,2))';
pcolor(n,len,sig);
hold on;
contour(n,len,sig,5,'LineColor','k');
a = colorbar;
shading interp;
ylabel(ax,'Length Coil [mm]');
xlabel(ax,'Number Layer (Mid)');
title(ax,'L (uH)');
xline(ch_finalCoil(1),'w--','finalCoil');yline(ch_finalCoil(2),'w--');

ax = nexttile;
sig = squeeze(data(:,:,3))';
pcolor(n,len,sig);
hold on;
contour(n,len,sig,5,'LineColor','k');
a = colorbar;
shading interp;
ylabel(ax,'Length Coil [mm]');
xlabel(ax,'Number Layer (Mid)');
title(ax,'B_P (mT)');
clim(ax,[50 80]);
xline(ch_finalCoil(1),'w--','finalCoil');yline(ch_finalCoil(2),'w--');

% 1D Plots
figure('WindowState','maximized');
ax = tiledlayout(1,3);
title(ax, 'Simulation Prepolarization Coil');
ax=nexttile;
hold on;
plot(len,R(1,:));
plot(len,R(2,:));
plot(len,R(3,:));
title(ax,'R');
xline(ch_finalCoil(2),'--','finalCoil');yline(R(getI(n,ch_finalCoil(1)),getI(len,ch_finalCoil(2))),'--');
% xline(len(5),'--','finalCoil');yline(R(2,5),'--');
legend(ax,'n=2','n=3','n=4','','');
xlabel('PrePol Coil Length (mm)');
ylabel('mOhm');


ax=nexttile;
hold on;
plot(len,L(1,:));
plot(len,L(2,:));
plot(len,L(3,:));
title(ax,'L');
xline(ch_finalCoil(2),'--','finalCoil');yline(L(getI(n,ch_finalCoil(1)),getI(len,ch_finalCoil(2))),'--');
legend(ax,'n=2','n=3','n=4','','')
xlabel('PrePol Coil Length (mm)');
ylabel('µH');

ax=nexttile;
hold on;
plot(len,Bcen(1,:));
plot(len,Bcen(2,:));
plot(len,Bcen(3,:));
title(ax,'B_P)');
xline(ch_finalCoil(2),'--','finalCoil');yline(Bcen(getI(n,ch_finalCoil(1)),getI(len,ch_finalCoil(2))),'--');
legend(ax,'n=2','n=3','n=4','','');
xlabel('PrePol Coil Length (mm)');
ylabel('mT');


function[i] = getI(vector, goal)

[~,i] = min(abs(vector-goal));

end




function[n,len,data,R,L,Bcen] = LoadCSVData(filename,n_ly, n_nMid)
% savename = [extractBefore(filename,'\') '\' 'SweepResult.mat' ];

opts = delimitedTextImportOptions("NumVariables", 5);
opts.DataLines = [2, Inf];
opts.Delimiter = ",";
opts.VariableNames = ["n", "l", "R", "L", "Bcen"];
opts.VariableTypes = ["double", "double", "double", "double", "double"];
opts.ExtraColumnsRule = "ignore";
opts.EmptyLineRule = "read";

% Import the data
SweepResult = readtable(filename, opts);
SweepResult = table2array(SweepResult);

% Reshape for easier handling
n =     reshape(SweepResult(:,1),[n_ly n_nMid]);
len =   reshape(SweepResult(:,2),[n_ly n_nMid]);
R =     reshape(SweepResult(:,3),[n_ly n_nMid]);
L =     reshape(SweepResult(:,4),[n_ly n_nMid]);
Bcen =  reshape(SweepResult(:,5),[n_ly n_nMid]);
len=len';
n=n';
R=R';
L=L';
Bcen=Bcen';

len=len(1,:);
n = n(:,1)';
data = cat(3,R,L,Bcen);



end