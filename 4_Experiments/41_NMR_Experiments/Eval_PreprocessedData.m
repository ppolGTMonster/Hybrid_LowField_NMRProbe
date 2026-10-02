%%%%%%%%%%%%%%%%
%   Evaluation Bp Sweep Data (as Example)
%
%   Step 2: Import preprocessed .mat-Data
%
% Important:
% Due to Git limits, it is not possible to upload the sample dataset "3mT_BpAmp_Exp34.mat" in its entirety.
% Therefore, we have split it into sub-datasets. Before you start this script, please run the script “Overcome_Size_Limit_Repo_RECOMBINEDATA.m” (MeasData folder).
% This will reassemble the data as needed here.
%
%%%%%%%%%%%%%%%%
addpath('functions\');
clc; clear all; close all;

%% User Input
gain = 800; %mV, Voltage of Frontend VGA
datapath='MeasData\LowField\B0_3mT_Bp_Amp\'; % Folder, where the measured Data are saved
file = '3mT_BpAmp_Exp34.mat';                % File 
k = 15;         % Apodization Filter
T = 500e-3;     % Apodization Filter
movVal = 15;    % moving Average value for NMR Peal eval

%% Load Data
tic;
NMRdata= loadFIDData(file,datapath,gain);
clear datapath;
toc;
disp('...Data loaded');

%% Evaluation
% Order of Data
% 'SweepVal'	'NMR Amp (au)'	'NMR Freq (Hz)'	'T2* (s)'	'Phi0 Optimizer(°)'	'Phi1 Optimizer (sec)'	'Phase Total (°)'
Sh_5mT.Z.NMRPeakRaw = evalNMRPeakRaw(NMRdata.data,movVal);

% Apodization Filter
NMRdata.data = Filter_Apodization(NMRdata.data,T,k);
% Order: k| NMR Freq | NMR max | FWHM | FWHM Start | FWHM Stopp | SNRdb
NMRdata.NMR_Apo = squeeze(NMRdata.data {3, 3}.ApoFilter.NMRPeak)';


%% Show all Measurements
close all; clc;
meas_avg = NMRdata.data{1, 3}.meas_avg;
i_start=1;

%Plot Setting
df = 400;
maxV = 0;
minV=inf;

for i1=1:size(NMRdata.data,1)

    if max(movmean(real(NMRdata.data{i1,1}.FFT.Spec_interp(:,2)),50))>maxV
        maxV = max(movmean(real(NMRdata.data{i1,1}.FFT.Spec_interp(:,2)),50));
    end

    if min(movmean(real(NMRdata.data{i1,1}.FFT.Spec_interp(:,2)),50))<minV
        minV=min(movmean(real(NMRdata.data{i1,1}.FFT.Spec_interp(:,2)),50));
    end
end

figure('WindowState','maximized');
ax0=tiledlayout(max(meas_avg),length(meas_avg),'TileSpacing','none');
title(ax0,'All Spectra');

for i=1:length(meas_avg)
    i_ende = i_start+meas_avg(i)-1;

    for i1 = i_start:i_ende

        fcntr = NMRdata.data{1, 3}.NMRFreqCenter(i1);

        num = tilenum(ax0,(i1-i_start+1),i);
        ax=nexttile(num);
        d2plot = movmean(real(NMRdata.data{i1,1}.FFT.Spec_interp(:,2)),50);
        plot(NMRdata.data{i1,1}.FFT.Freq_interp/1000, d2plot,'LineWidth',1.5);
        xline(fcntr/1000,'--');

        xlim((fcntr + [-df df])/1000);
        ylim(1.1*[minV, maxV]);
        if i1==i_start
            title(ax,['S' num2str(i) ') ' NMRdata.data{1, 3}.sweep.type  ' = '  num2str(NMRdata.data{1, 3}.sweep.val(i))]);
        end
        if i1==i_ende
            xlabel('kHz');
        else
            set(gca,'XTick',[]);
        end
        if i==1
            ylabel('V/sqrtHz');
        else
            set(gca,'YTick',[]);
        end
    end
    i_start = i_ende+1;
end


%% Plot SNR and FWHM
figure('WindowState','maximized');
ax=tiledlayout(1,4);
title(ax,'Eval Sweep');

ax=nexttile();
plot(NMRdata.data{1, 3}.sweep.val,NMRdata.NMR_Apo(:,3)*1000,'-x');
ylabel('Amp (mV/sqrtHz)');
xlabel(NMRdata.data{1, 3}.sweep.type);
title(ax,'NMR Amp Evo');
grid on;

ax=nexttile();
plot(NMRdata.data{1, 3}.sweep.val,NMRdata.NMR_Apo(:,7),'-x');
ylabel('SNR (dB)');
xlabel(NMRdata.data{1, 3}.sweep.type);
title(ax,'SNR Evo');
grid on;

ax=nexttile();
plot(NMRdata.data{1, 3}.sweep.val,NMRdata.NMR_Apo(:,4),'-x');
ylabel('FWHM (Hz)');
xlabel(NMRdata.data{1, 3}.sweep.type);
ylim([0 150]);
title(ax,'FWHM Evo');
grid on;

ax=nexttile();
plot(NMRdata.data{1, 3}.sweep.val,NMRdata.NMR_Apo(:,2)/1000,'-x');
ylabel('f (kHz)');
xlabel(NMRdata.data{1, 3}.sweep.type);
title(ax,'Peak Freq Evo');
grid on;