%%%%%%%%%%%%%%%%
%   Evaluation Measured NMR Data
%
%   Step 1: Load Data, perform a semimanual Phase Correction and save the data as useable .mat File
%   Here we import Labview TDMS Data. Check the function "functions/Import_FIDData" and adapt to your file format
%%%%%%%%%%%%%%%%
addpath('functions\');

clear; close all; clc;

%% Data
% % Here for example:
% % B0 = 3mT, Bp Sweep Amplitude
datapath = 'MeasData\LowField\B0_3mT_Bp_Amp';   % Folder, where the measured Data are saved
savename = '3mT_BpAmp_Exp34';                   % Savename, used for the converted .mat file

file_IDs =  [ 12     9	       7		    5	        3	        1     13];  % File IDs in wanted order (here sorted with rising Bp Current, our file is named e.g. "003_Bp")
sweep.val = [0.1  5.57	   9.735		13.89		17.75		21.585	23.15]; % measured Current from Bp sweep (or other e.g. Gradient Currents, set B0 etc)
sweep.type ='Bp';                                                               % Sweep Variable (used for pltos and for logging)
meas_avg = [1 1 1 1 1 1 1];             % number of to be averaged measurements [take care, sum(meas_avg) = length(file_IDs)]
BP_Filter_Center = 126.9e3 * ones(size(file_IDs)); % Center Frequency used for BP. Its the measured field of Hall sensor *gyromag Ratio (logged in other file)
show_plot_debug = true;     % should be always true, shows the spectra during loading/converting figure

ADC_StartTime = 7.5e-3; % s, time where evaluation of ADC data should start


%% Create Figure 
if show_plot_debug==true
    ax00_t = figure('WindowState','maximized');
    ax01_t = tiledlayout(ax00_t,'flow','TileSpacing','tight');
    title(ax01_t,'Timedata');

    ax00_s = figure('WindowState','maximized');
    ax01_s = tiledlayout(ax00_s,'flow','TileSpacing','tight');
    title(ax01_s,'Spectrum (bl=real|gr=imag)');
end

%% Read Out Data
data = cell(length(sweep.val),3);
help_array_center=[];
time=5;

for i=1:length(sweep.val)
    disp(['Step: ' num2str(i) ' of ' num2str(length(sweep.val)) ' .. rest Time: ' num2str(((length(sweep.val)-(i-1))*time)/60) ' min']);
    tic;
    BP_Filter_Center_i = BP_Filter_Center(i);
    [data_load,data_info] = LoadFilterFFTData(BP_Filter_Center_i,ADC_StartTime,file_IDs(i),datapath); % Load Data
    time = toc;

    if show_plot_debug==true

        helpplot(ax01_t,ax01_s,data_load,data_info,i,sweep);

        [~,ix] = max(real(data_load.FFT.Spec_interp(:,2)));
        help_array_center(end+1) = data_load.FFT.Freq_interp(ix);

        disp(['  - Optimum Phase (BP): ' num2str(data_load.OptPhase) '°']);

    end
    data_load = UserCheckData(data_load,data_info,ax01_t,ax01_s,i,sweep); % Semi Manual Phase Correction for Plots in Paper -> User is asked for evaluation

    data{i,1} = data_load;
    data{i,2} = data_info;
end



%% Average, if needed
for pp=1:1
    if any(meas_avg>1)

        Spec_interp_avg = [];
        Spec_avg=[];

        i_start=1;

        if sum(meas_avg)==length(file_IDs)

            if show_plot_debug==true
                ax00_avgs = figure('WindowState','maximized');
                ax01_avgs = tiledlayout(ax00_avgs,'flow','TileSpacing','tight');
                title(ax01_avgs,'Spectrum Averaged');
            end


            for i=1:length(meas_avg)
                i_ende = i_start+meas_avg(i)-1;

                spec_temp1=[];
                spec_temp2=[];

                for i1 = i_start:i_ende
                    spec_temp1 = cat(3,spec_temp1,data{i1,1}.FFT.Spec_interp);
                    spec_temp2 = cat(3,spec_temp2,data{i1,1}.FFT.Spec);
                end
                spec_temp1 = mean(spec_temp1,3);
                spec_temp2 = mean(spec_temp2,3);

                Spec_interp_avg = cat(3,Spec_interp_avg,spec_temp1);
                if i==1 || length(spec_temp2(:,1)) == length(Spec_avg(:,1,1))
                    Spec_avg = cat(3,Spec_avg,spec_temp2);
                elseif length(spec_temp2(:,1)) >= length(Spec_avg(:,1,1)) % Remove first Bin 
                    lgoal = length(Spec_avg(:,1,1));
                    lis = length(spec_temp2(:,1));
                    delta = (lis-lgoal)+1;

                    spec_temp2 = spec_temp2(delta:end,:);
                    Spec_avg = cat(3,Spec_avg,spec_temp2);
                else
                    disp('... Avg Error: FFT different length?');
                end

                if show_plot_debug==true

                    plotdata_real = movmean(real(spec_temp1(:,2)),100);
                    plotdata_imag = movmean(imag(spec_temp1(:,2)),100);
                    plotdata_abs = movmean( mean(abs(spec_temp1(:,2)),3),100);

                    span_offset = 0.75*range(plotdata_real);
                    plotdata_imag = plotdata_imag - span_offset;

                    ax0=nexttile(ax01_avgs);
                    hold on;
                    plot(ax0,data{i_start, 1}.FFT.Freq_interp,plotdata_imag,'Color',[0 0.6 0.298 0.4]);
                    plot(ax0,data{i_start, 1}.FFT.Freq_interp,plotdata_real,'Color','b');

                    ylabel(ax0,'FFT');
                    xlabel(ax0,'Hz');
                    xlim(ax0,data{i_start, 2}.Filter.Bandpass.BPFilter_freq);
                    title(ax0,[num2str( num2str(i)) ') ' sweep.type '= ' num2str(sweep.val(i_start))]);
                    drawnow;
                end
                i_start = i_ende+1;
            end

            AVG.Spec_interp_avg=Spec_interp_avg;
            AVG.Spec_avg = Spec_avg;

            saveas(ax01_s,[datapath '\SpectrumData_Averaged.png']); % Save Plot
        else
            disp('Average Stopped: Wrong Values');
            AVG=[];
        end
    else
        AVG=[];
    end
end

%% Save Data
disp('--- SAFE DATA --- ')
tic;
info.datapath = datapath;
info.IDs = file_IDs;
info.sweep=sweep;
info.meas_avg = meas_avg;
info.NMRFreqCenter = BP_Filter_Center;

data{1,3} = info;
data{2,3} = AVG;

savename = [datapath '\' savename '.mat'];
save(savename,'data','-v7.3');
% 
saveas(ax01_t,[datapath '\TimeData.png']);
saveas(ax01_s,[datapath '\SpectrumData.png']);
toc;




%% FUNCTIONS


function[data_load] = UserCheckData(data_load,data_info,ax01_t,ax01_s,i,sweep)
% Semi automated Phase Correction -> Check by User
x = input(' --> Is the automated Phasecorrection okay? [y|n]    ',"s");
if strcmp(x,'y')
    disp(' --> ok, next step <--');
else
    disp(' --> ok, manual correction <--');
    slct=2;
    data_load = singleSelectStep_ManualPhaseCorrect(data_load,slct,data_info);
    helpplot(ax01_t,ax01_s,data_load,data_info,i,sweep);
end
end



function[] = helpplot(ax0_t,ax0_s,data_load,data_info,i,sweep)

    ax0_t=nexttile(ax0_t,i);
    cla(ax0_t,'reset');
    plot(ax0_t,data_info.time,real(data_load.timedata(:,2)));
    ylabel(ax0_t,'V');
    xlabel(ax0_t,'sec');
    title(ax0_t,[num2str( num2str(i)) ') ' sweep.type '= ' num2str(sweep.val(i))  ' | opt Phase= ' num2str(data_load.OptPhase) '°']);
    xlim(ax0_t,[0 250e-3]);
    
    plotdata_real = movmean(real(data_load.FFT.Spec_interp(:,2)),100);
    plotdata_imag = movmean(imag(data_load.FFT.Spec_interp(:,2)),100);
    span_offset = 0.75*range(plotdata_real);
    plotdata_imag = plotdata_imag - span_offset;
    
    ax0_s=nexttile(ax0_s,i);
    cla(ax0_s,'reset');
    hold on;
    plot(ax0_s,data_load.FFT.Freq_interp,plotdata_imag,'Color',[0 0.6 0.298 0.4]);
    plot(ax0_s,data_load.FFT.Freq_interp,plotdata_real,'Color','b');
    ylabel(ax0_s,'FFT');
    xlabel(ax0_s,'Hz');
    xlim(ax0_s,data_info.Filter.Bandpass.BPFilter_freq);
    title(ax0_s,[num2str( num2str(i)) ') ' sweep.type '= ' num2str(sweep.val(i))  ' | opt Phase= ' num2str(data_load.OptPhase) '°']);
    hold off;
    drawnow;
end