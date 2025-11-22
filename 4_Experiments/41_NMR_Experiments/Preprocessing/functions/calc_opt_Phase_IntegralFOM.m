function[Optimum_phase,Optimum_fwhm] = calc_opt_Phase_IntegralFOM(data,meas_info,BPFilter_freq,showplot,titleTXT)

step_iter1 = 20; 
step_iter2 = 1; 

freq_chosen = mean(BPFilter_freq) + 1/10 * range(BPFilter_freq)*[-1 1];

phase = 0:step_iter1:360;
phase = deg2rad(phase);
N = meas_info.NumberOfSamples;
Fs= meas_info.SampleRate;   

data_phase = zeros(length(data),length(phase))*NaN;
fft_phase = zeros((length(data)/2+1),length(phase))*NaN;

FFT_freq = linspace(0,1,length(fft_phase(:,1)))'*Fs/2;

parfor i=1:length(phase)
    temp = data *  exp(1i*phase(i));
    [fft1] = CalculateFFT_realimagMinimum(temp,N);
    fft_phase(:,i) = fft1; 
end

fwhm = help_getFWHM_interp(real(fft_phase),FFT_freq,BPFilter_freq); 
% % Structure FWHM
%  1) Frequency left shoulder FWHM
%  2) Frequency right shoulder FWHM
%  3) FWHM -> Line width
%  4) Average baseline (first 20 & last 20 values)
%  5) Maximum in  spectrum
%  6) Half maximum: (Max-Base)/2
%  7) SNR

% Algorithm for finding the promising area
peak_val = fwhm(:,5);
fwhm_val = fwhm(:,3);
[FOM,idx] = calcFOM(peak_val,fwhm_val);

if idx == 1
    idx_start = idx;
else
    idx_start=idx-1;
end

if idx == length(phase)
    idx_stopp = idx;
else
    idx_stopp=idx+1;
end

phase2 = phase(idx_start):deg2rad(step_iter2):phase(idx_stopp);

data_phase2 = zeros(length(data),length(phase2))*NaN;
fft_phase2 = zeros((length(data)/2)+1,length(phase2))*NaN;

FFT_freq2 = linspace(0,1,length(fft_phase2(:,1)))'*Fs/2;

parfor i=1:length(phase2)
    temp = data *  exp(1i*phase2(i));
    fft_phase2(:,i)  = CalculateFFT_realimagMinimum(temp,N);
    % data_phase2(:,i) = temp;
end

fwhm2 = help_getFWHM_interp(real(fft_phase2),FFT_freq2,BPFilter_freq); 

% Chose optimum phase
[FOM2,idx] = calcFOM(fwhm2(:,5),fwhm2(:,3));
Optimum_phase = rad2deg(phase2(idx));
Optimum_fwhm = fwhm2(idx,:);

% For Plots
peak_val = fwhm(:,5);
fwhm_val = fwhm(:,3);

FOM = peak_val./fwhm_val;
FOM = FOM./max(FOM);


[~,optphase] = calcFOM_Integral(phase,fft_phase,FFT_freq,freq_chosen,showplot);
Optimum_phase = optphase;

temp = data *  exp(1i * deg2rad(Optimum_phase));
fft_temp = CalculateFFT_realimagMinimum(temp,N);

Optimum_fwhm = help_getFWHM_interp(real(fft_temp),FFT_freq2,BPFilter_freq); 

if showplot==true
    helpPlot(phase,fft_phase,fwhm,FFT_freq,freq_chosen,titleTXT);
    
    figure('Position',[48,279,1366,578]);
    ax = tiledlayout(2,4);
    title(ax, titleTXT);

    % All
    ax = nexttile;
    hold on;
    plot(rad2deg(phase),fwhm(:,5),'-x');
    title(ax,'Peak Amplitude');
    ylabel(ax,'Max Peak Value');
    xlabel(ax,'added Phase °');
    xline(rad2deg(phase2(idx)),'--');
    hold off;
    
    ax = nexttile;
    plot(rad2deg(phase),fwhm(:,3),'-x');
    title(ax,'NMR FWHM');
    ylabel(ax,'FWHM (Hz)');
    xlabel(ax,'added Phase °');
    set(gca, 'YDir','reverse');
    xline(rad2deg(phase2(idx)),'--');  
    
    ax = nexttile;
    plot(rad2deg(phase),FOM,'-x');
    title(ax,'FOM');
    ylabel(ax,'Trend (a.u.)');
    xlabel(ax,'added Phase °');
    xline(rad2deg(phase2(idx)),'--');

    ax = nexttile;
    plot(rad2deg(phase),fwhm(:,7),'-x');
    title(ax,'SNR');
    ylabel(ax,'dB');
    xlabel(ax,'added Phase °');
    xline(rad2deg(phase2(idx)),'--');

    % Optimum
    ax = nexttile;
    hold on;
    plot(rad2deg(phase2),fwhm2(:,5),'-x');
    title(ax,'Peak Amplitude');
    ylabel(ax,'Max Peak Value');
    xlabel(ax,'added Phase °');
    xline(rad2deg(phase2(idx)),'--');
    hold off;
    
    ax = nexttile;
    plot(rad2deg(phase2),fwhm2(:,3),'-x');
    title(ax,'NMR FWHM');
    ylabel(ax,'FWHM (Hz)');
    xlabel(ax,'added Phase °');
    set(gca, 'YDir','reverse');
    xline(rad2deg(phase2(idx)),'--');  
    
    ax = nexttile;
    plot(rad2deg(phase2),FOM2,'-x');
    title(ax,'FOM');
    ylabel(ax,'Trend (a.u.)');
    xlabel(ax,'added Phase °');
    xline(rad2deg(phase2(idx)),'--');

    ax = nexttile;
    plot(rad2deg(phase2),fwhm2(:,7),'-x');
    title(ax,'SNR');
    ylabel(ax,'dB');
    xlabel(ax,'added Phase °');
    xline(rad2deg(phase2(idx)),'--');
    drawnow; 
end


end

function[FOM2,optIX] = calcFOM(peak_val,fwhm_val)
    FOM2 = peak_val./fwhm_val;
    FOM2 = FOM2./max(FOM2);
    [~,optIX] = max(FOM2,[],'omitnan'); 
end

function[] = helpPlot(phase,fft_phase,fwhm,FFT_freq,freq_chosen,titleTXT)
[i1] = findClosestIndex(FFT_freq,freq_chosen(1));
[i2] = findClosestIndex(FFT_freq,freq_chosen(2));

fft_amp_real = [min(real(fft_phase(i1:i2,:)),[],'all') max(real(fft_phase(i1:i2,:)),[],'all')];
fft_amp_imag = [min(imag(fft_phase(i1:i2,:)),[],'all') max(imag(fft_phase(i1:i2,:)),[],'all')]; 
fft_amp_abs =  [min( abs(fft_phase(i1:i2,:)),[],'all') max( abs(fft_phase(i1:i2,:)),[],'all')];

fft_amp_realimag = 1.1*[min([fft_amp_real fft_amp_imag]) max([fft_amp_real fft_amp_imag])];

figure('WindowState','maximized');
ax2 = tiledlayout('flow','TileSpacing','tight');
title(ax2,titleTXT);
for i1=1:length(phase)
    ax=nexttile();
    hold on;
    title(ax,[num2str(rad2deg(phase(i1))) ' °']);  
    plot(FFT_freq,      real(fft_phase(:,i1)));
    ylabel('Amplitude');
    xlabel('f (Hz)');
    xlim(freq_chosen);
    ylim(fft_amp_realimag);
    xline(fwhm(i1,1),'Linestyle','--','Color','r');
    xline(fwhm(i1,2),'Linestyle','--','Color','k');
    yline(fwhm(i1,4),'--');
    yline(fwhm(i1,5),'--');
    yline(fwhm(i1,6),'--');

    %Imaginary Part
    plot(FFT_freq,      imag(fft_phase(:,i1)),'Color',[0.3608 0.8510 0.3608,0.6]);
    ylabel('Amplitude');
    xlabel('f (Hz)');
    xlim(freq_chosen);
    hold off;

end

end



