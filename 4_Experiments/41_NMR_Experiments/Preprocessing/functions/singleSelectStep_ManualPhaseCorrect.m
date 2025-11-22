function[d_temp] = singleSelectStep_ManualPhaseCorrect(d_temp,slct,d_info)
data_time =  d_temp.timedata(:,slct);
first_phase = d_temp.OptPhase;

phase_sweeps = 20;
[fig,idealphase_auto] = PhaseSweepPlot(data_time,0:phase_sweeps:360,...
                            d_info.Filter.Bandpass.BPFilter_freq,d_info.SampleRate,d_info.NumberOfSamples);
[phase_rng_orig] = ParseCommand('    --> Optimaler Range (°)?   ');
close(fig);
if phase_rng_orig>360 || phase_rng_orig<0
    phase_rng_orig = idealphase_auto;
    disp(['.. wrong input. Range ' num2str(phase_rng_orig) '° choosen']);
end

phase_area = phase_rng_orig + (-(phase_sweeps/2):1:phase_sweeps/2);
[fig,idealphase_auto] = PhaseSweepPlot(data_time,phase_area,d_info.Filter.Bandpass.BPFilter_freq,...
                                        d_info.SampleRate,d_info.NumberOfSamples);
disp(['.. calc Opt = ' num2str(idealphase_auto) ' °']);
[phase_ideal] = ParseCommand('    --> Ideale Phase (°)?   ');
close(fig);

if phase_ideal>phase_area(end) || phase_ideal<phase_area(1)
    phase_ideal = phase_rng_orig;
    disp(['.. wrong input. Ideal ' num2str(phase_ideal) '° choosen']);
end

final_phase = mod(first_phase + phase_ideal,360);

disp(['-> new Phase: ' num2str(final_phase) '° (old: ' num2str(first_phase) '°)']);



%Calculate new Timedomain
FFT_freq = linspace(0,1,(length(data_time)/2+1))'*d_info.SampleRate/2;
f_interp = FFT_freq(1):0.1:FFT_freq(end);
start_interp = findClosestIndex(f_interp,d_info.Filter.Bandpass.BPFilter_freq(1));
stop_interp  = findClosestIndex(f_interp,d_info.Filter.Bandpass.BPFilter_freq(2));

start = findClosestIndex(FFT_freq,d_info.Filter.Bandpass.BPFilter_freq(1));
stop  = findClosestIndex(FFT_freq,d_info.Filter.Bandpass.BPFilter_freq(2));

d_time_new = data_time *  exp(1i*deg2rad(phase_ideal));
[fft1] = CalculateFFT_realimagMinimum(d_time_new,d_info.NumberOfSamples);
[~,fft_new] = interpolateFFTData(FFT_freq,fft1);
fft_new =fft_new(start_interp:stop_interp)';
f_interp = f_interp(start_interp:stop_interp);
fft1=fft1(start:stop);

d_temp.timedata(:,slct)=d_time_new;
d_temp.OptPhase(slct)=final_phase;
d_temp.FFT.Spec_interp(:,slct) = fft_new;
d_temp.FFT.Spec(:,slct) =fft1;


end

function[fig,idealphase] = PhaseSweepPlot(data,phase_sweep,BPFilter_freq,SampleRate,SampleNumber)
freq_chosen = mean(BPFilter_freq) + 1/8 * range(BPFilter_freq)*[-1 1];
phase = phase_sweep ;%0:step_iter1:360;
phase = deg2rad(phase);
N = SampleNumber;
Fs= SampleRate;

FFT_freq = linspace(0,1,(length(data)/2+1))'*Fs/2;
f_interp = FFT_freq(1):0.1:FFT_freq(end);
start_interp = findClosestIndex(f_interp,BPFilter_freq(1));
stop_interp  = findClosestIndex(f_interp,BPFilter_freq(2));
%data_phase = zeros(length(data),length(phase))*NaN;
fft_phase = zeros((stop_interp-start_interp+1),length(phase))*NaN;

parfor i=1:length(phase)
    temp = data *  exp(1i*phase(i));
    [fft1] = CalculateFFT_realimagMinimum(temp,N);
    [~,d_interp] = interpolateFFTData(FFT_freq,fft1);
    fft_phase(:,i) =d_interp(start_interp:stop_interp)';
end
f_interp = f_interp(start_interp:stop_interp);

fwhm = help_getFWHM_interp(real(fft_phase),f_interp,BPFilter_freq);
% % Aufbau FWHM
%  1) Frequenz linke Schulter FWHM
%  2) Frequenz rechte Schulter FWHM
%  3) FWHM -> Linienbreite
%  4) Average Baseline (erste 20 &letzte 20 Werte)
%  5) Maximum im Spektrum
%  6) Halbes Maximum: (Max-Base)/2
%  7) SNR
[fig,idealphase] = helpPlot(phase,fft_phase,fwhm,f_interp,freq_chosen);
end

function[x] = ParseCommand(txt)
    x = input(txt,"s");
    x = round(str2double(x));  
end

function[FOM2,optIX] = calcFOM(peak_val,fwhm_val)
FOM2 = peak_val./fwhm_val;
FOM2 = FOM2./max(FOM2);
[~,optIX] = max(FOM2,[],'omitnan');
end

function[fig,idealphase] = helpPlot(phase,fft_phase,fwhm,FFT_freq,freq_chosen)

[FOM,idx] = calcFOM(fwhm(:,5),fwhm(:,3));
[i1] = findClosestIndex(FFT_freq,freq_chosen(1));
[i2] = findClosestIndex(FFT_freq,freq_chosen(2));
idealphase=rad2deg(phase(idx));

fft_amp_real = [min(real(fft_phase(i1:i2,:)),[],'all') max(real(fft_phase(i1:i2,:)),[],'all')];
fft_amp_imag = [min(imag(fft_phase(i1:i2,:)),[],'all') max(imag(fft_phase(i1:i2,:)),[],'all')];
fft_amp_realimag = 1.1*[min([fft_amp_real fft_amp_imag]) max([fft_amp_real fft_amp_imag])];

fig = figure('WindowState','maximized');
ax2 = tiledlayout('flow','TileSpacing','tight');

title(ax2,['Stepsize ' num2str(rad2deg(phase(2)-phase(1))) ' °']);
for i1=1:length(phase)

    plotdata_real = movmean( real( fft_phase(:,i1)    )                    ,10);
    plotdata_imag = movmean( imag( fft_phase(:,i1)    )                    ,10);
    span_offset = 0.75*range(plotdata_real);
    plotdata_imag = plotdata_imag - span_offset;

    ax=nexttile();
    hold on;
    title(ax,[num2str(rad2deg(phase(i1))) ' °']);
    plot(FFT_freq, plotdata_real);
    ylabel('Amplitude');
    xlabel('f (Hz)');
    xlim(freq_chosen);
    %ylim(fft_amp_realimag);
    xline(fwhm(i1,1),'Linestyle','--','Color','r');
    xline(fwhm(i1,2),'Linestyle','--','Color','k');
    yline(fwhm(i1,4),'--');
    yline(fwhm(i1,5),'--');
    yline(fwhm(i1,6),'--');

    %Imaginärteil
    plot(FFT_freq, plotdata_imag,'Color',[0.3608 0.8510 0.3608,0.6]);
    ylabel('Amplitude');
    xlabel('f (Hz)');
    xlim(freq_chosen);
    % ylim(fft_amp_imag);

    hold off;
end


[~,i_max_peak] = max(fwhm(:,5));
ax = nexttile;
hold on;
plot(rad2deg(phase),fwhm(:,5),'-x');
title(ax,'Peak Amplitude');
ylabel(ax,'Max Peak Value');
xlabel(ax,'added Phase °');
xline(rad2deg(phase(i_max_peak)),'--',['Ideal:' num2str(rad2deg(phase(i_max_peak))) '°'],'LabelVerticalAlignment','bottom');
xline(rad2deg(phase(idx)),'--');
xlim([min(rad2deg(phase))-10 max(rad2deg(phase))+10]);
hold off;

ax = nexttile;
plot(rad2deg(phase),fwhm(:,3),'-x');
title(ax,'NMR FWHM');
ylabel(ax,'FWHM (Hz)');
xlabel(ax,'added Phase °');
set(gca, 'YDir','reverse');
xline(rad2deg(phase(idx)),'--');
xlim([min(rad2deg(phase))-10 max(rad2deg(phase))+10]);
ylim([0 50]);

ax = nexttile;
plot(rad2deg(phase),FOM,'-x');
title(ax,'FOM');
ylabel(ax,'Trend (a.u.)');
xlabel(ax,'added Phase °');
xline(rad2deg(phase(idx)),'--');
xlim([min(rad2deg(phase))-10 max(rad2deg(phase))+10]);

drawnow;

%disp(['Optimale Phase: ' num2str(rad2deg(phase(idx))) '°']);

end
