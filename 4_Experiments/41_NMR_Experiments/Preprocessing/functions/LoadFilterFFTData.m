function[data,data_info] = LoadFilterFFTData(BP_Filter_Center,ADC_StartTime,file_ID,datapath)

%% Parameter Setup
% Filter
BP_Filter_Limit = 4000; % BP Filter
FilterOrder=4;
% Phase Correction
T_FID = 250e-3;
k_FID = 10; % k= 1/T2
% show Plots?
showplot=false;
saveFlag=false;

%% Parameter Calculated
BPFilter_freq = BP_Filter_Center + BP_Filter_Limit*[-1 1];
HalfPowerFrequency1=BPFilter_freq(1);
HalfPowerFrequency2=BPFilter_freq(2);

%% Load Data
[meas_data,meas_info] = Import_FIDData_SeqFixed(datapath,file_ID,saveFlag,[],ADC_StartTime);
disp('    ... File loaded');

%% Generate Bandpass Filter
SampleRate=meas_info.SampleRate;
BPFilter = designfilt('bandpassiir','DesignMethod','butter','FilterOrder',FilterOrder,'HalfPowerFrequency1', HalfPowerFrequency1, ...
    'HalfPowerFrequency2',HalfPowerFrequency2,'SampleRate', SampleRate);

%% Filter Data in Time Domain
data_filt_BP =  filtfilt(BPFilter,meas_data);
disp('    ... Data filtered');

%% Calculate optimum Phase for the filtered Data
[Opt_ph_BP,Opt_fwhm_BP]             = calc_opt_Phase_IntegralFOM(  data_filt_BP,        meas_info,BPFilter_freq,showplot,'');

disp(['    ... Optimum Phase found: ' num2str(Opt_ph_BP) '°']);
Opt_ph_Orig = Opt_ph_BP;


%% Correct Meas Values (Phase Correction)
meas_data = meas_data*exp(1i*deg2rad(Opt_ph_BP));
data_filt_BP =  filtfilt(BPFilter,meas_data);
timedata = [meas_data  data_filt_BP];



%% FFT data 
FFTdata = [];
FFTdatainterp=[];
fwhm2=[];

for i=1:length(timedata(1,:))

    fft_data = CalculateFFT_realimagMinimum(timedata(:,i),meas_info.NumberOfSamples);
    FFT_freq = linspace(0,1,length(fft_data))'*(meas_info.SampleRate)/2;
    
    [f_interp,d_interp] = interpolateFFTData(FFT_freq,fft_data);

    FFTdatainterp = [FFTdatainterp d_interp'];
    FFTdata = [FFTdata fft_data];
end

% Trimming the interpolated data to bandpass to save memory
start_interp = findClosestIndex(f_interp,BPFilter_freq(1));
stop_interp  = findClosestIndex(f_interp,BPFilter_freq(2));
start = findClosestIndex(FFT_freq,BPFilter_freq(1));
stop  = findClosestIndex(FFT_freq,BPFilter_freq(2));

FFT.Spec = FFTdata(start:stop,:);
FFT.Spec_interp = FFTdatainterp(start_interp:stop_interp,:);
FFT.Freq = FFT_freq(start:stop);
FFT.Freq_interp = (f_interp(start_interp:stop_interp))';
disp('    ... FFT finished');


fwhm2=[];
for i=1:length(timedata(1,:))

    temp = help_getFWHM_interp(real(FFTdatainterp(start_interp:stop_interp,i)),FFT_freq(start:stop),BPFilter_freq); 
    fwhm2 = [fwhm2;temp];
end

%% Assemble Results
Opt_ph = [Opt_ph_Orig];
i= 5;
peak_val = fwhm2(:,i)';
i= 3;
fwhm_val = fwhm2(:,i)';
i= 7;
snr_val = fwhm2(:,i)';

%% Clean Up Results
data.timedata = timedata; 
data.FFT = FFT;
data.OptPhase = Opt_ph;
data.fwhm = fwhm_val;
data.peak = peak_val;
data.SNR = snr_val;

%% Clean Up meas_info
data_info.file.path = datapath;
data_info.file.ID = file_ID;
data_info.Sequence.S1_Hall = meas_info.Block1_ms_;
data_info.Sequence.S2_Delay = meas_info.Block2;
data_info.Sequence.S3_BpOn = meas_info.Block3;
data_info.Sequence.S4_Delay1 = meas_info.Block4;
data_info.Sequence.S5_Delay2 = meas_info.Block5;
data_info.Sequence.S6_SampleTime = meas_info.Block6;
data_info.ADC_StartTime = ADC_StartTime;
data_info.NumberOfSamples = meas_info.NumberOfSamples;
data_info.SampleRate=meas_info.SampleRate;
data_info.StartDelayDAQ=meas_info.StartDelayDAQ;
data_info.RangeReadout=meas_info.RangeReadout;
data_info.SampleTime=meas_info.SampleTime;
data_info.time=meas_info.time;

data_info.Filter.Bandpass.BPFilter = BPFilter;
data_info.Filter.Bandpass.BPFilter_freq = BPFilter_freq;
data_info.Filter.Bandpass.BP_Filter_Limit = BP_Filter_Limit;

data_info.Filter.FID.T_FID = T_FID;
data_info.Filter.FID.k_FID = k_FID;

end