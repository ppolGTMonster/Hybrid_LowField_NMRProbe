function[NMRPeak] = evalNMRPeakRaw(data,movVal)
% Analyze NMR Peak

sweepVal = data{1, 3}.sweep.val;

NMRPeak = [];
for i=1:length(data(:,1))
    FFTData = movmean(abs(data{i, 1}.FFT.Spec_interp(:,2)),movVal); % change to abs, since phase correction not perfect all the time
    FFTfreq = data{i, 1}.FFT.Freq_interp(:,1); 

    FFTData(FFTfreq<0)=0; % delete spectrum for <0 Hz

    [NMRmax,ix] = max(FFTData);

    NMRfreq = FFTfreq(ix);    

    [fwhm,SNRdb] = calcFWHM(FFTData,FFTfreq,data{i,2}.Filter.Bandpass.BPFilter_freq);
    temp = [sweepVal(i) NMRfreq NMRmax fwhm SNRdb];
    % Order:  SweepVal | NMR Freq | NMR Max | FWHM | FWHM Start | FWHM Stopp | SNR
    NMRPeak = [NMRPeak; temp];
end


end