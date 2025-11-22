function[data] = Filter_Apodization(data,T1,k)
% Sweep through data & apply Apodization Filter

NMRPeak = [];
for i=1:length(data(:,1))
    NMRPeakT = [];
    for ik=1:length(k)

        [data{i, 1}.ApoFilt.timedata,data{i, 1}.ApoFilt.a0] = apofilt(data{i, 2}.time ,data{i, 1}.timedata(:,2),T1,k(ik));
        
        dt=diff(data{i, 2}.time(1:2)); %s
        faxis=linspace(-0.5/dt,0.5/dt,length(data{i, 2}.time(:,1)));
        
        ix = findClosestIndex(faxis,0);
        faxis=faxis(ix:end);
        [fft1] = CalculateFFT_realimagMinimum(data{i, 1}.ApoFilt.timedata,length(faxis));
        % Evaluate peaks
        [NMRAmp,ix] = max(abs(fft1));
        NMRFreq = faxis(ix);
        [fwhm,SNRdb] = calcFWHM(abs(fft1),faxis,data{i,2}.Filter.Bandpass.BPFilter_freq);
        NMRPeakT = [NMRPeakT; k(ik) NMRFreq NMRAmp fwhm SNRdb];
    end

    NMRPeak = cat(3,NMRPeak,NMRPeakT);
end
data{3,3}.ApoFilter.NMRPeak = NMRPeak;
data{3,3}.ApoFilter.T1 = T1;
data{3,3}.ApoFilter.k = k;

end

