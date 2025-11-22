function [SNRdb] = getSNR_AmpRatio(spec,freq,frangePeak,fcntr)
% Calculation SNR in dB

if size(spec,1)<size(spec,2)
    spec=spec';
end
if size(freq,1)<size(freq,2)
    freq=freq';
end

fmax = frangePeak/2 *[-1 1] + fcntr;
fstamp = range(fmax)*2;

istart = findClosestIndex(freq,fmax(1));
istopp = findClosestIndex(freq,fmax(2));

[max_d,max_if] = max(spec(istart:istopp));

% Calculate Noise. Note the low pass (bandpass named here due to an early design) 
% -> Strip 1. and 3. third vectorpart
i_drit = round(length(freq)/(2*3));

fnoise = fcntr + fstamp/2 *[-1 1]; 

istart = findClosestIndex(freq,fnoise(1));
istopp = findClosestIndex(freq,fnoise(2));

if istopp>(length(spec)-i_drit)
    istopp = max_if + round(0.1*(length(spec)-i_drit));
end
if istart<i_drit
    istart = max_if - round(0.1*i_drit);
end

s_noise = [spec(i_drit:istart); spec(istopp:(end-i_drit))]; 


% Ratio
A_peak = max_d; 
% Noise as RMS
A_noise_rms = sqrt( sumsqr(s_noise)/length(s_noise));

SNRdb = 20*log10(A_peak/A_noise_rms);
end
