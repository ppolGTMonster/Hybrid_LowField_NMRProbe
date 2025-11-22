function[fwhm,SNRdb] = calcFWHM(data,freq,freqlimit)
% Calculate FWHM

f_stepsize = mean(diff(freq)); %Hz
baseline_freqpart = 0.1 * range(freqlimit); %Hz
base_indices = floor(baseline_freqpart/f_stepsize);

% Choose data area
[id_start] = findClosestIndex(freq,freqlimit(1));
[id_stopp] = findClosestIndex(freq,freqlimit(2));
d_temp = data(id_start:id_stopp);
f_temp = freq(id_start:id_stopp);

d_temp = real(d_temp)'; % analyze only real part

% calculation Max / Baseline 
baseline = mean([d_temp(1:base_indices)  d_temp((length(d_temp)-base_indices):end)]);

[max_d,ix_max] = max(d_temp);
halfMaxValue = (max_d+baseline)/2;

% search the correct indices for linewidth 
indices = find(d_temp >= halfMaxValue);
leftIndex = indices(find(indices<=ix_max,1,'first'));

d_temp_fl = fliplr(d_temp);
[~,ix_max_fl] = max(d_temp_fl);
indices = find(d_temp_fl >= halfMaxValue);
rightIndex = indices(find(indices<=ix_max_fl,1,'first'));
rightIndex = length(d_temp_fl)-rightIndex+1;

fwhm = [f_temp(rightIndex)-f_temp(leftIndex) f_temp(rightIndex) f_temp(leftIndex)];

[SNRdb] = getSNR_AmpRatio(d_temp,f_temp,2*fwhm(1),f_temp(ix_max));


end

