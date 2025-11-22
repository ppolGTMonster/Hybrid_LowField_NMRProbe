function[fwhm] = help_getFWHM_interp(data,freq,freqlimit)

fwhm = zeros(length(data(1,:)),7);
% fwhm = zeros(length(data(1,:)),9);


f_stepsize = 0.1; %Hz
baseline_freqpart = 0.1 * range(freqlimit); %Hz
base_indices = floor(baseline_freqpart/f_stepsize);

for i=1:length(data(1,:))

    %Bestimme Datenbereich
    [id_start] = findClosestIndex(freq,freqlimit(1));
    [id_stopp] = findClosestIndex(freq,freqlimit(2));
    d_temp = data(id_start:id_stopp,i);
    f_temp = freq(id_start:id_stopp);

    %Interpoliere
    [f_interp,d_interp] = interpolateFFTData(f_temp,d_temp);
    % f_interp = freq(id_start):f_stepsize:freq(id_stopp);
    % d_interp = interp1(f_temp,d_temp,f_interp,'spline');

    % Berechnung Max/Baseline/
    baseline = mean([d_interp(1:base_indices)  d_interp((length(d_interp)-base_indices):end)]);
    [max_d,ix_max] = max(d_interp);
    halfMaxValue = (max_d+baseline)/2;

    % Finde die richtigen Indizes
    indices = find(d_interp >= halfMaxValue);
    leftIndex = indices(find(indices<=ix_max,1,'first'));

    d_interp_fl = fliplr(d_interp);
    [~,ix_max_fl] = max(d_interp_fl);
    indices = find(d_interp_fl >= halfMaxValue);
    rightIndex = indices(find(indices<=ix_max_fl,1,'first'));
    rightIndex = length(d_interp_fl)-rightIndex+1;






    %Fülle Return Array
    if ~isempty(leftIndex) && ~isempty(rightIndex)

        SNRdb =  help_getSNR(d_interp,f_interp,leftIndex,rightIndex);

        fwhm(i,:) =[f_interp(leftIndex) ...
                    f_interp(rightIndex) ...
                    f_interp(rightIndex)-f_interp(leftIndex) ...
                    baseline ...
                    max_d ...
                    halfMaxValue...
                    SNRdb];

        
 
    else
        fwhm(i,:) = -1 + [0 0 0 0 0 0 0];
        % fwhm(i,:) = -1 + [0 0 0 0 0 0 0 0 0];
    end

end
end


function[SNRdb] =  help_getSNR(fdata,freq,leftIndex,rightIndex)

    f_stepsize = freq(2)-freq(1);
    [max_d,ix_max] = max(fdata);
    offset = floor(0.5 * (freq(rightIndex)-freq(leftIndex))/f_stepsize);
    noise_wo_peak = [fdata(1:ix_max-offset) fdata((ix_max+offset):end)];

    % noise_power = abs(mean(noise_wo_peak));
    % SNR = max_d/noise_power;

    max_d=(max_d^2)/(1*f_stepsize);
    
    noise_power = sumsqr(noise_wo_peak)/(length(noise_wo_peak)*f_stepsize);
    SNR = max_d/noise_power;
 
    SNRdb = 10*log10(SNR);
    % SNRdb = [SNRdb max_d noise_power];
end