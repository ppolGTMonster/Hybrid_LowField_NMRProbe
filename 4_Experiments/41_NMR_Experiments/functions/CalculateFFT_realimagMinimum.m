function[fft1] = CalculateFFT_realimagMinimum(data,N)
% Calculate FFT

fft1 = fftshift(fft(data,[],1),1);
fft1 = 2/N*fft1(length(data(:,1))/2:end,:); %One sided spectrum
end

